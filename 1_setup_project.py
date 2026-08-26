#!/usr/bin/env python3
"""Register a prepared OpenMM system with AdaptiveMD.

The normal PDB-ID workflow is::

    python prepare_pdb_md.py --pdb-id 1UBQ
    python 1_setup_project.py --project 1ubq-md --prepared-dir prepared/1ubq

This step only loads the small preparation inputs into MongoDB.  It does not
create trajectories or start a worker; run ``3_run.py`` explicitly when the
compute allocation is ready.  Without ``--prepared-dir`` the original,
repository-bundled alanine example is used.

Usage:
    python 1_setup_project.py [--project alanine-demo]
    python 1_setup_project.py --project 1ubq-md --prepared-dir prepared/1ubq \
        --output-stride 100
"""

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--project', default='alanine-demo',
                    help='project name (default: alanine-demo)')
    ap.add_argument('--dblocation', default='localhost:27017',
                    help='MongoDB host:port (default: localhost:27017)')
    ap.add_argument('--shared-path', default=None,
                    help='project sandbox (default: ~/admd/<project>)')
    ap.add_argument('--prepared-dir', default=None,
                    help='directory produced by prepare_pdb_md.py')
    ap.add_argument('--output-stride', type=int, default=None,
                    help='native MD steps between saved frames (manifest or 100 for prepared systems)')
    ap.add_argument('--platform', choices=['CPU', 'CUDA', 'OpenCL', 'Reference', 'fastest'],
                    default='CPU', help='OpenMM platform')
    ap.add_argument('--report-interval', type=int, default=100,
                    help='energy/report interval in native steps')
    ap.add_argument('--equilibration-steps', type=int, default=1000,
                    help='unreported thermalisation steps before each trajectory')
    ap.add_argument('--no-minimize', action='store_true',
                    help='skip per-trajectory energy minimisation (not recommended)')
    ap.add_argument('--analysis-selection', default='protein',
                    help='MDTraj selection for the analyzed output (default: protein)')
    ap.add_argument('--delete', action='store_true',
                    help='delete the project (and all its data) first')
    args = ap.parse_args()

    if args.output_stride is not None and args.output_stride < 1:
        ap.error('--output-stride must be positive')
    if args.report_interval < 1:
        ap.error('--report-interval must be positive')
    if args.equilibration_steps < 0:
        ap.error('--equilibration-steps cannot be negative')

    from adaptivemd import Project, File
    from adaptivemd.engine.openmm import OpenMMEngine
    from adaptivemd.analysis.pyemma import PyEMMAAnalysis
    from adaptivemd.mongodb import MongoDBStorage

    MongoDBStorage.set_location(args.dblocation)

    if args.delete:
        print('Deleting project `%s` ...' % args.project)
        Project.delete(args.project)

    # ------------------------------------------------------------------
    # Resolve the three-file filesystem contract.
    # ------------------------------------------------------------------
    if args.prepared_dir:
        sys_dir = os.path.abspath(os.path.expanduser(args.prepared_dir))
        required = ['topology.pdb', 'system.xml', 'integrator.xml']
        manifest = {}
        manifest_path = os.path.join(sys_dir, 'manifest.json')
        if os.path.exists(manifest_path):
            with open(manifest_path) as handle:
                manifest = json.load(handle)
        if args.output_stride is None:
            args.output_stride = manifest.get('storage_policy', {}).get(
                'output_stride_native_steps', 100)
        if manifest and manifest.get('status') != 'prepared':
            sys.exit('prepared directory status is `%s`; rerun '
                     'prepare_pdb_md.py after fixing its recorded error' %
                     manifest.get('status'))
    else:
        # The legacy alanine example remains useful as a tiny smoke test.
        sys_dir = os.path.join(HERE, 'system', 'alanine')
        required = ['alanine_clean.pdb', 'system.xml', 'integrator.xml']
        if args.output_stride is None:
            args.output_stride = 1
        manifest = {}

    if args.output_stride < 1:
        ap.error('resolved output stride must be positive')

    for filename in required:
        if not os.path.exists(os.path.join(sys_dir, filename)):
            if args.prepared_dir:
                sys.exit('missing %s in prepared directory %s; run '
                         '`python prepare_pdb_md.py ...` first' %
                         (filename, sys_dir))
            sys.exit('missing %s; run `python system/alanine/make_system.py`' %
                     filename)

    if args.shared_path is None:
        args.shared_path = os.path.expanduser('~/admd/%s' % args.project)

    project = Project(args.project)
    print('Project `%s` (shared path: %s)' % (project.name, args.shared_path))
    project.initialize({'shared_path': args.shared_path})

    pdb_file = File('file://' + os.path.join(sys_dir, required[0])) \
        .named('initial_pdb').load()
    system_file = File('file://' + os.path.join(sys_dir, 'system.xml')).load()
    integrator_file = File('file://' + os.path.join(sys_dir, 'integrator.xml')).load()

    # A full-coordinate output is required for adaptive frame branching.  A
    # coarse stride is intentional: storing every 2 fs frame for a solvated
    # protein can exhaust a small filesystem very quickly.
    equilibration = ' --equilibration-steps %d' % args.equilibration_steps
    minimization = '' if args.no_minimize else ' --minimize'
    engine = OpenMMEngine(
        pdb_file=pdb_file,
        system_file=system_file,
        integrator_file=integrator_file,
        args='-r --report-interval %d -p %s%s%s' %
             (args.report_interval, args.platform, minimization, equilibration),
    ).named('openmm')
    engine.add_output_type('master', 'master.dcd', args.output_stride)
    engine.add_output_type('protein', 'protein.dcd', args.output_stride,
                            selection=args.analysis_selection)

    # Backbone torsions are a sensible default for a protein PDB.  For a
    # nucleic-acid/ligand-specific project, change both this feature and the
    # selection to a descriptor appropriate to that force field.
    modeller = PyEMMAAnalysis(
        engine=engine,
        outtype='protein',
        features={'add_backbone_torsions': None},
    ).named('pyemma')

    project.generators.add([engine, modeller])

    print('Project setup finished. Generators: %s' %
          [g.name for g in project.generators])
    print('Trajectory output stride: %d native steps' % args.output_stride)
    print('No MD was run. Next: python 3_run.py --project %s' % args.project)
    project.close()


if __name__ == '__main__':
    main()
