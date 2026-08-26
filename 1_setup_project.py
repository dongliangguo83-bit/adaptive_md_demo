#!/usr/bin/env python
"""
Step 1 -- create the AdaptiveMD project and register everything:

  * the alanine dipeptide system files (PDB + OpenMM system/integrator XML)
  * the OpenMM engine (including its output trajectory types)
  * the PyEMMA-based MSM analysis generator (the "modeller")

Run this once (it is idempotent -- re-running it just re-loads the
project). Requires a running MongoDB (see setup.sh).

Usage:
    python 1_setup_project.py [--project alanine-demo] [--dblocation localhost:27017]
                              [--shared-path ~/admd/alanine-demo] [--delete]
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project', default='alanine-demo',
                    help='project name (default: alanine-demo)')
    ap.add_argument('--dblocation', default='localhost:27017',
                    help='MongoDB host:port (default: localhost:27017)')
    ap.add_argument('--shared-path',
                    default=os.path.expanduser('~/admd/alanine-demo'),
                    help='base folder for the project sandbox')
    ap.add_argument('--delete', action='store_true',
                    help='delete the project (and all its data) first')
    args = ap.parse_args()

    from adaptivemd import Project, File
    from adaptivemd.engine.openmm import OpenMMEngine
    from adaptivemd.analysis.pyemma import PyEMMAAnalysis
    from adaptivemd.mongodb import MongoDBStorage

    MongoDBStorage.set_location(args.dblocation)

    if args.delete:
        print('Deleting project `%s` ...' % args.project)
        Project.delete(args.project)

    project = Project(args.project)
    print('Project `%s` (shared path: %s)' % (project.name, args.shared_path))

    # first-time initialisation creates the DB stores + configuration
    project.initialize({'shared_path': args.shared_path})

    # ------------------------------------------------------------------
    # system files
    # ------------------------------------------------------------------
    # NOTE: use the *clean* PDB (standard ACE/ALA/NME residues, correct
    # box) produced by `system/alanine/make_system.py` together with the
    # matching system.xml / integrator.xml.
    sys_dir = os.path.join(HERE, 'system', 'alanine')
    for f in ['alanine_clean.pdb', 'system.xml', 'integrator.xml']:
        if not os.path.exists(os.path.join(sys_dir, f)):
            sys.exit('missing %s - run `python system/alanine/make_system.py`' % f)

    pdb_file = File('file://' + os.path.join(sys_dir, 'alanine_clean.pdb')) \
        .named('initial_pdb').load()
    system_file = File('file://' + os.path.join(sys_dir, 'system.xml')).load()
    integrator_file = File('file://' + os.path.join(sys_dir, 'integrator.xml')).load()

    # ------------------------------------------------------------------
    # OpenMM engine
    # ------------------------------------------------------------------
    # `master`  : full coordinates, every step   (needed as source for
    #             restarting from picked frames during adaptive sampling)
    # `protein` : peptide atoms only, every step (analyzed by PyEMMA)
    #
    # NOTE: with 2 fs time steps, stride 1 == 2 fs per stored frame.
    engine = OpenMMEngine(
        pdb_file=pdb_file,
        system_file=system_file,
        integrator_file=integrator_file,
        args='-r --report-interval 1 -p CPU',
    ).named('openmm')

    engine.add_output_type('master', 'master.dcd', 1)
    engine.add_output_type('protein', 'protein.dcd', 1, selection='protein')

    # ------------------------------------------------------------------
    # MSM analysis (PyEMMA)
    # ------------------------------------------------------------------
    # featurise the peptide backbone torsions on the `protein` output
    # -> tICA -> k-means clustering -> MSM (see _remote.remote_analysis)
    modeller = PyEMMAAnalysis(
        engine=engine,
        outtype='protein',
        features={'add_backbone_torsions': None},
    ).named('pyemma')

    project.generators.add([engine, modeller])

    print('Project setup finished. Generators: %s'
          % [g.name for g in project.generators])
    project.close()
    print('Next: python 3_run.py')


if __name__ == '__main__':
    main()
