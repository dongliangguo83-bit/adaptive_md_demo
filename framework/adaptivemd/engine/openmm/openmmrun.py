##############################################################################
# adaptiveMD: A Python Framework to Run Adaptive Molecular Dynamics (MD)
#             Simulations on HPC Resources
# Copyright 2017 FU Berlin and the Authors
#
# Authors: Jan-Hendrik Prinz
# Contributors:
#
# This script is the (archived) master-branch `openmmrun.py` modernised for
# OpenMM >= 8:
#   * `openmm` instead of the legacy `simtk` namespace
#   * DCDReporter `atomIndices` keyword (OpenMM 8)
#   * modern platform property names (e.g. CPU -> Threads)
#   * no bare except clauses
#   * optional per-trajectory minimisation and unreported equilibration
##############################################################################
from __future__ import absolute_import, print_function

import os
import argparse
import ujson
from sys import stdout, exit
import socket
import numpy as np
import mdtraj as md

import time, random

from openmm import Platform, XmlSerializer, unit as u
from openmm.app import PDBFile, Simulation, DCDReporter, StateDataReporter


# DCDReporter keyword for the atom subset differs between OpenMM 8.0
# ('atomIndices') and OpenMM >= 8.1 ('atomSubset')
try:
    import inspect as _inspect
    _dcd_params = _inspect.signature(DCDReporter.__init__).parameters
    if 'atomIndices' in _dcd_params:
        _DCD_SUBSET_KW = 'atomIndices'
    elif 'atomSubset' in _dcd_params:
        _DCD_SUBSET_KW = 'atomSubset'
    else:
        # this OpenMM build (e.g. 8.1 PyPI wheel) cannot write atom
        # subsets at all -- handled by an mdtraj post-processing step
        _DCD_SUBSET_KW = None
except (ValueError, TypeError):
    _DCD_SUBSET_KW = 'atomSubset'


# Map of (platform, argument-property) -> property name understood by the
# modern OpenMM platform implementations.
PROPERTY_ALIASES = {
    'CPU_Threads': 'Threads',
    'CPU_PMEGridSpacing': 'PMEGridSpacing',
    'CUDA_Cuda_Device_Index': 'CudaDeviceIndex',
    'CUDA_Cuda_Precision': 'CudaPrecision',
    'CUDA_Cuda_Use_Cpu_Pme': 'CudaUseCpuPme',
    'CUDA_Cuda_Temp_Directory': 'CudaTempDirectory',
    'CUDA_Cuda_Use_Blocking_Sync': 'CudaUseBlockingSync',
    'CUDA_Cuda_Deterministic_Forces': 'CudaDeterministicForces',
    'OpenCL_OpenCL_Device_Index': 'OpenCLDeviceIndex',
    'OpenCL_OpenCL_Precision': 'OpenCLPrecision',
    'OpenCL_OpenCL_Use_Cpu_Pme': 'OpenCLUseCpuPme',
    'OpenCL_OpenCL_OpenCL_Platform_Index': 'OpenCLPlatformIndex',
}


def _platform_property(platform, prop):
    key = platform + '_' + prop.replace('_', '')
    return PROPERTY_ALIASES.get(key, key)


def get_xml(xml_file):
    attempt = 0
    retries = 10
    if not xml_file.endswith('.xml'):
        raise IOError("{} must end in '.xml' for reading as XML file".format(xml_file))
    while True:
        try:
            with open(xml_file) as f:
                xml = f.read()
                cereal = XmlSerializer.deserialize(xml)
            return xml, cereal

        except Exception as e:
            if attempt < retries:
                attempt += 1
                time.sleep(5*random.random())
            else:
                raise e


def get_platform(platform_name):
    if platform_name == 'fastest':
        platform = None
    else:
        attempt = 0
        retries = 10
        while True:
            try:
                platform = Platform.getPlatformByName(platform_name)
                return platform

            except Exception as e:
                if attempt < retries:
                    attempt += 1
                    time.sleep(5*random.random())
                else:
                    raise e


def get_pdbfile(topology_pdb):
    attempt = 0
    retries = 10
    if not topology_pdb.endswith('.pdb'):
        raise IOError("{} must end in '.pdb' for reading as PDB file".format(topology_pdb))
    while True:
        try:
            pdb = PDBFile(topology_pdb)
            return pdb

        except Exception as e:
            if attempt < retries:
                attempt += 1
                time.sleep(5*random.random())
            else:
                raise e


def read_input(platform, pdbfile, system, integrator):

    return_order = ['get_platform', 'get_pdbfile',
                    'get_system', 'get_integrator']

    funcs = {'get_platform':   [get_platform, platform],
             'get_pdbfile':    [get_pdbfile, pdbfile],
             'get_system':     [get_xml, system],
             'get_integrator': [get_xml, integrator]}

    kfuncs = list(funcs.keys())
    random.shuffle(kfuncs)
    returns = dict()
    while kfuncs:
        op_name = kfuncs.pop(0)
        func, arg = funcs[op_name]

        returns.update({op_name: func(arg)})

    return [returns[nxt] for nxt in return_order]


if __name__ == '__main__':

    # add further auto options here
    platform_properties = {
        'CUDA': ['Cuda_Device_Index', 'Cuda_Precision', 'Cuda_Use_Cpu_Pme',
                 'Cuda_Cuda_Compiler', 'Cuda_Temp_Directory', 'Cuda_Use_Blocking_Sync',
                 'Cuda_Deterministic_Forces'],
        'OpenCL': ['OpenCL_Device_Index', 'OpenCL_Precision', 'OpenCL_Use_Cpu_Pme',
                   'OpenCL_OpenCL_Platform_Index'],
        'CPU': ['CPU_Threads', 'CPU_PMEGridSpacing'],
        'Reference': []
    }

    platform_names = [
        Platform.getPlatform(no_platform).getName()
        for no_platform in range(Platform.getNumPlatforms())]

    parser = argparse.ArgumentParser(
        description='Run an MD simulation using OpenMM')

    parser.add_argument(
        'output',
        metavar='output/',
        help='the output directory',
        type=str)

    parser.add_argument(
        '-l', '--length', dest='length',
        type=int, default=100, nargs='?',
        help='the number of frames to be simulated')

    parser.add_argument(
        '--store-interval', dest='interval_store',
        type=int, default=1, nargs='?',
        help='store every nth interval')

    parser.add_argument(
        '--report-interval', dest='interval_report',
        type=int, default=1, nargs='?',
        help='report every nth interval')

    parser.add_argument(
        '-s', '--system', dest='system_xml',
        type=str, default='system.xml', nargs='?',
        help='the path to the system.xml file')

    parser.add_argument(
        '--restart', dest='restart',
        type=str, default='', nargs='?',
        help='the path to the restart file. If given the coordinates in the topology file '
             'will be ignored.')

    parser.add_argument(
        '-i', '--integrator', dest='integrator_xml',
        type=str, default='integrator.xml', nargs='?',
        help='the path to the integrator.xml file')

    parser.add_argument(
        '-t', '--topology', dest='topology_pdb',
        type=str, default='topology.pdb', nargs='?',
        help='the path to the topology.pdb file')

    parser.add_argument(
        '-v', '--verbose',
        dest='verbose', action='store_true',
        default=False,
        help='if set then text output is send to the ' +
             'console.')

    parser.add_argument(
        '--types', dest='types',
        type=str, default='', nargs='?',
        help='alternative definition for output files and strides')

    for p in platform_properties:
        for v in platform_properties[p]:
            p_name = (p + '_' + v)
            parser.add_argument(
                '--' + p_name.lower().replace('_', '-'),
                dest=v.lower(), type=str,
                default="",
                help=('This will set the platform property `%s`. ' % p_name.replace('_', '') +
                      'If not set the environment variable '
                      '``%s`` will be used instead. ' % p_name.upper()
                     ) + '[NOT INSTALLED!]' if p not in platform_names else ''
            )

    parser.add_argument(
        '-r', '--report',
        dest='report', action='store_true',
        default=False,
        help='if set then a report is send to STDOUT')

    parser.add_argument(
        '-p', '--platform', dest='platform',
        type=str, default='fastest', nargs='?',
        help=('used platform. Currently allowed choices are ' +
              ', '.join(['`%s`' % p if p in platform_names else '`(%s)`' % p
                         for p in platform_properties.keys()]) +
              ' but are machine and installation dependend'))

    parser.add_argument(
        '--temperature',
        type=int, default=300,
        help='temperature if not given in integrator xml')

    parser.add_argument(
        '--minimize',
        action='store_true',
        help='minimize the starting coordinates before equilibration/production')

    parser.add_argument(
        '--equilibration-steps',
        type=int, default=0,
        help='unreported thermalisation steps before production (default: 0)')

    args = parser.parse_args()
    if args.length < 0 or args.interval_store < 1 or args.interval_report < 1:
        parser.error('length must be non-negative and reporting intervals must be positive')
    if args.equilibration_steps < 0:
        parser.error('equilibration-steps must be non-negative')

    print('GO...')

    properties = None

    if args.platform in platform_properties:
        properties = {}
        props = platform_properties[args.platform]
        for v in props:
            p_name = args.platform + '_' + v
            value = os.environ.get(p_name.upper(), None)
            if hasattr(args, p_name.lower()):
                value = getattr(args, v.lower())

            if value:
                properties[_platform_property(args.platform, v)] = value

    # Randomizes the order of file reading to
    # alleviate traffic from synchronization
    platform, pdb, (system_xml, system), (integrator_xml, integrator) \
     = read_input(args.platform, args.topology_pdb,
                  args.system_xml, args.integrator_xml)

    print('Done')
    print('Initialize Simulation')

    try:
        simulation = Simulation(
            pdb.topology,
            system,
            integrator,
            platform,
            properties
        )
        print("SIMULATION: ", simulation)

    except Exception:
        print('EXCEPTION', (socket.gethostname()))
        raise

    print('Done.')

    print('# platform used:', simulation.context.getPlatform().getName())

    if args.verbose:
        print('# platforms available')
        for no_platform in range(Platform.getNumPlatforms()):
            print('(%d) %s' % (no_platform, Platform.getPlatform(no_platform).getName()))

        print(os.environ)

        print(Platform.getPluginLoadFailures())
        print(Platform.getDefaultPluginsDirectory())

    if args.restart:
        arr = np.load(args.restart)
        simulation.context.setPositions(arr['positions'] * u.nanometers)

        simulation.context.setVelocities(arr['velocities'] * u.nanometers/u.picosecond)
        simulation.context.setPeriodicBoxVectors(*arr['box_vectors'] * u.nanometers)

    else:
        simulation.context.setPositions(pdb.positions)
        pbv = system.getDefaultPeriodicBoxVectors()
        simulation.context.setPeriodicBoxVectors(*pbv)
        # set velocities to temperature in integrator
        try:
            temperature = integrator.getTemperature()
        except AttributeError:
            assert args.temperature > 0
            temperature = args.temperature * u.kelvin

        print('# temperature:', temperature)

        simulation.context.setVelocitiesToTemperature(temperature)

    # Preparation and production are intentionally separate.  A fresh PDB
    # (and every adaptive branch) starts with minimisation plus optional
    # thermalisation, but those steps are not written into the production
    # trajectory or counted in its requested length.
    if args.minimize:
        print('MINIMIZE START')
        simulation.minimizeEnergy()
        print('MINIMIZE DONE')
    if args.equilibration_steps:
        print('EQUILIBRATION START (%d steps)' % args.equilibration_steps)
        simulation.step(args.equilibration_steps)
        print('EQUILIBRATION DONE')

    output = args.output

    types = None
    pending_subsets = []
    if args.types:
        # seems like we have JSON
        types_str = args.types.replace("'", '"')
        print(types_str)
        types = ujson.loads(types_str)
        if isinstance(types, dict):
            for name, opts in types.items():
                if 'filename' in opts and 'stride' in opts:
                    output_file = os.path.join(output, opts['filename'])

                    selection = opts.get('selection')
                    if selection is not None:
                        mdtraj_topology = md.Topology.from_openmm(pdb.topology)
                        atom_subset = mdtraj_topology.select(selection)
                    else:
                        atom_subset = None

                    if _DCD_SUBSET_KW is not None:
                        reporter_file = output_file
                        reporter_kwargs = {_DCD_SUBSET_KW: atom_subset}
                    elif atom_subset is not None:
                        # no subset support in this OpenMM build: write a
                        # full-atom DCD and extract the subset afterwards
                        reporter_file = output_file + '.full.tmp.dcd'
                        reporter_kwargs = {}
                        pending_subsets.append(
                            (reporter_file, output_file, atom_subset))
                    else:
                        reporter_file = output_file
                        reporter_kwargs = {}

                    simulation.reporters.append(
                        DCDReporter(
                            reporter_file, opts['stride'],
                            **reporter_kwargs))

                    print('Writing stride %d to file `%s` with selection `%s`' % (
                        opts['stride'], opts['filename'], opts['selection']))

    else:
        # use defaults from arguments
        output_file = os.path.join(output, 'output.dcd')
        simulation.reporters.append(
            DCDReporter(output_file, args.interval_store))

    if not args.restart:
        # if not a restart write first frame
        state = simulation.context.getState(getPositions=True)
        for r in simulation.reporters:
            r.report(simulation, state)

    if args.report and args.verbose:
        output_stride = args.interval_store
        if types:
            output_stride = min([oty['stride'] for oty in types.values()])
        simulation.reporters.append(
            StateDataReporter(
                stdout,
                output_stride,
                step=True,
                potentialEnergy=True,
                temperature=True,
                speed=True,
                separator="  ||  ",
            ))

    restart_file = os.path.join(output, 'restart.npz')

    print('START SIMULATION')

    simulation.step(args.length)

    print('DONE')

    state = simulation.context.getState(getPositions=True, getVelocities=True)
    pbv = state.getPeriodicBoxVectors(asNumpy=True)
    vel = state.getVelocities(asNumpy=True)
    pos = state.getPositions(asNumpy=True)

    np.savez(restart_file, positions=pos, box_vectors=pbv, velocities=vel, index=args.length)

    # extract atom subsets written as full-atom DCDs (OpenMM builds
    # without DCDReporter subset support)
    for full_path, final_path, atom_subset in pending_subsets:
        trj = md.load(full_path, top=args.topology_pdb)
        trj.atom_slice(atom_subset).save_dcd(final_path)
        os.remove(full_path)
        print('extracted %d atoms to `%s`' % (len(atom_subset), final_path))

    print('Written to directory `%s`' % args.output)

    exit(0)
