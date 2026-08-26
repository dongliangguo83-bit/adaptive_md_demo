#!/usr/bin/env python
"""
Build the OpenMM system files for the alanine dipeptide (Ac-ALA-NMe)
in a TIP3P water box, using the current OpenMM (>= 8) API.

The shipped `alanine.pdb` (created with MDTraj in 2018) has two
defects that break modern OpenMM:
  1. two atoms of residue 1 share the name 'H'  ->  OpenMM >= 7.5
     drops one of them ("duplicate atom" warning)
  2. the 22-atom capped molecule is written as a single 'ALA'
     residue, which does not match any force field template

This script fixes both by splitting the capped molecule into the
standard residues ACE / ALA / NMe (with the atom names expected by
amber99sb.xml) and writing a clean PDB:

    CH3-CO-NH-CH(CH3)-CO-NH-CH3
    |----ACE----|---ALA---|----NMe----|

Usage:
    python make_system.py            # regenerates all three files
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC_PDB = os.path.join(HERE, 'alanine.pdb')
CLEAN_PDB = os.path.join(HERE, 'alanine_clean.pdb')

# ----------------------------------------------------------------------
# atom name / residue mapping for the 22 atoms of the capped molecule
# (order as written in alanine.pdb, residue 1)
# ----------------------------------------------------------------------
RENAME = [
    # (old name, new name, new resname, new resseq)
    ('CAY', 'CH3',  'ACE', 1),
    ('HY1', 'HH31', 'ACE', 1),
    ('HY2', 'HH32', 'ACE', 1),
    ('HY3', 'HH33', 'ACE', 1),
    ('CY',  'C',    'ACE', 1),
    ('OY',  'O',    'ACE', 1),
    ('N',   'N',    'ALA', 2),
    ('H',   'H',    'ALA', 2),
    ('CA',  'CA',   'ALA', 2),
    ('HA',  'HA',   'ALA', 2),
    ('CB',  'CB',   'ALA', 2),
    ('HB1', 'HB1',  'ALA', 2),
    ('HB2', 'HB2',  'ALA', 2),
    ('HB3', 'HB3',  'ALA', 2),
    ('C',   'C',    'ALA', 2),
    ('O',   'O',    'ALA', 2),
    ('NT',  'N',    'NME', 3),
    ('HNT', 'H',    'NME', 3),
    ('CAT', 'CH3',  'NME', 3),
    ('H',   'HH31', 'NME', 3),
    ('H2',  'HH32', 'NME', 3),
    ('H3',  'HH33', 'NME', 3),
]


def make_clean_pdb(src=SRC_PDB, out=CLEAN_PDB):
    """Rewrite the PDB with standard ACE/ALA/NME residues."""
    lines = open(src).read().splitlines()
    out_lines = []
    in_residue_1 = False
    res1_idx = 0
    for line in lines:
        if line.startswith('ATOM') and \
                line[22:26].strip() == '1' and line[17:20].strip() == 'ALA':
            in_residue_1 = True
            old_name = line[12:16].strip()
            expected, new_name, resname, resseq = RENAME[res1_idx]
            assert old_name == expected, \
                'unexpected atom %r at residue-1 position %d (expected %r)' \
                % (old_name, res1_idx, expected)
            res1_idx += 1
            fixed = list(line)
            fixed[12:16] = new_name[:4].ljust(4)
            fixed[17:20] = resname[:3].ljust(3)
            fixed[22:26] = str(resseq).rjust(4)
            out_lines.append(''.join(fixed))
        elif line.startswith(('ATOM', 'HETATM', 'TER', 'END')):
            in_residue_1 = False
            out_lines.append(line)
        else:
            out_lines.append(line)
    assert res1_idx == len(RENAME), \
        'residue 1 has %d atoms, expected %d' % (res1_idx, len(RENAME))
    with open(out, 'w') as f:
        f.write('\n'.join(out_lines) + '\n')
    return out


def fix_box(lines, margin_angstrom=0.5):
    """
    Replace the CRYST1 box with one that actually contains all atoms
    (the shipped PDB has a 2 nm box while the coordinates extend to
    ~2.1 nm -- an artifact of the original MDTraj export).
    """
    mins = [1e9, 1e9, 1e9]
    maxs = [-1e9, -1e9, -1e9]
    for line in lines:
        if line.startswith('ATOM') or line.startswith('HETATM'):
            for i, (a, b) in enumerate(((30, 38), (38, 46), (46, 54))):
                v = float(line[a:b])
                mins[i] = min(mins[i], v)
                maxs[i] = max(maxs[i], v)
    box = [maxs[i] - mins[i] + 2*margin_angstrom for i in range(3)]
    crystal1 = 'CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1' \
        % (box[0], box[1], box[2], 90.0, 90.0, 90.0)
    out = []
    for line in lines:
        if line.startswith('CRYST1'):
            out.append(crystal1)
        else:
            out.append(line)
    return out, box


def build(clean_pdb=CLEAN_PDB,
          out_system=os.path.join(HERE, 'system.xml'),
          out_integrator=os.path.join(HERE, 'integrator.xml'),
          temperature=300,
          friction=1.0,
          timestep=0.002):
    from openmm import XmlSerializer, LangevinIntegrator
    from openmm.app import PDBFile, ForceField, PME, HBonds
    from openmm.unit import kelvin, picosecond, nanometer

    pdb = PDBFile(clean_pdb)
    n_atoms = pdb.topology.getNumAtoms()

    forcefield = ForceField('amber99sb.xml', 'tip3p.xml')
    system = forcefield.createSystem(
        pdb.topology,
        nonbondedMethod=PME,
        nonbondedCutoff=1*nanometer,
        constraints=HBonds,
    )
    assert system.getNumParticles() == n_atoms, \
        'system has %d particles but topology has %d atoms' \
        % (system.getNumParticles(), n_atoms)

    # ``timestep`` is expressed in picoseconds: 0.002 ps = 2 fs.
    # Multiplying 0.002 by femtoseconds would accidentally produce 0.002 fs.
    integrator = LangevinIntegrator(
        temperature*kelvin, friction/picosecond, timestep*picosecond)

    with open(out_system, 'w') as f:
        f.write(XmlSerializer.serialize(system))
    with open(out_integrator, 'w') as f:
        f.write(XmlSerializer.serialize(integrator))

    print('clean PDB      : %s (%d atoms)' % (clean_pdb, n_atoms))
    print('wrote %s and %s'
          % (os.path.basename(out_system), os.path.basename(out_integrator)))
    return pdb.topology


if __name__ == '__main__':
    make_clean_pdb()
    # fix the CRYST1 box to match the coordinates
    lines = open(CLEAN_PDB).read().splitlines()
    lines, box = fix_box(lines)
    with open(CLEAN_PDB, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('box size       : %.1f x %.1f x %.1f A' % tuple(box))
    build()
