#!/usr/bin/env python3
"""The two ligand files: the crystal pose (the answer) and the start conformer (the input).

    python3 make_start_conformer.py --ligand <ID>_ligand.sdf \\
                                    --start  <ID>_ligand_start_conf.sdf

Writes, in the current directory:

  l.mol2                  the crystal ligand, with hydrogens added where the
                          deposited file has none.  THE DOCKING NEVER READS THIS
                          FILE.  It is the reference the RMSD is measured
                          against, and the box is built from it.

  l_rdkit_1_single.mol2   the start conformer, written in l.mol2's atom order
                          and centred on its own centroid.  This is what the
                          program docks.

Why the atom order matters.  Success is a heavy-atom RMSD between a pose and
`l.mol2`, and the pose carries the atom order of the docked ligand.  If the two
files disagree in order or in count, the RMSD is computed against the wrong atoms
-- and the RMSD tool of the campaign returns -2 on a count mismatch, which a
naive reading would count as a success under 2 A.  So the mapping is made here,
once, and checked by `check_inputs.py` afterwards.

How the mapping is made.  Both files come from the same deposited molecule, so
heavy atoms are matched **by index**, in file order, after confirming that the
element sequences agree.  

A substructure match is deliberately not used: nine of the 393 PoseBusters and 
Astex complexes differ in bond order or formal charge between the deposited 
ligand and its start conformer, which is enough to make a match fail or, worse, 
map atoms wrongly.  

Hydrogens follow their parent heavy atom, in file order within that parent; 
which hydrogen of a parent takes which position does not matter, because no RMSD 
of the campaign reads hydrogens and the box is built from the united-atom PDBQT.

Hydrogens are added to the crystal ligand only because the box rule counts them.
They never move a heavy atom.

Centring the start conformer on the origin is what the campaign's inputs do; the
docking input then carries the box centre, so the pose is placed from the box and
not from wherever the conformer happened to sit.

"""
import argparse
import os
import sys


def read_mol2_lines(path):
    """(all lines, the line numbers of the ATOM records) of a mol2 file."""
    lines = open(path, errors='replace').read().split('\n')
    atoms, section = [], None
    for i, line in enumerate(lines):
        if line.startswith('@<TRIPOS>'):
            if section == '@<TRIPOS>ATOM':
                break
            section = line.strip()
        elif section == '@<TRIPOS>ATOM' and len(line.split()) >= 6:
            atoms.append(i)
    return lines, atoms


def write_coords(src_mol2, dst, xyz, centre=True):
    """A mol2 like src_mol2 with coordinates xyz in the same order."""
    lines, atoms = read_mol2_lines(src_mol2)
    if len(atoms) != len(xyz):
        raise SystemExit('make_start_conformer: %s has %d atoms, %d coordinates given'
                         % (src_mol2, len(atoms), len(xyz)))
    c = [0.0, 0.0, 0.0]
    if centre:
        c = [sum(p[k] for p in xyz) / len(xyz) for k in range(3)]
    for i, n in enumerate(atoms):
        p = lines[n].split()
        p[2:5] = ['%.4f' % (xyz[i][k] - c[k]) for k in range(3)]
        lines[n] = '%7s %-8s %9s %9s %9s %-7s %s' % (p[0], p[1], p[2], p[3], p[4], p[5],
                                                     ' '.join(p[6:]))
    open(dst, 'w').write('\n'.join(lines))


def crystal(lig, obabel):
    """Write l.mol2 from the deposited ligand; return the RDKit molecule."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    if lig.endswith('.mol2'):
        m = Chem.MolFromMol2File(lig, removeHs=False)
        if m is None:
            raise SystemExit('make_start_conformer: RDKit cannot read %s' % lig)
        if os.path.abspath(lig) != os.path.abspath('l.mol2'):
            open('l.mol2', 'w').write(open(lig, errors='replace').read())
        return m, 'mol2 provided'
    m = Chem.MolFromMolFile(lig, removeHs=False)
    if m is None:
        raise SystemExit('make_start_conformer: RDKit cannot read %s' % lig)
    note = []
    if not any(a.GetAtomicNum() == 1 for a in m.GetAtoms()):
        m = Chem.AddHs(m, addCoords=True)
        note.append('hydrogens added')
    Chem.MolToMolFile(m, 'l_h.sdf')
    rc = os.system('%s -isdf l_h.sdf -omol2 -O l.mol2 >> prep_lig.log 2>&1' % obabel)
    if rc != 0 or not os.path.exists('l.mol2'):
        raise SystemExit('make_start_conformer: obabel failed on l_h.sdf (see prep_lig.log)')
    _, atoms = read_mol2_lines('l.mol2')
    if len(atoms) != m.GetNumAtoms():
        raise SystemExit('make_start_conformer: obabel wrote %d atoms, RDKit has %d'
                         % (len(atoms), m.GetNumAtoms()))
    return m, ', '.join(note) or 'sdf, hydrogens already present'


def start_conformer(mol_c, start):
    """Write l_rdkit_1_single.mol2: the start conformer in l.mol2's atom order."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    ms = Chem.MolFromMolFile(start, removeHs=False)
    if ms is None:
        raise SystemExit('make_start_conformer: RDKit cannot read %s' % start)
    hc = [a.GetIdx() for a in mol_c.GetAtoms() if a.GetAtomicNum() > 1]
    hs = [a.GetIdx() for a in ms.GetAtoms() if a.GetAtomicNum() > 1]
    if len(hc) != len(hs):
        raise SystemExit('make_start_conformer: heavy-atom count differs: crystal %d, '
                         'start conformer %d' % (len(hc), len(hs)))
    for i, j in zip(hc, hs):
        if mol_c.GetAtomWithIdx(i).GetAtomicNum() != ms.GetAtomWithIdx(j).GetAtomicNum():
            raise SystemExit('make_start_conformer: the heavy-atom element order of the '
                             'start conformer differs from the crystal ligand')
    conf = ms.GetConformer()
    xyz = [None] * mol_c.GetNumAtoms()
    for i, j in zip(hc, hs):
        xyz[i] = conf.GetAtomPosition(j)
    hyd_s = {}
    for a in ms.GetAtoms():
        if a.GetAtomicNum() == 1 and a.GetDegree() == 1:
            hyd_s.setdefault(a.GetNeighbors()[0].GetIdx(), []).append(a.GetIdx())
    pos = {j: i for i, j in zip(hc, hs)}
    for a in mol_c.GetAtoms():
        if a.GetAtomicNum() != 1 or a.GetDegree() != 1:
            continue
        parent_c = a.GetNeighbors()[0].GetIdx()
        parent_s = next((j for j, i in pos.items() if i == parent_c), None)
        avail = hyd_s.get(parent_s, [])
        if not avail:
            raise SystemExit('make_start_conformer: the start conformer has no hydrogen '
                             'for a parent atom of l.mol2')
        xyz[a.GetIdx()] = conf.GetAtomPosition(avail.pop(0))
    if any(q is None for q in xyz):
        raise SystemExit('make_start_conformer: incomplete start-conformer mapping')
    write_coords('l.mol2', 'l_rdkit_1_single.mol2', xyz, centre=True)
    return len(hc)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--ligand', required=True,
                    help='the deposited crystal ligand, <ID>_ligand.sdf')
    ap.add_argument('--start', required=True,
                    help='the provided start conformer, <ID>_ligand_start_conf.sdf')
    ap.add_argument('--obabel', default='obabel',
                    help='the Open Babel executable (default: obabel on the PATH)')
    a = ap.parse_args()
    mol_c, how = crystal(a.ligand, a.obabel)
    n_heavy = start_conformer(mol_c, a.start)
    _, a_c = read_mol2_lines('l.mol2')
    _, a_s = read_mol2_lines('l_rdkit_1_single.mol2')
    print('l.mol2                 %d atoms (%d heavy)   from %s  [%s]'
          % (len(a_c), n_heavy, a.ligand, how))
    print('l_rdkit_1_single.mol2  %d atoms              from %s, in l.mol2 order, centred'
          % (len(a_s), a.start))
    if len(a_c) != len(a_s):
        print('  PROBLEM: the two files have different atom counts', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
