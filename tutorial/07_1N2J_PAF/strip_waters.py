#!/usr/bin/env python3
"""Step 1 of the receptor route: waters out, hydrogens out, everything else kept.

    python3 strip_waters.py <ID>_protein.pdb p_nowat.pdb

Two kinds of record are dropped and nothing else is touched:

  * **waters** -- any residue named HOH, DOD, WAT, TIP or SOL.  The benchmark
    docks into a dry site: no water of the crystal is kept as part of the
    receptor, so a water cannot stand in for a ligand atom.
  * **every hydrogen** -- `reduce` rebuilds the whole hydrogen set in the next
    step, and a crystal hydrogen left behind would be duplicated or would fix an
    OH rotamer that `reduce` is meant to choose.

Metals, cofactors, additives and modified residues all stay.  They are the
receptor's chemistry: `vd_protein_pdb_standard` decides what happens to them in
the step that follows, not this filter.

The element is read from columns 77-78 of the PDB record, which is where the
deposited files carry it.  A file without that column would lose no hydrogen
here; the check at the end of this step is what catches it.
"""
import argparse
import sys

WATERS = {'HOH', 'DOD', 'WAT', 'TIP', 'SOL'}


def strip(src, dst):
    """Write dst from src and return (records in, records out, waters, hydrogens)."""
    keep, n_in, n_wat, n_h = [], 0, 0, 0
    for line in open(src, errors='replace'):
        if line.startswith(('ATOM', 'HETATM')):
            n_in += 1
            if line[17:20].strip().upper() in WATERS:
                n_wat += 1
                continue
            if line[76:78].strip().upper() == 'H':
                n_h += 1
                continue
            keep.append(line)
        elif line.startswith(('TER', 'END')):
            keep.append(line)
    if not keep:
        raise SystemExit('strip_waters: no receptor atom survived %s' % src)
    with open(dst, 'w') as f:
        f.writelines(keep)
        if not keep[-1].startswith('END'):
            f.write('END\n')
    return n_in, n_in - n_wat - n_h, n_wat, n_h


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('src', help='the deposited receptor, <ID>_protein.pdb')
    ap.add_argument('dst', nargs='?', default='p_nowat.pdb',
                    help='the filtered receptor (default p_nowat.pdb)')
    a = ap.parse_args()
    n_in, n_out, n_wat, n_h = strip(a.src, a.dst)
    print('%s: %d atom records' % (a.src, n_in))
    print('  waters removed     %d' % n_wat)
    print('  hydrogens removed  %d   (reduce rebuilds them)' % n_h)
    print('%s: %d atom records' % (a.dst, n_out))
    if n_out < 10:
        print('  PROBLEM: fewer than ten atoms left', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
