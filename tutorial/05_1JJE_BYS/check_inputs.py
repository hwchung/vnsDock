#!/usr/bin/env python3
"""The four checks the campaign ran on every prepared complex before docking it.

    python3 check_inputs.py                 # in the directory holding the inputs
    python3 check_inputs.py --dir prepared
    python3 check_inputs.py --dir prepared --vina /usr/bin/vina

Each check exists because something it catches happened once:

  1. **The crystal ligand and the start conformer have the same heavy-atom
     count.**  The RMSD endpoint maps the pose onto `l.mol2` atom by atom.  On a
     count mismatch the campaign's RMSD tool returns -2, and -2 is less than 2,
     so a mismatch would be reported as a success on every pose.  This is the
     check that makes the endpoint trustworthy.

  2. **The crystal ligand's symmetry-corrected RMSD to itself is zero.**  The
     same machinery that will judge the poses is run on a pose that is exactly
     right.  If the automorphism search or the element typing is wrong, this
     prints a number that is not zero, before any run is started.

  3. **Every heavy atom of the crystal ligand is inside the box.**  The box comes
     from `grid.gpf` (`gridcenter`, `npts`, `spacing`).  A ligand atom outside it
     cannot be reproduced by any pose, so the complex would be unwinnable for a
     reason that has nothing to do with the search.

  4. **AutoDock Vina scores the crystal pose negative** (optional, needs vina).
     An independent reading that the receptor and the box describe a real
     binding site.  Vina needs the box even for --score_only, so the box of the
     gpf is passed to it: the crystal pose is scored in the box the run will use.

Check 2 needs `spyrmsd`; check 3 and check 1 need only `numpy`.  A missing
package or a missing `vina` is reported as `skipped`, not as a pass.
"""
import argparse
import os
import subprocess
import sys

Z = {'H': 1, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'NA': 11, 'MG': 12, 'AL': 13,
     'SI': 14, 'P': 15, 'S': 16, 'CL': 17, 'K': 19, 'CA': 20, 'MN': 25, 'FE': 26,
     'CO': 27, 'NI': 28, 'CU': 29, 'ZN': 30, 'AS': 33, 'SE': 34, 'BR': 35, 'MO': 42,
     'RU': 44, 'CD': 48, 'I': 53, 'W': 74, 'PT': 78, 'AU': 79, 'HG': 80}


def mol2_graph(path):
    """Heavy-atom coordinates, atomic numbers and adjacency of a mol2 file."""
    import numpy as np
    sec, at, bo = None, [], []
    for line in open(path, errors='replace'):
        if line.startswith('@<TRIPOS>'):
            sec = line.strip()
            continue
        t = line.split()
        if sec == '@<TRIPOS>ATOM' and len(t) >= 6:
            at.append((t[1], float(t[2]), float(t[3]), float(t[4]), t[5]))
        elif sec == '@<TRIPOS>BOND' and len(t) >= 4:
            bo.append((int(t[1]) - 1, int(t[2]) - 1))

    def elem(name, sybyl):
        e = sybyl.split('.')[0]
        return e if e not in ('Du', 'Any') else name[:1]

    keep = [i for i, a in enumerate(at) if elem(a[0], a[4]) != 'H']
    unknown = sorted({elem(at[j][0], at[j][4]).upper() for j in keep} - set(Z))
    if unknown:
        raise SystemExit('check_inputs: unknown element(s) %s in %s'
                         % (','.join(unknown), path))
    idx = {j: i for i, j in enumerate(keep)}
    x = np.array([[at[j][1], at[j][2], at[j][3]] for j in keep])
    zn = np.array([Z.get(elem(at[j][0], at[j][4]).upper(), 6) for j in keep])
    A = np.zeros((len(keep), len(keep)), dtype=int)
    for u, v in bo:
        if u in idx and v in idx:
            A[idx[u], idx[v]] = A[idx[v], idx[u]] = 1
    return x, zn, A


def box_of(gpf):
    """(centre, half-edge, npts, spacing) of a grid parameter file."""
    g = {}
    for line in open(gpf, errors='replace'):
        t = line.split()
        if t:
            g[t[0]] = t[1:]
    npts = [int(v) for v in g['npts']]
    sp = float(g['spacing'][0])
    c = [float(v) for v in g['gridcenter'][:3]]
    half = [npts[k] * sp / 2.0 for k in range(3)]
    return c, half, npts, sp


def ligand_to_vina(text):
    """Our ligand PDBQT as Vina reads it.

    Atom lines are cut after column 79, the AutoDock type, which drops the Sybyl
    type and atom index that vnsDock writes in extra columns and that Vina's parser
    refuses; the halogens CL and BR are rewritten Cl and Br, because Vina's atom
    types are case-sensitive.  Atoms, their order, the torsion tree and the
    coordinates are untouched: this is a column edit, not a conversion.
    """
    out = []
    for line in text.split('\n'):
        if line.startswith(('ATOM', 'HETATM')):
            line = line[:79].ljust(79)
            t = line[77:79].strip()
            if t in ('CL', 'BR'):
                line = line[:77] + {'CL': 'Cl', 'BR': 'Br'}[t]
            line = line.rstrip()
        out.append(line)
    return '\n'.join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dir', default='.', help='the directory holding the inputs (default .)')
    ap.add_argument('--vina', default='', help='the vina executable, for check 4')
    a = ap.parse_args()
    d = a.dir
    fail = []

    def path(name):
        return os.path.join(d, name)

    print('checking the inputs in %s' % os.path.abspath(d))
    for f in ('l.mol2', 'l_rdkit_1_single.mol2', 'grid.gpf'):
        if not os.path.exists(path(f)):
            raise SystemExit('check_inputs: %s is missing' % path(f))

    xc, zc, Ac = mol2_graph(path('l.mol2'))
    xs, _, _ = mol2_graph(path('l_rdkit_1_single.mol2'))
    ok = len(xc) == len(xs)
    print('  1 heavy-atom counts    crystal %d, start conformer %d   %s'
          % (len(xc), len(xs), 'ok' if ok else 'FAIL'))
    if not ok:
        fail.append('atom_count')

    try:
        from spyrmsd import rmsd as srmsd
        v = srmsd.symmrmsd(xc, xc, zc, zc, Ac, Ac, minimize=False)
        ok = abs(v) <= 1e-6
        print('  2 crystal self-RMSD    %.3g A   %s' % (v, 'ok' if ok else 'FAIL'))
        if not ok:
            fail.append('self_rmsd')
    except ImportError:
        print('  2 crystal self-RMSD    skipped (spyrmsd is not installed)')

    c, half, npts, sp = box_of(path('grid.gpf'))
    out = sum(1 for p in xc if any(abs(p[k] - c[k]) > half[k] for k in range(3)))
    margin = min(half[k] - max(abs(p[k] - c[k]) for p in xc) for k in range(3))
    print('  3 crystal in the box   %d x %d x %d points, %.3f A spacing, '
          'centre (%.3f, %.3f, %.3f)' % (npts[0], npts[1], npts[2], sp, c[0], c[1], c[2]))
    print('                         %d atom(s) outside, smallest margin %.2f A   %s'
          % (out, margin, 'ok' if not out else 'FAIL'))
    if out:
        fail.append('outside_box')

    if a.vina and os.path.exists(path('l.pdbqt')) and os.path.exists(path('p_vina.pdbqt')):
        lv = path('l_crystal_vina.pdbqt')
        open(lv, 'w').write(ligand_to_vina(open(path('l.pdbqt'), errors='replace').read()))
        box = ['--center_x', '%.4f' % c[0], '--center_y', '%.4f' % c[1],
               '--center_z', '%.4f' % c[2],
               '--size_x', '%.4f' % (npts[0] * sp), '--size_y', '%.4f' % (npts[1] * sp),
               '--size_z', '%.4f' % (npts[2] * sp)]
        q = subprocess.run([a.vina, '--receptor', 'p_vina.pdbqt', '--ligand',
                            os.path.basename(lv), '--score_only', '--cpu', '1'] + box,
                           cwd=d, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=600)
        val = None
        for line in q.stdout.decode(errors='replace').split('\n'):
            if line.startswith('Estimated Free Energy of Binding'):
                val = float(line.split(':')[1].split()[0])
        ok = val is not None and val < 0
        print('  4 vina --score_only    %s kcal/mol   %s'
              % ('%.3f' % val if val is not None else 'no value', 'ok' if ok else 'FAIL'))
        if not ok:
            fail.append('vina_xtal')
    else:
        print('  4 vina --score_only    skipped (pass --vina and keep l.pdbqt, '
              'p_vina.pdbqt to run it)')

    print('%s' % ('all checks ok' if not fail else 'FAILED: ' + ', '.join(fail)))
    return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
