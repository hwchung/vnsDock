#!/usr/bin/env python3
"""The endpoint of the paper: symmetry-corrected heavy-atom RMSD to the crystal pose.

    python3 rmsd_to_crystal.py --crystal l.mol2 \\
            --poses run_on/out_d1/d1_pose_bank_top_ranked_all.mol2 --top 5
    python3 rmsd_to_crystal.py --crystal l.mol2 --poses run_on/out_d1/..._all.mol2 --all
    python3 rmsd_to_crystal.py --crystal reference/crystal.mol2 \\
            --poses reference/pose_on.mol2
    python3 rmsd_to_crystal.py --crystal l.mol2 --poses run_on/refined_poses.mol2 \\
            --order run_on/refined.tsv

What is measured, exactly as the campaign measured it:

  * **heavy atoms only.**  Hydrogen positions are not determined by the
    experiment and no RMSD of the paper reads them.
  * **no superposition.**  The pose is compared where it sits in the receptor
    frame.  A pose that has the right shape in the wrong place is wrong.
  * **the lowest value over the automorphisms** of the ligand's heavy-atom graph
    -- every relabelling of the molecule onto itself that preserves elements and
    bonds.  A phenyl ring flipped by 180 degrees is the same structure, so it
    must not be charged an RMSD.  This is what "symmetry-corrected" means and
    what `spyrmsd` computes; the automorphisms are enumerated with networkx.
  * **success is RMSD < 2 A**, the criterion of the whole paper.

The pose file is read in its reported order, which is the order the program
wrote: the poses that passed the 2 A diversity filter first, then the rest of
the archive, each group in CHEMPLP order.  So pose 1 is the reported pose,
"top-1" is `rmsd[0] < 2`, "top-3" is any of the first three, "top-5" any of the
first five, and `in_bank` is any pose at all.

**A refined pose file is not in refined order.**  `vd_refine_chemplp_own_tree`
writes `-optout`'s poses in the order of its `-d` file -- the docking order --
because refinement rescores the archive, it does not reorder it.  Ranking that
file by position therefore reports the *docking* selection carrying refined
coordinates, and on a complex that refinement rescued it prints `top-1 failure`
for a refinement that succeeded.  Give `--order refined.tsv` to rank by
`opt_total` instead, which is the selection the refinement actually makes; the
verdicts are then labelled `refined top-k`.

Reading the whole archive of a full-budget run means parsing about 30 MB and a
few thousand poses, which takes some seconds; `--top N` stops after N poses and
`--all` reads everything.  `--max-poses` bounds it explicitly.
"""
import argparse
import sys

ELEMENTS = {'H': 1, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'NA': 11, 'MG': 12,
            'AL': 13, 'SI': 14, 'P': 15, 'S': 16, 'CL': 17, 'K': 19, 'CA': 20,
            'MN': 25, 'FE': 26, 'CO': 27, 'NI': 28, 'CU': 29, 'ZN': 30, 'AS': 33,
            'SE': 34, 'BR': 35, 'MO': 42, 'RU': 44, 'CD': 48, 'I': 53, 'W': 74,
            'PT': 78, 'AU': 79, 'HG': 80}


def is_h(atom_type):
    return atom_type.upper().split('.')[0] in ('H', 'HD', 'HS')


def read_mol2(path, limit=0):
    """The molecules of a mol2 file, stopping after `limit` of them (0 = all)."""
    mols, cur, section, expect_name = [], None, None, False
    for line in open(path, errors='replace'):
        if line.startswith('@<TRIPOS>'):
            section = line.strip()
            if section == '@<TRIPOS>MOLECULE':
                if limit and len(mols) >= limit:
                    break
                cur = {'name': '', 'atoms': [], 'bonds': []}
                mols.append(cur)
                expect_name = True
            continue
        if cur is None:
            continue
        p = line.split()
        if section == '@<TRIPOS>MOLECULE' and expect_name:
            cur['name'] = line.strip()
            expect_name = False
        elif section == '@<TRIPOS>ATOM' and len(p) >= 6:
            cur['atoms'].append([int(p[0]), p[1], float(p[2]), float(p[3]), float(p[4]),
                                 p[5]])
        elif section == '@<TRIPOS>BOND' and len(p) >= 4:
            cur['bonds'].append([int(p[1]), int(p[2]), p[3]])
    return mols


def crystal(path):
    """(heavy mask, heavy coordinates, atomic numbers, adjacency) of the reference."""
    import numpy as np
    mol = read_mol2(path, limit=1)[0]
    xyz = np.array([[a[2], a[3], a[4]] for a in mol['atoms']])
    heavy = np.array([not is_h(a[5]) for a in mol['atoms']])
    idx = np.where(heavy)[0]
    pos = {int(i): k for k, i in enumerate(idx)}
    anum = np.array([ELEMENTS.get(mol['atoms'][i][5].split('.')[0].upper(), 6) for i in idx])
    adj = np.zeros((len(idx), len(idx)), dtype=int)
    for b in mol['bonds']:
        a, c = b[0] - 1, b[1] - 1
        if a in pos and c in pos:
            adj[pos[a], pos[c]] = adj[pos[c], pos[a]] = 1
    return heavy, xyz[heavy], anum, adj


def automorphisms(anum, adj):
    """Every mapping of the heavy-atom graph onto itself that keeps the elements."""
    import numpy as np
    import networkx as nx
    from networkx.algorithms import isomorphism
    g = nx.Graph()
    for i, z in enumerate(anum):
        g.add_node(i, z=int(z))
    for i, j in zip(*np.where(np.triu(adj))):
        g.add_edge(int(i), int(j))
    gm = isomorphism.GraphMatcher(g, g, node_match=lambda a, b: a['z'] == b['z'])
    return np.array([[m[i] for i in range(len(anum))] for m in gm.isomorphisms_iter()])


def sym_rmsd(ref_xyz, xyz_list, anum, adj, chunk=2000):
    """RMSD of each pose to ref_xyz, lowest over the automorphisms, no superposition."""
    import numpy as np
    X = np.asarray(list(xyz_list), dtype=float)
    if len(X) == 0:
        return np.array([])
    perms = automorphisms(anum, adj)
    R = np.asarray(ref_xyz, dtype=float)[np.argsort(perms, axis=1)].reshape(len(perms), -1)
    n = X.shape[1]
    F = X.reshape(len(X), -1)
    r2 = (R ** 2).sum(1)
    out = np.empty(len(X))
    for s in range(0, len(X), chunk):
        f = F[s:s + chunk]
        d2 = (f ** 2).sum(1)[:, None] + r2[None, :] - 2 * f @ R.T
        out[s:s + chunk] = np.sqrt(np.maximum(d2.min(1), 0) / n)
    return out


def read_order(path, column, n_poses):
    """Ranking of pose positions by a refinement table's column, lowest first.

    `vd_refine_chemplp_own_tree -o` writes one row per pose of its `-d` file:
    `pose` is the pose's 1-based position in that file -- the same position it
    has in the mol2 that `-optout` writes -- and `opt_total` is its CHEMPLP
    total after refinement, empty for a pose that was not refined.  Only the
    refined poses are ranked, because only they are candidates for the refined
    selection.

    Returns (positions, scores, rows read), positions 0-based into the pose file.
    """
    try:
        lines = open(path).readlines()
    except OSError as e:
        raise SystemExit('rmsd_to_crystal: cannot read the order table %s: %s'
                         % (path, e.strerror))
    rows = [l.rstrip('\n').split('\t') for l in lines if not l.startswith('#')]
    if not rows:
        raise SystemExit('rmsd_to_crystal: no rows in %s' % path)
    head, rows = rows[0], rows[1:]
    for name in ('pose', column):
        if name not in head:
            raise SystemExit('rmsd_to_crystal: %s has no %r column; it has %s'
                             % (path, name, ', '.join(head)))
    i_p, i_c = head.index('pose'), head.index(column)
    keep = []
    for r in rows:
        if len(r) <= max(i_p, i_c) or r[i_c].strip() in ('', 'NA'):
            continue
        p = int(r[i_p])
        if not 1 <= p <= n_poses:
            raise SystemExit('rmsd_to_crystal: %s names pose %d but %d poses were read '
                             'from the pose file -- the table and the poses are not '
                             'from the same run' % (path, p, n_poses))
        keep.append((float(r[i_c]), p - 1))
    if not keep:
        raise SystemExit('rmsd_to_crystal: no row of %s carries a value in the %s '
                         'column -- was the refinement run with -optn 0 or more?'
                         % (path, column))
    keep.sort()
    return [p for _, p in keep], [s for s, _ in keep], len(rows)


def main():
    import numpy as np
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--crystal', default='l.mol2', help='the reference pose (default l.mol2)')
    ap.add_argument('--poses', required=True, help='a mol2 file of one or more poses')
    ap.add_argument('--top', type=int, default=5, help='how many poses to list (default 5)')
    ap.add_argument('--all', action='store_true', help='read every pose of the file')
    ap.add_argument('--max-poses', type=int, default=0,
                    help='stop after this many poses (0 = --top, or all with --all)')
    ap.add_argument('--cutoff', type=float, default=2.0, help='the success cutoff (2.0 A)')
    ap.add_argument('--order', metavar='TABLE',
                    help='rank the poses by a refinement table (refined.tsv) instead of '
                         'by their position in --poses, which is the docking order; '
                         'reads every pose of the file')
    ap.add_argument('--order-column', default='opt_total', metavar='COLUMN',
                    help='the column of --order to rank by, lowest first (opt_total)')
    a = ap.parse_args()

    heavy, ref, anum, adj = crystal(a.crystal)
    #: --order names poses by position, so every pose has to be read, not just --top.
    limit = a.max_poses or (0 if (a.all or a.order) else max(a.top, 1))
    mols = read_mol2(a.poses, limit=limit)
    if not mols:
        raise SystemExit('rmsd_to_crystal: no pose in %s' % a.poses)
    X = np.array([[[q[2], q[3], q[4]] for q in m['atoms']] for m in mols])
    if X.shape[1] != len(heavy):
        raise SystemExit('rmsd_to_crystal: %d atoms in the poses, %d in %s -- the pose '
                         'file and the reference are not the same molecule'
                         % (X.shape[1], len(heavy), a.crystal))
    r = sym_rmsd(ref, X[:, heavy, :], anum, adj)
    n_auto = len(automorphisms(anum, adj))

    #: the ranking the verdicts are read in: the file's own order, or a score's.
    scores, n_rows = None, 0
    if a.order:
        pos, scores, n_rows = read_order(a.order, a.order_column, len(r))
    else:
        pos = list(range(len(r)))
    rr = r[np.asarray(pos, dtype=int)]
    names = [mols[i]['name'] for i in pos]

    whole = a.all or bool(a.order) or not limit or len(r) < limit
    print('reference %s: %d atoms, %d heavy, %d automorphism(s)'
          % (a.crystal, len(heavy), int(heavy.sum()), n_auto))
    print('poses     %s: %d read%s'
          % (a.poses, len(r), '' if whole else ' of the file (--all reads them all)'))
    if a.order:
        print('order     %s: %d of %d poses ranked by %s, lowest first (%d row(s) have '
              'none)' % (a.order, len(pos), len(r), a.order_column, n_rows - len(pos)))
    print('')
    if a.order:
        print('  rank   pose   %-10s   RMSD (A)   under %.1f A   name'
              % (a.order_column[:10], a.cutoff))
        for k in range(min(a.top, len(rr))):
            print('  %4d   %4d   %10.4f   %8.4f   %-11s %s'
                  % (k + 1, pos[k] + 1, scores[k], rr[k],
                     'yes' if rr[k] < a.cutoff else 'no', names[k][:40]))
    else:
        print('  rank   RMSD (A)   under %.1f A   name' % a.cutoff)
        for k in range(min(a.top, len(rr))):
            print('  %4d   %8.4f   %-11s %s'
                  % (k + 1, rr[k], 'yes' if rr[k] < a.cutoff else 'no', names[k][:40]))
    print('')
    #: a top-k verdict needs k poses to have been read, or it would report on
    #: fewer poses than it names.
    label = 'refined top' if a.order else 'top'
    for k in (1, 3, 5):
        if len(rr) >= k:
            hit = bool((rr[:k] < a.cutoff).any())
            print('  %s-%-2d  %s' % (label, k, 'SUCCESS' if hit else 'failure'))
    if whole:
        n2a = int((rr < a.cutoff).sum())
        rank = int(np.argmax(rr < a.cutoff)) + 1 if n2a else None
        print('')
        print('  poses %-15s %d' % ('ranked' if a.order else 'read', len(rr)))
        print('  lowest RMSD           %.4f A' % rr.min())
        print('  poses under %.1f A     %d' % (a.cutoff, n2a))
        print('  first one at rank     %s' % (rank if rank else 'none'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
