#!/usr/bin/env python3
"""One finished run directory, read as the campaign read it: one row per run.

    python3 report_run.py run_on
    python3 report_run.py run_on run_off          # the two arms side by side
    python3 report_run.py run_on --crystal l.mol2 --all

For each run directory it reports, in three groups:

  **the run**        did it finish, what it cost, how many poses it archived

  **the reservoir**  the program's own `#RES done` line: how many segments ran,
                     how many reference switches happened, which conformer
                     produced the global best, and whether anything was refused
                     or warned about.  An arm with `res_flag 0` has no such line
                     and shows `-`, which is not a fault.

  **the endpoint**   top-1, top-3, top-5, the lowest RMSD in the archive and the
                     rank of the first pose under 2 A -- the same quantities as
                     `rmsd_to_crystal.py`, which this script calls into.

`exit` and the timings are read from `run_status.txt` when the run was started by
the campaign's runner, or from `run_time.txt` when the tutorial's own
`/usr/bin/time -o run_time.txt` wrote one; with neither, they show `-` and
nothing else changes.

The endpoint needs the crystal ligand.  By default it is looked for as `l.mol2`
in the run directory, then one level up, then in `../prepared/`.
"""
import argparse
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

DONE = re.compile(
    r'#RES done run \d+: segments (\d+) of (\d+) \(starts ([^)]*)\), switches (\d+),'
    r' proposals (\d+), accepted (\d+), final conformer (-?\d+), best conformer (-?\d+)'
    r' \(energy ([-\d.e+]+)\), bank (\d+) poses by conformer \[([^\]]*)\],'
    r' restore failures (\d+), stale centres (\d+), energy mismatches (\d+),'
    r' warnings (\d+)')

BANK = os.path.join('out_d1', 'd1_pose_bank_top_ranked_all.mol2')
AD4_BEST = os.path.join('out_d1', 'd1_pose_bank_global_lowest_ADT40.mol2')


def log_text(rd):
    text = ''
    for f in sorted(glob.glob(os.path.join(rd, 'log_d1', '*.log'))):
        text += open(f, errors='replace').read()
    jl = os.path.join(rd, 'd1_job.log')
    if os.path.exists(jl):
        text += open(jl, errors='replace').read()
    return text


def reservoir(rd):
    """The #RES done fields, or {} when the arm ran without a reservoir."""
    text = log_text(rd)
    warns = re.findall(r'#RES_WARN[^\n]*', text)
    refused = re.findall(r'#RES refused[^\n]*', text)
    m = DONE.search(text)
    if not m:
        return {'present': False, 'warnings': len(warns), 'refused': len(refused)}
    g = m.groups()
    return {'present': True, 'segments': int(g[0]), 'segments_all': int(g[1]),
            'switches': int(g[3]), 'proposals': int(g[4]), 'accepted': int(g[5]),
            'final_conformer': int(g[6]), 'best_conformer': int(g[7]),
            'best_energy': float(g[8]), 'bank': int(g[9]), 'by_conformer': g[10],
            'restore_failures': int(g[11]), 'stale_centres': int(g[12]),
            'energy_mismatches': int(g[13]), 'warnings': len(warns) + int(g[14]),
            'refused': len(refused)}


def timings(rd):
    """exit status, CPU seconds, wall seconds and peak memory, where recorded."""
    out = {}
    p = os.path.join(rd, 'run_status.txt')
    if os.path.exists(p):
        kv = {}
        for line in open(p):
            f = line.split()
            if len(f) == 2:
                kv[f[0]] = f[1]
        out['exit'] = kv.get('exit_status')
        try:
            out['cpu_s'] = float(kv.get('user_seconds', 0)) + float(kv.get('system_seconds', 0))
            out['wall_s'] = float(kv.get('wall_seconds'))
            out['rss_mb'] = float(kv.get('max_rss_kb')) / 1024
        except (TypeError, ValueError):
            pass
        return out
    p = os.path.join(rd, 'run_time.txt')
    if os.path.exists(p):
        #: /usr/bin/time -f '%e %U %S %M'
        f = open(p, errors='replace').read().split()
        if len(f) >= 4:
            try:
                out['wall_s'] = float(f[0])
                out['cpu_s'] = float(f[1]) + float(f[2])
                out['rss_mb'] = float(f[3]) / 1024
            except ValueError:
                pass
    return out


def find_crystal(rd, given):
    if given:
        return given
    for p in (os.path.join(rd, 'l.mol2'), os.path.join(rd, '..', 'l.mol2'),
              os.path.join(rd, '..', 'prepared', 'l.mol2'),
              os.path.join(HERE, 'prepared', 'l.mol2')):
        if os.path.exists(p):
            return p
    return None


def endpoint(rd, crystal_path, read_all):
    """top-1/3/5, rmsd1..5, the lowest RMSD and the first rank under 2 A."""
    import numpy as np
    import rmsd_to_crystal as R
    bank = os.path.join(rd, BANK)
    if not os.path.exists(bank) or not crystal_path:
        return {}
    heavy, ref, anum, adj = R.crystal(crystal_path)
    mols = R.read_mol2(bank, limit=0 if read_all else 5)
    if not mols:
        return {}
    X = np.array([[[q[2], q[3], q[4]] for q in m['atoms']] for m in mols])
    if X.shape[1] != len(heavy):
        return {'error': '%d atoms in the poses, %d in the reference'
                         % (X.shape[1], len(heavy))}
    r = R.sym_rmsd(ref, X[:, heavy, :], anum, adj)
    out = {'poses_read': len(r), 'rmsd_min': float(r.min()),
           'top1': int(r[0] < 2.0),
           'top3': int(bool((r[:3] < 2.0).any())), 'top5': int(bool((r[:5] < 2.0).any())),
           'rmsd': [float(v) for v in r[:5]]}
    if read_all:
        out['n2A'] = int((r < 2.0).sum())
        out['rank2A'] = (int(np.argmax(r < 2.0)) + 1) if out['n2A'] else None
        out['in_bank'] = int(out['n2A'] > 0)
    ad4 = os.path.join(rd, AD4_BEST)
    if os.path.exists(ad4):
        am = R.read_mol2(ad4, limit=1)
        if am:
            xa = np.array([[[q[2], q[3], q[4]] for q in am[0]['atoms']]])
            if xa.shape[1] == len(heavy):
                out['rmsd_ad4'] = float(R.sym_rmsd(ref, xa[:, heavy, :], anum, adj)[0])
    return out


def bank_size(rd):
    """How many poses the archive holds, counted without parsing the coordinates."""
    p = os.path.join(rd, 'out_d1', 'd1_pose_bank_top_ranked_all_engy.txt')
    if os.path.exists(p):
        return sum(1 for line in open(p, errors='replace')
                   if line.strip() and not line.startswith('#'))
    bank = os.path.join(rd, BANK)
    if os.path.exists(bank):
        return sum(1 for line in open(bank, errors='replace')
                   if line.startswith('@<TRIPOS>MOLECULE'))
    return None


def report(rd, crystal_path, read_all):
    t = timings(rd)
    res = reservoir(rd)
    end = endpoint(rd, crystal_path, read_all)
    n = bank_size(rd)
    print('=== %s' % os.path.abspath(rd))
    out = os.path.join(rd, 'out_d1')
    if not os.path.isdir(out):
        print('  no out_d1/: this run has not produced output')
        return 1
    print('  the run')
    print('    exit status          %s' % t.get('exit', '-'))
    print('    CPU seconds          %s' % ('%.1f' % t['cpu_s'] if 'cpu_s' in t else '-'))
    print('    wall seconds         %s' % ('%.1f' % t['wall_s'] if 'wall_s' in t else '-'))
    print('    peak memory          %s' % ('%.0f MiB' % t['rss_mb'] if 'rss_mb' in t else '-'))
    print('    poses archived       %s' % (n if n is not None else '-'))
    print('  the reservoir')
    if res.get('present'):
        print('    segments             %d of %d' % (res['segments'], res['segments_all']))
        print('    reference switches   %d' % res['switches'])
        print('    best from conformer  %d   (0 is the docking conformer itself)'
              % res['best_conformer'])
        print('    best energy          %.4f' % res['best_energy'])
        print('    poses by conformer   %s' % res['by_conformer'])
        print('    refused / warnings   %d / %d' % (res['refused'], res['warnings']))
        print('    restore fail/stale/mismatch  %d / %d / %d'
              % (res['restore_failures'], res['stale_centres'], res['energy_mismatches']))
        clean = (not res['warnings'] and not res['refused']
                 and res['restore_failures'] == 0 and res['energy_mismatches'] == 0)
        whole = res['segments'] == res['segments_all']
        if clean and whole:
            verdict = '1 (every segment ran, nothing refused)'
        elif clean:
            #: the budget is divided into segments and spent in order, so a short
            #: run simply stops partway: nothing was refused and nothing warned.
            verdict = ('0 (only %d of %d segments ran: the evaluation budget ended '
                       'first -- expected in a short run, a fault at full budget)'
                       % (res['segments'], res['segments_all']))
        else:
            verdict = '0  <-- a warning, a refusal or a mismatch; look at the log'
        print('    res_ok               %s' % verdict)
    else:
        print('    no #RES done line    this run had res_flag 0, or it did not finish')
        if res.get('refused'):
            print('    REFUSED              %d  <-- the reservoir was rejected, see the log'
                  % res['refused'])
    print('  the endpoint (symmetry-corrected heavy-atom RMSD, success < 2 A)')
    if not end:
        print('    no pose bank, or no crystal ligand to compare with')
    elif 'error' in end:
        print('    %s' % end['error'])
    else:
        print('    reported poses       %s'
              % '  '.join('%.4f' % v for v in end['rmsd']))
        print('    top-1 / top-3 / top-5  %s / %s / %s'
              % tuple('SUCCESS' if end['top%d' % k] else 'failure' for k in (1, 3, 5)))
        if 'rmsd_ad4' in end:
            print('    the AD4-ranked pose  %.4f A   (the stage before CHEMPLP selection)'
                  % end['rmsd_ad4'])
        if read_all:
            print('    poses under 2 A      %d of %d' % (end['n2A'], end['poses_read']))
            print('    lowest RMSD          %.4f A' % end['rmsd_min'])
            print('    first under 2 A at rank %s' % (end['rank2A'] or 'none'))
        else:
            print('    (only the first five poses were read; pass --all for the whole '
                  'archive, the in_bank reading of the paper)')
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('runs', nargs='+', help='one or more run directories')
    ap.add_argument('--crystal', default='', help='the crystal ligand (default: l.mol2 found '
                                                  'in the run directory, .. or ../prepared)')
    ap.add_argument('--all', action='store_true',
                    help='read the whole archive, not only the five reported poses')
    a = ap.parse_args()
    bad = 0
    for rd in a.runs:
        bad += report(rd, find_crystal(rd, a.crystal), a.all)
        print('')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
