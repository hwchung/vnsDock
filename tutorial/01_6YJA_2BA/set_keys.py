#!/usr/bin/env python3
"""Set a key of a vnsDock input file in place, the way the campaign's runner did.

    python3 set_keys.py d1.inp Run/random_seed=1
    python3 set_keys.py d1.inp Vns/res_flag=0
    python3 set_keys.py d1.inp Run/max_evaluation_limit=200000 Vns/trajectory_log_flag=1
    python3 set_keys.py --show d1.inp Run/random_seed Vns/res_flag

An argument is `Section/key=value`, with the section name exactly as the file
writes it between brackets (`[Run]`, `[Vns]`, `[DockGeneral]`, ...).  A key that
is already in that section is rewritten in place and keeps its trailing comment;
a key that is absent is added just after the section header.  A section that is
not in the file at all is an error, because a key under a misspelt section would
be read by nothing and the run would quietly use the default.

The four keys this tutorial changes:

  Run/random_seed             0 in the prepared input; the campaign ran seeds
                              1, 2 and 3.  Seed 0 lets the program draw its own.
  Run/max_evaluation_limit    5000000 in the prepared input, the paper's budget.
                              200000 is the one-minute pipeline check.
  Run/true_evaluation_stat_flag  1 makes the program count and report the
                              evaluations it really spent.
  Vns/trajectory_log_flag     1 writes out_d1/d1_traj_*.bin, which is the only
                              record of what the SEARCH visited (as against what
                              the archive kept).  It is off in the prepared input
                              and the file is large: about 40 MB at the paper's
                              budget.
  Vns/res_flag                1 with a reservoir, 0 without.  This single key is
                              the whole difference between the two arms the paper
                              compares (`P-VNS` and `P-VNS-k0`).

The file is rewritten in place, so copy it first if the original matters:
the tutorial always works on a copy inside the run directory.
"""
import argparse
import re
import sys


def parse_sets(items, with_value=True):
    """['Sec/key=value', ...] to {'Sec': {'key': 'value'}}."""
    keys = {}
    for item in items:
        if with_value:
            if '=' not in item or '/' not in item.split('=')[0]:
                raise SystemExit('set_keys: expected Section/key=value, got %r' % item)
            path, value = item.split('=', 1)
        else:
            path, value = item, None
        section, key = path.split('/', 1)
        keys.setdefault(section.strip(), {})[key.strip()] = value
    return keys


def set_keys(text, keys):
    """text with keys {section: {key: value}} set in the GetPot sections."""
    lines = text.split('\n')
    section, seen, header_at = None, set(), {}
    for i, line in enumerate(lines):
        m = re.match(r'\s*\[([^\]]+)\]\s*$', line)
        if m:
            section = m.group(1).strip()
            header_at.setdefault(section, i)
            continue
        if section in keys:
            m = re.match(r'\s*([A-Za-z0-9_]+)\s*=', line)
            if m and m.group(1) in keys[section]:
                key = m.group(1)
                comment = '  ' + line[line.index('#'):] if '#' in line else ''
                lines[i] = '%s = %s%s' % (key, keys[section][key], comment)
                seen.add((section, key))
    missing = [s for s in keys if s not in header_at]
    if missing:
        raise SystemExit('set_keys: section(s) not in the input file: %s'
                         % ', '.join(missing))
    #: add what was not there, last section first so the line numbers stay valid
    for section in sorted(keys, key=lambda s: -header_at[s]):
        add = ['%s = %s' % (k, v) for k, v in keys[section].items()
               if (section, k) not in seen]
        at = header_at[section] + 1
        lines[at:at] = add
    return '\n'.join(lines), seen


def show(text, keys):
    """Print the current value of each Section/key."""
    section = None
    found = {}
    for line in text.split('\n'):
        m = re.match(r'\s*\[([^\]]+)\]\s*$', line)
        if m:
            section = m.group(1).strip()
            continue
        if section in keys:
            m = re.match(r'\s*([A-Za-z0-9_]+)\s*=\s*(.*?)\s*(#.*)?$', line)
            if m and m.group(1) in keys[section]:
                found[(section, m.group(1))] = m.group(2)
    bad = 0
    for section in keys:
        for key in keys[section]:
            v = found.get((section, key))
            print('%-14s %-28s %s' % ('[%s]' % section, key,
                                      v if v is not None else '(not in the file)'))
            bad += v is None
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('inp', help='the input file, normally d1.inp')
    ap.add_argument('keys', nargs='+', help='Section/key=value, or Section/key with --show')
    ap.add_argument('--show', action='store_true', help='print the values, change nothing')
    a = ap.parse_args()
    text = open(a.inp, errors='replace').read()
    if a.show:
        return 1 if show(text, parse_sets(a.keys, with_value=False)) else 0
    keys = parse_sets(a.keys)
    out, seen = set_keys(text, keys)
    open(a.inp, 'w').write(out)
    for section in keys:
        for key, value in keys[section].items():
            how = 'set' if (section, key) in seen else 'added'
            print('%-6s [%s] %s = %s' % (how, section, key, value))
    return 0


if __name__ == '__main__':
    sys.exit(main())
