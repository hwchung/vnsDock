# 05 — 1JJE / BYS: a zinc site, found and then mis-selected

*Prerequisites: `../PREREQUISITES.md`. Every step explained: `../01_6YJA_2BA/TUTORIAL.md`.*

A nine-torsion ligand at a zinc site, from the Astex Diverse Set. The search
archives about a hundred near-native poses per run and the selector still reports
one 4.11 Å away: the article's clearest single case of a selection failure rather
than a search failure.

## Running it

Exactly as in example 03, with `prepared/` as the input. One 200,000-evaluation
check takes about 80 s; the article's full-budget mean is 1284 s of CPU.

```bash
export PATH=/usr/local/vnsdock/bin:$PATH
PY=/data/home/hwchung/miniconda3/envs/openmm_env_py38/bin/python3

mkdir -p run_on && cd run_on
cp ../prepared/{d1.inp,p.pdbqt,p.mol2,grid.gpf,reservoir.mol2,l.mol2} .
cp ../prepared/{l_rdkit_1_single.pdbqt,l_rdkit_1_single.mol2} .
$PY ../set_keys.py d1.inp Run/random_seed=1 Run/max_evaluation_limit=200000 \
                          Run/true_evaluation_stat_flag=1 Vns/trajectory_log_flag=1

vd_vnsDock d1.inp > d1_job.log 2>&1

$PY report_run.py run_on --all
```

**What a short run shows here.** The run behind this tutorial reported a 8.55 Å
pose first while its archive held a 1.89 Å pose at rank 58, of 505 poses — the
same shape of failure the article reports at the full budget, with smaller numbers.

**Zinc and the receptor.** `vd_protein_pdb_standard` keeps the zinc and its
charge; it deletes only ions that AutoDock 4 cannot type. For this complex it
changed nothing at all, so `prepared/prep_std.tsv` holds only its header row. The
six zinc atoms survive into the docked receptor with the AutoDock type `ZN` and a
charge of +0.950:

```bash
grep ZN prepared/p.pdbqt
```
```
ATOM   3441 ZN    ZN A 251      57.964  28.718  30.981  1.00 21.95     0.950 ZN Zn
ATOM   3442 ZN    ZN A 252      55.225  27.372  32.811  1.00 20.73     0.950 ZN Zn
...   (six in all, two per chain)
```

For a complex where the standardiser *does* act, see `02_7ZZW_KKW`, whose three
sodium ions it deletes because sodium has no AutoDock 4 type.

## Files

```
source/      1JJE_BYS_protein.pdb, _ligand.sdf, _ligand_start_conf.sdf
prepared/    the inputs of record (see ../01_6YJA_2BA/TUTORIAL.md for each file)
reference/   tableS11.tex, case_rows.tsv
*.py         the six helper scripts
```
