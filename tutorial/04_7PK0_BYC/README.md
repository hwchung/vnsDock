# 04 — 7PK0 / BYC: an archive that almost never holds the answer

*Prerequisites: `../PREREQUISITES.md`. Every step explained: `../01_6YJA_2BA/TUTORIAL.md`.*

A 27-torsion, 56-heavy-atom ligand in a PoseBusters V2 complex: the most flexible
of the three complexes the article uses to show how near-native content varies.
The search does find near-native geometry, but only a handful of times in five
thousand archived poses, and never where it would be reported.

## What the paper measured

Three seeds at 5,000,000 evaluations each, the reservoir on; means over seeds.

| quantity | value |
|---|---:|
| benchmark | PoseBusters V2 |
| docking torsions | 27 |
| heavy atoms | 56 |
| metal | none |
| development overlap | no |
| top-1 successes | **0 of 3 seeds** |
| top-5 successes | 0 of 3 seeds |
| RMSD of the selected pose | 7.31 Å |
| lowest RMSD in the archive | 1.62 Å |
| archived poses | 4912.3 |
| near-native poses archived | 2.7 |
| rank of the first near-native pose | 185.3 |
| evaluations to the first near-native minimum | 725,979 |
| CPU per run | 4148 s |
| best external program | QuickVina 2.1, 0.91 Å |

This complex is the article's example of a search limit rather than a selection
limit: with 27 torsions the near-native basin is found late (after some 726,000
evaluations, against 38,020 for the 18-torsion `7SDD_4IP`) and is then crowded out.

Source: `reference/tableS11.tex` and `reference/case_rows.tsv`.

## Running it

As in example 03, with one warning: this is the most expensive of the seven. The
article's mean is 4148 s of CPU for one full-budget run, and a 200,000-evaluation
check takes about 170 s.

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

**What a short run shows here.** At 200,000 evaluations — 4 % of the article's
budget — the archive of this complex holds *no* near-native pose at all (the run
behind this tutorial archived 316 poses, the closest 5.48 Å). That is consistent
with the article: at the full budget the first near-native minimum appears only
after about 726,000 evaluations, so a short run stops before the search gets
there. Use the full budget if you want to see the 1.62 Å pose in the archive.

## Files

```
source/      7PK0_BYC_protein.pdb, _ligand.sdf, _ligand_start_conf.sdf
prepared/    the inputs of record (see ../01_6YJA_2BA/TUTORIAL.md for each file)
reference/   tableS11.tex, case_rows.tsv
*.py         the six helper scripts
```
