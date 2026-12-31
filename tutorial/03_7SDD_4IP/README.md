# 03 — 7SDD / 4IP: a flexible ligand the pipeline gets right

*Prerequisites: `../PREREQUISITES.md`. Every step explained: `../01_6YJA_2BA/TUTORIAL.md`.*

An 18-torsion ligand in a PoseBusters V2 complex. It is the favourable end of the
range the article describes: the archive is full of near-native poses and one of
them is ranked first on every seed.

## Running it

Preparation is already done: `prepared/` holds the inputs of record. Read
`../01_6YJA_2BA/TUTORIAL.md` for what each file is and how it was made; this is
the short route from the finished inputs.

```bash
export PATH=/usr/local/vnsdock/bin:$PATH
PY=/data/home/hwchung/miniconda3/envs/openmm_env_py38/bin/python3

mkdir -p run_on && cd run_on
cp ../prepared/{d1.inp,p.pdbqt,p.mol2,grid.gpf,reservoir.mol2,l.mol2} .
cp ../prepared/{l_rdkit_1_single.pdbqt,l_rdkit_1_single.mol2} .

# seed 1, and a one-minute budget instead of the paper's 5,000,000 evaluations
python3 ../set_keys.py d1.inp Run/random_seed=1 Run/max_evaluation_limit=200000 \
                          Run/true_evaluation_stat_flag=1 Vns/trajectory_log_flag=1


vd_vnsDock d1.inp > d1_job.log 2>&1


python3 ../report_run.py run_on --all
```

For the paper's budget, leave `Run/max_evaluation_limit` at its prepared value of
5,000,000 and expect about 1,700 s of CPU for this complex (the article's measured
mean). For the reservoir-off arm, add `Vns/res_flag=0` to the `set_keys.py` call
and run it in a second directory.

## Files

```
source/      7SDD_4IP_protein.pdb, _ligand.sdf, _ligand_start_conf.sdf
prepared/    d1.inp p.pdbqt p.mol2 l.mol2 l.pdbqt grid.gpf box.pdb
             l_rdkit_1_single.{mol2,pdbqt} reservoir.mol2
             reservoir_{select,dist,strain,energy}.tsv res_status.txt prep_std.tsv
reference/   tableS11.tex   the table of record behind Table S11
             case_rows.tsv  this complex's rows of the frozen case table
*.py         the six helper scripts (identical in every example directory)
```
