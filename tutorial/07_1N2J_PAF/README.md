# 07 — 1N2J / PAF: the same refinement loses a good selection

*Prerequisites: `../PREREQUISITES.md`. Every step explained: `../01_6YJA_2BA/TUTORIAL.md`.*

A five-torsion Astex Diverse Set ligand whose run reports a pose 1.76 Å from the
crystal pose — a success — and whose own-tree refinement then promotes a
better-scoring pose 4.00 Å away. It is panel (c,d) of **Figure S5**, and the
counterexample to `06_7QE4_NGA`.

This complex is one of those six. Refinement improves the *score* of the pose it
promotes — that is all minimisation guarantees. Whether the better-scoring pose is
also the better pose is a property of the scoring function, not of the
minimisation, and here it is not.

## Running it

Identical to example 06 — the docking, then the refinement:

```bash
export PATH=/usr/local/vnsdock/bin:$PATH
PY=/data/home/hwchung/miniconda3/envs/openmm_env_py38/bin/python3

mkdir -p run_on && cd run_on
cp ../prepared/{d1.inp,p.pdbqt,p.mol2,grid.gpf,reservoir.mol2,l.mol2} .
cp ../prepared/{l_rdkit_1_single.pdbqt,l_rdkit_1_single.mol2} .
$PY ../set_keys.py d1.inp Run/random_seed=1 Run/max_evaluation_limit=200000 \
                          Run/true_evaluation_stat_flag=1 Vns/trajectory_log_flag=1

vd_vnsDock d1.inp > d1_job.log 2>&1

vd_refine_chemplp_own_tree -ir p.pdbqt \
                           -il l_rdkit_1_single.mol2 \
                           -d  out_d1/d1_pose_bank_top_ranked_all.mol2 \
                           -o  refined.tsv \
                           -res reservoir.mol2 \
                           -table out_d1/d1_pose_bank_chemplp.txt \
                           -gpf grid.gpf \
                           -optn 100 \
                           -optout refined_poses.mol2 > refine.log 2>&1
```

Every option is explained in `../06_7QE4_NGA/README.md`; the four mandatory ones
are `-ir`, `-il`, `-d` and `-o`, and `-res` is what makes the refinement
*own-tree*.

### Check that it worked

```bash
tail -4 refine.log
```

The run behind this tutorial printed:

```
#7 trees (7 reservoir conformers, 0 skipped), 493 poses, refining 100 of them, each in its own tree
#assign: 7 of 7 trees carry poses, 7 carry refined poses
#opt_fit of the 100 refined poses: median 0.000901846 A, max 0.0020727 A, 0 above 0.01 A
#conf_idx: the assignment agrees with the run's record for 493 of 493 poses
```

**What a short run shows here.** At 200,000 evaluations the reported pose was
0.53 Å — right. After own-tree refinement the best-scoring pose was pose 151,
`opt_total` −34.39, whose refined geometry lies **3.77 Å** from the crystal pose.
The loss reproduces: the article's seed-1 numbers at the full budget are 1.76 Å
→ 4.00 Å.

To see it for yourself:

```bash

$PY ../rmsd_to_crystal.py --crystal l.mol2 --poses out_d1/d1_pose_bank_top_ranked_all.mol2 --top 3
$PY ../rmsd_to_crystal.py --crystal l.mol2 --poses refined_poses.mol2 --order refined.tsv --all --top 5

```

`rmsd_to_crystal.py --all` lists the first five and then the whole archive's
summary; to read one particular pose by number, note that the pose numbers of
`refined.tsv` are positions in `-d`, which is the same order as
`refined_poses.mol2`.

