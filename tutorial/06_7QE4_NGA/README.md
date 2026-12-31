# 06 — 7QE4 / NGA: refinement rescues the selection

*Prerequisites: `../PREREQUISITES.md`. Every step explained: `../01_6YJA_2BA/TUTORIAL.md`.*

A six-torsion PoseBusters V2 ligand whose run reports a pose 5.08 Å from the
crystal pose, and whose archive, rebuilt and minimised in each pose's own torsion
tree, then yields a 0.65 Å pose as the best-scoring one. It is panel (a,b) of
**Figure S5**.

`07_1N2J_PAF` is the opposite case. Read the two together: refinement is a net
gain over 678 complexes and not a repair that always works.

## Running it

Docking first, exactly as in example 03:

```bash
export PATH=/usr/local/vnsdock/bin:$PATH
PY=/data/home/hwchung/miniconda3/envs/openmm_env_py38/bin/python3

mkdir -p run_on && cd run_on
cp ../prepared/{d1.inp,p.pdbqt,p.mol2,grid.gpf,reservoir.mol2,l.mol2} .
cp ../prepared/{l_rdkit_1_single.pdbqt,l_rdkit_1_single.mol2} .
$PY ../set_keys.py d1.inp Run/random_seed=1 Run/max_evaluation_limit=200000 \
                          Run/true_evaluation_stat_flag=1 Vns/trajectory_log_flag=1

vd_vnsDock d1.inp > d1_job.log 2>&1
```

Then the refinement, in the same directory:

```bash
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

The mandatory options are the first four; `-res` is what makes it the *own-tree*
arm of the paper:

| option | argument | what it does |
|---|---|---|
| `-ir` | `p.pdbqt` | the receptor, AutoDock types, both kinds of hydrogen present |
| `-il` | `l_rdkit_1_single.mol2` | the ligand template: Sybyl types and bonds, and the atom order every pose is in |
| `-d` | the pose bank | the poses to score, a multi-mol2 in `-il`'s atom order |
| `-o` | `refined.tsv` | the output table; its last line is `#done` |
| `-res` | `reservoir.mol2` | the run's conformer reservoir. Each pose is rebuilt in the torsion tree of the conformer it was *docked* on, which is what "own tree" means. Without `-res` the program needs `-ilq` and refines every pose in the single docking tree instead |
| `-table` | the run's CHEMPLP table | refine the N best poses **by score** rather than the first N of `-d`, and cross-check the conformer assignment against the run's own record |
| `-gpf` | `grid.gpf` | a quadratic penalty that keeps the heavy atoms inside the docking box |
| `-optn` | `100` | how many poses to refine (default 100, the paper's cap; `0` means every pose) |
| `-optout` | `refined_poses.mol2` | write the refined coordinates, in `-d`'s order, so the RMSD can be measured |

### Check that it worked

```bash
tail -4 refine.log        # the same summary lines are also the last lines of refined.tsv
```

The run behind this tutorial printed:

```
#10 trees (10 reservoir conformers, 0 skipped), 305 poses, refining 100 of them, each in its own tree
#assign: 10 of 10 trees carry poses, 10 carry refined poses
#opt_fit of the 100 refined poses: median 0.000774744 A, max 0.00151004 A, 0 above 0.01 A
#conf_idx: the assignment agrees with the run's record for 305 of 305 poses
```

`opt_fit` is the check that matters: it is how far the pose had to move to be
expressed in the assigned tree. It must be near zero — a pose that does not fit
its tree is being refined as a different molecule. The default tolerance is
0.01 Å and the worst pose here was 0.0015 Å. `conf_idx […] agrees […] for 305 of
305` says the program's own assignment matches the conformer index the docking
run recorded for every pose.

### Read the result

The new selection is the pose with the lowest `opt_total`:

```bash
$PY - <<'PY'
rows = [l.rstrip('\n').split('\t') for l in open('refined.tsv') if not l.startswith('#')]
h, rows = rows[0], rows[1:]
i_t, i_o = h.index('total'), h.index('opt_total')
best = min((r for r in rows if r[i_o] not in ('', 'NA')), key=lambda r: float(r[i_o]))
print('refined selection: pose %s  total %s -> opt_total %s' % (best[0], best[i_t], best[i_o]))
PY

$PY ../rmsd_to_crystal.py --crystal l.mol2 --poses refined_poses.mol2 --all --top 6
```

**What a short run shows here.** At 200,000 evaluations, 4 % of the article's
budget, this tutorial's run reported a 4.10 Å pose as docked; after own-tree
refinement the best-scoring pose was pose 5, `opt_total` −49.93, whose refined
geometry lies **0.64 Å** from the crystal pose. The article's full-budget
numbers for seed 1 are 5.08 Å → 0.65 Å. The effect reproduces in kind, and
here almost in value; the particular poses do not.

## Files

```
source/      7QE4_NGA_protein.pdb, _ligand.sdf, _ligand_start_conf.sdf
prepared/    the inputs of record (see ../01_6YJA_2BA/TUTORIAL.md for each file)
reference/   crystal.mol2        the crystal ligand of Figure S5a
             pose_shipped.mol2   the pose the run reported, 5.08 A
             pose_refined.mol2   the pose refinement selected, 0.65 A
             receptor.pdb        the receptor the panel shows
             view.cxc            the ChimeraX script that renders the overlay
             landscape.tsv       the scores panel (b) plots
             mol.png             the rendered overlay panel, what view.cxc writes
             case_contrast.png   Figure S5 as published, all four panels
             figureS5_cases.tsv  the frozen table behind the figure
*.py         the six helper scripts
```

To render the overlay panel yourself, with ChimeraX installed:

```bash
cp -r reference /tmp/view_7QE4 && cd /tmp/view_7QE4
chimerax --offscreen --silent --exit view.cxc
```

Work on a copy: the script opens its inputs by bare filename and **writes
`mol.png` in the current directory**, so running it inside `reference/` would
overwrite the shipped panel.

ChimeraX is not installed on the machine this tutorial was written on, so this is
the only command in this tutorial that was **not** executed here; the rendered
panel and the published figure are shipped instead.
