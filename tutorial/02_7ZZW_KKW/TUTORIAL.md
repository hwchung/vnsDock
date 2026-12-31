# Tutorial 2 — docking 7ZZW / KKW from scratch

The second complete walkthrough. It follows the same ten steps as
`../01_6YJA_2BA/TUTORIAL.md` and every command is given in full here too, but the
long explanations of *why* a step is the way it is live in tutorial 1; this one
concentrates on what is different, and this complex differs in four instructive
ways:

* the deposited receptor **carries 157 crystal hydrogens**, which must go;
* it carries **three sodium ions, which the standardiser deletes** — sodium has no
  AutoDock 4 atom type — while keeping its zinc;
* the ligand has **3 docking torsions**, the smallest of the two walkthroughs;
* without the reservoir the search **does** archive a near-native pose and then
  reports a different one. This is a *selection* failure, where `6YJA_2BA` was a
  *search* failure.

Read `../PREREQUISITES.md` first, then:

```bash
export PATH=/usr/local/vnsdock/bin:$PATH
export REDUCE_HET_DICT=/usr/local/reduce/dat/reduce_het_dict.txt
PY=/data/home/hwchung/miniconda3/envs/openmm_env_py38/bin/python3
OB=/data/home/hwchung/miniconda3/envs/openmm_env_py38/bin/obabel
HERE=02_7ZZW_KKW

mkdir -p ${HERE}/work 
cd ${HERE}/work
cp ../source/* .
```

---

## Part 0 — What this example is

PDB entry **7ZZW** with ligand **KKW**, from PoseBusters V2: 29 heavy atoms, 3
docking torsions, a zinc site. 

**What the paper measured** (seed 1, 5,000,000 evaluations):

| | reservoir on | reservoir off |
|---|---:|---:|
| RMSD of the reported pose | **1.5099 Å** | 10.7669 Å |
| lowest RMSD in the archive | 0.7017 Å | 1.6552 Å |
| a pose under 2 Å anywhere in the archive | yes | **yes** |
| near-native poses archived | 36 of 4769 | 5 of 4672 |
| CHEMPLP total of the reported pose | −101.8487 | −62.5908 |
| conformer that produced the global best | 3 | — |

Both arms find the pose; only one reports it. This complex too is one of the
seventeen that changed from failure on all three seeds to success on all three,
so the flip is not a one-seed accident.

The same three cautions as in tutorial 1 apply: the installed build is not the
build of record, the reservoir is built unseeded, and a short run is a pipeline
check.

---

## Step 1 — The receptor

```bash
python3 ../strip_waters.py 7ZZW_KKW_protein.pdb p_nowat.pdb
```

```
7ZZW_KKW_protein.pdb: 9165 atom records
  waters removed     0
  hydrogens removed  157   (reduce rebuilds them)
p_nowat.pdb: 9008 atom records
```

157 crystal hydrogens are dropped here because `reduce` rebuilds the whole set two
steps on; leaving them would duplicate hydrogens and would fix hydroxyl rotamers
that `reduce` is meant to choose.

```bash
vd_protein_pdb_standard -i p_nowat.pdb -o p_std.pdb -l prep_std.tsv
cat prep_std.tsv
```

```
file         chain  res_seq  old_name  new_name  status       ...  note
p_nowat.pdb  A      608      NA                  ion_deleted  ...  element NA has no AutoDock 4 type
p_nowat.pdb  B      609      NA                  ion_deleted  ...  element NA has no AutoDock 4 type
p_nowat.pdb  C      607      NA                  ion_deleted  ...  element NA has no AutoDock 4 type
```

Three sodium ions, gone: 9008 → 9005 atoms. The default `-std ri` renames
non-standard residues (**r**) and deletes lone ions with no AutoDock 4 type
(**i**). The zinc of this site has a type and stays — `grep ZN p.pdbqt` at the end
of this part shows it. `-l` writes the report, and it is the only record of what
this step did; write it every time.

```bash
reduce -TRIM  -quiet -DB "$REDUCE_HET_DICT" p_std.pdb  > p_trim.pdb
reduce -BUILD -NUCLEAR -quiet -DB "$REDUCE_HET_DICT" p_trim.pdb > p_h.pdb
vd_protein_pdb_to_pdbqt -i p_h.pdb -o p.pdbqt -fx qpnsht
$OB -ipdbqt p.pdbqt -omol2 -O p.mol2
```

`-TRIM` removes every hydrogen so there is one starting point; `-BUILD` adds them
and optimises the network, flipping Asn, Gln and His and orienting OH and SH;
`-NUCLEAR` places them at nuclear rather than electron-cloud positions, which is
what the AutoDock 4 hydrogen-bond terms were parameterised on; `-DB` is the
heterogen dictionary, without which cofactors get no hydrogens. `-fx qpnsht` is
the receptor fix set (the default `qpnshmt` without the methyl repair `m`, which a
receptor has no torsions to need). `p.mol2` is converted **from the PDBQT**, not
from the PDB, so it describes the same atoms in the same order as the file the
search reads. Tutorial 1 part 1 explains each at length.

**Check that it worked.**

```bash
for f in p_std.pdb p_trim.pdb p_h.pdb p.pdbqt; do
  printf '%-12s %s\n' "$f" "$(grep -c '^ATOM\|^HETATM' $f)"
done
grep -c ZN p.pdbqt
cmp -s p.pdbqt "$HERE"/prepared/p.pdbqt && echo "p.pdbqt identical to the record"
cmp -s p.mol2  "$HERE"/prepared/p.mol2  && echo "p.mol2 identical to the record"
```

```
p_std.pdb    9005
p_trim.pdb   9005
p_h.pdb      17778
p.pdbqt      17778
3
p.pdbqt identical to the record
p.mol2 identical to the record
```

9005 heavy atoms, 8773 hydrogens built. Trimming did not grow the receptor and
building did not lose an atom — the two rules this check exists for. Remember that
`reduce` exits 255 or 0 regardless of success; the file is the only test.

Here, the two structure files may differ with the variation of reduce version and dictionary files.

---

## Step 2 — The ligand

```bash
python3 ../make_start_conformer.py --ligand 7ZZW_KKW_ligand.sdf \
                                    --start  7ZZW_KKW_ligand_start_conf.sdf \
                                    --obabel "$OB"
```

```
l.mol2                 52 atoms (29 heavy)   from 7ZZW_KKW_ligand.sdf  [hydrogens added]
l_rdkit_1_single.mol2  52 atoms              from 7ZZW_KKW_ligand_start_conf.sdf, in l.mol2 order, centred
```

`l.mol2` is the crystal ligand — the answer, which the docking never reads — and
`l_rdkit_1_single.mol2` is the start conformer, which is what gets docked, written
in `l.mol2`'s atom order so that the RMSD compares the right atoms. Tutorial 1
part 2 explains why the mapping is by index and not by substructure match.

```bash
vd_mol2_to_pdbqt -i l.mol2                -o l.pdbqt                -fx qpnshm
vd_mol2_to_pdbqt -i l_rdkit_1_single.mol2 -o l_rdkit_1_single.pdbqt -fx qpnshm
```

`-i` the mol2 in, `-o` the PDBQT out with AutoDock types, Gasteiger charges and
the torsion tree, `-fx qpnshm` the ligand fix set (`m` keeps a methoxy O–CH₃ from
counting as a torsion; `t` is about protein residues and is left out).

**Check that it worked.**

```bash
grep -c '^BRANCH' l_rdkit_1_single.pdbqt       # 3
```

Three torsions, as the article's Figure 5 caption implies and as part 5 will
confirm as `dimension_size = 10`.

---

## Step 3 — The search box

```bash
vd_make_grid_parameter_optimal -il l.pdbqt -ir p.pdbqt -ogpf grid.gpf -fm 4
head -8 grid.gpf

# check 4 needs the receptor in Vina's own format, a separate conversion the
# benchmark made; it is shipped for this complex, so copy it in:
cp "$HERE"/prepared/p_vina.pdbqt .
$PY "$HERE"/check_inputs.py --dir . --vina "$(command -v vina)"
```

`-il` the crystal ligand, which the box is centred on and sized from; `-ir` the
receptor the box must lie inside; `-ogpf` the grid parameter file; `-fm 4` the
AutoDock 4.1 free-energy model, which decides which maps are needed and which must
match the `-fm` of step 5.

```
npts 60 60 60
gridfld p.maps.fld
spacing    0.375
receptor_types NA C OA N H HD SA A ZN CA
ligand_types H HD C A N NA OA SA CL
receptor p.pdbqt
gridcenter   23.001  -18.614    0.341
smooth 0.5
```

```
  1 heavy-atom counts    crystal 29, start conformer 29   ok
  2 crystal self-RMSD    0 A   ok
  3 crystal in the box   60 x 60 x 60 points, 0.375 A spacing, centre (23.001, -18.614, 0.341)
                         0 atom(s) outside, smallest margin 3.96 A   ok
  4 vina --score_only    -9.852 kcal/mol   ok
all checks ok
```

`ZN` in `receptor_types` is the zinc of this site: it survived the standardiser
and the program will build a map for it. The four checks are the ones tutorial 1
part 3 explains; each exists because of something it catches.

---

## Step 4 — The conformer reservoir

```bash
vd_prepare_reservoir.sh -b /usr/local/vnsdock/bin -g auto
```

`-b` is where to find the two programs it calls; `-g auto` is the default
generator rule: the torsion search below 15 docking torsions, the ETKDGv3 port at
15 and above, counted from the `BRANCH` lines of `l_rdkit_1_single.pdbqt`. With 3
torsions this ligand takes the search branch. It must be run in the directory that
holds `l_rdkit_1_single.mol2` and `l_rdkit_1_single.pdbqt`; the two programs it
runs, and their full option lines, are quoted in tutorial 1 step 4 and in the
script's own header (`head -40 $(command -v vd_prepare_reservoir.sh)`).

**This build was executed for this tutorial and took 10 minutes 4 seconds** of one
core — the pool generator is the expensive part of the whole pipeline, which is
why the article notes that the reservoir's cost "lies mostly in building the
conformer pool, not in the 3.7 % it adds to docking time". 

### Check that it worked

```bash
grep -c '@<TRIPOS>MOLECULE' reservoir.mol2     # models, the docking ligand included
grep -c '@<TRIPOS>MOLECULE' confs.mol2         # the pool it chose from
cat reservoir_strain.tsv
head -14 reservoir_select.tsv
```

What this run produced:

```
10        models in reservoir.mol2
27        conformers in the pool
```

Ten models — the docking ligand plus nine conformers, the maximum `-n 10` allows.
The pool held 27 distinct conformers, not the 300 requested: `-cn 300` is a
ceiling, and the sampler returns what it actually finds for this molecule.

```
# MMFF94s strain of each conformer above the lowest conformer of the pool, kcal/mol
k	dE
1	9.0283
2	1.5430
3	2.3484
...
9	0.0000
```

Every surviving conformer is within the 10 kcal/mol window; anything above it was
dropped before the diversity pick.

```
k	pool_model	d_sel	d_0	d_0_sup	dE	n_inv	n_amide	name
0	0	0.0000	0.0000	0.0000	NA	0	0	conformer_0_docking_ligand
1	1	2.7071	2.7071	3.2084	9.0283	0	1	conformer_1_model_1
2	16	1.9466	1.9466	2.2839	1.5430	1	0	conformer_2_model_16
3	3	1.3881	2.1057	2.6908	2.3484	2	1	conformer_3_model_3
...
9	22	0.4221	0.8371	0.8595	0.0000	1	0	conformer_9_model_22
```

Three things to read here. **`k 0` is the docking ligand itself**, always, so the
reservoir is a superset of the single-conformer input. **`d_sel` decreases down
the column** (2.71, 1.95, 1.39, … 0.42): that is MaxMin working — each pick is the
pool member furthest from everything already picked, so the marginal gain in
diversity falls off, and by model 9 there is little left to add. **`d_0`** is the
distance to the docking ligand, and `n_amide` flags conformers that differ from it
by an amide flip, which matters for this complex: the article's geometric reading
of it is about an amide dihedral.

Your own numbers will differ — the pool is unseeded — but the shape of the table
will not.

---

## Step 5 — The docking input

```bash
vd_make_dock_input -o   d1.inp \
                   -n   d1 \
                   -l   l_rdkit_1_single.pdbqt \
                   -m   l_rdkit_1_single.mol2 \
                   -r   p.pdbqt \
                   -rm  p.mol2 \
                   -gpf grid.gpf \
                   -me  5000000 \
                   -fm  4
```

Every option is explained in tutorial 1 part 5. In short: `-o` the input to write,
`-n` the run name that every output file is named after, `-l`/`-m` the ligand as
PDBQT and mol2, `-r`/`-rm` the receptor as PDBQT and mol2, `-gpf` the box (the
program builds the grid maps itself at run time — there is no `autogrid` step),
`-me` the evaluation budget, `-fm 4` the AutoDock 4.1 model, the same number as in
part 3. Two defaults matter: `-res reservoir.mol2` turns the reservoir keys on
when a usable file is there, and `-rs 16` makes CHEMPLP the rescoring model that
orders the reported poses.

**Check that it worked.**

```bash
grep -n 'res_flag\|res_segments' d1.inp
grep -n 'dimension_size' d1.inp
diff d1.inp "$HERE"/prepared/d1.inp && echo "identical to the record"
```

With the reservoir **of record** in the directory the program reported

```
#reservoir reservoir.mol2: 10 models (the docking ligand + 9 conformers); res_flag 1, res_max_conformers 10, res_segments 10
```

and

```
617:res_flag = 1
620:res_segments = 10
34:dimension_size = 10
identical to the record
```

`dimension_size = 10` is `7 + 3`: three translations, four quaternion components,
one per torsion. It must equal 7 plus the `BRANCH` count of part 2.

---

## Step 6 — A one-minute pipeline check
Before spending half an hour of CPU, run the whole thing at 4 % of the budget. We need to create a subdirectory named as `run_check` , copy necessary files to it, and run next commands in the given order.

```bash
mkdir -p ../run_check
cp d1.inp p.pdbqt p.mol2 grid.gpf reservoir.mol2 l.mol2 ../run_check/
cp l_rdkit_1_single.pdbqt l_rdkit_1_single.mol2 ../run_check/
cd ../run_check

python3 ../set_keys.py d1.inp Run/max_evaluation_limit=200000 Run/random_seed=1
OMP_NUM_THREADS=1 vd_vnsDock d1.inp > d1_job.log 2>&1
echo "exit $?"

```

You can monitor the short check run by `tail -f ./run_check/d1_job.log`.

`vd_vnsDock` takes one argument, the input file. **`vd_vnsDock -h` starts a run**
— it does not print help. 


---

## Step 7 — The two runs for reservoir on and off
One directory per run. The *only* difference between the two arms is one key.

```bash
cd "$HERE"/work

cd work
# run with reservoir on
arm=on
d=../run_$arm
mkdir -p $d
cp d1.inp p.pdbqt p.mol2 grid.gpf reservoir.mol2 l.mol2 $d/
cp l_rdkit_1_single.pdbqt l_rdkit_1_single.mol2 $d/
cd $d

python3 ../set_keys.py d1.inp Run/random_seed=1 \
                                   Run/true_evaluation_stat_flag=1 \
                                   Vns/trajectory_log_flag=1 \
                                   Vns/res_flag=1
vd_vnsDock d1.inp > d1_job.log 2>&1

# run with reservoir off
arm=off
d=../run_$arm
mkdir -p $d
cp d1.inp p.pdbqt p.mol2 grid.gpf reservoir.mol2 l.mol2 $d/
cp l_rdkit_1_single.pdbqt l_rdkit_1_single.mol2 $d/
cd $d

python3 ../set_keys.py d1.inp Run/random_seed=1 \
                                   Run/true_evaluation_stat_flag=1 \
                                   Vns/trajectory_log_flag=1 \
                                   Vns/res_flag=0
vd_vnsDock d1.inp > d1_job.log 2>&1

```


---

## Step 8 — Reading the output

```bash
cd "$HERE"
$PY rmsd_to_crystal.py --crystal prepared/l.mol2 \
                       --poses   run_on/out_d1/d1_pose_bank_top_ranked_all.mol2 --top 5
$PY report_run.py run_on run_off --all
```

The file map of `out_d1/` is in tutorial 1 part 8. The one thing to re-read here
is the **reported order**: the archive is put in CHEMPLP order, a 2 Å diversity
filter keeps a pose only if it is at least 2 Å from every pose already kept
(`[PoseBank] output_diversity_rmsd = 2`), the kept poses come first and the rest
of the archive follows. Top-1 is pose 1; `in_bank` is any pose at all. For this
complex that distinction *is* the result.

The RMSD is heavy-atom only, computed without superposition, minimised over the
automorphisms of the heavy-atom graph, and success is < 2 Å.

---

## Step 9 — Compare reservoir on and off side by side

The claim here is about **ranking**, not about finding:

**What the article found** (seed 1, 5,000,000 evaluations):

| | reservoir on | reservoir off |
|---|---:|---:|
| reported pose | 1.5099 Å | 10.7669 Å |
| lowest in the archive | 0.7017 Å | **1.6552 Å** |
| poses under 2 Å | 36 of 4769 | **5 of 4672** |
| CHEMPLP total of the reported pose | −101.8487 | −62.5908 |

---

## Step 10 — Optional: post hoc own-tree refinement

The same step as tutorial 1 step 10, and the two worked examples of it are
`../06_7QE4_NGA` and `../07_1N2J_PAF`:

```bash
cd run_on
vd_refine_chemplp_own_tree -ir p.pdbqt -il l_rdkit_1_single.mol2 \
                           -d out_d1/d1_pose_bank_top_ranked_all.mol2 \
                           -o refined.tsv -res reservoir.mol2 \
                           -table out_d1/d1_pose_bank_chemplp.txt \
                           -gpf grid.gpf -optn 100 -optout refined_poses.mol2 > refine.log 2>&1
tail -4 refine.log
```

Mandatory: `-ir -il -d -o`. `-res` is what makes it own-tree. Read `opt_fit` in
the summary: it must be near zero, or the pose is being refined as a different
molecule.

---
