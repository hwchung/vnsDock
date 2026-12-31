# Tutorial 1 — docking 6YJA / 2BA from scratch

This is the complete walkthrough: from the two deposited files to a docked pose. Every command is given in full, with
each mandatory option explained, and every step ends with a check and the output
to expect.

Read `../PREREQUISITES.md` first. Then work in a fresh directory; nothing below
writes into `source/`, `prepared/` or `reference/`.

```bash
export PATH=/usr/local/vnsdock/bin:$PATH
export REDUCE_HET_DICT=/usr/local/reduce/dat/reduce_het_dict.txt
export HERE=01_6YJA_2BA
mkdir -p ${HERE}/work
cd work
cp ../source/* .
```

---

## Step 0 — What this example is

PDB entry **6YJA** with ligand **2BA**, from PoseBusters V2. A 44-heavy-atom
ligand with **6 docking torsions**. The article uses it, with `7ZZW_KKW`, to show
what the conformer reservoir does, because the two fail differently without it:

This example fails on the **archive** side without the reservoir: no
near-native pose is ever retained, so selection never gets the chance to rank one
wrongly.

**What the paper measured for this complex** (seed 1, 5,000,000 evaluations a run):

|                                          | reservoir on | reservoir off |
| ---------------------------------------- | -----------: | ------------: |
| RMSD of the reported pose                | **1.8584 Å** |      4.9093 Å |
| lowest RMSD in the archive               |     1.3950 Å |      3.4004 Å |
| a pose under 2 Å anywhere in the archive |          yes |        **no** |
| near-native poses archived               |   22 of 4484 |     0 of 4013 |
| CHEMPLP total of the reported pose       |     −78.3845 |      −58.3465 |
| conformer that produced the global best  |            1 |             — |

These are the first seed. The complex is one of the seventeen that changed from
failure on all three seeds to success on all three, so the flip is not a
one-seed accident, and the seed-1 files were fixed before the poses were looked
at.

**Three things to keep in mind.**

1. The installed build is not the build the article's runs were made with. A run
   of your own will not reproduce 1.8584 Å. It should reproduce the *pattern*.
2. The conformer reservoir is built unseeded, so your `reservoir.mol2` will differ
   from the one in `prepared/`. 
3. The short run of part 6 is a pipeline check, not a reproduction.

---

## Step 1 — The receptor

Five programs turn a deposited PDB into the two receptor files the program reads:
`p.pdbqt`, which carries AutoDock 4 atom types and partial charges, and `p.mol2`,
which carries Sybyl types for the CHEMPLP rescoring.

### 1.1 Waters and crystal hydrogens out

```bash
python3 ../strip_waters.py 6YJA_2BA_protein.pdb p_nowat.pdb
```

`strip_waters.py` takes the input file and the output file, and nothing else. It
drops two kinds of record and keeps everything else — metals, cofactors,
additives, modified residues all stay:

* **waters**, by residue name (`HOH`, `DOD`, `WAT`, `TIP`, `SOL`). The benchmark
  docks into a dry site, so no crystal water stands in for a ligand atom.
* **every hydrogen**, because `reduce` rebuilds the whole hydrogen set two steps
  from here. A crystal hydrogen left in place would be duplicated, and it would
  fix a hydroxyl rotamer that `reduce` is meant to choose.

**Check that it worked.** The script prints the three counts:

```
6YJA_2BA_protein.pdb: 2196 atom records
  waters removed     0
  hydrogens removed  0   (reduce rebuilds them)
p_nowat.pdb: 2196 atom records
```

This particular entry was deposited without waters and without hydrogens, so
nothing was dropped.
### 1.2 Standardise what AutoDock 4 cannot type

```bash
vd_protein_pdb_standard -i p_nowat.pdb -o p_std.pdb -l prep_std.tsv
```

| option | argument       | what it does                                                        |
| ------ | -------------- | ------------------------------------------------------------------- |
| `-i`   | `p_nowat.pdb`  | the receptor to read                                                |
| `-o`   | `p_std.pdb`    | the standardised receptor to write                                  |
| `-l`   | `prep_std.tsv` | optional report: one line per residue changed and per ion deleted.  |

With no `-std` the default is `ri`: **r** renames non-standard residues to their
standard parents from a table of 1081 names (`MSE` → `MET`, `SEP` → `SER`, …),
and **i** deletes lone ions that have no AutoDock 4 atom type (Na, K, Cd, Co, …).
Zinc, magnesium, calcium, manganese, iron and the halides have types and stay.

This step must come **before** `reduce`: a residue renamed afterwards would carry
hydrogens built for the wrong parent.

**Check that it worked.**

```bash
cat prep_std.tsv
grep -c '^ATOM\|^HETATM' p_std.pdb
```

For this complex the report has only its header line — nothing needed changing —
and the atom count is still `2196`. For a complex where it does act, the report
names each residue or ion and why, as in `02_7ZZW_KKW`:

```
p_nowat.pdb  A  608  NA    ion_deleted  ...  element NA has no AutoDock 4 type
```

### 1.3 and 1.4 Hydrogens, by reduce

```bash
reduce -TRIM  -quiet -DB "$REDUCE_HET_DICT" p_std.pdb  > p_trim.pdb
reduce -BUILD -NUCLEAR -quiet -DB "$REDUCE_HET_DICT" p_trim.pdb > p_h.pdb
```

Two passes, and both are needed:

| option | what it does |
|---|---|
| `-TRIM` | remove every hydrogen that is there. Deposited files are inconsistent about hydrogens, and this guarantees one starting point |
| `-BUILD` | add hydrogens and optimise them: it flips Asn, Gln and His side chains and orients hydroxyl and thiol hydrogens to make the best hydrogen-bond network |
| `-NUCLEAR` | place hydrogens at **nuclear** positions (as neutron diffraction sees them) rather than at electron-cloud centroids. The AutoDock 4 hydrogen-bond terms were parameterised on nuclear positions |
| `-quiet` | suppress the progress commentary |
| `-DB` | the heterogen dictionary, without which cofactors and modified residues get no hydrogens |

**Check that it worked.**

```bash
for f in p_std.pdb p_trim.pdb p_h.pdb; do
  printf '%-12s %s\n' "$f" "$(grep -c '^ATOM\|^HETATM' $f)"
done
```

```
p_std.pdb    2196
p_trim.pdb   2196
p_h.pdb      4429
```

2196 heavy atoms, 2233 hydrogens built.

### 1.5 The receptor PDBQT

```bash
vd_protein_pdb_to_pdbqt -i p_h.pdb -o p.pdbqt -fx qpnsht
```

| option | argument | what it does |
|---|---|---|
| `-i` | `p_h.pdb` | the receptor **with hydrogens** |
| `-o` | `p.pdbqt` | AutoDock 4 atom types and Gasteiger partial charges |
| `-fx` | `qpnsht` | which typing and charge repairs to apply |

The `-fx` letters are the repairs this program makes to the original AutoDock 4
typing. `qpnsht` is the default `qpnshmt` **without `m`**:

| letter | repair |
|---|---|
| `q` | charge seeds |
| `p` | nitrogen parameters |
| `n` | nitrogen type |
| `s` | sulfur type |
| `h` | hydrogen on sulfur |
| `m` | methyl — **left out for the receptor**: a receptor has no torsions, so the methyl repair has nothing to act on |
| `t` | types of Arg, Asp, Glu, Tyr, the N-terminus, phosphorus and the ions, and charge −1 on a halide ion |

Non-polar hydrogens are kept, by design: the program types the receptor for
CHEMPLP from this file as well, and CHEMPLP needs them. In the AutoDock 4 terms
they contribute only through electrostatics, as in AutoDock itself. Do not strip
them. Note that the `p.pdbqt` has additional column for `Sybyl` type which is necessary for further atom typing, like knowledge-based potential, so keep it.

### 1.6 The receptor mol2, from the PDBQT

```bash
$OB -ipdbqt p.pdbqt -omol2 -O p.mol2
```

Note the input: **the PDBQT, not the PDB**. The conversion is from the file that
already carries the AutoDock types and charges, so the mol2 describes the same
atoms, in the same order, as the file the search reads.

**Check that it worked.**

```bash
grep -c '^ATOM\|^HETATM' p.pdbqt     # 4429
ls -l p.mol2                         # not zero bytes
```

### Check the whole receptor route

Check your receptor files *identical or similar* to the
ones provided. If you are using different `reduce` version or dictionary file, then this comparision can be different.

```bash
for f in p.pdbqt p.mol2; do
  cmp -s $f "$HERE"/prepared/$f && echo "$f identical to the record" || echo "$f DIFFERS"
done
```

---

## Step 2 — The ligand

Two files, and the difference between them is the point:

* **`l.mol2`** — the crystal ligand, the *answer*. The docking never reads it. It
  is what the RMSD is measured against, and the box is built from it.
* **`l_rdkit_1_single.mol2`** — the provided start conformer, the *input*. This is
  the molecule that gets docked.

```bash
python3 ../make_start_conformer.py --ligand 6YJA_2BA_ligand.sdf \
        --start  6YJA_2BA_ligand_start_conf.sdf \
        --obabel "$OB"
```

| option | argument | what it does |
|---|---|---|
| `--ligand` | `<ID>_ligand.sdf` | the deposited crystal ligand. Hydrogens are added if the file has none, then it is written as `l.mol2` |
| `--start` | `<ID>_ligand_start_conf.sdf` | the start conformer that ships with the benchmark. It is rewritten as `l_rdkit_1_single.mol2` in `l.mol2`'s atom order, centred on its own centroid |
| `--obabel` | the executable | needed only for the SDF → mol2 conversion |

**Why the atom order is made to match here, once.** Success is a heavy-atom RMSD
between a pose and `l.mol2`, and a pose carries the atom order of the *docked*
molecule. If the two files disagree in order, the RMSD compares the wrong atoms;
if they disagree in count, the campaign's RMSD tool returns −2, and −2 is less
than 2, so every pose would score as a success. The mapping is by index over the
heavy atoms after checking that the element sequences agree — not by substructure
match, because nine of the 393 PoseBusters and Astex complexes differ in bond
order or formal charge between the deposited ligand and its start conformer, which
is enough to make a match fail or map atoms wrongly. Hydrogens follow their parent
heavy atom.

```bash
vd_mol2_to_pdbqt -i l.mol2                 -o l.pdbqt                 -fx qpnshm
vd_mol2_to_pdbqt -i l_rdkit_1_single.mol2  -o l_rdkit_1_single.pdbqt  -fx qpnshm
```

| option | argument | what it does |
|---|---|---|
| `-i` | the ligand mol2 | Sybyl types and bonds are read from it |
| `-o` | the ligand PDBQT | AutoDock 4 types, Gasteiger charges, **and the torsion tree**: `ROOT`, `BRANCH`/`ENDBRANCH` and `TORSDOF` |
| `-fx` | `qpnshm` | the same repairs as for the receptor, with `m` (methyl) kept and `t` left out: `t` is about protein residues and ions, `m` keeps an O–CH₃ of a methoxy group from being counted as a torsion |

Both files are converted. `l.pdbqt` is needed only to define the box in step 3 and
for the optional Vina check; `l_rdkit_1_single.pdbqt` is the docked ligand.

**Check that it worked.** The torsion count must be the article's:

```bash
grep -c '^BRANCH' l_rdkit_1_single.pdbqt       # 6
```

```
6
```

Six `BRANCH` lines, six docking torsions, as the article says for `6YJA_2BA`.
This number comes back in step 5 as `dimension_size = 7 + 6 = 13`.

---

## Step 3 — The search box

```bash
vd_make_grid_parameter_optimal -il l.pdbqt -ir p.pdbqt -ogpf grid.gpf -fm 4
```

| option | argument | what it does |
|---|---|---|
| `-il` | `l.pdbqt` | the **crystal** ligand: the box is centred on it and sized from it |
| `-ir` | `p.pdbqt` | the receptor, which the box must lie inside |
| `-ogpf` | `grid.gpf` | the grid parameter file: box centre, number of points, spacing, and the atom types the maps will be built for |
| `-fm` | `4` | the free-energy model, `4` = AutoDock 4.1 with unbound-same-as-bound. It decides which maps are needed |

The edge is set from the ligand's radius of gyration, hydrogens included, by a
modified Feinstein–Brylinski rule[^CalculatingOptimal2015feinstein], and the spacing is AutoDock's 0.375 Å. Adding
`-obox box.pdb` writes the box as a PDB you can open in a viewer.

**Check that it worked.**

```bash
cat grid.gpf | head -8
```

```
npts 56 56 56
gridfld p.maps.fld
spacing    0.375
receptor_types NA C OA H N HD A SA CA CL
ligand_types H HD C A N NA OA P
receptor p.pdbqt
gridcenter    1.743    3.302   15.152
smooth 0.5
```

These are the four checks the campaign ran on every one of its 678 complexes
before docking any of them:

1. the two ligand files agree in heavy-atom count;
2. the crystal pose's symmetry-corrected RMSD **to itself** is zero;
3. every crystal heavy atom is inside the box — a ligand atom outside it cannot be
   reproduced by any pose;
4. Vina scores the crystal pose negative.

We will skip this four checks.

---

## Step 4 — The conformer reservoir

The search does not dock one rigid
conformer: it is given a small set of low-strain, mutually diverse conformers of
the same ligand and spends its budget in ten segments, taking a different one of
them as the reference geometry in each segment.

```bash
vd_prepare_reservoir.sh -b /usr/local/vnsdock/bin -g auto
```

| option | argument | what it does |
|---|---|---|
| `-b` | the bin directory | where to find the two programs it calls. Without it they are looked up on the `PATH` |
| `-g` | `auto` | which generator makes the conformer pool: **`auto`** (the default) uses the torsion search below 15 docking torsions and the ETKDGv3 port at 15 and above. The count is the `BRANCH` lines of `l_rdkit_1_single.pdbqt` — the same torsions the docking input dimensions, so no calibration is involved |

It must be run in the directory that already holds `l_rdkit_1_single.mol2` and
`l_rdkit_1_single.pdbqt`. It runs two programs, and the script's own header quotes
both:

```
vd_conf_sample_ligand -i l_rdkit_1_single.mol2 -o confs.mol2 \
                      -cn 300 -gn 0 -ct 1 -rp 1 -ewin 50 -v 0
```
the **pool**: up to 300 conformers grown from the input 3D structure; `-gn 0`
keeps its stereocentres, `-ct 1` seeds every cis/trans isomer (amide flips),
`-rp 1` perturbs rings. For this ligand, with 6 torsions, `auto` chooses this
generator.

```
vd_make_conformer_reservoir -il l_rdkit_1_single.mol2 -ip l_rdkit_1_single.pdbqt \
                            -i confs.mol2 -o reservoir.mol2 -n 10 -ewin 10 -sym 1 -mode 1 \
                            -ot reservoir_select.tsv -od reservoir_dist.tsv \
                            -os reservoir_strain.tsv -oe reservoir_energy.tsv
```
the **selection**: the MMFF94s strain of every pool member is computed, everything
more than 10 kcal/mol above the lowest is dropped, and MaxMin on a
torsion-invariant distance then picks the 9 most diverse survivors. **Model 1 of
`reservoir.mol2` is the docking ligand itself**, so the file holds at most ten
models and the first one is always the conformer the input was built from.

**It is slow.** The pool generator is the expensive part of the whole pipeline:
the article notes that the reservoir's cost "lies mostly in building the conformer
pool, not in the 3.7 % it adds to docking time". On this machine the 3-torsion
ligand of `02_7ZZW_KKW` took **10 minutes 4 seconds**; this 6-torsion ligand took
longer. The script's `-t` option caps the generator (default 7200 s) and a
timeout is reported as exit status 3 with no reservoir written — so do not lower
`-t` casually. One ligand of the 402 development complexes needed more than two
hours.

### Check that it worked

```bash
grep -c '@<TRIPOS>MOLECULE' reservoir.mol2     # models, including the docking ligand
grep -c '@<TRIPOS>MOLECULE' confs.mol2         # the pool the selector chose from
head -12 reservoir_select.tsv
cat reservoir_strain.tsv
```

Four tables are written beside the reservoir and each answers one question:

| file | what it records |
|---|---|
| `reservoir_select.tsv` | which pool member became model *k*, the MaxMin distance at which it was picked (`d_sel`), and its distance to the docking ligand (`d_0`) |
| `reservoir_strain.tsv` | the MMFF94s strain of every model above the lowest, and which were dropped by the 10 kcal/mol window |
| `reservoir_dist.tsv` | the full pairwise torsion-invariant distance matrix |
| `reservoir_energy.tsv` | the energy of every pool member |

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

| option | argument | what it does |
|---|---|---|
| `-o` | `d1.inp` | the input file to write. It is a GetPot file of about 900 lines: every key of the program, with its default and a comment |
| `-n` | `d1` | the run name. **Every output file is named after it** — `out_d1/`, `log_d1/`, `d1_pose_bank_*`. Keep it short |
| `-l` | `l_rdkit_1_single.pdbqt` | the ligand to dock: its torsion tree sets the search dimensions |
| `-m` | `l_rdkit_1_single.mol2` | the same ligand as mol2. The Sybyl types and bonds come from here, for the CHEMPLP rescoring and the MMFF94s torsion term |
| `-r` | `p.pdbqt` | the receptor, AutoDock types and charges |
| `-rm` | `p.mol2` | the receptor as mol2, for the same reason as `-m` |
| `-gpf` | `grid.gpf` | the box. The program builds the AutoDock 4 maps **itself** from this file at run time — there is no `autogrid` step, and `[DockGridmap] gen_gridmap_for_autodock4 = 1` in the written input is what says so |
| `-me` | `5000000` | the evaluation budget of one run. This is the article's budget |
| `-fm` | `4` | the free-energy model of the search, `4` = AutoDock 4.1, unbound same as bound. The same number was given to `vd_make_grid_parameter_optimal`, and the two must agree |

Two defaults are doing important work and are worth knowing about:

* **`-res reservoir.mol2`** is the default. If a usable `reservoir.mol2` is in the
  directory, the input gets `[Vns] res_flag = 1`, `res_max_conformers = 10` and
  `res_segments = 10`; if it is absent or holds only the docking ligand, the input
  gets `res_flag = 0` and a `#reservoir` line in the program's output says why.
* **`-rs 16`** is the default rescoring model: the archive is rescored with
  CHEMPLP, and that is the order the reported poses come in.

### Check that it worked

```bash
grep -m1 '#reservoir' prep_inp.log                      # if you redirected the output
grep -n 'res_flag\|res_file\|res_segments' d1.inp
grep -n 'dimension_size' d1.inp
grep -n 'gen_gridmap_for_autodock4' d1.inp
diff d1.inp "$HERE"/prepared/d1.inp && echo "identical to the record"
```

```
#reservoir reservoir.mol2: 7 models (the docking ligand + 6 conformers); res_flag 1, res_max_conformers 10, res_segments 10
617:res_flag = 1
618:res_file = 'reservoir.mol2'
620:res_segments = 10
34:dimension_size = 13
155:gen_gridmap_for_autodock4 = 1
```

**`dimension_size = 13` is a free consistency check**: the search space is
`7 + T`, three translations, four quaternion components and one dimension per
torsion, so 7 + 6 = 13 for this ligand. If it is not `7 +` the `BRANCH` count of
part 2, something in the previous steps are wrong.

---

## Step 6 — A short run check

Before spending half an hour of CPU, run the whole thing at 4 % of the budget. We need to create a subdirectory named as `run_check` , copy necessary files to it, and run next commands in the given order.

```bash
mkdir -p ../run_check 
cp d1.inp p.pdbqt p.mol2 grid.gpf reservoir.mol2 l.mol2 ../run_check/
cp l_rdkit_1_single.pdbqt l_rdkit_1_single.mol2 ../run_check/
cd ../run_check

python3 ../set_keys.py d1.inp Run/max_evaluation_limit=200000 Run/random_seed=1

vd_vnsDock d1.inp > d1_job.log 2>&1 &
echo "exit $?"
```

You can monitor the short check run by `tail -f ./run_check/d1_job.log`.

`vd_vnsDock` takes one argument, the input file, and nothing else.

> **`vd_vnsDock -h` starts a docking run.** It does not print help. The program
> reads its single argument as an input file name; `-h` is not a file, and what
> happens next is a run with defaults, not a usage message. Every other program of
> the suite prints its usage when called with no argument at all.

### Check that it worked

```bash
ls out_d1/
grep -c '#RES done' log_d1/*.log        # 1
$PY "$HERE"/report_run.py .
```

The four things to look for, in order: **exit status 0**; a `#RES done` line in
the log; `out_d1/d1_pose_bank_top_ranked_all.mol2` written; and the reservoir
report clean. `report_run.py` prints all four. In a *short* run the reservoir
report will say something like

```
    segments             8 of 10
    res_ok               0 (only 8 of 10 segments ran: the evaluation budget ended
                            first -- expected in a short run, a fault at full budget)
```

which is not a fault: the budget is divided into ten segments and spent in order,
so a short run simply stops partway through. At the full budget all ten must run,
and `res_ok 1` is then the best to expect.

---

## Step 7 — The two runs for reservoir on and off

One directory per run. The *only* difference between the two arms is one key.

```bash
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

The four keys, and why each:

| key                             | value      | why                                                                                                                                                                                           |
| ------------------------------- | ---------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Run/random_seed`               | `1`        | the prepared input has `0`, which means the program draws its own seed. The article ran seeds 1, 2 and 3; a named seed is what makes a run repeatable at all                                  |
| `Run/true_evaluation_stat_flag` | `1`        | report the evaluations actually spent, not only the budget                                                                                                                                    |
| `Vns/trajectory_log_flag`       | `1`        | write `out_d1/d1_traj_*.bin`, the record of what the **search visited**, as against what the archive kept.                                                                                    |
| `Vns/res_flag`                  | `1` or `0` | **the whole experiment.** `1` is the reservoir arm, which the article calls `VNS`; `0` is the reservoir-off arm, `VNS-k0`. Nothing else differs: same input, same seed, same box, same budget |

---

## Step 8 — Reading the output

```bash
cd "$HERE"
ls run_on/out_d1/
```

| file                                    | what it is                                                                                                                                                              |
| --------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `d1_pose_bank_top_ranked_all.mol2`      | **the answer.** Every archived pose, in the order the program reports them.                                                                                             |
| `d1_pose_bank_top_ranked_all_engy.txt`  | one energy per pose of that file, same order                                                                                                                            |
| `d1_pose_bank_top_ranked_all_order.txt` | how the order was made: `rank`, the pose's rank in free-energy order, `1` if the diversity pick kept it, and the score the order is made on                             |
| `d1_pose_bank_chemplp.txt`              | the CHEMPLP rescoring table of the archive: `rank`, `name`, `fe_rank`, `total`, and — the useful one here — `conf_idx`, the reservoir conformer each pose was docked on |
| `d1_pose_bank_global_lowest.mol2`       | the single best pose under the rescoring model                                                                                                                          |
| `d1_pose_bank_global_lowest_ADT40.mol2` | the single best pose under the AutoDock 4 ranking, i.e. the selection *before* CHEMPLP                                                                                  |
| `d1_global_lowest.{mol2,pdbqt,txt}`     | the best pose the search found, with its clustering line                                                                                                                |
| `d1_res_s1_r0_t0_best.mol2`             | the reservoir's witness: the conformer that produced the global best                                                                                                    |
| `d1_traj_s1_r0_t0.{bin,json}`           | the trajectory log, when it was asked for                                                                                                                               |
| `../log_d1/d1_docking_*.log`            | the run log, including the `#RES` lines                                                                                                                                 |

**The reported order.** The archive can hold thousands of poses. What the program
reports is built in two steps: the poses are put in CHEMPLP order, then a 2 Å
diversity filter walks down that order and keeps a pose only if it is at least
2 Å from every pose already kept (`[PoseBank] output_diversity_rmsd = 2`). The
kept poses come first, then the rest of the archive follows in CHEMPLP order. So
"top-1" is pose 1 of the file, "top-5" is any of the first five, and `in_bank` is
any pose at all.

Now measure:

```bash
$PY rmsd_to_crystal.py --crystal prepared/l.mol2 \
                       --poses   run_on/out_d1/d1_pose_bank_top_ranked_all.mol2 --top 5
$PY report_run.py run_on run_off --all
```

`rmsd_to_crystal.py` computes the endpoint, and what it computes is worth stating
precisely:

* **heavy atoms only** — hydrogen positions are not determined by the experiment;
* **no superposition** — the pose is compared where it sits in the receptor frame,
  so a pose with the right shape in the wrong place is wrong;
* **the lowest value over the automorphisms** of the heavy-atom graph: every
  relabelling of the molecule onto itself that preserves elements and bonds. A
  phenyl ring flipped by 180° is the same structure and must not be charged an
  RMSD. This is what "symmetry-corrected" means;
* **success is RMSD < 2 Å.**

`--top N` stops reading after N poses, which matters: the full-budget archive is
about 30 MB. `--all` reads all of it and then also reports the lowest RMSD in the
archive, how many poses are under 2 Å, and the rank of the first one — the
`rmsd_min`, `n2A` and `rank2A` of the article's tables.

---

## Step 9 — Compare resvoir on and off side by side

The claim for this complex is **not** that the reservoir improves a ranking. It is
that without the reservoir the near-native geometry is never archived at all:

so the comparison to make is the `in_bank` line, not the top-1 line.

```bash
python ../report_run.py ../run_on ../run_off --all
```

**What the article found** (seed 1, 5,000,000 evaluations):

| | reservoir on | reservoir off |
|---|---:|---:|
| reported pose | 1.8584 Å | 4.9093 Å |
| lowest in the archive | 1.3950 Å | 3.4004 Å |
| poses under 2 Å | 22 of 4484 | **0 of 4013** |
| CHEMPLP total of the reported pose | −78.3845 | −58.3465 |
| conformer behind the global best | 1 | — |

---

## Step 10 — Optional: post hoc own-tree refinement

The last result is a post hoc step: take the archive of a finished run,
rebuild each pose in the torsion tree of the reservoir conformer it was docked on,
minimise it under CHEMPLP, and re-select. On the whole benchmark it turns 296
top-1 failures into successes and 101 successes into failures.

```bash
cd run_on
vd_refine_chemplp_own_tree -ir p.pdbqt \
                           -il l_rdkit_1_single.mol2 \
                           -d  out_d1/d1_pose_bank_top_ranked_all.mol2 \
                           -o  refined.tsv \
                           -res reservoir.mol2 \
                           -table out_d1/d1_pose_bank_chemplp.txt \
                           -gpf grid.gpf \
                           -optn 100 \
                           -optout refined_poses.mol2 > refine.log 2>&1
tail -4 refine.log
```

The four mandatory options are `-ir`, `-il`, `-d` and `-o`; `-res` is what makes
the refinement *own-tree* rather than single-tree. The check to read is `opt_fit`,
the distance a pose had to move to be expressed in its assigned tree: it must be
near zero, because a pose that does not fit its tree is being refined as a
different molecule. The default tolerance is 0.01 Å.

`06_7QE4_NGA` and `07_1N2J_PAF` are the two worked examples of this step, one in
each direction, with every option explained and the output read. Go there next.

---

# Reference

[^CalculatingOptimal2015feinstein]: Feinstein, Wei P.; Brylinski, Michal. Calculating an Optimal Box Size for Ligand Docking and Virtual Screening against Experimental and Predicted Binding Pockets. *Journal of Cheminformatics* **2015**, *7*, 18. [doi:10.1186/s13321-015-0067-5](https://doi.org/10.1186/s13321-015-0067-5)

