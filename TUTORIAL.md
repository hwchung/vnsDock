# Tutorial 1 — docking 6YJA / 2BA from scratch

This is the complete walkthrough: from the two deposited files to a docked pose
and the number that says whether it is right. Every command is given in full, with
each mandatory option explained, and every step ends with a check and the output
to expect.

Read `../PREREQUISITES.md` first. Then work in a fresh directory; nothing below
writes into `source/`, `prepared/` or `reference/`.

```bash
export PATH=/usr/local/vnsdock/bin:$PATH
export REDUCE_HET_DICT=/usr/local/reduce/dat/reduce_het_dict.txt
PY=/data/home/hwchung/miniconda3/envs/openmm_env_py38/bin/python3
OB=/data/home/hwchung/miniconda3/envs/openmm_env_py38/bin/obabel
HERE=$PWD                       # the directory holding this file

mkdir -p work && cd work
cp "$HERE"/source/* .
```

---

## Part 0 — What this example is

PDB entry **6YJA** with ligand **2BA**, from PoseBusters V2. A 44-heavy-atom
ligand with **6 docking torsions**. The article uses it, with `7ZZW_KKW`, to show
what the conformer reservoir does, because the two fail differently without it:

> Seventeen complexes changed from top-1 failure on all three seeds with the
> reservoir off to success on all three with it on. Ten changed in the opposite
> direction. Two complexes illustrate the two routes to failure without the
> reservoir. For `6YJA_2BA`, the reservoir-off search never archived a near-native
> pose. For `7ZZW_KKW`, it archived one but ranked another pose first (Figure 5).
> — main text §3.4, *Contribution of the conformer reservoir*

> **Figure 5.** […] (a) For `6YJA_2BA`, only the reservoir-on arm archived a
> near-native pose.

So this example fails on the **archive** side without the reservoir: no
near-native pose is ever retained, so selection never gets the chance to rank one
wrongly. Part 9 reproduces that contrast.

**What the paper measured for this complex** (seed 1, 5,000,000 evaluations a run;
from `reference/figure5_cases.tsv`):

| | reservoir on | reservoir off |
|---|---:|---:|
| RMSD of the reported pose | **1.8584 Å** | 4.9093 Å |
| lowest RMSD in the archive | 1.3950 Å | 3.4004 Å |
| a pose under 2 Å anywhere in the archive | yes | **no** |
| near-native poses archived | 22 of 4484 | 0 of 4013 |
| CHEMPLP total of the reported pose | −78.3845 | −58.3465 |
| conformer that produced the global best | 1 | — |

These are the first seed. The complex is one of the seventeen that changed from
failure on all three seeds to success on all three, so the flip is not a
one-seed accident, and the seed-1 files were fixed before the poses were looked
at.

**Three things to keep in mind.**

1. The installed build is not the build the article's runs were made with. A run
   of your own will not reproduce 1.8584 Å. It should reproduce the *pattern*.
2. The conformer reservoir is built unseeded, so your `reservoir.mol2` will differ
   from the one in `prepared/`. Part 4 says what to do about it.
3. The short run of part 6 is a pipeline check, not a reproduction.

---

## Part 1 — The receptor

Five programs turn a deposited PDB into the two receptor files the program reads:
`p.pdbqt`, which carries AutoDock 4 atom types and partial charges, and `p.mol2`,
which carries Sybyl types for the CHEMPLP rescoring.

### 1.1 Waters and crystal hydrogens out

```bash
$PY "$HERE"/strip_waters.py 6YJA_2BA_protein.pdb p_nowat.pdb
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
nothing was dropped. (`02_7ZZW_KKW` is the instructive case: 157 hydrogens
removed.) What matters is that the count printed for the output file is not zero.

### 1.2 Standardise what AutoDock 4 cannot type

```bash
vd_protein_pdb_standard -i p_nowat.pdb -o p_std.pdb -l prep_std.tsv
```

| option | argument | what it does |
|---|---|---|
| `-i` | `p_nowat.pdb` | the receptor to read |
| `-o` | `p_std.pdb` | the standardised receptor to write |
| `-l` | `prep_std.tsv` | optional report: one line per residue changed and per ion deleted. Write it — it is the only record of what this step did |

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

> **`reduce` exits non-zero on success.** The `-TRIM` pass returned 255 and the
> `-BUILD` pass returned 0 in the run behind this tutorial. Do not test `$?`; test
> the output file.

**Check that it worked.** The rule is: trimming may not *grow* the receptor, and
building may not *lose* atoms.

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
them.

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

If you are following the paper, your receptor files should be *identical* to the
ones shipped — this part of the preparation is deterministic:

```bash
for f in p.pdbqt p.mol2; do
  cmp -s $f "$HERE"/prepared/$f && echo "$f identical to the record" || echo "$f DIFFERS"
done
```

Both printed `identical to the record` when this tutorial was written, on both
walkthrough complexes.

---

## Part 2 — The ligand

Two files, and the difference between them is the point:

* **`l.mol2`** — the crystal ligand, the *answer*. The docking never reads it. It
  is what the RMSD is measured against, and the box is built from it.
* **`l_rdkit_1_single.mol2`** — the provided start conformer, the *input*. This is
  the molecule that gets docked.

```bash
$PY "$HERE"/make_start_conformer.py --ligand 6YJA_2BA_ligand.sdf \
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

Both files are converted. `l.pdbqt` is needed only to define the box in part 3 and
for the optional Vina check; `l_rdkit_1_single.pdbqt` is the docked ligand.

**Check that it worked.** The torsion count must be the article's:

```bash
grep -c '^BRANCH' l_rdkit_1_single.pdbqt       # 6
```

```
6
```

Six `BRANCH` lines, six docking torsions, as the article says for `6YJA_2BA`.
This number comes back in part 5 as `dimension_size = 7 + 6 = 13`.

---

## Part 3 — The search box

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
modified Feinstein–Brylinski rule, and the spacing is AutoDock's 0.375 Å. Adding
`-obox box.pdb` writes the box as a PDB you can open in a viewer.

**Check that it worked.**

```bash
cat grid.gpf | head -8

# check 4 needs a receptor in Vina's own format; it is a separate conversion the
# benchmark made, and it is shipped for this complex, so copy it in:
cp "$HERE"/prepared/p_vina.pdbqt .
$PY "$HERE"/check_inputs.py --dir . --vina "$(command -v vina)"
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

```
  1 heavy-atom counts    crystal 44, start conformer 44   ok
  2 crystal self-RMSD    0 A   ok
  3 crystal in the box   56 x 56 x 56 points, 0.375 A spacing, centre (1.743, 3.302, 15.152)
                         0 atom(s) outside, smallest margin 4.77 A   ok
  4 vina --score_only    -11.277 kcal/mol   ok
all checks ok
```

These are the four checks the campaign ran on every one of its 678 complexes
before docking any of them, and each exists because of something it catches:

1. the two ligand files agree in heavy-atom count — the check that makes the RMSD
   endpoint trustworthy at all;
2. the crystal pose's symmetry-corrected RMSD **to itself** is zero — the same
   machinery that will judge the poses, run on a pose that is exactly right;
3. every crystal heavy atom is inside the box — a ligand atom outside it cannot be
   reproduced by any pose, so the complex would be unwinnable for a reason that
   has nothing to do with the search;
4. Vina scores the crystal pose negative — an independent reading that the
   receptor and box describe a real binding site. Vina needs the box even for
   `--score_only`, so the box of the gpf is passed to it; the check writes
   `l_crystal_vina.pdbqt` beside the inputs and needs `p_vina.pdbqt`, the receptor
   in Vina's format, which is shipped in `prepared/` for this complex and for
   `02_7ZZW_KKW` and is not produced by any of the commands above. Without it the
   check reports `skipped`.

Checks 2 and 4 are skipped with a message, not silently, when `spyrmsd` or `vina`
is missing.

---

## Part 4 — The conformer reservoir

This is the step the article is about. The search does not dock one rigid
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

> **This step is unseeded.** `vd_conf_sample_ligand` seeds itself from
> `/dev/urandom`, so no two runs produce the same pool, and therefore no two runs
> produce the same `reservoir.mol2` — in coordinates, and sometimes in the number
> of models. The script's own first lines say so:
>
> ```
> #POOL_GENERATOR search (-g auto, 6 docking torsions, boundary 15)
> #POOL_SEED none (unseeded; -seed N makes the reservoir reproducible)
> ```
>
> Pass `-seed N` with N > 0 to make it reproducible, or — **to follow the paper** —
> skip this step and copy the reservoir of record:
>
> ```bash
> cp "$HERE"/prepared/reservoir.mol2 .
> ```
>
> Everything else in the preparation is deterministic; this is the one step that
> is not.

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

**What this step produced when it was run for this tutorial.** The first attempt
on this ligand was given `-t 900` and was killed by that cap after exactly 15
minutes, exit status 3, with no reservoir written — which is the documented
behaviour and the reason not to lower `-t`. The second attempt, at the default
cap, finished in **32 m 49 s** and wrote:

```
#POOL confs.mol2 models 5 kept 5 dropped atom_count 0 atom_order 0 strain 0 stereo 0
#STRAIN from MMFF94s computed in-process, lowest model energy 71.3521 kcal/mol, window 10.00
#RESERVOIR reservoir.mol2 models 6 (docking ligand + 5 conformers), d_sel 0.1973 to 1.9069 A,
          nitrogen inversions 0, amide flips 0
```

```
k	pool_model	d_sel	d_0	d_0_sup	dE	n_inv	n_amide	name
0	0	0.0000	0.0000	0.0000	NA	0	0	conformer_0_docking_ligand
1	2	1.9069	1.9069	2.0381	0.1094	0	0	conformer_1_model_2
2	3	1.2524	1.2524	1.3281	1.0415	0	0	conformer_2_model_3
3	1	0.7100	0.7100	0.7100	0.0000	0	0	conformer_3_model_1
4	4	0.1978	1.8742	2.0080	0.3310	0	0	conformer_4_model_4
5	5	0.1973	0.6624	0.6624	0.6958	0	0	conformer_5_model_5
```

**Six models, where the reservoir of record has seven.** That is the unseeded
step showing itself: not only the coordinates but the *number* of conformers
varies between runs, so a rebuilt reservoir is a different experiment from the
article's. The pool held five conformers — the sampler returns what it finds for
a molecule, and `-cn 300` is only a ceiling; this ligand has ten flexible ring
bonds and no amide or pyramidal nitrogen to flip, so there is little for the
generator to vary. All five survived the 10 kcal/mol strain window (`dropped …
strain 0`), and `d_sel` falls from 1.91 Å to 0.20 Å as MaxMin runs out of
diversity to add.

Compare the 3-torsion ligand of `02_7ZZW_KKW`, read line by line in that
tutorial's part 4: 10 m 04 s, a pool of 27, ten models, and `d_sel` from 2.71 Å
to 0.42 Å. The shape of the table is the same; every number in it is not.

A run that gets no usable conformer removes `reservoir.mol2` and exits 2; the
docking input then gets `res_flag 0` and the search runs without a reservoir,
which is a legitimate outcome for a rigid ligand.

---

## Part 5 — The docking input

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
part 2, something upstream is wrong.

The `diff` against the record prints nothing — the input written here is
byte-identical to the one the article's runs used, **provided the same
`reservoir.mol2` is in the directory**. That was checked while this tutorial was
written, for both walkthrough complexes.

---

## Part 6 — A one-minute pipeline check

Before spending half an hour of CPU, run the whole thing at 4 % of the budget.

```bash
mkdir -p ../run_check && cp d1.inp p.pdbqt p.mol2 grid.gpf reservoir.mol2 l.mol2 ../run_check/
cp l_rdkit_1_single.pdbqt l_rdkit_1_single.mol2 ../run_check/
cd ../run_check

$PY "$HERE"/set_keys.py d1.inp Run/max_evaluation_limit=200000 Run/random_seed=1

OMP_NUM_THREADS=1 vd_vnsDock d1.inp > d1_job.log 2>&1
echo "exit $?"
```

`vd_vnsDock` takes one argument, the input file, and nothing else.

> **`vd_vnsDock -h` starts a docking run.** It does not print help. The program
> reads its single argument as an input file name; `-h` is not a file, and what
> happens next is a run with defaults, not a usage message. Every other program of
> the suite prints its usage when called with no argument at all.

Why these copies: the run writes `out_d1/` and `log_d1/` into the current
directory and reads its inputs from it, so one directory holds one run. The eight
files copied are everything an input needs — the input itself, the two receptor
files, the two ligand files, the box, the reservoir, and `l.mol2`, which the run
does **not** read but which the RMSD needs, so it is convenient to have it there.

`OMP_NUM_THREADS=1` pins the run to one thread: the program links a threaded BLAS,
and without the pin a single run will spread over every core and several runs will
fight each other.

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
and `res_ok 1` is then the verdict to expect.

---

## Part 7 — The two runs the article compares

One directory per run. The *only* difference between the two arms is one key.

```bash
cd "$HERE"/work

for arm in on off; do
  d=../run_$arm
  mkdir -p $d
  cp d1.inp p.pdbqt p.mol2 grid.gpf reservoir.mol2 l.mol2 $d/
  cp l_rdkit_1_single.pdbqt l_rdkit_1_single.mol2 $d/
  ( cd $d
    $PY "$HERE"/set_keys.py d1.inp Run/random_seed=1 \
                                   Run/true_evaluation_stat_flag=1 \
                                   Vns/trajectory_log_flag=1 \
                                   Vns/res_flag=$([ $arm = on ] && echo 1 || echo 0)
    OMP_NUM_THREADS=1 /usr/bin/time -f '%e %U %S %M' -o run_time.txt \
        vd_vnsDock d1.inp > d1_job.log 2>&1
    echo "$arm exit $?" )
done
```

The four keys, and why each:

| key | value | why |
|---|---|---|
| `Run/random_seed` | `1` | the prepared input has `0`, which means the program draws its own seed. The article ran seeds 1, 2 and 3; a named seed is what makes a run repeatable at all |
| `Run/true_evaluation_stat_flag` | `1` | report the evaluations actually spent, not only the budget |
| `Vns/trajectory_log_flag` | `1` | write `out_d1/d1_traj_*.bin`, the record of what the **search visited**, as against what the archive kept. It is off in the prepared input and it is the bulk of the output — 1.7 MB at the short budget, and a full-budget run with it on is 24 to 73 MB against a few MB without. Leave it `0` unless you want those two measures |
| `Vns/res_flag` | `1` or `0` | **the whole experiment.** `1` is the reservoir arm, which the article calls `P-VNS`; `0` is the reservoir-off arm, `P-VNS-k0`. Nothing else differs: same input, same seed, same box, same budget |

`/usr/bin/time -f '%e %U %S %M'` writes wall, user, system and peak resident
memory to `run_time.txt`, which is exactly what `report_run.py` reads.

**What one run costs.** At the article's 5,000,000 evaluations: about 1,800 s of
CPU for a typical complex of this size, one core, and about **1.8 GB of resident
memory** — most of it the AutoDock grid maps, which are built in memory at the
start of every run, so the memory is the same whatever the budget. The output is
**24 to 73 MB** with the trajectory on and a few MB without it. The nine short
runs behind this tutorial, at 200,000 evaluations, took 34 to 186 s, peaked at
1.7 to 1.9 GB, and wrote 6.9 MB each.

To reproduce the article's three seeds, run the loop above for
`Run/random_seed` 1, 2 and 3 in six directories.

---

## Part 8 — Reading the output

```bash
cd "$HERE"
ls run_on/out_d1/
```

| file | what it is |
|---|---|
| `d1_pose_bank_top_ranked_all.mol2` | **the answer.** Every archived pose, in the order the program reports them. The endpoint of the whole paper is the RMSD of pose 1 of this file |
| `d1_pose_bank_top_ranked_all_engy.txt` | one energy per pose of that file, same order |
| `d1_pose_bank_top_ranked_all_order.txt` | how the order was made: `rank`, the pose's rank in free-energy order, `1` if the diversity pick kept it, and the score the order is made on |
| `d1_pose_bank_chemplp.txt` | the CHEMPLP rescoring table of the archive: `rank`, `name`, `fe_rank`, `total`, and — the useful one here — `conf_idx`, the reservoir conformer each pose was docked on |
| `d1_pose_bank_global_lowest.mol2` | the single best pose under the rescoring model |
| `d1_pose_bank_global_lowest_ADT40.mol2` | the single best pose under the AutoDock 4 ranking, i.e. the selection *before* CHEMPLP |
| `d1_global_lowest.{mol2,pdbqt,txt}` | the best pose the search found, with its clustering line |
| `d1_res_s1_r0_t0_best.mol2` | the reservoir's witness: the conformer that produced the global best |
| `d1_traj_s1_r0_t0.{bin,json}` | the trajectory log, when it was asked for |
| `../log_d1/d1_docking_*.log` | the run log, including the `#RES` lines |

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

## Part 9 — The article's claim, side by side

The claim for this complex is **not** that the reservoir improves a ranking. It is
that without the reservoir the near-native geometry is never archived at all:

> For `6YJA_2BA`, the reservoir-off search never archived a near-native pose.
> — main §3.4

so the comparison to make is the `in_bank` line, not the top-1 line.

```bash
$PY report_run.py run_on run_off --all
```

**What the article found** (seed 1, 5,000,000 evaluations;
`reference/figure5_cases.tsv`):

| | reservoir on | reservoir off |
|---|---:|---:|
| reported pose | 1.8584 Å | 4.9093 Å |
| lowest in the archive | 1.3950 Å | 3.4004 Å |
| poses under 2 Å | 22 of 4484 | **0 of 4013** |
| CHEMPLP total of the reported pose | −78.3845 | −58.3465 |
| conformer behind the global best | 1 | — |

**What the short runs behind this tutorial found** (seed 1, 200,000 evaluations —
4 % of the budget; 123 s of CPU for the reservoir arm and 114 s without it, against
the roughly 1,800 s a full-budget run of this size takes):

| | reservoir on | reservoir off |
|---|---:|---:|
| reported pose | 4.5859 Å | 4.5227 Å |
| lowest in the archive | **1.8522 Å** | 4.2379 Å |
| poses under 2 Å | **1 of 464** | **0 of 411** |
| rank of the first one | 86 | — |
| conformer behind the global best | 3 | — |

The claim reproduces where it is made: with the reservoir the archive contains a
near-native pose, without it nothing comes within 4 Å. The *reported* pose is
still wrong in both arms at this budget, because 200,000 evaluations is not enough
for selection to have 22 near-native candidates to choose among. Run the full
budget to see the 1.86 Å report.

### The figure

`reference/reservoir_cases.png` is Figure 5 as published; `reference/mol.png` is
this complex's panel. The overlays use green for the crystal pose, orange for the
pose reported with the reservoir off and purple for the pose reported with it on,
and the three poses themselves are shipped:

```bash
ls reference/              # crystal.mol2 pose_off.mol2 pose_on.mol2 receptor.pdb view.cxc
$PY rmsd_to_crystal.py --crystal reference/crystal.mol2 --poses reference/pose_on.mol2
$PY rmsd_to_crystal.py --crystal reference/crystal.mol2 --poses reference/pose_off.mol2
```

Those two commands reproduce 1.8584 Å and 4.9093 Å exactly — they are the
article's own poses, measured by the script you have been using, which is a check
on the script rather than on the program.

To re-render the panel, with ChimeraX installed, work on a copy: the script opens
its inputs by bare filename and writes `mol.png` in the current directory.

```bash
cp -r reference /tmp/view_6YJA && cd /tmp/view_6YJA
chimerax --offscreen --silent --exit view.cxc
```

### What the geometry was

The Supporting Information reports what actually differed, measured on the first
seed (§S11):

> In the first example, the two ribose ring dihedrals were 36° and 34° in the
> crystal, −20° and 24° with the reservoir off and 33° and 33° with it on.
> The nearest phosphate oxygen lay 2.78, 5.41 and 2.79 Å, respectively, from the
> Arg132 backbone nitrogen. — main §3.4

> For the first-seed structural examples we measured the C1′–C2′–C3′–C4′
> endocyclic dihedral in each ribose of `6YJA_2BA` and the nearest nonbridging
> phosphate oxygen to the backbone nitrogen of chain B Arg132. […] Both examples
> had a development protein-cluster match but no PDB identifier or ligand match.
> The distances describe geometry alone. — SI §S11

Two cautions the article states and this tutorial repeats: the ring pucker is a
*description* of the selected geometry, not a demonstration that the reservoir
caused it — "the pool records do not show which conformer produced them" — and the
protein cluster of this complex also appears in the development set.

---

## Part 10 — Optional: post hoc own-tree refinement

The article's last result is a post hoc step: take the archive of a finished run,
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

## What this tutorial executed

Every command above was run while this file was written, on 2026-12-30, except
the two ChimeraX renderings (ChimeraX is not installed on this machine). The
receptor, ligand, box and docking-input steps reproduced the files in `prepared/`
**byte for byte**; the reservoir step did not and cannot, for the reason given in
part 4 — it was rebuilt in 32 m 49 s and came out with six models where the
record has seven; the docking runs were at 200,000 evaluations, not the article's
5,000,000, and their numbers are reported as such wherever they appear.
