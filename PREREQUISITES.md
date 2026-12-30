# Prerequisites

Everything the seven examples need, how to check that you have it, and what each
piece is for. The versions given are the ones this tutorial was written and
checked against on 2026-12-30.

## 1 The vnsDock programs

The tutorial uses nine programs of the suite. They are installed together:

| program | used for |
|---|---|
| `vd_protein_pdb_standard` | standardise the receptor: rename or delete residues and ions AutoDock 4 cannot type |
| `vd_protein_pdb_to_pdbqt` | receptor PDB (with hydrogens) to PDBQT with AutoDock 4 types and charges |
| `vd_mol2_to_pdbqt` | ligand mol2 to PDBQT, building the torsion tree |
| `vd_make_grid_parameter_optimal` | choose the search box and write `grid.gpf` |
| `vd_prepare_reservoir.sh` | build the conformer reservoir (`reservoir.mol2`) |
| `vd_make_dock_input` | write the docking input `d1.inp` |
| `vd_vnsDock` | the docking program itself |
| `vd_refine_chemplp_own_tree` | post hoc own-tree CHEMPLP refinement (examples 06 and 07) |
| `vd_compute_chemplp_multi_mol2` | score or minimise poses with CHEMPLP (optional reading) |

Check:

```bash
export PATH=/usr/local/vnsdock/bin:$PATH
for p in vd_protein_pdb_standard vd_protein_pdb_to_pdbqt vd_mol2_to_pdbqt \
         vd_make_grid_parameter_optimal vd_prepare_reservoir.sh vd_make_dock_input \
         vd_vnsDock vd_refine_chemplp_own_tree; do
  printf '%-34s %s\n' "$p" "$(command -v $p || echo MISSING)"
done
```

All eight must print a path. The build used here was installed on 2026-12-24 in
`/usr/local/vnsdock/bin` (633 programs).

> **`vd_vnsDock -h` starts a docking run.** It does not print help. Most programs of
> the suite print their usage when called with no argument at all, or with `-h`;
> `vd_vnsDock` is the exception, because its only argument is the input file.
> To see what a program expects, run it with no argument and read the usage block.

## 2 External programs

| program | version here | needed for | if missing |
|---|---|---|---|
| `reduce` | 4.17.261012 | adds and optimises receptor hydrogens | required; the receptor cannot be prepared without it |
| Open Babel (`obabel`) | 3.1.0 | converts the receptor PDBQT to mol2 and the ligand SDF to mol2 | required |
| AutoDock Vina | 1.2.5 | optional check 4 of `check_inputs.py`: the crystal pose scores negative | optional, the check reports `skipped` |
| ChimeraX | **not installed here** | renders the overlay panels from the shipped `view.cxc` | optional; the rendered figure is shipped as a PNG in each `reference/` |

Check:

```bash
reduce -version 2>&1 | head -1          # reduce.4.17.261012
obabel -V                               # Open Babel 3.1.0
vina --version                          # AutoDock Vina v1.2.5
```

`reduce` needs its heterogen dictionary. On this machine it is set in `~/.profile`:

```bash
echo "$REDUCE_HET_DICT"                 # /usr/local/reduce/dat/reduce_het_dict.txt
test -s "$REDUCE_HET_DICT" && echo ok
```

Without it, `reduce` cannot place hydrogens on cofactors and modified residues.
Do not point it somewhere else: the prepared inputs of the paper were made with
this dictionary.

> **`reduce` exits non-zero on success.** `-TRIM` returned 255 and `-BUILD`
> returned 0 in the runs behind this tutorial, on the same receptor. The exit
> status is not a verdict; the only test is the output file, which the walkthrough
> checks by atom count at every step.

## 3 Python

The helper scripts are plain Python 3 and import only what each one needs.

| package | version here | needed by |
|---|---|---|
| numpy | 1.24.4 | `check_inputs.py`, `rmsd_to_crystal.py`, `report_run.py` |
| rdkit | 2024.03.5 | `make_start_conformer.py` |
| spyrmsd | 0.6.0 | check 2 of `check_inputs.py` |
| networkx | 3.1 | the automorphism search of `rmsd_to_crystal.py` |

The interpreter used throughout this tutorial, and by the paper's own analysis, is
the one that has all four:

```bash
PY=/data/home/hwchung/miniconda3/envs/openmm_env_py38/bin/python3
$PY -c "import numpy, networkx, rdkit, spyrmsd; print('all four import')"
```

The system `python3` (3.12.3 in `/usr/bin`) does **not** carry rdkit or spyrmsd.
Every command in the walkthrough writes `$PY`, not `python3`, for that reason.
`strip_waters.py` and `set_keys.py` need no package at all and run under any
Python 3.

## 4 Hardware and time

One docking run is single-threaded and the tutorial pins it with
`OMP_NUM_THREADS=1`, so runs can be started in parallel, one per core.

| step | evaluations | CPU | output |
|---|---:|---:|---:|
| the conformer reservoir (part 4) | — | 10 m 04 s and 32 m 49 s for the two walkthrough ligands | under 1 MB |
| the pipeline check of part 6 | 200,000 | 34 to 186 s across the nine runs | about 7 MB |
| the paper's budget, one arm, one seed | 5,000,000 | about 1,800 s | 24 to 73 MB with the trajectory on, a few MB without |

Building the reservoir is the slowest step of the whole pipeline and the one with
the widest spread; `-t` caps it at 7200 s and a timeout writes no reservoir at all
(exit status 3).

The trajectory log (`Vns/trajectory_log_flag = 1`) is most of a run's output. It is
off in the shipped `d1.inp` and is only needed to answer "what did the search
visit", as against "what did the archive keep".

Memory: each run holds the AutoDock grid maps in RAM and peaked at **1.7 to
1.9 GB** of resident memory in the nine short runs behind this tutorial. The maps
do not depend on the budget, so a full-budget run peaks at about the same place.
Give each parallel run about 2 GB.

Disk: this directory is about 26 MB. Allow some tens of MB per full-budget run.

## 5 One check that everything is in place

From any example directory:

```bash
cd 01_6YJA_2BA
$PY check_inputs.py --dir prepared
```

Expected, for `6YJA_2BA`:

```
  1 heavy-atom counts    crystal 44, start conformer 44   ok
  2 crystal self-RMSD    0 A   ok
  3 crystal in the box   56 x 56 x 56 points, 0.375 A spacing, centre (1.743, 3.302, 15.152)
                         0 atom(s) outside, smallest margin 4.77 A   ok
  4 vina --score_only    skipped (pass --vina and keep l.pdbqt, p_vina.pdbqt to run it)
all checks ok
```

With Vina installed, and in `01_6YJA_2BA` or `02_7ZZW_KKW`, which ship the Vina
receptor file, check 4 runs too:

```bash
$PY check_inputs.py --dir prepared --vina $(command -v vina)
```
