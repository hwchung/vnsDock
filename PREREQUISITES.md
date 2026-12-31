# Prerequisites

Everything the seven examples need.

## 1 The vnsDock programs

The tutorial uses nine programs of the suite. They are installed together:

| program                          | used for                                                                            |
| -------------------------------- | ----------------------------------------------------------------------------------- |
| `vd_protein_pdb_standard`        | standardise the receptor: rename or delete residues and ions AutoDock 4 cannot type |
| `vd_protein_pdb_to_pdbqt`        | receptor PDB (with hydrogens) to PDBQT with AutoDock 4 types and charges            |
| `vd_mol2_to_pdbqt`               | ligand mol2 to PDBQT, building the torsion tree                                     |
| `vd_make_grid_parameter_optimal` | choose the search box and write `grid.gpf`                                          |
| `vd_prepare_reservoir.sh`        | build the conformer reservoir (`reservoir.mol2`)                                    |
| `vd_make_dock_input`             | write the docking input `d1.inp`                                                    |
| `vd_vnsDock`                     | the docking program itself                                                          |
| `vd_refine_chemplp_own_tree`     | post hoc own-tree CHEMPLP refinement (examples 06 and 07)                           |
| `vd_compute_chemplp_multi_mol2`  | score or minimise poses with CHEMPLP (optional reading)                             |
Above nine programs will be installed to `/usr/local/vnsdock/bin/` and their associated shared library objects (.so files) will be installed to `/usr/local/vnsdock/lib/`.

## 2 External programs

| program               | version here | needed for                                                              | if missing                                           |
| --------------------- | ------------ | ----------------------------------------------------------------------- | ---------------------------------------------------- |
| `reduce`              | 4.17.261012  | adds and optimises receptor hydrogens                                   | required; the receptor cannot be prepared without it |
| Open Babel (`obabel`) | 3.1.0        | converts the receptor PDBQT to mol2 and the ligand SDF to mol2          | required                                             |
| AutoDock Vina         | 1.2.5        | optional check 4 of `check_inputs.py`: the crystal pose scores negative | optional, the check reports `skipped`                |
| ChimeraX              |              | renders the overlay panels from the shipped `view.cxc`                  | optional                                             |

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

