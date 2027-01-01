# vnsDock
vnsDock: Variable Neighborhood Search for Protein-Ligand Docking with a 
Ligand-Conformer Reservoir

## vnsDock tutorial: seven worked docking examples

The `program` directory includes four binary releases which can be downloaded and
executed for four different systems: mac-intel, mac-m1-silicon, ubuntu-24.04.1, and centos-9.5.

The `tutorial` directory teaches a software user to dock a ligand with `vd_vnsDock` from
scratch: from a deposited receptor and ligand to a finished run and the one number
the paper reports. 

Start with **`PREREQUISITES.md`**, then work through
**`01_6YJA_2BA/TUTORIAL.md`**. It is the complete walkthrough; everything else
refers back to it.

## The seven examples

| directory     | complex          | torsions | what it shows                                                                                                                                    |
| ------------- | ---------------- | -------: | ------------------------------------------------------------------------------------------------------------------------------------------------ |
| `01_6YJA_2BA` | 6YJA, ligand 2BA |        6 | **Full walkthrough.** Without the conformer reservoir the search never archives a near-native pose; with it, the reported pose is 1.86 Å         |
| `02_7ZZW_KKW` | 7ZZW, ligand KKW |        3 | **Full walkthrough.** Without the reservoir the archive *holds* a 1.66 Å pose but reports one 10.77 Å away; with it, the reported pose is 1.51 Å |
| `03_7SDD_4IP` | 7SDD, ligand 4IP |       18 | A flexible ligand the pipeline gets right: 738 of 4719 archived poses near-native, ranked first on every seed                                    |
| `04_7PK0_BYC` | 7PK0, ligand BYC |       27 | The archive holds only 2.7 near-native poses of 4912 and never reports one                                                                       |
| `05_1JJE_BYS` | 1JJE, ligand BYS |        9 | A zinc site: 106 near-native poses archived, selected pose 4.11 Å — a selection failure, not a search failure                                    |
| `06_7QE4_NGA` | 7QE4, ligand NGA |        6 | Post hoc own-tree refinement rescues the selection: 5.08 Å → **0.65 Å**                                                                          |
| `07_1N2J_PAF` | 1N2J, ligand PAF |        5 | The same refinement loses a good selection: 1.76 Å → **4.00 Å**                                                                                  |

`01` and `02` carry a full step-by-step `TUTORIAL.md`. `03`–`07` carry a
`README.md`, their prepared inputs and the paper's own numbers, so they can be run
in a few commands once the walkthrough has been read.

## What is in every example directory

```
source/      the deposited files, exactly as the benchmark received them:
             <ID>_protein.pdb, <ID>_ligand.sdf, <ID>_ligand_start_conf.sdf
prepared/    the inputs of record: the eight files a run needs, plus the
             intermediate tables the preparation wrote
reference/   the paper's own output for this complex: crystal and reported
             poses, the receptor it used, the figure, and the numbers as a table
*.py         six helper scripts, the same six in every directory, so each
             directory is self-contained
```

The six scripts, each with a long `--help`:

| script | what it does |
|---|---|
| `strip_waters.py` | the receptor filter: waters out by residue name, every crystal hydrogen out |
| `make_start_conformer.py` | writes `l.mol2` (the crystal answer) and `l_rdkit_1_single.mol2` (the docking input) in one atom order |
| `set_keys.py` | sets a `[Section] key = value` of `d1.inp` in place (seed, budget, `res_flag`, trajectory) |
| `check_inputs.py` | the four checks the campaign ran before docking anything |
| `rmsd_to_crystal.py` | the endpoint: symmetry-corrected heavy-atom RMSD of each pose to the crystal pose |
| `report_run.py` | one finished run directory read as one row: cost, reservoir report, top-1/3/5 |

## Licence and release

This tutorial is an internal companion to the manuscript. The public release of
`vnsDock` and its licensing are a separate, deferred piece of work; nothing here
adds a licence or publishes anything.


## Support
For support, contact Hwan Won Chung (hwchung@kist.re.kr).


