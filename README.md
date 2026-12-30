# vnsDock tutorial: seven worked docking examples

This directory teaches a software user to dock a ligand with `vd_vnsDock` from
scratch: from a deposited receptor and ligand to a finished run and the one number
the paper reports. Everything here is taken from the JCIM manuscript
`vd_vnsdock_paper/`, so each example reproduces a claim that the article makes
about that complex, and the tutorial says where in the article it is made.

Start with **`PREREQUISITES.md`**, then work through
**`01_6YJA_2BA/TUTORIAL.md`**. It is the complete walkthrough; everything else
refers back to it.

## The seven examples

| directory | complex | torsions | what it shows | in the manuscript |
|---|---|---:|---|---|
| `01_6YJA_2BA` | 6YJA, ligand 2BA | 6 | **Full walkthrough.** Without the conformer reservoir the search never archives a near-native pose; with it, the reported pose is 1.86 Å | main §3.4, **Figure 5a**; SI §S11 |
| `02_7ZZW_KKW` | 7ZZW, ligand KKW | 3 | **Full walkthrough.** Without the reservoir the archive *holds* a 1.66 Å pose but reports one 10.77 Å away; with it, the reported pose is 1.51 Å | main §3.4, **Figure 5b**; SI §S11 |
| `03_7SDD_4IP` | 7SDD, ligand 4IP | 18 | A flexible ligand the pipeline gets right: 738 of 4719 archived poses near-native, ranked first on every seed | main §3.3, **Table S11**; SI §S10.3 |
| `04_7PK0_BYC` | 7PK0, ligand BYC | 27 | The archive holds only 2.7 near-native poses of 4912 and never reports one | main §3.3, **Table S11**; SI §S10.3 |
| `05_1JJE_BYS` | 1JJE, ligand BYS | 9 | A zinc site: 106 near-native poses archived, selected pose 4.11 Å — a selection failure, not a search failure | main §3.3, **Table S11**; SI §S10.3 |
| `06_7QE4_NGA` | 7QE4, ligand NGA | 6 | Post hoc own-tree refinement rescues the selection: 5.08 Å → **0.65 Å** | SI §S12.3, **Figure S5a,b** |
| `07_1N2J_PAF` | 1N2J, ligand PAF | 5 | The same refinement loses a good selection: 1.76 Å → **4.00 Å** | SI §S12.3, **Figure S5c,d** |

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

## Three things to know before you trust a number you produce here

1. **The installed build is not the paper's build of record.** The programs in
   `/usr/local/vnsdock/bin` were installed on 2026-12-24; the article's 2034 runs
   were made with an earlier build. The two are statistically equivalent, not
   byte-identical. A single run of your own will not reproduce a published RMSD to
   four decimals, and it is not meant to.

2. **Preparation is deterministic; the conformer reservoir is not.** Every
   receptor, ligand, box and input file in `prepared/` can be rebuilt byte for
   byte from `source/` with the commands in the walkthrough. This was checked for
   both walkthrough complexes while this tutorial was written: the seven
   preparation files (`p.pdbqt`, `p.mol2`, `l.mol2`, `l.pdbqt`,
   `l_rdkit_1_single.mol2`, `l_rdkit_1_single.pdbqt`, `grid.gpf`) matched for
   each, and so did `d1.inp` once the reservoir of record was in the directory.

   The exception is the conformer reservoir. `vd_prepare_reservoir.sh` draws its
   pool **without a seed**, so `reservoir.mol2` never reproduces — in coordinates,
   and sometimes in the number of models: rebuilding `6YJA_2BA`'s while this
   tutorial was written gave six models where the one of record has seven. To follow the paper exactly, copy the
   shipped `prepared/reservoir.mol2`; to see the step work, build your own and
   expect a different file.

3. **A short run is a pipeline check, not a reproduction.** The article's budget
   is 5,000,000 energy evaluations a run, about 1,800 s of CPU and 24 to 73 MB of
   output. The walkthrough first runs 200,000 evaluations, which took 34 to 186 s
   for these seven complexes and proves the chain works; it then gives the
   full-budget command. Every table in these files says which kind of number it
   holds: the article's values name the frozen record they come from, and the
   short runs' values are labelled as short runs wherever they appear.

## Where the numbers come from

Every figure quoted in these files is traced to the file it was computed in. The
manuscript is `vd_vnsdock_paper/manuscript-hwchung/{main.md,si.md}` and its
compiled PDFs; the per-complex values come from the frozen item directories of the
paper's repeat tree (`figures/F5_reservoir_cases/data/reservoir_cases/cases.tsv`,
`tables/S11_cases/data/`, `figures/S10_case_contrast/data/cases.tsv`), which are
shipped here under each `reference/`.

## Licence and release

This tutorial is an internal companion to the manuscript. The public release of
`vnsDock` and its licensing are a separate, deferred piece of work; nothing here
adds a licence or publishes anything.
