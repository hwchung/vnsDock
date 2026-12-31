# Resolving the refinement-report problem, 2026-12-31

The author followed `06_7QE4_NGA/README.md`, the example whose point is that post
hoc own-tree refinement rescues a failed selection, and could not find the
refined pose within 2 Å of the crystal pose.

**The case is sound. The reading step was wrong.** The command the README ended
on reported the verdict of the *docking* selection, not of the refined one, and
on this complex that prints `top-1 failure` for a refinement that succeeded. The
rescued pose was in the output all along, at rank 5 of the same listing.

## 1 The claim verifies, at three levels

**The shipped reference.** Measured with the tutorial's own script:

| file | RMSD to `reference/crystal.mol2` | |
|---|---:|---|
| `reference/pose_shipped.mol2` | 5.0782 Å | top-1 failure |
| `reference/pose_refined.mol2` | **0.6506 Å** | SUCCESS, named `d1_pose_5` |

Both equal the `7QE4_NGA` row of `reference/figureS5_cases.tsv`, the frozen table
behind Figure S5 (`un_rmsd 5.0782`, `rf_rmsd 0.6506`), to the printed digit.
`prepared/l.mol2` is byte-identical to `reference/crystal.mol2`, so the reference
the tutorial tells you to measure against is the right molecule.

**The run.** The whole recipe was followed again from `prepared/` on
2026-12-31 — seed 1, 200,000 evaluations, `OMP_NUM_THREADS=1`, the installed
2026-12-24 build. Docking 37.1 s, 305 poses archived, as-docked top-1 **4.1032 Å**
(the README records 4.10 Å). The refinement log came out identical to the four
lines the README quotes, `median 0.000774744 A, max 0.00151004 A` and
`conf_idx […] 305 of 305` included.

**The selection.** `refined.tsv` names pose 5, `total -23.561567 -> opt_total
-49.929226` (the README records −49.93), and that pose's refined geometry lies
**0.6381 Å** from the crystal pose (the README records 0.64 Å). The effect
reproduces, and here nearly in value.

`07_1N2J_PAF`, the opposite example, reproduced as exactly: 493 poses, pose 151,
`opt_total` −34.3897, **3.7656 Å** against the README's −34.39 and 3.77 Å.

## 2 Why the pose could not be found

`vd_refine_chemplp_own_tree -optout` writes its poses **in the order of `-d`** —
the docking order — because refinement rescores the archive, it does not reorder
it. `rmsd_to_crystal.py` ranked poses by position in the file and by nothing
else. So the README's closing command,

```bash
$PY ../rmsd_to_crystal.py --crystal l.mol2 --poses refined_poses.mol2 --all --top 6
```

printed what follows, which is its own output with two arrows added:

```
  rank   RMSD (A)   under 2.0 A   name
     1     4.0271   no          d1_pose_1      <- the DOCKING selection, refined in place
     2     0.6929   yes         d1_pose_2
     3     2.7440   no          d1_pose_3
     4     2.7667   no          d1_pose_4
     5     0.6381   yes         d1_pose_5      <- what refinement actually selects
     6     3.9212   no          d1_pose_6

  top-1   failure
  top-3   SUCCESS
  top-5   SUCCESS
```

The rescued pose is at rank 5, and the only thing that identified it was the
*other* command's one line, `refined selection: pose 5`. The two outputs had to
be crossed by hand, and §06 never said so — §07 did, in one sentence at the end
of its reading step.

Two things made it worse. The as-docked archive's own summary block looks almost
the same (`lowest RMSD 0.6912 A`, `first one at rank 2`, `top-1 failure`), so
before and after were not visibly different. And the error is **not conservative**:

| example | what position order printed | the truth |
|---|---|---|
| `06_7QE4_NGA`, the rescue | `top-1 failure` | refined top-1 **SUCCESS**, 0.6381 Å |
| `07_1N2J_PAF`, the loss | `top-1 SUCCESS` | refined top-1 **failure**, 3.7656 Å |

Both verdicts came out backwards, in opposite directions, in the two examples
whose whole purpose is to show the step working and the step failing.

## 3 The fix

**`rmsd_to_crystal.py`** — all seven copies, which remain one file — takes two
new options:

```
--order TABLE           rank by a refinement table (refined.tsv) instead of by
                        position in --poses; reads every pose of the file
--order-column COLUMN   the column to rank by, lowest first (default opt_total)
```

With `--order` it joins `refined.tsv`'s `pose` column — a 1-based position in
`-optout`'s mol2 — to the coordinates, ranks the refined poses by `opt_total`,
prints `pose` and `opt_total` beside the RMSD, and labels the verdicts
**`refined top-k`** so they cannot be read as the docking verdicts. Poses that
were not refined are excluded from the ranking and counted in the header. The
module docstring carries the reason under the heading *A refined pose file is not
in refined order*.

Reading `06`'s result is now one command:

```
  rank   pose   opt_total    RMSD (A)   under 2.0 A   name
     1      5     -49.9292     0.6381   yes         d1_pose_5
     2      2     -49.4121     0.6929   yes         d1_pose_2
     3    113     -46.8125     0.7052   yes         d1_pose_113
     4    110     -44.7127     0.6776   yes         d1_pose_110
     5     13     -43.0606     4.7886   no          d1_pose_13

  refined top-1   SUCCESS
```

Error paths give a message, not a traceback: an unreadable table, a missing
column (it lists the columns the file has), pose numbers larger than the pose
file ("the table and the poses are not from the same run"), and a table with no
refined row.

**`06_7QE4_NGA/README.md`** reads the result with `--order` and quotes the
command's complete output; it then shows the position-order command explicitly as
the trap, says what it prints and why, and points at `07`. Its `-optout` row says
the file is in `-d`'s order, not refined order.

**`07_1N2J_PAF/README.md`** quotes both outputs literally, as docked and after
refinement. The new table is a better illustration of the loss than the old text:
the pose that was right is still in the archive, still **0.5539 Å** after being
refined in its own tree, and refinement has put pose 151 above it on score.

**`01_6YJA_2BA/TUTORIAL.md` and `02_7ZZW_KKW/TUTORIAL.md`**, parts 10, gain the
`--order` command and one sentence of warning. Both produce `refined_poses.mol2`
and said nothing about how to measure it.

## 4 What was checked

| check | result |
|---|---|
| `--order` against an independent join written separately | the same five rows, to the printed digit |
| default path, patched against committed original, 5 invocations (`--top`, `--all`, `--max-poses`, `--cutoff`, single pose) | **byte-identical output** |
| `report_run.py`, which imports the module | uses only `crystal`, `read_mol2`, `sym_rmsd`, none of them touched; run on the reproduction |
| every output block quoted in the edited files, against the live command | **three blocks, all byte-identical** |
| the seven copies of the script | one md5; all compile |
| error paths | four, each a clean `rmsd_to_crystal:` message |
| the four documents' own commands | executed; `01` and `02` were rerun so that their "every command above was run" still holds |
| the rest of the repository | untouched — no manuscript, figure, locked result or program default |

Four dockings, 379 s of CPU in all, seed 1 at 200,000 evaluations, in a scratch
directory outside the repository.

## 5 What this does not change

No result of the article is affected. The refinement program was not changed and
is not at fault: `-optout` has always documented itself as writing `-d`'s order,
and the campaign's own analysis joined on `opt_total`, which is why
`figureS5_cases.tsv` carries the right numbers. What was wrong was the tutorial's
last step, in the two examples where reading it wrongly reverses the answer.
