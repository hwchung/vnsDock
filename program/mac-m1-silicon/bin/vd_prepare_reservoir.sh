#!/bin/bash
# vd_prepare_reservoir.sh - the conformer reservoir of one ligand for vd_make_dock_input
#
# Run in the directory of a complex which holds the docking ligand as
# l_rdkit_1_single.mol2 and l_rdkit_1_single.pdbqt. Two programs:
#
#   the pool, by one of two generators (-g, default auto: the torsion search
#   below -ntor docking torsions, the ETKDGv3 port at and above it; the count is
#   the BRANCH lines of l_rdkit_1_single.pdbqt, the same torsions the docking
#   input dimensions, so no calibration is involved)
#
#   vd_conf_sample_ligand -i l_rdkit_1_single.mol2 -o confs.mol2 -cn 300 -gn 0 -ct 1 -rp 1 -ewin 50 -v 0
#       the pool: 300 conformers from the input 3D structure (-gn 0 keeps its
#       stereocentres), every cis/trans isomer seeded (-ct 1, amide flips),
#       rings perturbed (-rp 1); killed after -t seconds (default 7200: one
#       ligand of 402 needed more than two hours)
#   vd_conf_etkdg -i l_rdkit_1_single.mol2 -o confs.mol2 -cn 300 -rl 0.5 -ks 1 -min M -v 0
#       the same pool from the RDKit ETKDGv3 port (smiles_etkdg/REPORT_C1-C4:
#       equal to RDKit 2024.03.5 on perception, bounds, embedding and torsion
#       histograms), which keeps the input's stereo at every conformer (-ks 1).
#       Over 48 development ligands at 15+ docking torsions the reservoir built
#       this way reaches the crystal conformer as well as the search's does
#       (-0.037 A [-0.078, +0.009]), from a pool the selector can use (201 of
#       300 candidates kept against 90) and at 44 % less CPU, but it spreads
#       half as far from the docking conformer (d0_max 1.51 against 2.83 A);
#       whether that trade helps docking is NOT measured
#       (conformer_reservoir/REPORT_9.md sections 5-7)
#   vd_make_conformer_reservoir -il l_rdkit_1_single.mol2 -ip l_rdkit_1_single.pdbqt -i confs.mol2
#       -o reservoir.mol2 -n 10 -ewin 10 -sym 1 -mode 1 -ot reservoir_select.tsv
#       -od reservoir_dist.tsv -os reservoir_strain.tsv -oe reservoir_energy.tsv
#       the MMFF94s strain is computed in the tool; models more than 10 kcal/mol
#       above the lowest are dropped, then MaxMin on the torsion-invariant
#       distance picks the 9 most diverse conformers after the docking ligand
#
# Then vd_make_dock_input (run as before, in the same directory) finds
# reservoir.mol2 and writes [Vns] res_flag 1 with ten segments over it; without
# the file, or when it holds the docking ligand alone (a rigid ligand), the
# input gets res_flag 0 as before. The settings are those measured in
# conformer_reservoir/REPORT_7 (2026-11-09), re-measured on rebuilt pools in
# REPORT_8 (2026-11-16: those are the numbers to quote, REPORT_6/7's superseded).
#
#   vd_prepare_reservoir.sh [-b BIN_DIR] [-t TIMEOUT_S] [-n 10] [-cn 300] [-ewin 10] [-f]
#                           [-g auto|search|etkdg] [-ntor 15] [-min 0|1] [-seed N]
#
#   -b    directory of the programs (default: the PATH)
#   -g    pool generator: auto (default) = search below -ntor torsions and the
#         ETKDG port at and above; search = always vd_conf_sample_ligand (the
#         behaviour up to 2026-11-15); etkdg = always vd_conf_etkdg
#   -ntor the boundary in docking torsions for -g auto (15, the flexible
#         stratum of the paper)
#   -min  for the ETKDG pool: minimise every conformer with MMFF94s (1 default).
#         REPORT_C5 recommended the cheaper unminimised arm (`only`) for a
#         reservoir, but that arm has no selector in the loop: the strain window
#         of vd_make_conformer_reservoir (-ewin 10, measured on minimised pools)
#         throws unminimised ETKDG structures away wholesale - 287 of 294 models
#         over 48 development ligands, leaving 4.8 models of 10 in the reservoir
#         and a reach 0.115 A [0.041, 0.195] WORSE than the search's
#         (conformer_reservoir/REPORT_9.md section 4). Use -min 0 only with a
#         wider -ewin, which nobody has measured.
#   -t    seconds allowed for the pool generator (7200, an integer); on a timeout no
#         reservoir is written and the exit status is 3. On Linux the limit is GNU
#         timeout(1); macOS has no timeout, so there the generator runs as a background
#         job that a watcher subshell kills at the limit (run_with_timeout below) - no
#         coreutils install is needed
#   -n    models of the reservoir including the docking ligand (10)
#   -cn   conformers of the pool (300)
#   -ewin strain window of the selection, kcal/mol (10)
#   -f    make the pool again even when confs.mol2 is there
#   -seed seed of the pool generator (0 default: unseeded, as before). With N > 0 the
#         pool and therefore the reservoir are reproducible - two runs of this script
#         write the same reservoir.mol2, and two different N give unrelated pools. The
#         seed reaches whichever generator runs: vd_conf_sample_ligand -seed for the
#         search branch (which without it seeds itself from /dev/urandom, so no two
#         runs agree) and vd_conf_etkdg -seed for the ETKDG branch (whose own default
#         is 42, so that branch is already reproducible and -seed only moves it to
#         another stream). vd_make_conformer_reservoir draws no random numbers, so the
#         selection step is reproducible either way. The chosen value is echoed as
#         #POOL_SEED.
#
# exit status: 0 reservoir.mol2 written with at least two models; 2 the pool
# gave no usable conformer (reservoir.mol2 removed, vd_make_dock_input writes
# res_flag 0); 3 the sampler timed out; 1 another error.
# Logs: confsample.log, reservoir.log.

set -u
BIN=""
TIMEOUT=7200
NRES=10
NPOOL=300
EWIN=10
FORCE=0
GEN=auto
NTOR_BOUND=15
ETK_MIN=1
ETK_RL=0.5
SEED=0
# One explicit loop, so that the long spellings (-cn, -ewin, -ntor, -min, -rl) work in any
# position. Up to 2026-11-15 these went through getopts "c:e:", which read `-cn 300` as -c with
# the value "n" and then refused the 300: the documented long forms never took effect.
need() { [ $# -ge 2 ] || { echo "vd_prepare_reservoir.sh: $1 needs a value"; exit 1; }; }
# The header above, printed for -h and for a wrong argument. It used to be `sed -n
# '2,70p'`, a hard-coded range that silently truncated the help as soon as the header
# grew by a line - which documenting -seed did.
usage() { awk 'NR > 1 { if (/^#/) print; else exit }' "$0"; }
while [ $# -gt 0 ]; do
  case $1 in
    -b)    need "$@"; BIN="${2%/}/"; shift 2 ;;
    -t)    need "$@"; TIMEOUT=$2; shift 2 ;;
    -n)    need "$@"; NRES=$2; shift 2 ;;
    -cn)   need "$@"; NPOOL=$2; shift 2 ;;
    -ewin) need "$@"; EWIN=$2; shift 2 ;;
    -g)    need "$@"; GEN=$2; shift 2 ;;
    -ntor) need "$@"; NTOR_BOUND=$2; shift 2 ;;
    -min)  need "$@"; ETK_MIN=$2; shift 2 ;;
    -rl)   need "$@"; ETK_RL=$2; shift 2 ;;
    -seed) need "$@"; SEED=$2; shift 2 ;;
    -f)    FORCE=1; shift ;;
    -h)    usage; exit 1 ;;
    *)     echo "vd_prepare_reservoir.sh: unknown argument $1"; usage; exit 1 ;;
  esac
done
case $GEN in
  auto|search|etkdg) ;;
  *) echo "vd_prepare_reservoir.sh: -g must be auto, search or etkdg (got '$GEN')"; exit 1 ;;
esac
# A -seed that is not a non-negative integer is refused rather than passed on: a typo
# like `-seed x` would otherwise reach the generator as a stray argument, and the run
# would quietly be an unseeded one that looks seeded.
case $SEED in
  ''|*[!0-9]*) echo "vd_prepare_reservoir.sh: -seed must be a non-negative integer (got '$SEED')"; exit 1 ;;
esac
SEED_ARG=""
if [ "$SEED" -gt 0 ]; then SEED_ARG="-seed $SEED"; fi
# -t must be whole seconds: the macOS fallback counts them in a shell loop, and `[ 1.5 -lt N ]`
# would fail there and kill the generator at once (GNU timeout took "1.5" or "2h"; this script
# never documented anything but seconds)
case $TIMEOUT in
  ''|*[!0-9]*) echo "vd_prepare_reservoir.sh: -t must be a non-negative integer of seconds (got '$TIMEOUT')"; exit 1 ;;
esac

# run_with_timeout SECONDS COMMAND [ARG...]
# Runs COMMAND and kills it with SIGKILL after SECONDS; returns the command's own status, or
# 137 (128 + KILL) when it was killed, the value the callers test. SECONDS 0 = no limit, as
# with timeout. On Linux this is GNU coreutils `timeout --signal=KILL`. macOS ships no
# timeout(1) and this script must not depend on a Homebrew coreutils, so there (and on any
# system without timeout in the PATH) COMMAND runs as a background job and a subshell watches
# it: once a second it checks that the job is still alive, leaving as soon as it is not, and
# at SECONDS it sends the KILL; `wait` on a job killed that way returns 137. The watcher is
# stopped the moment the job ends, so nothing outlives the call but at most one `sleep 1`.
# Unlike GNU timeout, which signals its whole process group, the fallback kills the one
# process it started - which is all the two generators are (single binaries, no children).
OS_NAME=$(uname -s)
run_with_timeout() {
  local secs=$1; shift
  if [ "$OS_NAME" != Darwin ] && command -v timeout > /dev/null 2>&1; then
    timeout --signal=KILL "$secs" "$@"
    return $?
  fi
  if [ "$secs" -eq 0 ]; then "$@"; return $?; fi
  "$@" &
  local pid=$!
  ( i=0
    while [ "$i" -lt "$secs" ]; do
      kill -0 "$pid" 2> /dev/null || exit 0
      sleep 1
      i=$((i + 1))
    done
    kill -KILL "$pid" 2> /dev/null ) &
  local watcher=$!
  wait "$pid"
  local st=$?
  kill "$watcher" 2> /dev/null
  wait "$watcher" 2> /dev/null
  return $st
}

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

for f in l_rdkit_1_single.mol2 l_rdkit_1_single.pdbqt; do
  if [ ! -s "$f" ]; then echo "vd_prepare_reservoir.sh: no $f in $PWD"; exit 1; fi
done

rm -f reservoir.mol2 reservoir_select.tsv reservoir_dist.tsv reservoir_strain.tsv reservoir_energy.tsv

# the generator: -g auto splits on the docking torsions of this ligand, which are the BRANCH
# lines of its pdbqt (the count the docking input dimensions: dimension_size - 7)
NTOR=$(grep -c '^BRANCH' l_rdkit_1_single.pdbqt)
USE=$GEN
if [ "$GEN" = auto ]; then
  if [ "$NTOR" -ge "$NTOR_BOUND" ]; then USE=etkdg; else USE=search; fi
fi
echo "#POOL_GENERATOR $USE (-g $GEN, $NTOR docking torsions, boundary $NTOR_BOUND)"
#: on its own line, because make_stage4_tables.py parses the text of the line above
if [ "$SEED" -gt 0 ]; then
  echo "#POOL_SEED $SEED"
else
  echo "#POOL_SEED none (unseeded; -seed N makes the reservoir reproducible)"
fi

if [ $FORCE -eq 1 ] || [ ! -s confs.mol2 ]; then
  rm -f confs.mol2
  if [ "$USE" = etkdg ]; then
    PROG=vd_conf_etkdg
    run_with_timeout "$TIMEOUT" "${BIN}vd_conf_etkdg" -i l_rdkit_1_single.mol2 -o confs.mol2 \
        -cn "$NPOOL" -rl "$ETK_RL" -ks 1 -min "$ETK_MIN" -v 0 $SEED_ARG > confsample.log 2>&1
  else
    PROG=vd_conf_sample_ligand
    run_with_timeout "$TIMEOUT" "${BIN}vd_conf_sample_ligand" -i l_rdkit_1_single.mol2 -o confs.mol2 \
        -cn "$NPOOL" -gn 0 -ct 1 -rp 1 -ewin 50 -v 0 $SEED_ARG > confsample.log 2>&1
  fi
  st=$?
  if [ $st -eq 137 ] || [ $st -eq 124 ]; then
    echo "vd_prepare_reservoir.sh: $PROG killed after $TIMEOUT s; no reservoir ($PWD)" | tee -a confsample.log
    rm -f confs.mol2
    exit 3
  fi
  # vd_conf_etkdg exits 2 when a molecule gave no conformer at all; with one input molecule that
  # means an empty pool, which the next step reports as "no usable conformer"
  if { [ $st -ne 0 ] && ! { [ "$USE" = etkdg ] && [ $st -eq 2 ]; }; } || [ ! -s confs.mol2 ]; then
    echo "vd_prepare_reservoir.sh: $PROG failed (exit $st); no reservoir ($PWD)" | tee -a confsample.log
    rm -f confs.mol2
    exit 1
  fi
fi

"${BIN}vd_make_conformer_reservoir" -il l_rdkit_1_single.mol2 -ip l_rdkit_1_single.pdbqt -i confs.mol2 \
    -o reservoir.mol2 -n "$NRES" -ewin "$EWIN" -sym 1 -mode 1 -ot reservoir_select.tsv \
    -od reservoir_dist.tsv -os reservoir_strain.tsv -oe reservoir_energy.tsv > reservoir.log 2>&1
st=$?
if [ $st -eq 2 ]; then
  echo "vd_prepare_reservoir.sh: no usable conformer in the pool; reservoir.mol2 removed, the input gets res_flag 0 ($PWD)" | tee -a reservoir.log
  rm -f reservoir.mol2 reservoir_strain.tsv
  exit 2
fi
if [ $st -ne 0 ] || [ ! -s reservoir.mol2 ]; then
  echo "vd_prepare_reservoir.sh: vd_make_conformer_reservoir failed (exit $st) ($PWD)" | tee -a reservoir.log
  rm -f reservoir.mol2
  exit 1
fi
grep '^#RESERVOIR' reservoir.log
exit 0
