#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

python3 ../rmsd_to_crystal.py --crystal ../prepared/l.mol2 \
  --poses ../run_off/out_d1/d1_pose_bank_top_ranked_all.mol2 --top 5

echo "Result = $?"
exit $?
