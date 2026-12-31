#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

cd ../run_on

vd_refine_chemplp_own_tree -ir p.pdbqt \
                           -il l_rdkit_1_single.mol2 \
                           -d  out_d1/d1_pose_bank_top_ranked_all.mol2 \
                           -o  refined.tsv \
                           -res reservoir.mol2 \
                           -table out_d1/d1_pose_bank_chemplp.txt \
                           -gpf grid.gpf \
                           -optn 100 \
                           -optout refined_poses.mol2 > refine.log 2>&1

echo "Result = $?"
exit $?
