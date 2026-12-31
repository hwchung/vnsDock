#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

#python3 ../rmsd_to_crystal.py --crystal l.mol2 --poses refined_poses.mol2 --all --top 6
python3 ../rmsd_to_crystal.py --crystal l.mol2 --poses out_d1/d1_pose_bank_top_ranked_all.mol2 --top 3
#python3 ../rmsd_to_crystal.py --crystal l.mol2 --poses refined_poses.mol2 --order refined.tsv --all --top 5


echo "Result = $?"
exit $?
