#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

mkdir -p ../run_check 
cp d1.inp p.pdbqt p.mol2 grid.gpf reservoir.mol2 l.mol2 ../run_check/
cp l_rdkit_1_single.pdbqt l_rdkit_1_single.mol2 ../run_check/
cd ../run_check

python3 ../set_keys.py d1.inp Run/max_evaluation_limit=200000 Run/random_seed=1

vd_vnsDock d1.inp > d1_job.log 2>&1 &
echo "exit $?"
exit $?
