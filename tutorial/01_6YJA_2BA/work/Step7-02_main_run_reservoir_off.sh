#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

arm=off
d=../run_$arm
mkdir -p $d

cp d1.inp p.pdbqt p.mol2 grid.gpf reservoir.mol2 l.mol2 $d/
cp l_rdkit_1_single.pdbqt l_rdkit_1_single.mol2 $d/
cd $d

python3 ../set_keys.py d1.inp Run/random_seed=1 \
                                   Run/true_evaluation_stat_flag=1 \
                                   Vns/trajectory_log_flag=1 \
                                   Vns/res_flag=0

vd_vnsDock d1.inp > d1_job.log 2>&1

echo "$arm exit $?"
exit $?
