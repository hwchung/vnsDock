#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

python3 ../set_keys.py d1.inp Run/random_seed=1 Run/max_evaluation_limit=5000000 \
                          Run/true_evaluation_stat_flag=1 Vns/trajectory_log_flag=1

echo "Result = $?"
exit $?
