#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

ls ../run_check/out_d1/
grep -c '#RES done' ../run_check/log_d1/*.log        # 1
python3 ../report_run.py ../run_check

echo "Result = $?"
exit $?
