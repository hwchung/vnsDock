#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

python3 ../report_run.py ../run_on ../run_off --all

echo "Result = $?"
exit $?
