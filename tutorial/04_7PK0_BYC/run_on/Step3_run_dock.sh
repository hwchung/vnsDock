#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

vd_vnsDock d1.inp > d1_job.log 2>&1

echo "Result = $?"
exit $?
