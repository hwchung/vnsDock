#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

grep -m1 '#reservoir' prep_inp.log                      # if you redirected the output
grep -n 'res_flag\|res_file\|res_segments' d1.inp
grep -n 'dimension_size' d1.inp
grep -n 'gen_gridmap_for_autodock4' d1.inp
diff d1.inp ../prepared/d1.inp && echo "identical to the record"

echo "Result = $?"
exit $?
