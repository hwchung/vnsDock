#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

#export REDUCE_HET_DICT=/usr/local/reduce/dat/reduce_het_dict.txt
# Check if the reduce dictionary files exists.
# If not, the hydrogen will not be added correctly.
export REDUCE_HET_DICT=/usr/local/reduce_wwPDB_het_dict.txt

reduce -TRIM  -quiet -DB "$REDUCE_HET_DICT" p_std.pdb  > p_trim.pdb

reduce -BUILD -NUCLEAR -quiet -DB "$REDUCE_HET_DICT" p_trim.pdb > p_h.pdb

exit $?
