#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

# models, the docking ligand included
grep -c '@<TRIPOS>MOLECULE' reservoir.mol2     

# the pool it chose from
grep -c '@<TRIPOS>MOLECULE' confs.mol2         

cat reservoir_strain.tsv
head -12 reservoir_select.tsv

echo "Result = $?"
exit $?
