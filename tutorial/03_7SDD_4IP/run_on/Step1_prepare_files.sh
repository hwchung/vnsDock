#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

cp ../prepared/{d1.inp,p.pdbqt,p.mol2,grid.gpf,reservoir.mol2,l.mol2} .
cp ../prepared/{l_rdkit_1_single.pdbqt,l_rdkit_1_single.mol2} .


echo "Result = $?"
exit $?
