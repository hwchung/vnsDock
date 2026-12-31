#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

vd_make_dock_input -o   d1.inp \
                   -n   d1 \
                   -l   l_rdkit_1_single.pdbqt \
                   -m   l_rdkit_1_single.mol2 \
                   -r   p.pdbqt \
                   -rm  p.mol2 \
                   -gpf grid.gpf \
                   -me  5000000 \
                   -fm  4

echo "Result = $?"
exit $?
