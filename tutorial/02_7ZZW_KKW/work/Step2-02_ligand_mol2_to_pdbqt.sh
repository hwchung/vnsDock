#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

vd_mol2_to_pdbqt -i l.mol2                 -o l.pdbqt                 -fx qpnshm
vd_mol2_to_pdbqt -i l_rdkit_1_single.mol2  -o l_rdkit_1_single.pdbqt  -fx qpnshm

exit $?
