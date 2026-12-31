#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

export OB=obabel
$OB -ipdbqt p.pdbqt -omol2 -O p.mol2

# Check that it worked.
grep -c '^ATOM\|^HETATM' p.pdbqt     # 4429
ls -l p.mol2

exit $?
