#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

vd_make_grid_parameter_optimal -il l.pdbqt -ir p.pdbqt -ogpf grid.gpf -fm 4

#Check that it worked.
cat grid.gpf | head -8

exit $?
