#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

for f in p.pdbqt p.mol2; do
  cmp -s $f ../prepared/$f && echo "$f identical to the record" || echo "$f DIFFERS"
done

exit $?
