#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

for f in p_std.pdb p_trim.pdb p_h.pdb; do
  printf '%-12s %s\n' "$f" "$(grep -c '^ATOM\|^HETATM' $f)"
done

exit $?
