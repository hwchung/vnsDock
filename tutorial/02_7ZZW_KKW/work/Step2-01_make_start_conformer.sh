#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

OB=obabel
python3 ../make_start_conformer.py --ligand 7ZZW_KKW_ligand.sdf \
  --start 7ZZW_KKW_ligand_start_conf.sdf --obabel "$OB"

exit $?
