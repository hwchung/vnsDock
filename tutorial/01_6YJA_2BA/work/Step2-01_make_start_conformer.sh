#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

OB=obabel
python3 ../make_start_conformer.py --ligand 6YJA_2BA_ligand.sdf \
  --start 6YJA_2BA_ligand_start_conf.sdf --obabel "$OB"

exit $?
