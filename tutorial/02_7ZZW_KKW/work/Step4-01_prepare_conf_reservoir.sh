#!/bin/bash
# This file was written by HW Chung (hwchung@kist.re.kr)

# THis bash script should be called in the directory that already holds
# `l_rdkit_1_single.mol2` and `l_rdkit_1_single.pdbqt`.
#

if [ ! -e l_rdkit_1_single.mol2 ]; then
  echo "l_rdkit_1_single.mol2" file does not exist
  exit 2
fi
if [ ! -e l_rdkit_1_single.pdbqt ]; then
  echo "l_rdkit_1_single.pdbqt" file does not exist
  exit 2
fi

# Below will call two programs:
# 1) vd_conf_sample_ligand
# vd_conf_sample_ligand -i l_rdkit_1_single.mol2 -o confs.mol2 \
#                      -cn 300 -gn 0 -ct 1 -rp 1 -ewin 50 -v 0
# 2) vd_make_conformer_reservoir
# vd_make_conformer_reservoir -il l_rdkit_1_single.mol2 -ip l_rdkit_1_single.pdbqt \
#                            -i confs.mol2 -o reservoir.mol2 -n 10 -ewin 10 -sym 1 -mode 1 \
#                            -ot reservoir_select.tsv -od reservoir_dist.tsv \
#                            -os reservoir_strain.tsv -oe reservoir_energy.tsv

vd_prepare_reservoir.sh -b /usr/local/vnsdock/bin -g auto -f
# -f option let vd_conf_sample_ligand run if confs.mol2 already exists

#vd_conf_sample_ligand -i l_rdkit_1_single.mol2 -o confs.mol2 \
#                      -cn 300 -gn 0 -ct 1 -rp 1 -ewin 50 -v 0
#vd_conf_sample_ligand -i l_rdkit_1_single.mol2 -o confs.mol2 \
#                      -cn 30 -gn 0 -ct 1 -rp 1 -ewin 80 -v 0

#vd_make_conformer_reservoir -il l_rdkit_1_single.mol2 -ip l_rdkit_1_single.pdbqt \
#                            -i confs.mol2 -o reservoir.mol2 -n 10 -ewin 10 -sym 1 -mode 1 \
#                            -ot reservoir_select.tsv -od reservoir_dist.tsv \
#                            -os reservoir_strain.tsv -oe reservoir_energy.tsv


exit $?
