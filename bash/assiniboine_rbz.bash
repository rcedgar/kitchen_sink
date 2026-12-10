#!/bin/bash
# Ribozymes on the ROD contigs of the new (non-trusted) kitchen_sink hits from
# the 8 assiniboine runs: extract nt contigs, cmsearch with the small ribozyme
# CM library, find ambisense pairs (ribozyme hits on both strands), and join
# back to families and HMMs. Output in ../assiniboine/rbz. Run from bash/.
set -euo pipefail

ROD=~/assiniboine/rod/ROD_v1.1.fa
CM=~/rce_assiniboine/data/small-2026-11-06.cm
CMSEARCH=~/rce_assiniboine/bin/cmsearch
AMBI=~/rce_assiniboine/py/dv_find_ambisense_rbzs.py
D=../assiniboine/rbz
mkdir -p $D

dirs=""
for fam in obelisk ribozy mito ambi avsun pospi uncvir uncsat; do
	dirs="$dirs ../assiniboine/${fam}_output"
done

python3 ../py/assiniboine_rbz_extract.py $ROD $D/new_hits.tsv $D/new_hit_contigs.fna $dirs

$CMSEARCH --cpu 64 -o /dev/null --tblout $D/new_hit_contigs_cmsearch.tbl \
	$CM $D/new_hit_contigs.fna

# dv_find_ambisense_rbzs.py reads cmscan tblout (model first, sequence third);
# cmsearch tblout has these swapped, so swap columns 1<->3 and 2<->4.
awk 'BEGIN{OFS=" "} /^#/{print; next} {t=$1; $1=$3; $3=t; t=$2; $2=$4; $4=t; print}' \
	$D/new_hit_contigs_cmsearch.tbl > $D/new_hit_contigs_cmscan_format.tbl

python3 $AMBI $D/new_hit_contigs_cmscan_format.tbl $D/new_hit_contigs_ambisense.tsv

python3 ../py/assiniboine_rbz_summary.py $D/new_hits.tsv $D/new_hit_contigs_cmsearch.tbl \
	$D/new_hit_contigs_ambisense.tsv $D/rbz

column -t -s $'\t' $D/rbz.family.tsv
