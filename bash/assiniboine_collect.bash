#!/bin/bash
# Collect key numbers from finished assiniboine runs into
# ../assiniboine/collected.tsv and ../assiniboine/collected.top.tsv. Run from bash/.
set -euo pipefail
dirs=""
for fam in obelisk ribozy mito ambi avsun pospi uncvir uncsat; do
	if [ -s ../assiniboine/${fam}_output/kitchen_sink.tsv ]; then
		dirs="$dirs ../assiniboine/${fam}_output"
	fi
done
python3 ../py/assiniboine_collect.py ../assiniboine/collected.tsv $dirs
column -t -s $'\t' ../assiniboine/collected.tsv
