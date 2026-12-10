#!/bin/bash
# TSV of protein-novel ambisense ROD contigs (novel / borderline) with best
# kitchen_sink HMM, best DIAMOND hit and ribozymes. Run from bash/.
set -euo pipefail
python3 ../py/assiniboine_novel_table.py ../assiniboine/rbz ../assiniboine/novelty \
	../assiniboine/novelty/novel_contigs
column -t -s $'\t' ../assiniboine/novelty/novel_contigs.family.tsv
