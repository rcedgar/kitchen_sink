#!/bin/bash
# Histogram of best protein-hit identity for protein-novel ambisense contigs.
# Needs outputs of assiniboine_novelty.bash (protein part) and
# assiniboine_novelty_diamond_all.bash. Run from bash/.
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate std
D=../assiniboine/novelty
python ../py/assiniboine_novelty_hist.py $D/orf_counts.tsv $D/diamond.tsv $D/diamond_all.tsv \
	$D/protein_novel_identity_hist
