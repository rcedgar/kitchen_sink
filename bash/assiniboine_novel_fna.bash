#!/bin/bash
# nt sequences of the protein-novel ambisense contigs (all rows of
# novel_contigs.tsv: novel + borderline). Header: >ROD_LABEL status=STATUS best_hmm=HMM
# Run from bash/.
set -euo pipefail
D=../assiniboine/novelty
awk -F'\t' '
	FNR == NR { if (FNR > 1) { st[$2] = $4; hmm[$2] = $6 }; next }
	/^>/ { split($0, w, " "); name = substr(w[1], 2); keep = (name in st)
		if (keep) print ">" name " status=" st[name] " best_hmm=" hmm[name]; next }
	keep { print }
' $D/novel_contigs.tsv $D/rod_contigs.fna > $D/novel_contigs.fna
grep -c '^>' $D/novel_contigs.fna
