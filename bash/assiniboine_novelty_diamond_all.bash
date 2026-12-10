#!/bin/bash
# DIAMOND --sensitive of all ORFs (>= 50 aa) of the ambisense ROD contigs against
# the trusted proteins, without identity/coverage filters, so the best protein
# identity of every contig is known (for histograms of novel contigs).
# Needs ../assiniboine/novelty/rod_orfs.faa and trusted.dmnd from
# bash/assiniboine_novelty.bash. Output ../assiniboine/novelty/diamond_all.tsv.
# Run from bash/.
set -euo pipefail
D=../assiniboine/novelty
/usr/bin/time -v diamond blastp --query $D/rod_orfs.faa --db $D/trusted --sensitive \
	--max-target-seqs 5 \
	--outfmt 6 qseqid sseqid pident length qlen slen qcovhsp evalue bitscore \
	--threads 64 --out $D/diamond_all.tsv --quiet 2> $D/diamond_all.time
wc -l $D/diamond_all.tsv
grep Elapsed $D/diamond_all.time
