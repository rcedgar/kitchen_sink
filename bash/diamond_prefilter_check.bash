#!/bin/bash
# How many kept jackhmmer HMMs would the DIAMOND --very-sensitive prefilter lose?
# Uses jackhmmer results from the stopped assiniboine runs (avsun, pospi, uncvir).
# Output in ../assiniboine/diamond_check. Run from the bash/ directory.
set -euo pipefail

SEARCHDB=~/rce_assiniboine/big_output/ROD_v1.1_all_reorf_fixed_labels.faa
D=../assiniboine/diamond_check
mkdir -p $D

if [ ! -s $D/searchdb.dmnd ]; then
	/usr/bin/time -v diamond makedb --in $SEARCHDB --db $D/searchdb --threads 32 --quiet 2> $D/makedb.time
fi

rm -f $D/queries.faa
for fam in avsun pospi uncvir; do
	cat ../assiniboine/${fam}_output/work/jack/jack_seeds.faa >> $D/queries.faa
done

/usr/bin/time -v diamond blastp --query $D/queries.faa --db $D/searchdb --very-sensitive \
	--evalue 1e-2 --max-target-seqs 5 --outfmt 6 qseqid sseqid evalue bitscore \
	--threads 32 --out $D/diamond.tsv --quiet 2> $D/blastp.time

python3 ../py/diamond_prefilter_check.py $D/diamond.tsv \
	../assiniboine/avsun_output ../assiniboine/pospi_output ../assiniboine/uncvir_output \
	> $D/summary.tsv
cat $D/summary.tsv
grep -h "Elapsed" $D/makedb.time $D/blastp.time
