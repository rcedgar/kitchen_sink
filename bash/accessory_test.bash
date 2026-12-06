#!/bin/bash
# Accessory-domain sanity check on tyrosine kinases (shared kinase domain,
# different flanking domains) plus SH2-only proteins and unrelated negatives.
# Input: ../accessory_test/ (built by ../py/make_accessory_test.py from UniProt).
# Output: ../accessory_test_output/ (ks/, ks.log, score.txt)
set -euo pipefail

OUT=../accessory_test_output
rm -rf $OUT
mkdir -p $OUT

python3 ../py/kitchen_sink.py \
	--searchdb ../accessory_test/searchdb.fa \
	--seed-seqs ../accessory_test/seed_seqs.fa \
	--output-dir $OUT/ks \
	"$@" \
	> $OUT/ks.log 2>&1

python3 ../py/accessory_score.py --output-dir $OUT/ks \
	--truth ../accessory_test/truth.tsv > $OUT/score.txt
cat $OUT/score.txt
