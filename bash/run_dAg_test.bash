#!/bin/bash
# Run the full kitchen_sink pipeline on ../dAg_test, output to ../dAg_test_output.
# Run from the bash/ directory.
set -euo pipefail

rm -rf ../dAg_test_output

python3 ../py/kitchen_sink.py \
	--searchdb ../dAg_test/searchdb.fa \
	--seed-seqs ../dAg_test/seed_seqs.fa \
	--msas ../dAg_test/msas \
	--hmms ../dAg_test/hmms \
	--libname dAg_ \
	--output-dir ../dAg_test_output \
	"$@"

python3 ../py/ks_check.py --output-dir ../dAg_test_output --baseline ../dAg_test/baseline_counts.tsv
