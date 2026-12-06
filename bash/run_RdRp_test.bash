#!/bin/bash
# Run the full kitchen_sink pipeline on ../RdRp_test, output to ../RdRp_test_output.
# Run from the bash/ directory.
set -euo pipefail

rm -rf ../RdRp_test_output

python3 ../py/kitchen_sink.py \
	--searchdb ../RdRp_test/searchdb.fa \
	--seed-seqs ../RdRp_test/seed_seqs.fa \
	--msas ../RdRp_test/msas \
	--hmms ../RdRp_test/hmms \
	--libname RdRp_ \
	--output-dir ../RdRp_test_output \
	"$@"

python3 ../py/ks_check.py --output-dir ../RdRp_test_output --baseline ../RdRp_test/baseline_counts.tsv
