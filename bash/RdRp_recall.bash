#!/bin/bash
# Recall per viral order on RdRp_test (all searchdb sequences are RdRps).
# Run after run_RdRp_test.bash. Output: ../RdRp_test_output/recall.txt
set -euo pipefail
python3 ../py/rdrp_recall.py --output-dir ../RdRp_test_output \
	--searchdb ../RdRp_test/searchdb.fa > ../RdRp_test_output/recall.txt
cat ../RdRp_test_output/recall.txt
