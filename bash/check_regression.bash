#!/bin/bash
# Regression checks on an existing output directory.
# Usage: ./check_regression.bash RdRp|dAg [--update]
set -euo pipefail
T=$1
shift
python3 ../py/ks_check.py --output-dir ../${T}_test_output --baseline ../${T}_test/baseline_counts.tsv "$@"
