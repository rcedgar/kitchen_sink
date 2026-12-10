#!/bin/bash
# Run every external command line once on ../dependency_test.
# Intermediate files go to a temp dir; versions and OK go to ../dependency_test_output. Run from the bash/ directory.
set -euo pipefail
python3 ../py/ks_deps.py --recheck "$@"
