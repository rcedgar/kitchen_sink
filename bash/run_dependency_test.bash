#!/bin/bash
# Run every external command line once on ../dependency_test.
# Output goes to ../dependency_test_output. Run from the bash/ directory.
set -euo pipefail
python3 ../py/ks_deps.py --recheck "$@"
