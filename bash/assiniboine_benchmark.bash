#!/bin/bash
# Time one hmmsearch (32 CPUs) against the full ROD_v1.1 searchdb, to estimate
# the cost of each full-database search in ../assiniboine runs. Run from bash/.
set -euo pipefail
mkdir -p ../assiniboine
/usr/bin/time -v hmmsearch --cpu 32 -Z 30121000 -E 1 --domE 1 --noali \
	--domtblout ../assiniboine/benchmark.domtbl \
	~/rce_assiniboine/hmms/AmRdRp_chong.hmm \
	~/rce_assiniboine/big_output/ROD_v1.1_all_reorf_fixed_labels.faa \
	> /dev/null 2> ../assiniboine/benchmark.txt
