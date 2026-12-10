#!/bin/bash
# Run kitchen_sink on 8 assiniboine families against ROD_v1.1.
# All 8 families run concurrently; output in ../assiniboine/FAMILY_output,
# stderr/stdout in ../assiniboine/FAMILY.stderr. Run from the bash/ directory.
set -euo pipefail

SEEDS_DIR=~/rce_assiniboine/vle_genbank_plus_lit_pctid90
HMMS_SRC=~/rce_assiniboine/hmms
SEARCHDB=~/rce_assiniboine/big_output/ROD_v1.1_all_reorf_fixed_labels.faa
OUT=../assiniboine

# Per-family copies of the input MSAs and HMMs, so that each run sees only its own files.
mkdir -p $OUT/inputs
for fam in obelisk ribozy ambi; do
	rm -rf $OUT/inputs/$fam
	mkdir -p $OUT/inputs/$fam/msas $OUT/inputs/$fam/hmms
done
cp $HMMS_SRC/Oblin1_v250407.fa                 $OUT/inputs/obelisk/msas/
cp $HMMS_SRC/Oblin1_v250407.hmm                $OUT/inputs/obelisk/hmms/
cp $HMMS_SRC/Oblin2_v221107.hmm                $OUT/inputs/obelisk/hmms/
cp $HMMS_SRC/dAg_v210114.fa                    $OUT/inputs/ribozy/msas/
cp $HMMS_SRC/dAg_hmms_v1-2026-12-02.hmm        $OUT/inputs/ribozy/hmms/
cp $HMMS_SRC/AmRdRp_chong.fa                   $OUT/inputs/ambi/msas/
cp $HMMS_SRC/AmRdRp_chong.hmm                  $OUT/inputs/ambi/hmms/

# Seed files have several ORFs per genome under one label; make labels unique.
for fam in obelisk ribozy mito ambi avsun pospi uncvir uncsat; do
	mkdir -p $OUT/inputs/$fam
	python3 ../py/relabel_orfs.py $SEEDS_DIR/$fam.combined_orfs.pctid90.faa $OUT/inputs/$fam/seeds.faa
done

# Dependency test once, so concurrent runs do not race on dependency_test_output/.
python3 ../py/kitchen_sink.py --recheck-deps

# hmmsearch/jackhmmer use at most 32 CPUs, so run families concurrently.
# Large families 24 threads each (96), small families 8 each (32), total 128.
run_family() {
	fam=$1
	threads=$2
	opts=""
	if [ -d $OUT/inputs/$fam/msas ]; then
		opts="--msas $OUT/inputs/$fam/msas --hmms $OUT/inputs/$fam/hmms"
	fi
	rm -rf $OUT/${fam}_output
	status=0
	python3 ../py/kitchen_sink.py \
		--searchdb $SEARCHDB \
		--seed-seqs $OUT/inputs/$fam/seeds.faa \
		$opts \
		--libname ${fam}_ \
		--threads $threads \
		--output-dir $OUT/${fam}_output \
		> $OUT/$fam.stderr 2>&1 || status=$?
	echo "$(date '+%F %T') $fam finished, exit status $status" >> $OUT/status.txt
}

rm -f $OUT/status.txt
for fam in obelisk ribozy mito ambi; do
	run_family $fam 24 &
done
for fam in avsun pospi uncvir uncsat; do
	run_family $fam 8 &
done
wait
