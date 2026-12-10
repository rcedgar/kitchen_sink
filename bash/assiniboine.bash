#!/bin/bash
# Run kitchen_sink on 8 assiniboine families against ROD_v1.1.
# Families run concurrently; output in ../assiniboine/FAMILY_output,
# stderr/stdout in ../assiniboine/FAMILY.stderr. Run from the bash/ directory.
#
# Usage: bash assiniboine.bash [FAMILY ...]   (default: all 8 families)
# Giving families reruns only those, leaving other runs untouched.
# RESUME=1 bash assiniboine.bash FAMILY ...   continues interrupted runs with
# kitchen_sink --resume, keeping inputs and finished phases.
set -euo pipefail

SEEDS_DIR=~/rce_assiniboine/vle_genbank_plus_lit_pctid90
HMMS_SRC=~/rce_assiniboine/hmms
SEARCHDB=~/rce_assiniboine/big_output/ROD_v1.1_all_reorf_fixed_labels.faa
OUT=../assiniboine

ALL_FAMILIES="obelisk ribozy mito ambi avsun pospi uncvir uncsat"
if [ $# -gt 0 ]; then
	FAMILIES="$*"
else
	FAMILIES=$ALL_FAMILIES
fi

# Families run concurrently, 128 threads in total. jackhmmer runs threads/4
# jobs at a time, so families with the most singletons get the most threads.
threads_for() {
	case $1 in
		ribozy) echo 40 ;;
		obelisk|mito) echo 24 ;;
		ambi) echo 16 ;;
		*) echo 6 ;;
	esac
}

# Per-family input directory, so that each run sees only its own files.
setup_family() {
	fam=$1
	d=$OUT/inputs/$fam
	rm -rf $d
	mkdir -p $d

	# Seed files have several ORFs per genome under one label; make labels unique.
	python3 ../py/relabel_orfs.py $SEEDS_DIR/$fam.combined_orfs.pctid90.faa $d/seeds.faa

	case $fam in
		obelisk)
			mkdir -p $d/msas $d/hmms
			# Source MSA starts with a stray 'z' before the first '>'.
			sed '1s/^z>/>/' $HMMS_SRC/Oblin1_v250407.fa > $d/msas/Oblin1_v250407.fa
			cp $HMMS_SRC/Oblin1_v250407.hmm $d/hmms/
			cp $HMMS_SRC/Oblin2_v221107.hmm $d/hmms/
			;;
		ribozy)
			mkdir -p $d/msas $d/hmms
			cp $HMMS_SRC/dAg_v210114.fa $d/msas/
			cp $HMMS_SRC/dAg_hmms_v1-2026-12-02.hmm $d/hmms/
			;;
		ambi)
			mkdir -p $d/msas $d/hmms
			cp $HMMS_SRC/AmRdRp_chong.fa $d/msas/
			cp $HMMS_SRC/AmRdRp_chong.hmm $d/hmms/
			;;
	esac
}

run_family() {
	fam=$1
	threads=$(threads_for $fam)
	opts=""
	if [ -d $OUT/inputs/$fam/msas ]; then
		opts="--msas $OUT/inputs/$fam/msas --hmms $OUT/inputs/$fam/hmms"
	fi
	# Too many singletons in obelisk for jackhmmer within a day.
	if [ $fam = obelisk ]; then
		opts="$opts --no-jack"
	fi
	if [ $RESUME = 1 ]; then
		opts="$opts --resume"
	else
		rm -rf $OUT/${fam}_output $OUT/$fam.stderr
	fi
	status=0
	python3 ../py/kitchen_sink.py \
		--searchdb $SEARCHDB \
		--seed-seqs $OUT/inputs/$fam/seeds.faa \
		$opts \
		--libname ${fam}_ \
		--threads $threads \
		--output-dir $OUT/${fam}_output \
		>> $OUT/$fam.stderr 2>&1 || status=$?
	echo "$(date '+%F %T') $fam finished, exit status $status" >> $OUT/status.txt
}

RESUME=${RESUME:-0}
mkdir -p $OUT/inputs
if [ $RESUME = 0 ]; then
	for fam in $FAMILIES; do
		setup_family $fam
	done
fi

# Dependency test once, so concurrent runs do not race on dependency_test_output/.
# Skipped when rerunning selected families, since other runs may be reading it.
if [ "$FAMILIES" = "$ALL_FAMILIES" ]; then
	rm -f $OUT/status.txt
	python3 ../py/kitchen_sink.py --recheck-deps
fi

for fam in $FAMILIES; do
	run_family $fam &
done
wait
