#!/bin/bash
# Negative control: RdRp_test with a reversed and a shuffled decoy of every
# searchdb sequence added. Counts decoys reported by kitchen_sink.
# Output: ../RdRp_decoy_output/ (searchdb_decoys.fa, ks/, decoy_summary.txt)
set -euo pipefail

OUT=../RdRp_decoy_output
rm -rf $OUT
mkdir -p $OUT
python3 ../py/make_decoys.py ../RdRp_test/searchdb.fa $OUT/searchdb_decoys.fa

python3 ../py/kitchen_sink.py \
	--searchdb $OUT/searchdb_decoys.fa \
	--seed-seqs ../RdRp_test/seed_seqs.fa \
	--msas ../RdRp_test/msas \
	--hmms ../RdRp_test/hmms \
	--output-dir $OUT/ks \
	> $OUT/ks.log 2>&1

S=$OUT/decoy_summary.txt
echo "Reported sequences by type (true=RdRp, rev_/shuf_=decoy), kind and support" > $S
awk -F'\t' 'NR>1 {
	t = "true"
	if ($1 ~ /^rev_/) t = "rev"
	if ($1 ~ /^shuf_/) t = "shuf"
	print t "\t" $4 "\t" $5 }' $OUT/ks/kitchen_sink.tsv | sort | uniq -c >> $S
echo "" >> $S
echo "Decoys by origin class:" >> $S
awk -F'\t' 'NR>1 && $1 ~ /^(rev|shuf)_/ { o = $2; sub(/[0-9]+$/, "", o); print o }' \
	$OUT/ks/kitchen_sink.tsv | sort | uniq -c >> $S
echo "" >> $S
echo "Decoy E-values (best HMM), lowest 20:" >> $S
awk -F'\t' 'NR>1 && $1 ~ /^(rev|shuf)_/ { print $6 "\t" $1 "\t" $2 "\t" $3 "\t" $5 }' \
	$OUT/ks/kitchen_sink.tsv | sort -g | awk 'NR <= 20' >> $S
cat $S
