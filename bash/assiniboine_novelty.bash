#!/bin/bash
# Novelty check for the ambisense ROD contigs found by bash/assiniboine_rbz.bash.
# A contig is known if one of its ORFs (>= 50 aa) matches a trusted protein at
# >= 90% identity over >= 90% of the ROD ORF (DIAMOND --sensitive), or the
# contig matches a known genome at >= 90% identity (circuclust circular
# alignment). Output in ../assiniboine/novelty. Run from bash/.
set -euo pipefail

SEARCHDB=~/rce_assiniboine/big_output/ROD_v1.1_all_reorf_fixed_labels.faa
GENOMES=~/rce_assiniboine/vle_genbank_plus_lit_pctid90
CIRCUCLUST=/watson/rnalab/robedgar/src/circuclust/bin/circuclust
R=../assiniboine/rbz
D=../assiniboine/novelty
MIN_LEN=50
mkdir -p $D

dirs=""
for fam in obelisk ribozy mito ambi avsun pospi uncvir uncsat; do
	dirs="$dirs ../assiniboine/${fam}_output"
done

python3 ../py/assiniboine_novelty_inputs.py $R/new_hit_contigs_ambisense.tsv \
	$R/new_hit_contigs.fna $SEARCHDB $MIN_LEN $D $dirs

# Protein level
diamond makedb --in $D/trusted.faa --db $D/trusted --threads 64 --quiet
diamond blastp --query $D/rod_orfs.faa --db $D/trusted --sensitive \
	--id 90 --query-cover 90 --max-target-seqs 5 \
	--outfmt 6 qseqid sseqid pident length qlen slen qcovhsp evalue \
	--threads 64 --out $D/diamond.tsv --quiet

# Nucleotide level, circular alignment to known genomes.
# circuclust -align is single-threaded, so split the contigs into chunks and
# run one circuclust per chunk in parallel.
CHUNKS=64
cat $GENOMES/*_genomes.pctid90.fna > $D/known_genomes.fna
rm -rf $D/cc_chunks
mkdir -p $D/cc_chunks
awk -v n=$CHUNKS -v d=$D/cc_chunks '/^>/{k++} {print > (d "/chunk" (k % n) ".fna")}' $D/rod_contigs.fna
for i in $(seq 0 $((CHUNKS - 1))); do
	$CIRCUCLUST -align $D/cc_chunks/chunk$i.fna -db $D/known_genomes.fna \
		-tsvout $D/cc_chunks/chunk$i.tsv > $D/cc_chunks/chunk$i.log 2>&1 &
done
wait
cat $D/cc_chunks/chunk*.tsv > $D/circuclust.tsv

python3 ../py/assiniboine_novelty_summary.py $D/orf_counts.tsv $D/diamond.tsv \
	$D/circuclust.tsv $R/rbz.contigs.tsv $D/novelty

column -t -s $'\t' $D/novelty.family.tsv
