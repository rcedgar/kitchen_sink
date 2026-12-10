#!/usr/bin/env python3
"""Inputs for the novelty check of ambisense ROD contigs.

Writes:
  OUT_DIR/rod_orfs.faa       ORFs (>= MIN_LEN aa) of the ambisense contigs, from the
                             search database (ORF label CONTIG_orfN)
  OUT_DIR/rod_contigs.fna    nt sequences of the ambisense contigs (from HIT_CONTIGS.fna)
  OUT_DIR/trusted.faa        trusted proteins of all families (work/input/trusted.faa),
                             label prefixed FAMILY| so families stay distinguishable
  OUT_DIR/orf_counts.tsv     contig, n_orfs (all), n_orfs (>= MIN_LEN)

Usage: assiniboine_novelty_inputs.py AMBI.tsv HIT_CONTIGS.fna SEARCHDB.faa MIN_LEN OUT_DIR
                                     FAMILY_OUTPUT_DIR ...
"""

import json
import os
import re
import sys

import ks_fasta


def contig_of_rod(name):
    i = name.find("_circle_")
    if i >= 0:
        return name[:i]
    return name


def main():
    ambi_path = sys.argv[1]
    fna_path = sys.argv[2]
    db_path = sys.argv[3]
    min_len = int(sys.argv[4])
    out = sys.argv[5]
    out_dirs = sys.argv[6:]

    contigs = set()
    f = open(ambi_path)
    f.readline()
    for line in f:
        contigs.add(contig_of_rod(line.split("\t")[0]))
    f.close()
    sys.stderr.write("%d ambisense contigs\n" % len(contigs))

    # nt contigs
    keep = False
    n_nt = 0
    fout = open(os.path.join(out, "rod_contigs.fna"), "w")
    for line in open(fna_path):
        if line.startswith(">"):
            keep = contig_of_rod(line[1:].split()[0]) in contigs
            if keep:
                n_nt += 1
        if keep:
            fout.write(line)
    fout.close()
    sys.stderr.write("%d contigs written to rod_contigs.fna\n" % n_nt)

    # ORFs: one pass over the search database, streaming records
    n_all = {}
    n_long = {}
    for c in contigs:
        n_all[c] = 0
        n_long[c] = 0
    fout = open(os.path.join(out, "rod_orfs.faa"), "w")
    label = None
    seq_parts = []

    def flush():
        if label is None:
            return
        m = re.match(r"^(.+)_orf\d+$", label)
        if m is None or m.group(1) not in contigs:
            return
        c = m.group(1)
        seq = "".join(seq_parts)
        n_all[c] += 1
        if len(seq) >= min_len:
            n_long[c] += 1
            fout.write(">" + label + "\n" + seq + "\n")

    for line in open(db_path):
        if line.startswith(">"):
            flush()
            label = line[1:].split()[0]
            seq_parts = []
        else:
            seq_parts.append(line.strip())
    flush()
    fout.close()
    total_long = 0
    no_orf = 0
    f = open(os.path.join(out, "orf_counts.tsv"), "w")
    f.write("contig\tn_orfs\tn_orfs_min_len\n")
    for c in sorted(contigs):
        f.write("%s\t%d\t%d\n" % (c, n_all[c], n_long[c]))
        total_long += n_long[c]
        if n_long[c] == 0:
            no_orf += 1
    f.close()
    sys.stderr.write("%d ORFs >= %d aa; %d contigs have none\n" % (total_long, min_len, no_orf))

    # trusted proteins
    fout = open(os.path.join(out, "trusted.faa"), "w")
    n = 0
    for out_dir in out_dirs:
        state = json.load(open(os.path.join(out_dir, "work", "state.json")))
        family = state["libname"].rstrip("_")
        for lab, seq in ks_fasta.read_fasta(os.path.join(out_dir, "work", "input",
                                                         "trusted.faa")):
            fout.write(">" + family + "|" + lab + "\n" + seq + "\n")
            n += 1
    fout.close()
    sys.stderr.write("%d trusted proteins\n" % n)


if __name__ == "__main__":
    main()
