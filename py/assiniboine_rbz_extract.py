#!/usr/bin/env python3
"""List the new (non-trusted) searchdb hits of finished kitchen_sink runs and
extract the ROD nucleotide contigs they come from.

ORF label  e.g. DRR000346_804025_orf1          -> contig DRR000346_804025
ROD label  e.g. DRR000346_804025_circle_804025 -> contig DRR000346_804025

Usage: assiniboine_rbz_extract.py ROD.fa OUT_HITS.tsv OUT_CONTIGS.fna FAMILY_OUTPUT_DIR ...

OUT_HITS.tsv has one row per (family, ORF): family, orf, contig, hmm, kind, evalue.
"""

import json
import os
import re
import sys


def contig_of_orf(label):
    m = re.match(r"^(.+)_orf\d+$", label)
    if m is None:
        return None
    return m.group(1)


def main():
    rod_path = sys.argv[1]
    hits_path = sys.argv[2]
    fna_path = sys.argv[3]
    out_dirs = sys.argv[4:]

    contigs = set()
    n_hits = 0
    f = open(hits_path, "w")
    f.write("family\torf\tcontig\thmm\tkind\tevalue\n")
    for out_dir in out_dirs:
        state = json.load(open(os.path.join(out_dir, "work", "state.json")))
        family = state["libname"].rstrip("_")
        trusted = state["trusted_origin"]
        tsv = open(os.path.join(out_dir, "kitchen_sink.tsv"))
        header = tsv.readline().rstrip("\n").split("\t")
        for line in tsv:
            fields = line.rstrip("\n").split("\t")
            row = {}
            for i in range(len(header)):
                row[header[i]] = fields[i]
            label = row["label"]
            if label in trusted:
                continue
            contig = contig_of_orf(label)
            if contig is None:
                sys.stderr.write("ERROR: ORF label without _orfN: %s\n" % label)
                sys.exit(1)
            contigs.add(contig)
            f.write("%s\t%s\t%s\t%s\t%s\t%s\n" % (family, label, contig, row["hmm"],
                                                 row["kind"], row["evalue"]))
            n_hits += 1
        tsv.close()
    f.close()
    sys.stderr.write("%d new hits, %d contigs\n" % (n_hits, len(contigs)))

    found = set()
    keep = False
    out = open(fna_path, "w")
    for line in open(rod_path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            i = name.find("_circle_")
            if i >= 0:
                contig = name[:i]
            else:
                contig = name
            keep = contig in contigs
            if keep:
                if contig in found:
                    sys.stderr.write("ERROR: duplicate ROD contig %s\n" % contig)
                    sys.exit(1)
                found.add(contig)
        if keep:
            out.write(line)
    out.close()
    sys.stderr.write("%d / %d contigs found in %s\n" % (len(found), len(contigs), rod_path))
    missing = sorted(contigs - found)
    for name in missing[:10]:
        sys.stderr.write("missing " + name + "\n")
    if len(missing) > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
