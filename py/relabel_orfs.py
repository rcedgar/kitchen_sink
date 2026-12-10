#!/usr/bin/env python3
"""Make FASTA labels unique when several ORFs share a genome label.

The new label is the first word of the defline plus "_orfN" if the defline
contains a word orfN, otherwise plus "_N" where N counts copies of that label.
The rest of the defline is kept.

Usage: relabel_orfs.py IN.faa OUT.faa
"""

import re
import sys


def new_label(defline, counts):
    words = defline.split()
    label = words[0]
    orf = ""
    for word in words[1:]:
        if re.match(r"^orf[0-9]+$", word):
            orf = word
            break
    if label not in counts:
        counts[label] = 0
    counts[label] += 1
    if orf != "":
        return label + "_" + orf
    return label + "_" + str(counts[label])


def main():
    in_path = sys.argv[1]
    out_path = sys.argv[2]
    counts = {}
    seen = set()
    fin = open(in_path)
    fout = open(out_path, "w")
    for line in fin:
        if line.startswith(">"):
            defline = line[1:].strip()
            label = new_label(defline, counts)
            if label in seen:
                sys.stderr.write("ERROR: label %s is still not unique\n" % label)
                sys.exit(1)
            seen.add(label)
            rest = defline[len(defline.split()[0]):]
            fout.write(">" + label + rest + "\n")
        else:
            fout.write(line)
    fout.close()
    fin.close()


if __name__ == "__main__":
    main()
