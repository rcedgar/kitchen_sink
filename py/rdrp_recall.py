#!/usr/bin/env python3
"""Recall benchmark for RdRp_test.

Every sequence in RdRp_test/searchdb.fa is an RdRp, with its order as the
label suffix (e.g. BK013654.Timlovirales). Reports, per order, how many
searchdb sequences are found by the input HMMs alone (hmm_*) and by the
full kitchen_sink library (kind=target, and any kind).
"""

import argparse
import os

import ks_fasta
import ks_parse


def order_of(label):
    if "." in label:
        return label.split(".", 1)[1]
    return "?"


def main():
    p = argparse.ArgumentParser(description="RdRp recall per order")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--searchdb", required=True)
    args = p.parse_args()

    db_labels = []
    for label, seq in ks_fasta.read_fasta(args.searchdb):
        db_labels.append(label)

    libname = ks_parse.read_libname(args.output_dir)
    input_hmm_hits = set()
    domtbl = os.path.join(args.output_dir, "work", "library_db.domtbl")
    for row in ks_parse.read_domtbl(domtbl):
        if ks_parse.strip_libname(row["hmm"], libname).startswith("hmm_"):
            input_hmm_hits.add(row["target"])

    kind = {}
    f = open(os.path.join(args.output_dir, "kitchen_sink.tsv"))
    header = f.readline().rstrip("\n").split("\t")
    for line in f:
        values = line.rstrip("\n").split("\t")
        row = dict(zip(header, values))
        kind[row["label"]] = row["kind"]
    f.close()

    totals = {}
    for label in db_labels:
        o = order_of(label)
        if o not in totals:
            totals[o] = [0, 0, 0, 0]
        t = totals[o]
        t[0] += 1
        if label in input_hmm_hits:
            t[1] += 1
        if kind.get(label) == "target":
            t[2] += 1
        if label in kind:
            t[3] += 1

    print("%-18s %6s %12s %12s %12s" % ("order", "n", "input_hmms", "ks_target", "ks_any"))
    grand = [0, 0, 0, 0]
    for o in sorted(totals, key=lambda x: -totals[x][0]):
        t = totals[o]
        for i in range(4):
            grand[i] += t[i]
        print("%-18s %6d %5d %5.1f%% %5d %5.1f%% %5d %5.1f%%" % (
            o, t[0], t[1], 100.0 * t[1] / t[0], t[2], 100.0 * t[2] / t[0],
            t[3], 100.0 * t[3] / t[0]))
    t = grand
    print("%-18s %6d %5d %5.1f%% %5d %5.1f%% %5d %5.1f%%" % (
        "TOTAL", t[0], t[1], 100.0 * t[1] / t[0], t[2], 100.0 * t[2] / t[0],
        t[3], 100.0 * t[3] / t[0]))


if __name__ == "__main__":
    main()
