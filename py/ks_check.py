#!/usr/bin/env python3
"""Regression checks on a kitchen_sink output directory.

1. Every trusted label is in kitchen_sink.tsv.
2. Every searchdb sequence hit by an input --hmms model is in the TSV.
3. Labels in kitchen_sink.faa and kitchen_sink.tsv are the same.
4. Counts per origin class and kind are compared with a baseline file.

Exit status is 1 if checks 1-3 fail, 2 if only the counts differ.
"""

import argparse
import os
import sys

import ks_fasta
import ks_parse


def origin_class(origin, libname=""):
    """roundN -> round, mcl12 -> mcl, msa_X -> msa_, hmm_X -> hmm_, etc."""
    origin = ks_parse.strip_libname(origin, libname)
    if origin.startswith("msa_"):
        return "msa_"
    if origin.startswith("hmm_"):
        return "hmm_"
    if origin == "round0":
        return "round0"
    for prefix in ["round", "mcl", "jack", "acc"]:
        if origin.startswith(prefix) and origin[len(prefix):].isdigit():
            return prefix
    return origin


def read_tsv(path):
    rows = []
    f = open(path)
    header = f.readline().rstrip("\n").split("\t")
    for line in f:
        values = line.rstrip("\n").split("\t")
        row = {}
        for i in range(len(header)):
            row[header[i]] = values[i]
        rows.append(row)
    f.close()
    return rows


def read_counts(path):
    counts = {}
    for line in open(path):
        fields = line.rstrip("\n").split("\t")
        if len(fields) == 2 and fields[0] != "key":
            counts[fields[0]] = int(fields[1])
    return counts


def main():
    p = argparse.ArgumentParser(description="kitchen_sink regression checks")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--baseline", required=True, help="baseline counts TSV")
    p.add_argument("--update", action="store_true", help="rewrite the baseline")
    args = p.parse_args()
    out = args.output_dir
    libname = ks_parse.read_libname(out)

    rows = read_tsv(os.path.join(out, "kitchen_sink.tsv"))
    tsv_labels = set()
    for row in rows:
        tsv_labels.add(row["label"])
    failed = False

    # 1. trusted sequences
    trusted = ks_fasta.read_fasta(os.path.join(out, "work", "input", "trusted.faa"))
    missing = []
    for label, seq in trusted:
        if label not in tsv_labels:
            missing.append(label)
    print("check 1: %d trusted, %d missing from TSV" % (len(trusted), len(missing)))
    if len(missing) > 0:
        failed = True

    # 2. input HMM hits are kept
    input_hits = set()
    for row in ks_parse.read_domtbl(os.path.join(out, "work", "library_db.domtbl")):
        if ks_parse.strip_libname(row["hmm"], libname).startswith("hmm_"):
            input_hits.add(row["target"])
    missing = 0
    for label in input_hits:
        if label not in tsv_labels:
            missing += 1
    print("check 2: %d searchdb hits from input HMMs, %d missing from TSV"
          % (len(input_hits), missing))
    if missing > 0:
        failed = True

    # 3. FASTA and TSV agree
    faa_labels = set()
    for label, seq in ks_fasta.read_fasta(os.path.join(out, "kitchen_sink.faa")):
        faa_labels.add(label)
    same = faa_labels == tsv_labels
    print("check 3: FASTA %d labels, TSV %d labels, identical=%s"
          % (len(faa_labels), len(tsv_labels), same))
    if not same:
        failed = True

    # 4. counts
    counts = {"total": len(rows)}
    for row in rows:
        for key in ["origin=" + origin_class(row["origin"], libname), "kind=" + row["kind"]]:
            counts[key] = counts.get(key, 0) + 1
    counts_differ = False
    if args.update or not os.path.exists(args.baseline):
        f = open(args.baseline, "w")
        f.write("key\tcount\n")
        for key in sorted(counts):
            f.write("%s\t%d\n" % (key, counts[key]))
        f.close()
        print("check 4: baseline written to " + args.baseline)
    else:
        baseline = read_counts(args.baseline)
        keys = sorted(set(baseline) | set(counts))
        print("check 4: counts vs baseline")
        for key in keys:
            old = baseline.get(key, 0)
            new = counts.get(key, 0)
            flag = ""
            if old != new:
                flag = "  DIFF"
                counts_differ = True
            print("  %-20s %7d %7d%s" % (key, old, new, flag))

    if failed:
        print("FAILED")
        sys.exit(1)
    if counts_differ:
        print("PASSED checks 1-3, counts differ from baseline")
        sys.exit(2)
    print("PASSED")


if __name__ == "__main__":
    main()
