#!/usr/bin/env python3
"""Compare the DIAMOND jackhmmer prefilter with completed jackhmmer results.

For each OUTPUT_DIR, reads work/jack/jack_seeds.faa and, for every seed whose
jackhmmer check search finished (query<i>_check.domtbl), whether the HMM was
kept (hit to a label other than the seed). Then reports how many kept HMMs
the prefilter would have lost, using a DIAMOND output table (qseqid sseqid ...).

Usage: diamond_prefilter_check.py DIAMOND.tsv OUTPUT_DIR [OUTPUT_DIR ...]
"""

import os
import sys

import ks_fasta


def read_diamond_hits(path):
    found = set()
    f = open(path)
    for line in f:
        fields = line.rstrip("\n").split("\t")
        if len(fields) >= 2 and fields[0] != fields[1]:
            found.add(fields[0])
    f.close()
    return found


def kept_by_jackhmmer(check_path, label):
    f = open(check_path)
    for line in f:
        if line.startswith("#"):
            continue
        target = line.split()[0]
        if target != label:
            f.close()
            return True
    f.close()
    return False


def main():
    with_hit = read_diamond_hits(sys.argv[1])
    print("dir\tdone\tkept\tdiamond_pass\tkept_and_pass\tkept_lost\tjack_runs_saved")
    for out_dir in sys.argv[2:]:
        jack = os.path.join(out_dir, "work", "jack")
        seeds = ks_fasta.read_fasta(os.path.join(jack, "jack_seeds.faa"))
        done = 0
        kept = 0
        passed = 0
        kept_passed = 0
        lost = []
        for i in range(len(seeds)):
            label = seeds[i][0]
            check = os.path.join(jack, "query%d_check.domtbl" % i)
            if not os.path.exists(check):
                continue
            done += 1
            is_kept = kept_by_jackhmmer(check, label)
            is_passed = label in with_hit
            if is_kept:
                kept += 1
            if is_passed:
                passed += 1
            if is_kept and is_passed:
                kept_passed += 1
            if is_kept and not is_passed:
                lost.append(label)
        print("%s\t%d\t%d\t%d\t%d\t%d\t%d" % (os.path.basename(out_dir), done, kept, passed,
                                          kept_passed, len(lost), done - passed))
        for label in lost:
            print("  lost: " + label)


if __name__ == "__main__":
    main()
