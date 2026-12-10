#!/usr/bin/env python3
"""Novelty calls for ambisense ROD contigs.

A contig is "known" if
  protein: any of its ORFs (>= min length) has a DIAMOND hit to a trusted protein
           with identity >= MIN_ID and coverage of the ROD ORF >= MIN_COV, or
  nt:      circuclust circular alignment to a known genome with identity >= MIN_ID.
Otherwise it is "novel".

Inputs:
  ORF_COUNTS.tsv   from assiniboine_novelty_inputs.py
  DIAMOND.tsv      qseqid sseqid pident length qlen slen qcovhsp evalue
  CIRCUCLUST.tsv   query target offset strand identity
  RBZ_CONTIGS.tsv  rbz.contigs.tsv from assiniboine_rbz_summary.py

Outputs: OUT_PREFIX.contigs.tsv, OUT_PREFIX.family.tsv, OUT_PREFIX.hmm.tsv

Usage: assiniboine_novelty_summary.py ORF_COUNTS.tsv DIAMOND.tsv CIRCUCLUST.tsv
                                      RBZ_CONTIGS.tsv OUT_PREFIX
"""

import re
import sys

MIN_ID = 90.0
MIN_COV = 90.0


def contig_of_rod(name):
    i = name.find("_circle_")
    if i >= 0:
        return name[:i]
    return name


def read_tsv(path):
    f = open(path)
    header = f.readline().rstrip("\n").split("\t")
    rows = []
    for line in f:
        fields = line.rstrip("\n").split("\t")
        row = {}
        for i in range(len(header)):
            row[header[i]] = fields[i]
        rows.append(row)
    f.close()
    return rows


def main():
    orf_rows = read_tsv(sys.argv[1])
    diamond_path = sys.argv[2]
    cc_path = sys.argv[3]
    rbz_rows = read_tsv(sys.argv[4])
    prefix = sys.argv[5]

    # Best protein hit per contig: highest identity among hits passing coverage,
    # else best identity overall (for reporting).
    prot = {}
    for line in open(diamond_path):
        fields = line.rstrip("\n").split("\t")
        q = fields[0]
        m = re.match(r"^(.+)_orf\d+$", q)
        contig = m.group(1)
        pid = float(fields[2])
        qcov = float(fields[6])
        passes = pid >= MIN_ID and qcov >= MIN_COV
        key = (passes, pid, qcov)
        if contig not in prot or key > prot[contig][0]:
            prot[contig] = (key, q, fields[1], pid, qcov)

    nt = {}
    for line in open(cc_path):
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 5:
            continue
        contig = contig_of_rod(fields[0])
        pid = float(fields[4])
        if contig not in nt or pid > nt[contig][1]:
            nt[contig] = (fields[1], pid)

    rbz = {}
    for row in rbz_rows:
        rbz[row["contig"]] = row

    out_rows = []
    for row in orf_rows:
        c = row["contig"]
        p = prot.get(c)
        n = nt.get(c)
        prot_known = p is not None and p[0][0]
        nt_known = n is not None and n[1] >= MIN_ID
        r = rbz.get(c, {})
        out_rows.append({
            "contig": c,
            "n_orfs": row["n_orfs_min_len"],
            "prot_orf": p[1] if p else "",
            "prot_hit": p[2] if p else "",
            "prot_id": "%.1f" % p[3] if p else "",
            "prot_qcov": "%.1f" % p[4] if p else "",
            "prot_known": "yes" if prot_known else "no",
            "nt_hit": n[0] if n else "",
            "nt_id": "%.1f" % n[1] if n else "",
            "nt_known": "yes" if nt_known else "no",
            "novel": "no" if (prot_known or nt_known) else "yes",
            "strict": r.get("strict", ""),
            "families": r.get("families", ""),
            "hmms": r.get("hmms", ""),
        })

    cols = ["contig", "n_orfs", "prot_orf", "prot_hit", "prot_id", "prot_qcov", "prot_known",
            "nt_hit", "nt_id", "nt_known", "novel", "strict", "families", "hmms"]
    f = open(prefix + ".contigs.tsv", "w")
    f.write("\t".join(cols) + "\n")
    for r in out_rows:
        f.write("\t".join(r[c] for c in cols) + "\n")
    f.close()

    def summarise(key_func, path, key_name):
        groups = {}
        order = []
        for r in out_rows:
            for k in key_func(r):
                if k not in groups:
                    groups[k] = [0, 0, 0, 0, 0, 0]
                    order.append(k)
                g = groups[k]
                g[0] += 1
                if r["prot_known"] == "yes":
                    g[1] += 1
                if r["nt_known"] == "yes":
                    g[2] += 1
                if r["novel"] == "yes":
                    g[3] += 1
                if r["strict"] == "yes":
                    g[4] += 1
                    if r["novel"] == "yes":
                        g[5] += 1
        f = open(path, "w")
        f.write("%s\tambisense\tprot_known\tnt_known\tnovel\tstrict\tstrict_novel\n" % key_name)
        order.sort(key=lambda k: -groups[k][0])
        for k in order:
            f.write(k + "\t" + "\t".join(str(x) for x in groups[k]) + "\n")
        f.close()

    def fams(r):
        return [x for x in r["families"].split(",") if x != ""] + ["all"]

    def hmms(r):
        return [x for x in r["hmms"].split(",") if x != ""]

    summarise(fams, prefix + ".family.tsv", "family")
    summarise(hmms, prefix + ".hmm.tsv", "hmm")


if __name__ == "__main__":
    main()
