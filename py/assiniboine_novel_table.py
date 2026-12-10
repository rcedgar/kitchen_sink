#!/usr/bin/env python3
"""Table of novel ambisense ROD contigs.

A contig is protein-novel if none of its ORFs (>= 50 aa) has a DIAMOND hit to a
trusted protein at >= 90% identity over >= 90% of the ROD ORF. Status:
  novel               best protein hit < 90% identity
  borderline_partial  best protein hit >= 90% identity but < 90% ROD ORF coverage
                      (e.g. ORF boundary changed by an indel or stop)
  borderline_no_hit   no protein hit to any trusted protein

Columns (one row per contig, sorted by status, best HMM, contig):
  contig, rod_label, length_nt, status, families (kitchen_sink families with new
  hits on the contig), best_hmm, best_hmm_kind, best_hmm_evalue (lowest
  E-value over the contig's new-hit ORFs), n_hit_orfs, n_orfs (>= 50 aa),
  best_orf, best_orf_len, prot_hit_family, prot_hit, prot_identity,
  prot_qcov, prot_evalue (best protein hit by bitscore over all ORFs),
  rbz_plus, evalue_plus, rbz_minus, evalue_minus, ambisense_strict

Also writes OUT_PREFIX.family.tsv: per family, novel/borderline counts.

Usage: assiniboine_novel_table.py RBZ_DIR NOVELTY_DIR OUT_PREFIX
"""

import os
import re
import sys

MIN_ID = 90.0
STRICT_E = 1e-3


def contig_of_rod(name):
    i = name.find("_circle_")
    if i >= 0:
        return name[:i]
    return name


def contig_of_orf(label):
    return re.match(r"^(.+)_orf\d+$", label).group(1)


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
    rbz_dir, nov_dir, prefix = sys.argv[1:4]

    # Ambisense contigs and their ribozymes
    ambi = {}
    rod_label = {}
    for row in read_tsv(os.path.join(rbz_dir, "new_hit_contigs_ambisense.tsv")):
        c = contig_of_rod(row["label"])
        ambi[c] = row
        rod_label[c] = row["label"]

    # nt lengths
    length = {}
    name = None
    for line in open(os.path.join(nov_dir, "rod_contigs.fna")):
        if line.startswith(">"):
            name = contig_of_rod(line[1:].split()[0])
            length[name] = 0
        else:
            length[name] += len(line.strip())

    # kitchen_sink new hits per contig
    hits = {}
    for row in read_tsv(os.path.join(rbz_dir, "new_hits.tsv")):
        c = row["contig"]
        if c not in ambi:
            continue
        if c not in hits:
            hits[c] = []
        hits[c].append(row)

    n_orfs = {}
    for row in read_tsv(os.path.join(nov_dir, "orf_counts.tsv")):
        n_orfs[row["contig"]] = row["n_orfs_min_len"]

    known = set()
    for line in open(os.path.join(nov_dir, "diamond.tsv")):
        known.add(contig_of_orf(line.split("\t")[0]))

    # best protein hit by bitscore: qseqid sseqid pident length qlen slen qcovhsp evalue bitscore
    best = {}
    for line in open(os.path.join(nov_dir, "diamond_all.tsv")):
        f = line.rstrip("\n").split("\t")
        c = contig_of_orf(f[0])
        bits = float(f[8])
        if c not in best or bits > best[c]["bits"]:
            best[c] = {"bits": bits, "orf": f[0], "hit": f[1], "pid": float(f[2]),
                       "qlen": f[4], "qcov": float(f[6]), "evalue": f[7]}

    rows = []
    for c in ambi:
        if c in known:
            continue
        b = best.get(c)
        if b is None:
            status = "borderline_no_hit"
        elif b["pid"] >= MIN_ID:
            status = "borderline_partial"
        else:
            status = "novel"
        h = hits[c]
        fams = []
        for x in h:
            if x["family"] not in fams:
                fams.append(x["family"])
        best_hit = h[0]
        for x in h:
            if float(x["evalue"]) < float(best_hit["evalue"]):
                best_hit = x
        hit_orfs = set(x["orf"] for x in h)
        a = ambi[c]
        strict = float(a["E-value+"]) <= STRICT_E and float(a["E-value-"]) <= STRICT_E
        if b is not None:
            hit_family, hit_label = b["hit"].split("|", 1)
        rows.append({
            "contig": c,
            "rod_label": rod_label[c],
            "length_nt": str(length.get(c, "")),
            "status": status,
            "families": ",".join(fams),
            "best_hmm": best_hit["hmm"],
            "best_hmm_kind": best_hit["kind"],
            "best_hmm_evalue": best_hit["evalue"],
            "n_hit_orfs": str(len(hit_orfs)),
            "n_orfs": n_orfs.get(c, "0"),
            "best_orf": b["orf"] if b else "",
            "best_orf_len": b["qlen"] if b else "",
            "prot_hit_family": hit_family if b else "",
            "prot_hit": hit_label if b else "",
            "prot_identity": "%.1f" % b["pid"] if b else "",
            "prot_qcov": "%.1f" % b["qcov"] if b else "",
            "prot_evalue": b["evalue"] if b else "",
            "rbz_plus": a["rbz+"],
            "evalue_plus": a["E-value+"],
            "rbz_minus": a["rbz-"],
            "evalue_minus": a["E-value-"],
            "ambisense_strict": "yes" if strict else "no",
        })

    order = {"novel": 0, "borderline_partial": 1, "borderline_no_hit": 2}
    rows.sort(key=lambda r: (order[r["status"]], r["best_hmm"], r["contig"]))
    cols = ["contig", "rod_label", "length_nt", "status", "families", "best_hmm",
            "best_hmm_kind", "best_hmm_evalue", "n_hit_orfs", "n_orfs", "best_orf",
            "best_orf_len", "prot_hit_family", "prot_hit", "prot_identity", "prot_qcov",
            "prot_evalue", "rbz_plus", "evalue_plus", "rbz_minus", "evalue_minus",
            "ambisense_strict"]
    f = open(prefix + ".tsv", "w")
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join(r[c] for c in cols) + "\n")
    f.close()

    # per family summary (a contig counts for each family with hits on it)
    fam_counts = {}
    fam_order = []
    for r in rows:
        for fam in r["families"].split(",") + ["all"]:
            if fam not in fam_counts:
                fam_counts[fam] = {"novel": 0, "borderline_partial": 0,
                                   "borderline_no_hit": 0, "strict_novel": 0}
                fam_order.append(fam)
            fam_counts[fam][r["status"]] += 1
            if r["status"] == "novel" and r["ambisense_strict"] == "yes":
                fam_counts[fam]["strict_novel"] += 1
    fam_order.sort(key=lambda k: (k == "all", -fam_counts[k]["novel"]))
    f = open(prefix + ".family.tsv", "w")
    f.write("family\tnovel\tnovel_ambisense_strict\tborderline_partial\tborderline_no_hit\n")
    for fam in fam_order:
        x = fam_counts[fam]
        f.write("%s\t%d\t%d\t%d\t%d\n" % (fam, x["novel"], x["strict_novel"],
                                          x["borderline_partial"], x["borderline_no_hit"]))
    f.close()
    sys.stderr.write("%d protein-novel contigs written to %s.tsv\n" % (len(rows), prefix))


if __name__ == "__main__":
    main()
