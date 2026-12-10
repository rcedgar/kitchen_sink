#!/usr/bin/env python3
"""Join ribozyme results to the new kitchen_sink hits.

Inputs:
  HITS.tsv       from assiniboine_rbz_extract.py (family, orf, contig, hmm, kind, evalue)
  CMSEARCH.tbl   cmsearch --tblout on the hit contigs
  AMBI.tsv       dv_find_ambisense_rbzs.py output (label, rbz+, E-value+, rbz-, E-value-)

Outputs:
  OUT_PREFIX.family.tsv   per family: new hits, contigs, contigs with any ribozyme
                          hit, ambisense contigs (any E, and both strands E <= STRICT_E)
  OUT_PREFIX.contigs.tsv  one row per ambisense contig: ribozymes and E-values,
                          families, ORFs and best HMMs of the new hits on it
  OUT_PREFIX.hmm.tsv      per (family, hmm): new hits, ambisense contigs

Usage: assiniboine_rbz_summary.py HITS.tsv CMSEARCH.tbl AMBI.tsv OUT_PREFIX
"""

import sys

STRICT_E = 1e-3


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
    hits = read_tsv(sys.argv[1])
    tbl_path = sys.argv[2]
    ambi_rows = read_tsv(sys.argv[3])
    prefix = sys.argv[4]

    with_rbz = set()
    for line in open(tbl_path):
        if line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 16:
            continue
        with_rbz.add(contig_of_rod(fields[0]))

    ambi = {}
    for row in ambi_rows:
        ambi[contig_of_rod(row["label"])] = row

    def is_strict(contig):
        row = ambi[contig]
        return float(row["E-value+"]) <= STRICT_E and float(row["E-value-"]) <= STRICT_E

    families = []
    fam_hits = {}
    fam_contigs = {}
    contig_hits = {}
    hmm_hits = {}
    hmm_contigs = {}
    for row in hits:
        fam = row["family"]
        contig = row["contig"]
        if fam not in fam_hits:
            families.append(fam)
            fam_hits[fam] = 0
            fam_contigs[fam] = set()
        fam_hits[fam] += 1
        fam_contigs[fam].add(contig)
        if contig not in contig_hits:
            contig_hits[contig] = []
        contig_hits[contig].append(row)
        key = (fam, row["hmm"])
        hmm_hits[key] = hmm_hits.get(key, 0) + 1
        if key not in hmm_contigs:
            hmm_contigs[key] = set()
        hmm_contigs[key].add(contig)

    f = open(prefix + ".family.tsv", "w")
    f.write("family\tnew_hits\tcontigs\tcontigs_with_rbz\tambisense\tambisense_strict\n")
    all_contigs = set()
    for fam in families:
        contigs = fam_contigs[fam]
        all_contigs = all_contigs | contigs
        n_rbz = len(contigs & with_rbz)
        n_ambi = 0
        n_strict = 0
        for c in contigs:
            if c in ambi:
                n_ambi += 1
                if is_strict(c):
                    n_strict += 1
        f.write("%s\t%d\t%d\t%d\t%d\t%d\n" % (fam, fam_hits[fam], len(contigs), n_rbz,
                                            n_ambi, n_strict))
    n_ambi = 0
    n_strict = 0
    for c in all_contigs:
        if c in ambi:
            n_ambi += 1
            if is_strict(c):
                n_strict += 1
    f.write("all\t%d\t%d\t%d\t%d\t%d\n" % (len(hits), len(all_contigs),
                                          len(all_contigs & with_rbz), n_ambi, n_strict))
    f.close()

    f = open(prefix + ".contigs.tsv", "w")
    f.write("contig\trbz+\tE-value+\trbz-\tE-value-\tstrict\tfamilies\torfs\thmms\n")
    for contig in sorted(ambi):
        if contig not in contig_hits:
            continue
        row = ambi[contig]
        fams = []
        orfs = []
        hmms = []
        for h in contig_hits[contig]:
            if h["family"] not in fams:
                fams.append(h["family"])
            if h["orf"] not in orfs:
                orfs.append(h["orf"])
            if h["hmm"] not in hmms:
                hmms.append(h["hmm"])
        f.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (
            contig, row["rbz+"], row["E-value+"], row["rbz-"], row["E-value-"],
            "yes" if is_strict(contig) else "no",
            ",".join(fams), ",".join(orfs), ",".join(hmms)))
    f.close()

    f = open(prefix + ".hmm.tsv", "w")
    f.write("family\thmm\tnew_hits\tcontigs\tambisense\tambisense_strict\n")
    keys = sorted(hmm_hits, key=lambda k: (k[0], -hmm_hits[k]))
    for key in keys:
        contigs = hmm_contigs[key]
        n_ambi = 0
        n_strict = 0
        for c in contigs:
            if c in ambi:
                n_ambi += 1
                if is_strict(c):
                    n_strict += 1
        f.write("%s\t%s\t%d\t%d\t%d\t%d\n" % (key[0], key[1], hmm_hits[key], len(contigs),
                                            n_ambi, n_strict))
    f.close()


if __name__ == "__main__":
    main()
