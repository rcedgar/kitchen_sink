#!/usr/bin/env python3
"""Score a kitchen_sink run on accessory_test/.

Reports:
  1. Per class (tk_sh2, tk_nosh2, sh2_only, negative): how many sequences were
     reported, and with which kind (target/accessory).
  2. Per accessory HMM: which provisional group it came from, its hits, and the
     UniProt domain its hit envelopes overlap most (e.g. SH2).
  3. PASS/FAIL for the sanity criteria:
       all tyrosine kinases reported as kind=target
       at least half of sh2_only reported (necessarily via accessory HMMs)
       no negatives reported
"""

import argparse
import os

import ks_parse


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


def parse_domains(text):
    """'SH3:84-145,SH2:151-248' -> list of (name, start, end)."""
    out = []
    if text == "":
        return out
    for item in text.split(","):
        name, span = item.rsplit(":", 1)
        start, end = span.split("-")
        out.append((name, int(start), int(end)))
    return out


def overlapping_domain(domains, env_from, env_to):
    """UniProt domain with the largest overlap with the envelope, or '-'."""
    best = "-"
    best_overlap = 0
    for name, start, end in domains:
        overlap = min(end, env_to) - max(start, env_from) + 1
        if overlap > best_overlap:
            best_overlap = overlap
            best = name
    # Merge numbered names such as "SH3 1" -> "SH3"
    if best[-2:-1] == " " and best[-1].isdigit():
        best = best[:-2]
    return best


def main():
    p = argparse.ArgumentParser(description="Score kitchen_sink on accessory_test")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--truth", required=True)
    args = p.parse_args()
    out = args.output_dir
    libname = ks_parse.read_libname(out)

    truth = {}
    for row in read_tsv(args.truth):
        truth[row["label"]] = row
    reported = {}
    for row in read_tsv(os.path.join(out, "kitchen_sink.tsv")):
        reported[row["label"]] = row

    # 1. per class
    print("1. Reported sequences per class")
    print("%-10s %5s %9s %9s %11s" % ("class", "n", "reported", "target", "accessory"))
    counts = {}
    for label in truth:
        cls = truth[label]["class"]
        if cls not in counts:
            counts[cls] = [0, 0, 0, 0]
        c = counts[cls]
        c[0] += 1
        if label in reported:
            c[1] += 1
            if reported[label]["kind"] == "target":
                c[2] += 1
            else:
                c[3] += 1
    for cls in ["tk_sh2", "tk_nosh2", "sh2_only", "negative"]:
        c = counts.get(cls, [0, 0, 0, 0])
        print("%-10s %5d %9d %9d %11d" % (cls, c[0], c[1], c[2], c[3]))

    missed = []
    for label in truth:
        if truth[label]["class"] == "sh2_only" and label not in reported:
            missed.append(label.split(".")[0])
    print("sh2_only not reported: " + (", ".join(missed) if missed else "none"))

    # 2. per accessory HMM
    print("")
    print("2. Accessory HMMs (domain = UniProt domain overlapping most hit envelopes)")
    sources = {}
    cand_path = os.path.join(out, "work", "accessory", "candidates.tsv")
    for row in read_tsv(cand_path):
        sources[row["name"]] = row
    rows = ks_parse.read_domtbl(os.path.join(out, "work", "accessory_db.domtbl"))
    hits = ks_parse.summarise_hits(rows, 1e-3)
    per_hmm = {}
    for label in hits:
        for name in hits[label]:
            if name not in per_hmm:
                per_hmm[name] = []
            per_hmm[name].append((label, hits[label][name]))
    print("%-6s %-10s %-7s %5s %6s  %-28s %s" % ("hmm", "source", "type", "nseq", "hits",
                                                "domains hit (count)", "classes hit (count)"))
    for name in sorted(sources, key=lambda n: int(ks_parse.strip_libname(n, libname)[3:])):
        src = sources[name]
        domain_counts = {}
        class_counts = {}
        for label, hit in per_hmm.get(name, []):
            if label not in truth:
                continue
            doms = parse_domains(truth[label]["uniprot_domains"])
            d = overlapping_domain(doms, hit["env_from"], hit["env_to"])
            domain_counts[d] = domain_counts.get(d, 0) + 1
            cls = truth[label]["class"]
            class_counts[cls] = class_counts.get(cls, 0) + 1
        dom_text = []
        for d in sorted(domain_counts, key=lambda x: -domain_counts[x]):
            dom_text.append("%s(%d)" % (d, domain_counts[d]))
        cls_text = []
        for c in sorted(class_counts, key=lambda x: -class_counts[x]):
            cls_text.append("%s(%d)" % (c, class_counts[c]))
        print("%-6s %-10s %-7s %5s %6d  %-28s %s" % (
            name, src["source"], src["type"], src["nseqs"], len(per_hmm.get(name, [])),
            " ".join(dom_text), " ".join(cls_text)))

    # 3. criteria
    print("")
    ok = True
    n_tk = counts["tk_sh2"][0] + counts["tk_nosh2"][0]
    n_tk_target = counts["tk_sh2"][2] + counts["tk_nosh2"][2]
    checks = [
        ("all tyrosine kinases reported as target", n_tk_target == n_tk,
         "%d/%d" % (n_tk_target, n_tk)),
        ("at least half of sh2_only reported", 2 * counts["sh2_only"][1] >= counts["sh2_only"][0],
         "%d/%d" % (counts["sh2_only"][1], counts["sh2_only"][0])),
        ("no negatives reported", counts["negative"][1] == 0,
         "%d/%d" % (counts["negative"][1], counts["negative"][0])),
    ]
    print("3. Sanity criteria")
    for text, passed, detail in checks:
        if passed:
            status = "PASS"
        else:
            status = "FAIL"
            ok = False
        print("  %s  %s (%s)" % (status, text, detail))
    print("OVERALL " + ("PASS" if ok else "FAIL"))


if __name__ == "__main__":
    main()
