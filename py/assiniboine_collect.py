#!/usr/bin/env python3
"""Collect key numbers from finished kitchen_sink runs into one TSV table.

Usage: assiniboine_collect.py OUT.tsv FAMILY_OUTPUT_DIR [FAMILY_OUTPUT_DIR ...]

One row per run. Also writes OUT.top.tsv with the HMMs having the most
searchdb hits per run (5 target, 5 accessory).
"""

import json
import os
import sys

COLUMNS = ["family", "trusted", "input_hmms", "round0", "rounds", "mcl", "jack", "target_hmms",
           "accessory_hmms", "rounds_stop", "leftover", "jack_seeds", "diamond_pass",
           "output_seqs", "searchdb_hits", "accessory_only", "stragglers", "hmm_cap",
           "no_diamond_hit", "trusted_not_hit", "runtime_h"]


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


def collect(out_dir):
    state = json.load(open(os.path.join(out_dir, "work", "state.json")))
    stats = state["stats"]
    libname = state.get("libname", "")
    hmm_rows = read_tsv(os.path.join(out_dir, "hmm_stats.tsv"))
    out_rows = read_tsv(os.path.join(out_dir, "kitchen_sink.tsv"))

    counts = {}
    for row in hmm_rows:
        c = row["class"]
        counts[c] = counts.get(c, 0) + 1

    trusted = set(state["trusted_origin"].keys())
    n_acc_only = 0
    for row in out_rows:
        if row["kind"] == "accessory":
            n_acc_only += 1

    n_straggler = 0
    n_cap = 0
    n_no_diamond = 0
    for label in state["fate"]:
        fate = state["fate"][label]
        if fate.endswith(":seed") or fate.endswith(":hit"):
            continue
        n_straggler += 1
        if fate.startswith("hmm_cap:"):
            n_cap += 1
        if fate == "jackhmmer_no_diamond_hit":
            n_no_diamond += 1

    trusted_not_hit = ""
    report = open(os.path.join(out_dir, "summary_report.txt")).read()
    for line in report.splitlines():
        if "trusted sequences are not hit by any HMM" in line:
            trusted_not_hit = line.split("WARNING")[1].split()[0]
    if trusted_not_hit == "":
        trusted_not_hit = "0"

    seconds = 0.0
    for step, s in state["timings"]:
        seconds += s

    round0 = "built" if counts.get("round0", 0) > 0 else "skipped"
    target = 0
    for c in counts:
        if c != "acc":
            target += counts[c]
    row = {
        "family": libname.rstrip("_"),
        "trusted": len(trusted),
        "input_hmms": counts.get("msa_", 0) + counts.get("hmm_", 0),
        "round0": round0,
        "rounds": counts.get("round", 0),
        "mcl": counts.get("mcl", 0),
        "jack": counts.get("jack", 0),
        "target_hmms": target,
        "accessory_hmms": counts.get("acc", 0),
        "rounds_stop": stats.get("rounds_stop_reason", ""),
        "leftover": stats.get("leftover", 0),
        "jack_seeds": stats.get("jack_seeds", 0),
        "diamond_pass": stats.get("jack_diamond_hits", ""),
        "output_seqs": len(out_rows),
        "searchdb_hits": len(out_rows) - len(trusted & set(r["label"] for r in out_rows)),
        "accessory_only": n_acc_only,
        "stragglers": n_straggler,
        "hmm_cap": n_cap,
        "no_diamond_hit": n_no_diamond,
        "trusted_not_hit": trusted_not_hit,
        "runtime_h": "%.1f" % (seconds / 3600.0),
    }

    top = []
    for kind in ["target", "acc"]:
        chosen = []
        for r in hmm_rows:
            is_acc = r["class"] == "acc"
            if (kind == "acc") == is_acc:
                chosen.append(r)
        chosen.sort(key=lambda r: -int(r["searchdb_hits"]))
        for r in chosen[:5]:
            top.append([row["family"], kind, r["hmm"], r["class"], r["leng"], r["nseq"],
                        r["searchdb_hits"]])
    return row, top


def main():
    out_path = sys.argv[1]
    f = open(out_path, "w")
    g = open(out_path.replace(".tsv", "") + ".top.tsv", "w")
    f.write("\t".join(COLUMNS) + "\n")
    g.write("family\tkind\thmm\tclass\tleng\tnseq\tsearchdb_hits\n")
    for out_dir in sys.argv[2:]:
        row, top = collect(out_dir)
        values = []
        for c in COLUMNS:
            values.append(str(row[c]))
        f.write("\t".join(values) + "\n")
        for t in top:
            g.write("\t".join(str(x) for x in t) + "\n")
    f.close()
    g.close()


if __name__ == "__main__":
    main()
