"""Final phase: summary_report.txt, hmm_stats.tsv and stragglers.faa.

Definitions used in the report:
  seed pool   round1_seeds.faa: 90% representatives of the trusted sequences
              plus 90% representatives of searchdb hits at --init-evalue.
  fate        what happened to a seed-pool sequence in rounds / MCL / jackhmmer:
              NAME:seed (in the seed MSA of HMM NAME), NAME:hit (removed from the
              pool as a hit of round HMM NAME), or a straggler reason.
  straggler   a seed-pool sequence that is not in the seed MSA of any round, MCL
              or jackhmmer HMM and was not removed as a round-HMM hit. round0 is
              not counted, because every trusted representative is in round0.
"""

import os
import time

import ks_fasta
import ks_parse
import ks_phases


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


def hmm_class(name):
    """Class of an HMM name: msa_, hmm_, round0, round, mcl, jack, acc."""
    b = ks_phases.base(name)
    if b.startswith("msa_"):
        return "msa_"
    if b.startswith("hmm_"):
        return "hmm_"
    if b == "round0":
        return "round0"
    for prefix in ["round", "mcl", "jack", "acc"]:
        if ks_phases.number_suffix(b, prefix) is not None:
            return prefix
    return b


CLASS_ORDER = ["msa_", "hmm_", "round0", "round", "mcl", "jack", "acc"]
CLASS_TEXT = {
    "msa_": "built from input MSA",
    "hmm_": "input HMM",
    "round0": "all trusted sequences",
    "round": "iteration rounds",
    "mcl": "MCL clusters",
    "jack": "jackhmmer",
    "acc": "accessory domains",
}


def hmm_header_values(path):
    """LENG and NSEQ from an HMM file ('' if absent)."""
    leng = ""
    nseq = ""
    for line in open(path):
        if line.startswith("LENG "):
            leng = line.split()[1]
        elif line.startswith("NSEQ "):
            nseq = line.split()[1]
        elif line.startswith("HMM "):
            break
    return leng, nseq


def pct(n, d):
    if d == 0:
        return "  -  "
    return "%5.1f%%" % (100.0 * n / d)


def evalue_bin(e):
    if e <= 1e-30:
        return "E <= 1e-30"
    if e <= 1e-10:
        return "1e-30 < E <= 1e-10"
    if e <= 1e-5:
        return "1e-10 < E <= 1e-5"
    return "E > 1e-5"


EVALUE_BINS = ["E <= 1e-30", "1e-30 < E <= 1e-10", "1e-10 < E <= 1e-5", "E > 1e-5"]


def phase_report(state, params):
    out = state["out"]
    P = ks_phases.path
    lines = []

    def w(text=""):
        lines.append(text)

    rows = read_tsv(P(state, "kitchen_sink.tsv"))
    by_label = {}
    for row in rows:
        by_label[row["label"]] = row
    trusted = ks_fasta.read_fasta(P(state, "work", "input", "trusted.faa"))
    trusted_labels = set()
    for label, seq in trusted:
        trusted_labels.add(label)
    n_seed_seqs = 0
    n_msas = 0
    for label in state["trusted_origin"]:
        if state["trusted_origin"][label] == "msas":
            n_msas += 1
        else:
            n_seed_seqs += 1
    dbsize = state["dbsize"]
    stats = state["stats"]
    library = list(state["library"]) + list(state["accessory"])
    weak_names = set(state["weak_names"])

    # Per-HMM statistics
    db_targets = {}
    for filename in ["library_db.domtbl", "accessory_db.domtbl"]:
        for r in ks_parse.read_domtbl(P(state, "work", filename)):
            if r["hmm"] not in db_targets:
                db_targets[r["hmm"]] = set()
            db_targets[r["hmm"]].add(r["target"])
    assigned = {}
    origin_count = {}
    for row in rows:
        assigned[row["hmm"]] = assigned.get(row["hmm"], 0) + 1
        origin_count[row["origin"]] = origin_count.get(row["origin"], 0) + 1

    f = open(P(state, "hmm_stats.tsv"), "w")
    f.write("hmm\tclass\tsupport\tleng\tnseq\tsearchdb_hits\tbest_hmm_for\torigin_for\n")
    for name in library:
        leng, nseq = hmm_header_values(ks_phases.hmm_path(state, name))
        support = "weak" if name in weak_names else "strong"
        f.write("%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\n" % (
            name, hmm_class(name), support, leng, nseq, len(db_targets.get(name, set())),
            assigned.get(name, 0), origin_count.get(name, 0)))
    f.close()

    # Seed pool fates and stragglers
    pool = ks_fasta.read_fasta(P(state, "work", "rounds", "round1_seeds.faa"))
    fate_counts = {}
    stragglers = []
    straggler_reasons = {}
    n_trusted_stragglers = 0
    for label, seq in pool:
        fate = state["fate"].get(label, "unexplained")
        if fate.endswith(":seed"):
            key = "in seed MSA of a " + hmm_class(fate[:-5]) + " HMM"
        elif fate.endswith(":hit"):
            key = "removed as hit of a round HMM"
        else:
            key = "straggler: " + fate.split(":")[0]
            reason = fate
            if reason.startswith("weak_skipped:"):
                reason = "weak_skipped:" + hmm_class(reason.split(":", 1)[1])
            straggler_reasons[reason] = straggler_reasons.get(reason, 0) + 1
            if label in trusted_labels:
                n_trusted_stragglers += 1
            in_output = "yes" if label in by_label else "no"
            defline = "%s reason=%s;evidence=%.3g;trusted=%s;in_output=%s;" % (
                label, fate, state["evidence"].get(label, 0.0),
                "yes" if label in trusted_labels else "no", in_output)
            stragglers.append((defline, seq))
        fate_counts[key] = fate_counts.get(key, 0) + 1
    ks_fasta.write_fasta(P(state, "stragglers.faa"), stragglers)

    # ------------------------------------------------------------------ header
    w("kitchen_sink summary report")
    w("===========================")
    w("Output directory   %s" % out)
    w("Date               %s" % time.strftime("%Y-%m-%d %H:%M"))
    w("Library name       %s" % (ks_phases.LIBNAME if ks_phases.LIBNAME else "(none)"))
    w("Inputs             searchdb=%s" % params["searchdb"])
    w("                   seed-seqs=%s msas=%s hmms=%s"
      % (params["seed_seqs"], params["msas"], params["hmms"]))
    w("Key parameters     init-evalue=%g iterate-evalue=%g search-evalue=%g "
      "accessory-search-evalue=%g" % (params["init_evalue"], params["iterate_evalue"],
                                      params["search_evalue"],
                                      params["accessory_search_evalue"]))
    w("                   weak-evalue=%g max-weak-hmms=%d min-hmm-seqs=%d hit-flank=%d"
      % (params["weak_evalue"], params["max_weak_hmms"], params["min_hmm_seqs"],
         params["hit_flank"]))
    total_seconds = 0.0
    timing = []
    for step, seconds in state["timings"]:
        total_seconds += seconds
        timing.append("%s %.0fs" % (step, seconds))
    w("Run time           %.0fs (%s)" % (total_seconds, ", ".join(timing)))
    w("")

    # ------------------------------------------------------------------ inputs
    w("1. INPUTS")
    w("  searchdb sequences            %7d" % dbsize)
    w("  trusted sequences             %7d  (seed-seqs %d, from MSAs %d)"
      % (len(trusted), n_seed_seqs, n_msas))
    n_input_msa = 0
    n_input_hmm = 0
    for name in library:
        if hmm_class(name) == "msa_":
            n_input_msa += 1
        if hmm_class(name) == "hmm_":
            n_input_hmm += 1
    w("  input MSAs / input HMMs       %7d / %d" % (n_input_msa, n_input_hmm))
    w("")

    # ------------------------------------------------------------------ library
    w("2. HMM LIBRARY")
    n_target = len(state["library"])
    w("  HMMs total                    %7d  (target %d, accessory %d)"
      % (len(library), n_target, len(state["accessory"])))
    w("  weak HMMs                     %7d  (cap --max-weak-hmms %d for round/mcl/jack)"
      % (len(weak_names), params["max_weak_hmms"]))
    w("")
    w("  %-8s %-24s %5s %5s %12s %12s %14s" % ("class", "", "HMMs", "weak", "with hits",
                                               "best HMM for", "median nseq"))
    for cls in CLASS_ORDER:
        names = []
        for name in library:
            if hmm_class(name) == cls:
                names.append(name)
        if len(names) == 0:
            continue
        n_weak = 0
        n_with_hits = 0
        n_best = 0
        nseqs = []
        for name in names:
            if name in weak_names:
                n_weak += 1
            if len(db_targets.get(name, set())) > 0:
                n_with_hits += 1
            n_best += assigned.get(name, 0)
            leng, nseq = hmm_header_values(ks_phases.hmm_path(state, name))
            if nseq != "":
                nseqs.append(int(nseq))
        nseqs.sort()
        median = str(nseqs[len(nseqs) // 2]) if len(nseqs) > 0 else "-"
        w("  %-8s %-24s %5d %5d %12d %12d %14s" % (cls, CLASS_TEXT[cls], len(names), n_weak,
                                                   n_with_hits, n_best, median))
    w("  (with hits = HMMs hitting >= 1 searchdb sequence; best HMM for = output sequences;")
    w("   per-HMM details in hmm_stats.tsv)")
    w("")

    # ------------------------------------------------------------------ pool
    w("3. SEED POOL AND HMM BUILDING")
    w("  initial HMMs                  %7d" % stats.get("init_hmms", 0))
    w("  searchdb hits at E <= %-8g %7d  (%d after 90%% clustering)"
      % (params["init_evalue"], stats.get("init_hits", 0), stats.get("init_hits90", 0)))
    w("  seed pool                     %7d  (trusted %d, weak %d)"
      % (stats.get("pool", 0), stats.get("pool_trusted", 0), stats.get("pool_weak", 0)))
    w("  rounds                        %7d  (stopped: %s)"
      % (stats.get("rounds", 0), stats.get("rounds_stop_reason", "")))
    w("  leftover after rounds         %7d" % stats.get("leftover", 0))
    w("  MCL clusters / HMMs built     %7d / %d  (%d edges)"
      % (stats.get("mcl_clusters", 0), stats.get("mcl_built", 0), stats.get("mcl_edges", 0)))
    w("  jackhmmer seeds / HMMs kept   %7d / %d"
      % (stats.get("jack_seeds", 0), stats.get("jack_kept", 0)))
    w("")
    w("  Fate of seed-pool sequences:")
    for key in sorted(fate_counts, key=lambda k: -fate_counts[k]):
        w("    %-40s %7d  %s" % (key, fate_counts[key], pct(fate_counts[key], len(pool))))
    w("")
    w("  Stragglers (pool sequences in no round/MCL/jackhmmer HMM): %d, of which trusted %d"
      % (len(stragglers), n_trusted_stragglers))
    for reason in sorted(straggler_reasons, key=lambda r: -straggler_reasons[r]):
        w("    %-40s %7d" % (reason, straggler_reasons[reason]))
    w("  Written to stragglers.faa (pool sequence = envelope +/- flank for searchdb hits).")
    w("")

    # ------------------------------------------------------------------ output
    w("4. OUTPUT (kitchen_sink.faa / kitchen_sink.tsv)")
    n_db = 0
    for row in rows:
        if row["label"] not in trusted_labels:
            n_db += 1
    w("  sequences                     %7d" % len(rows))
    w("  trusted                       %7d" % (len(rows) - n_db))
    w("  searchdb hits (not trusted)   %7d  %s of searchdb" % (n_db, pct(n_db, dbsize)))

    input_hits = set()
    for name in library:
        if hmm_class(name) in ["msa_", "hmm_"]:
            for t in db_targets.get(name, set()):
                input_hits.add(t)
    n_db_input = 0
    for row in rows:
        if row["label"] not in trusted_labels and row["label"] in input_hits:
            n_db_input += 1
    if n_input_msa + n_input_hmm > 0:
        w("  ...found by input MSA/HMMs    %7d" % n_db_input)
        w("  ...new (not found by inputs)  %7d" % (n_db - n_db_input))
    w("")
    for column in ["kind", "support"]:
        counts = {}
        for row in rows:
            counts[row[column]] = counts.get(row[column], 0) + 1
        text = []
        for key in sorted(counts):
            text.append("%s %d" % (key, counts[key]))
        w("  by %-27s %s" % (column, ", ".join(text)))
    counts = {}
    for row in rows:
        o = row["origin"]
        if o not in ["msas", "seed-seqs"]:
            o = hmm_class(o)
        counts[o] = counts.get(o, 0) + 1
    text = []
    for key in ["msas", "seed-seqs"] + CLASS_ORDER:
        if key in counts:
            text.append("%s %d" % (key, counts[key]))
    w("  by origin                     %s" % ", ".join(text))
    bins = {}
    for row in rows:
        if row["label"] in trusted_labels or row["evalue"] == "NA":
            continue
        b = evalue_bin(float(row["evalue"]))
        bins[b] = bins.get(b, 0) + 1
    w("  searchdb hits by best E-value:")
    for b in EVALUE_BINS:
        w("    %-28s %7d" % (b, bins.get(b, 0)))
    w("")

    # ------------------------------------------------------------------ QC
    w("5. QC")
    qc = []

    unassigned = []
    for row in rows:
        if row["hmm"] == "unassigned_trusted":
            unassigned.append(row["label"])
    if len(unassigned) > 0:
        trusted_seqs = ks_fasta.records_to_dict(trusted)
        lengths = []
        for label in unassigned:
            lengths.append(len(trusted_seqs[label]))
        lengths.sort()
        hit_lengths = []
        for label in trusted_seqs:
            if label not in unassigned:
                hit_lengths.append(len(trusted_seqs[label]))
        hit_lengths.sort()
        hit_text = ""
        if len(hit_lengths) > 0:
            hit_text = ", hit trusted median %d" % hit_lengths[len(hit_lengths) // 2]
        qc.append(("WARNING", "%d trusted sequences are not hit by any HMM (length min %d, "
                   "median %d, max %d%s): %s"
                   % (len(unassigned), lengths[0], lengths[len(lengths) // 2], lengths[-1],
                      hit_text, list_text(unassigned))))
    else:
        qc.append(("OK", "every trusted sequence is hit by at least one HMM"))

    not_hit_rounds = []
    n_not_hit = 0
    for name, n_big, not_hit, n_removed in state["round_qc"]:
        if not_hit > 0:
            not_hit_rounds.append("%s(%d/%d)" % (name, not_hit, n_big))
            n_not_hit += not_hit
    if len(not_hit_rounds) > 0:
        qc.append(("NOTE", "%d round HMMs miss some of their own seed sequences at "
                   "--iterate-evalue (%d sequences): %s"
                   % (len(not_hit_rounds), n_not_hit, list_text(not_hit_rounds))))
    else:
        qc.append(("OK", "every round HMM hits all its own seed sequences"))

    if state["weak_hmms"] >= params["max_weak_hmms"]:
        qc.append(("NOTE", "weak-HMM cap (%d) reached; see weak_skipped in stragglers"
                   % params["max_weak_hmms"]))
    n_capped = 0
    for label in state["fate"]:
        if state["fate"][label].startswith("hmm_cap:"):
            n_capped += 1
    if n_capped > 0:
        qc.append(("WARNING", "--max-hmms %d reached, %d seed-pool sequences not used "
                   "(reason=hmm_cap in stragglers.faa)" % (params["max_hmms"], n_capped)))

    no_hits = []
    for name in library:
        if len(db_targets.get(name, set())) == 0:
            no_hits.append(name)
    if len(no_hits) > 0:
        qc.append(("NOTE", "%d HMMs hit no searchdb sequence: %s"
                   % (len(no_hits), list_text(no_hits))))
    never_best = []
    for name in state["library"]:
        if assigned.get(name, 0) == 0:
            never_best.append(name)
    if len(never_best) > 0:
        qc.append(("NOTE", "%d target HMMs are best HMM for no output sequence "
                   "(redundant with other HMMs): %s" % (len(never_best), list_text(never_best))))

    missing_input = []
    for label in input_hits:
        if label not in by_label:
            missing_input.append(label)
    if len(missing_input) > 0:
        qc.append(("WARNING", "%d searchdb hits of input MSA/HMMs missing from output: %s"
                   % (len(missing_input), list_text(missing_input))))
    elif n_input_msa + n_input_hmm > 0:
        qc.append(("OK", "every searchdb hit of the input MSA/HMMs is in the output"))

    dropped = []
    for label in state["evidence"]:
        if label not in trusted_labels and label not in by_label:
            dropped.append(label)
    if len(dropped) > 0:
        qc.append(("NOTE", "%d seed-pool sequences recruited at E <= %g are not in the "
                   "output (no hit at --search-evalue): %s"
                   % (len(dropped), params["init_evalue"], list_text(dropped))))

    creep = 0
    acc_only = 0
    for row in rows:
        if hmm_class(row["hmm"]) == "acc":
            if row["kind"] == "target":
                creep += 1
            else:
                acc_only += 1
    if creep + acc_only > 0:
        qc.append(("NOTE", "%d sequences have an accessory HMM as best HMM (%d also hit by a "
                   "target HMM, %d accessory-only)" % (creep + acc_only, creep, acc_only)))

    weak_out = 0
    for row in rows:
        if row["support"] == "weak":
            weak_out += 1
    if weak_out > 0:
        qc.append(("NOTE", "%d output sequences are supported only by weak HMMs" % weak_out))

    faa_labels = set()
    for label, seq in ks_fasta.read_fasta(P(state, "kitchen_sink.faa")):
        faa_labels.add(label)
    if faa_labels != set(by_label):
        qc.append(("WARNING", "kitchen_sink.faa and kitchen_sink.tsv labels differ"))

    warnings_path = P(state, "log", "warnings.log")
    n_warn = 0
    if os.path.exists(warnings_path):
        n_warn = len(open(warnings_path).readlines())
    qc.append(("INFO", "%d lines in log/warnings.log" % n_warn))

    for level, text in qc:
        w("  %-8s %s" % (level, text))
    w("")

    f = open(P(state, "summary_report.txt"), "w")
    f.write("\n".join(lines) + "\n")
    f.close()
    ks_phases.info("report: summary_report.txt, hmm_stats.tsv, stragglers.faa (%d)"
                   % len(stragglers))


def list_text(items, max_items=10):
    items = list(items)
    if len(items) <= max_items:
        return ", ".join(items)
    return ", ".join(items[:max_items]) + ", ... (%d more)" % (len(items) - max_items)
