"""The pipeline phases of kitchen_sink. One function per phase.

Each phase function takes (state, params). state is a plain dict holding
paths, counters and small tables; it is saved to work/state.json after each
phase so that a run can be resumed. params is a dict of option values.
"""

import concurrent.futures
import math
import os
import re
import shutil

import find_accessory_domains
import ks_fasta
import ks_parse
import ks_tools
from ks_run import info, warn

MSA_EXTENSIONS = [".afa", ".fa", ".fasta", ".aln"]

# Prefix for all HMM names (--libname), set by kitchen_sink.py.
LIBNAME = ""


def lib(name):
    """Full HMM name: library prefix + name."""
    return LIBNAME + name


def base(name):
    """HMM name without the library prefix."""
    return ks_parse.strip_libname(name, LIBNAME)


def set_fate(state, label, fate):
    """Record what happened to a seed-pool sequence (first fate wins)."""
    if label not in state["fate"]:
        state["fate"][label] = fate


# ---------------------------------------------------------------------------
# Paths and small helpers
# ---------------------------------------------------------------------------

def path(state, *parts):
    return os.path.join(state["out"], *parts)


def hmm_path(state, name):
    return path(state, "hmms", name + ".hmm")


def safe_name(text):
    """Make text safe for use as an HMM name and file name."""
    return re.sub(r"[^A-Za-z0-9_.-]", "_", text)


def concatenate_hmms(state, names, out_path):
    f = open(out_path, "w")
    for name in names:
        f.write(open(hmm_path(state, name)).read())
    f.close()


def number_suffix(name, prefix):
    """For name like 'round12' with prefix 'round' return 12, else None."""
    if name.startswith(prefix) and name[len(prefix):].isdigit():
        return int(name[len(prefix):])
    return None


def is_accessory(name):
    return number_suffix(base(name), "acc") is not None


def is_target(name):
    return not is_accessory(name)


def hmm_priority(name):
    """Sort key giving the origin priority of an HMM name (lower is higher)."""
    name = base(name)
    if name.startswith("msa_"):
        return (2, 0, name)
    if name.startswith("hmm_"):
        return (3, 0, name)
    if name == "round0":
        return (4, 0, name)
    classes = [("round", 5), ("mcl", 6), ("jack", 7), ("acc", 8)]
    for prefix, rank in classes:
        n = number_suffix(name, prefix)
        if n is not None:
            return (rank, n, name)
    return (9, 0, name)


def origin_priority(origin):
    if origin == "msas":
        return (0, 0, origin)
    if origin == "seed-seqs":
        return (1, 0, origin)
    return hmm_priority(origin)


def built_hmm_count(state):
    """Number of HMMs built by the pipeline from seeds: round, mcl and jack.
    Input HMMs (msa_, hmm_) and accessory HMMs are not counted."""
    n = 0
    for name in state["library"]:
        b = base(name)
        if b.startswith("round") or b.startswith("mcl") or b.startswith("jack"):
            n += 1
    return n


def hmm_budget(state, params):
    """How many more HMMs may be built before --max-hmms is reached."""
    return params["max_hmms"] - built_hmm_count(state)


def is_weak(state, params, labels):
    """True if every label has evidence E-value above --weak-evalue."""
    for label in labels:
        if state["evidence"].get(label, 0.0) <= params["weak_evalue"]:
            return False
    return True


def weak_cap_allows(state, params, labels, what):
    """Check the weak-HMM cap for a group about to become an HMM.

    Returns True if the HMM may be built (and counts it if weak).
    """
    if not is_weak(state, params, labels):
        return True
    if state["weak_hmms"] < params["max_weak_hmms"]:
        state["weak_hmms"] += 1
        state["weak_names"].append(what)
        return True
    warn("weak_skipped %s (%d seqs): weak-HMM cap %d reached"
         % (what, len(labels), params["max_weak_hmms"]))
    return False


def build_from_seqs(state, records, name, work_dir, step):
    """Align records with muscle, build hmms/NAME.hmm, copy MSA to msas/."""
    faa = os.path.join(work_dir, name + ".faa")
    afa = os.path.join(work_dir, name + ".afa")
    ks_fasta.write_fasta(faa, records)
    ks_tools.align(faa, afa, step)
    ks_tools.build_hmm(afa, name, hmm_path(state, name), step)
    shutil.copyfile(afa, path(state, "msas", name + ".afa"))
    state["library"].append(name)


def select(records, labels):
    """Records whose label is in labels, in record order."""
    keep = set(labels)
    out = []
    for label, seq in records:
        if label in keep:
            out.append((label, seq))
    return out


def remove(records, labels):
    drop = set(labels)
    out = []
    for label, seq in records:
        if label not in drop:
            out.append((label, seq))
    return out


# ---------------------------------------------------------------------------
# Phase 0 - prepare inputs
# ---------------------------------------------------------------------------

def add_trusted(trusted, origins, label, seq, origin, source):
    if label in trusted:
        if trusted[label] != seq:
            ks_fasta.fatal("Label %s appears twice in trusted input with different "
                           "sequences (second copy in %s)" % (label, source))
        if origin == "msas":
            origins[label] = "msas"
        return
    trusted[label] = seq
    origins[label] = origin


def phase_prepare(state, params):
    input_dir = path(state, "work", "input")
    trusted = {}
    origins = {}

    # Seed sequences
    if params["seed_seqs"]:
        records = ks_fasta.read_fasta(params["seed_seqs"])
        ks_fasta.check_not_nucleotide(records, params["seed_seqs"])
        for label, seq in records:
            seq = ks_fasta.normalise_seq(seq)
            if seq == "":
                warn("empty sequence %s in %s, skipped" % (label, params["seed_seqs"]))
                continue
            add_trusted(trusted, origins, label, seq, "seed-seqs", params["seed_seqs"])

    # Input MSAs: HMM from the MSA unchanged (apart from letter clean-up),
    # sequences without gaps become trusted sequences.
    if params["msas"]:
        for filename in sorted(os.listdir(params["msas"])):
            stem, ext = os.path.splitext(filename)
            if ext not in MSA_EXTENSIONS:
                continue
            msa_path = os.path.join(params["msas"], filename)
            records = ks_fasta.read_fasta(msa_path)
            if len(records) == 0:
                warn("empty MSA " + msa_path + ", skipped")
                continue
            ks_fasta.check_not_nucleotide(records, msa_path)
            aligned = []
            for label, seq in records:
                aligned.append((label, ks_fasta.normalise_seq(seq, aligned=True)))
            for label, seq in aligned:
                if len(seq) != len(aligned[0][1]):
                    ks_fasta.fatal("Rows of MSA %s have different lengths" % msa_path)
            name = lib("msa_" + safe_name(stem))
            if name in state["library"]:
                ks_fasta.fatal("Two MSAs map to the same HMM name " + name)
            afa = os.path.join(input_dir, name + ".afa")
            ks_fasta.write_fasta(afa, aligned)
            ks_tools.build_hmm(afa, name, hmm_path(state, name), "prepare")
            state["library"].append(name)
            for label, seq in aligned:
                ungapped = ks_fasta.normalise_seq(seq)
                if ungapped != "":
                    add_trusted(trusted, origins, label, ungapped, "msas", msa_path)

    # Input HMMs: one file per model, renamed hmm_<name>.
    if params["hmms"]:
        for filename in sorted(os.listdir(params["hmms"])):
            if not filename.endswith(".hmm"):
                continue
            for model_name, text in ks_parse.split_hmm_file(os.path.join(params["hmms"], filename)):
                name = lib("hmm_" + safe_name(model_name))
                n = 2
                while name in state["library"]:
                    name = lib("hmm_%s_%d" % (safe_name(model_name), n))
                    n += 1
                f = open(hmm_path(state, name), "w")
                f.write(ks_parse.rename_hmm_text(text, name))
                f.close()
                state["library"].append(name)

    # Search database
    db_records = ks_fasta.read_fasta(params["searchdb"])
    ks_fasta.check_not_nucleotide(db_records, params["searchdb"])
    db_out = []
    seen = set()
    for label, seq in db_records:
        if label in seen:
            ks_fasta.fatal("Duplicate label %s in %s" % (label, params["searchdb"]))
        seen.add(label)
        seq = ks_fasta.normalise_seq(seq)
        if seq == "":
            warn("empty sequence %s in searchdb, skipped" % label)
            continue
        db_out.append((label, seq))
    ks_fasta.write_fasta(path(state, "work", "input", "searchdb.faa"), db_out)
    state["dbsize"] = len(db_out)

    trusted_records = []
    for label in trusted:
        trusted_records.append((label, trusted[label]))
    ks_fasta.write_fasta(path(state, "work", "input", "trusted.faa"), trusted_records)
    state["trusted_origin"] = origins
    f = open(path(state, "work", "input", "trusted_origin.tsv"), "w")
    for label in origins:
        f.write(label + "\t" + origins[label] + "\n")
    f.close()

    info("prepare: %d trusted sequences, %d searchdb sequences, %d input HMMs"
         % (len(trusted_records), len(db_out), len(state["library"])))
    if len(trusted_records) == 0 and len(state["library"]) == 0:
        ks_fasta.fatal("No trusted sequences and no input HMMs")


# ---------------------------------------------------------------------------
# Phase 1 - initial recruit
# ---------------------------------------------------------------------------

def phase_init(state, params):
    work = path(state, "work", "init")
    trusted_faa = path(state, "work", "input", "trusted.faa")
    searchdb_faa = path(state, "work", "input", "searchdb.faa")
    trusted_records = ks_fasta.read_fasta(trusted_faa)

    pool = []
    evidence = {}
    if len(trusted_records) > 0:
        trusted90_faa = os.path.join(work, "trusted90.faa")
        ks_tools.cluster_representatives(trusted_faa, 0.9, trusted90_faa,
                                         os.path.join(work, "trusted90.uc"), "init")
        trusted90 = ks_fasta.read_fasta(trusted90_faa)
        # round0 aligns all trusted representatives, which is slow and pointless
        # when there are many of them (e.g. all ORFs of a set of genomes).
        if len(trusted90) <= params["max_round0_seqs"]:
            build_from_seqs(state, trusted90, lib("round0"), work, "init")
        else:
            info("init: round0 skipped, %d trusted representatives > --max-round0-seqs %d"
                 % (len(trusted90), params["max_round0_seqs"]))
        for label, seq in trusted90:
            pool.append((label, seq))
            evidence[label] = 0.0

    init_names = list(state["library"])
    init_hmm = os.path.join(work, "init.hmm")
    rows = []
    if len(init_names) > 0:
        concatenate_hmms(state, init_names, init_hmm)
        rows = ks_tools.search(init_hmm, searchdb_faa, params["init_evalue"], state["dbsize"],
                               os.path.join(work, "init.domtbl"), "init")
    hits = ks_parse.summarise_hits(rows, params["init_evalue"])

    db = ks_fasta.records_to_dict(ks_fasta.read_fasta(searchdb_faa))
    trusted_labels = set()
    for label, seq in trusted_records:
        trusted_labels.add(label)
    hit_records = []
    for label, seq in ks_fasta.read_fasta(searchdb_faa):
        if label not in hits or label in trusted_labels:
            continue
        name, hit = ks_parse.best_hmm(hits[label])
        region = ks_fasta.extract_region(db[label], hit["env_from"], hit["env_to"],
                                         params["hit_flank"])
        hit_records.append((label, region))
        evidence[label] = hit["evalue"]
    init_hits_faa = os.path.join(work, "init_hits.faa")
    ks_fasta.write_fasta(init_hits_faa, hit_records)

    init_hits90_faa = os.path.join(work, "init_hits90.faa")
    if len(hit_records) > 0:
        ks_tools.cluster_representatives(init_hits_faa, 0.9, init_hits90_faa,
                                         os.path.join(work, "init_hits90.uc"), "init")
        pool += ks_fasta.read_fasta(init_hits90_faa)

    ks_fasta.write_fasta(path(state, "work", "rounds", "round1_seeds.faa"), pool)
    pool_labels = set()
    for label, seq in pool:
        pool_labels.add(label)
    state["evidence"] = {}
    for label in evidence:
        if label in pool_labels:
            state["evidence"][label] = evidence[label]
    f = open(os.path.join(work, "pool_evidence.tsv"), "w")
    for label, seq in pool:
        f.write("%s\t%.3g\n" % (label, state["evidence"][label]))
    f.close()
    n_weak = 0
    for label in state["evidence"]:
        if state["evidence"][label] > params["weak_evalue"]:
            n_weak += 1
    n_hits90 = len(pool) - count_trusted(pool, trusted_labels)
    state["stats"]["init_hmms"] = len(init_names)
    state["stats"]["init_hits"] = len(hit_records)
    state["stats"]["init_hits90"] = n_hits90
    state["stats"]["pool"] = len(pool)
    state["stats"]["pool_trusted"] = len(pool) - n_hits90
    state["stats"]["pool_weak"] = n_weak
    info("init: %d initial HMMs, %d searchdb hits, %d after 90%% clustering, "
         "seed pool %d (%d weak)" % (len(init_names), len(hit_records), n_hits90,
                                     len(pool), n_weak))


def count_trusted(records, trusted_labels):
    n = 0
    for label, seq in records:
        if label in trusted_labels:
            n += 1
    return n


# ---------------------------------------------------------------------------
# Phase 2 - iterate
# ---------------------------------------------------------------------------

def phase_rounds(state, params):
    work = path(state, "work", "rounds")
    n = 1
    stop_reason = ""
    while True:
        seeds_faa = os.path.join(work, "round%d_seeds.faa" % n)
        seeds = ks_fasta.read_fasta(seeds_faa)
        if len(seeds) < params["min_hmm_seqs"]:
            stop_reason = "pool smaller than --min-hmm-seqs"
            break
        clusters = ks_tools.cluster(seeds_faa, 0.5, os.path.join(work, "round%d_c50.faa" % n),
                                    os.path.join(work, "round%d_c50.uc" % n), "rounds")
        biggest = clusters[0]
        for c in clusters:
            if len(c) > len(biggest):
                biggest = c
        if len(biggest) < params["min_hmm_seqs"]:
            stop_reason = "largest 50% cluster smaller than --min-hmm-seqs"
            break
        if hmm_budget(state, params) <= 0:
            warn("--max-hmms %d reached in rounds" % params["max_hmms"])
            stop_reason = "--max-hmms reached"
            break
        big = select(seeds, biggest)
        ks_fasta.write_fasta(os.path.join(work, "round%d_big50.faa" % n), big)

        removed = set(biggest)
        name = lib("round%d" % n)
        if weak_cap_allows(state, params, biggest, name):
            build_from_seqs(state, big, name, work, "rounds")
            rows = ks_tools.search(hmm_path(state, name), seeds_faa, params["iterate_evalue"],
                                   state["dbsize"], os.path.join(work, name + "_seed_hits.domtbl"),
                                   "rounds")
            hit_labels = set()
            for row in rows:
                hit_labels.add(row["target"])
            not_hit = 0
            for label in biggest:
                if label not in hit_labels:
                    not_hit += 1
            if not_hit > 0:
                warn("%s: %d of %d big50 members not hit by %s at E <= %g"
                     % (name, not_hit, len(biggest), name, params["iterate_evalue"]))
            state["round_qc"].append([name, len(biggest), not_hit, len(hit_labels | set(biggest))])
            for label in biggest:
                set_fate(state, label, name + ":seed")
            for label in hit_labels:
                set_fate(state, label, name + ":hit")
            removed = removed | hit_labels
            info("%s: big50 %d, removed %d, pool left %d"
                 % (name, len(biggest), len(removed), len(seeds) - len(removed)))
        else:
            for label in biggest:
                set_fate(state, label, "weak_skipped:" + name)
        next_seeds = remove(seeds, removed)
        ks_fasta.write_fasta(os.path.join(work, "round%d_seeds.faa" % (n + 1)), next_seeds)
        n += 1

    last = os.path.join(work, "round%d_seeds.faa" % n)
    state["stats"]["rounds"] = n - 1
    state["stats"]["rounds_stop_reason"] = stop_reason
    state["stats"]["leftover"] = len(ks_fasta.read_fasta(last))
    shutil.copyfile(last, os.path.join(work, "leftover_seeds.faa"))
    info("rounds: %d rounds, %d leftover seeds"
         % (n - 1, len(ks_fasta.read_fasta(last))))


# ---------------------------------------------------------------------------
# Phase 3 - MCL on leftovers
# ---------------------------------------------------------------------------

def blast_mcl_clusters(in_faa, prefix, params, step):
    """blastp all-vs-all on in_faa, then MCL. Output files start with prefix.

    Edge weight is -log10(E) (capped at 200) of the best hit per unordered pair,
    self-hits removed. Returns (clusters, n_edges); clusters are lists of labels,
    largest first. Sequences with no edges are not in any cluster.
    """
    blast_hits = ks_tools.blast_all_vs_all(in_faa, prefix + "blastdb", params["blastp_evalue"],
                                           prefix + "all_vs_all.tsv", step)
    best = {}
    for q, s, evalue, score in blast_hits:
        if q == s:
            continue
        if q < s:
            pair = (q, s)
        else:
            pair = (s, q)
        if pair not in best or evalue < best[pair]:
            best[pair] = evalue
    abc_path = prefix + "edges.abc"
    f = open(abc_path, "w")
    for pair in best:
        evalue = best[pair]
        if evalue <= 0:
            weight = 200.0
        else:
            weight = -math.log10(evalue)
            if weight > 200.0:
                weight = 200.0
        if weight <= 0:
            weight = 0.001
        f.write("%s\t%s\t%.3f\n" % (pair[0], pair[1], weight))
    f.close()
    clusters = []
    if len(best) > 0:
        clusters = ks_tools.run_mcl(abc_path, params["mcl_inflation"], prefix + "clusters.txt",
                                    step)
    return clusters, len(best)


def phase_mcl(state, params):
    work = path(state, "work", "mcl")
    leftover = ks_fasta.read_fasta(path(state, "work", "rounds", "leftover_seeds.faa"))
    jack_seeds_faa = path(state, "work", "jack", "jack_seeds.faa")
    if hmm_budget(state, params) <= 0:
        for label, seq in leftover:
            set_fate(state, label, "hmm_cap:mcl")
        ks_fasta.write_fasta(jack_seeds_faa, [])
        state["stats"]["jack_seeds"] = 0
        info("mcl: skipped, --max-hmms %d reached, %d leftover seeds are stragglers"
             % (params["max_hmms"], len(leftover)))
        return
    if len(leftover) < 2:
        ks_fasta.write_fasta(jack_seeds_faa, leftover)
        info("mcl: skipped, %d leftover seeds" % len(leftover))
        return

    leftover_faa = os.path.join(work, "leftover_seeds.faa")
    ks_fasta.write_fasta(leftover_faa, leftover)
    clusters, n_edges = blast_mcl_clusters(leftover_faa, os.path.join(work, ""), params, "mcl")
    in_cluster = set()
    skipped = set()
    n_built = 0
    for k in range(len(clusters)):
        members = clusters[k]
        if len(members) < params["min_hmm_seqs"]:
            continue
        for label in members:
            in_cluster.add(label)
        if hmm_budget(state, params) <= 0:
            for label in members:
                set_fate(state, label, "hmm_cap:mcl")
            continue
        name = lib("mcl%d" % k)
        if not weak_cap_allows(state, params, members, name):
            for label in members:
                skipped.add(label)
                set_fate(state, label, "weak_skipped:" + name)
            continue
        build_from_seqs(state, select(leftover, members), name, work, "mcl")
        for label in members:
            set_fate(state, label, name + ":seed")
        n_built += 1

    jack_seeds = []
    for label, seq in leftover:
        if label not in in_cluster and label not in skipped:
            if hmm_budget(state, params) <= 0:
                set_fate(state, label, "hmm_cap:jack")
            else:
                jack_seeds.append((label, seq))
    ks_fasta.write_fasta(jack_seeds_faa, jack_seeds)
    state["stats"]["mcl_edges"] = n_edges
    state["stats"]["mcl_clusters"] = len(clusters)
    state["stats"]["mcl_built"] = n_built
    state["stats"]["jack_seeds"] = len(jack_seeds)
    info("mcl: %d edges, %d clusters, %d HMMs built, %d singletons for jackhmmer"
         % (n_edges, len(clusters), n_built, len(jack_seeds)))


# ---------------------------------------------------------------------------
# Phase 4 - jackhmmer
# ---------------------------------------------------------------------------

def jack_one_seed(state, params, work, searchdb_faa, i, record, cpus):
    """jackhmmer one seed, then check whether its HMM finds anything but the seed.

    Runs in a worker thread, so it must not change state.
    Returns (i, final_hmm or None, found_other).
    """
    label, seq = record
    query_faa = os.path.join(work, "query%d.faa" % i)
    ks_fasta.write_fasta(query_faa, [(label, seq)])
    chk_prefix = os.path.join(work, "query%d" % i)
    final_hmm = ks_tools.jackhmmer(query_faa, searchdb_faa, params["jack_iters"],
                                   params["jack_evalue"], state["dbsize"], chk_prefix,
                                   os.path.join(work, "query%d.domtbl" % i), "jack", cpus)
    if final_hmm is None:
        return i, None, False
    rows = ks_tools.search(final_hmm, searchdb_faa, params["jack_evalue"], state["dbsize"],
                           os.path.join(work, "query%d_check.domtbl" % i), "jack", cpus)
    found_other = False
    for row in rows:
        if row["target"] != label:
            found_other = True
            break
    return i, final_hmm, found_other


def phase_jack(state, params):
    work = path(state, "work", "jack")
    seeds = ks_fasta.read_fasta(os.path.join(work, "jack_seeds.faa"))
    searchdb_faa = path(state, "work", "input", "searchdb.faa")
    if params["no_jack"]:
        for label, seq in seeds:
            set_fate(state, label, "jackhmmer_off")
        state["stats"]["jack_kept"] = 0
        info("jack: skipped (--no-jack), %d singletons" % len(seeds))
        return

    # Prefilter: jackhmmer only seeds with a DIAMOND hit to another searchdb sequence.
    with_hit = None
    if params["diamond_effort"] != "off" and len(seeds) > 0:
        db_prefix = os.path.join(work, "searchdb")
        ks_tools.diamond_makedb(searchdb_faa, db_prefix, "jack")
        with_hit = ks_tools.diamond_search(os.path.join(work, "jack_seeds.faa"), db_prefix,
                                           params["diamond_effort"], params["diamond_evalue"],
                                           os.path.join(work, "diamond.tsv"), "jack")
        info("jack: %d of %d singletons have a DIAMOND --%s hit"
             % (len(with_hit), len(seeds), params["diamond_effort"]))
        state["stats"]["jack_diamond_hits"] = len(with_hit)

    # Decide which seeds get jackhmmer. Weak seeds subject to the weak-HMM cap
    # are run too; the cap is applied below in seed order, as in a serial run.
    to_run = []
    for i in range(len(seeds)):
        label, seq = seeds[i]
        if with_hit is not None and label not in with_hit:
            set_fate(state, label, "jackhmmer_no_diamond_hit")
            continue
        if is_weak(state, params, [label]) and not params["jack_weak_seeds"]:
            warn("weak_skipped jackhmmer seed %s: weak seeds need --jack-weak-seeds" % label)
            set_fate(state, label, "weak_skipped:jackhmmer")
            continue
        to_run.append(i)

    # Run jackhmmer jobs concurrently; HMMER gains little beyond a few threads per job.
    jobs = params["jack_jobs"]
    if jobs < 1:
        jobs = max(1, params["threads"] // 4)
    cpus = max(1, params["threads"] // jobs)
    info("jack: %d jackhmmer runs, %d at a time with %d CPUs each" % (len(to_run), jobs, cpus))
    # Runs go in batches of `jobs`; results are applied in seed order, so HMM
    # names, the weak cap and the --max-hmms cap match a serial run.
    k = 0
    pool = concurrent.futures.ThreadPoolExecutor(max_workers=jobs)
    n_done = 0
    pos = 0
    while pos < len(to_run):
        if hmm_budget(state, params) <= 0:
            break
        batch = to_run[pos:pos + jobs]
        pos += len(batch)
        futures = []
        for i in batch:
            futures.append(pool.submit(jack_one_seed, state, params, work, searchdb_faa,
                                       i, seeds[i], cpus))
        results = {}
        for future in futures:
            i, final_hmm, found_other = future.result()
            results[i] = (final_hmm, found_other)
        for i in batch:
            n_done += 1
            if n_done % 100 == 0:
                info("jack: %d of %d jackhmmer runs done" % (n_done, len(to_run)))
            label, seq = seeds[i]
            final_hmm, found_other = results[i]
            if hmm_budget(state, params) <= 0:
                set_fate(state, label, "hmm_cap:jack")
                continue
            seed_is_weak = is_weak(state, params, [label])
            if seed_is_weak and state["weak_hmms"] >= params["max_weak_hmms"]:
                warn("weak_skipped jackhmmer seed %s: weak-HMM cap reached" % label)
                set_fate(state, label, "weak_skipped:jackhmmer_cap")
                continue
            if final_hmm is None:
                set_fate(state, label, "jackhmmer_no_checkpoint")
                continue
            if not found_other:
                set_fate(state, label, "jackhmmer_found_only_itself")
                continue
            name = lib("jack%d" % k)
            if seed_is_weak:
                state["weak_hmms"] += 1
                state["weak_names"].append(name)
            text = ks_parse.split_hmm_file(final_hmm)[0][1]
            f = open(hmm_path(state, name), "w")
            f.write(ks_parse.rename_hmm_text(text, name))
            f.close()
            state["library"].append(name)
            set_fate(state, label, name + ":seed")
            k += 1
    pool.shutdown()
    for i in to_run[pos:]:
        set_fate(state, seeds[i][0], "hmm_cap:jack")
    if pos < len(to_run):
        warn("--max-hmms %d reached in jack, %d seeds not run" % (params["max_hmms"],
                                                                  len(to_run) - pos))
    state["stats"]["jack_kept"] = k
    info("jack: %d HMMs kept" % k)


# ---------------------------------------------------------------------------
# Phase 5 - library search
# ---------------------------------------------------------------------------

def phase_search(state, params):
    concatenate_hmms(state, state["library"], path(state, "hmms", "library.hmm"))
    library_hmm = path(state, "hmms", "library.hmm")
    ks_tools.search(library_hmm, path(state, "work", "input", "searchdb.faa"),
                    params["search_evalue"], state["dbsize"],
                    path(state, "work", "library_db.domtbl"), "search")
    search_trusted(state, library_hmm, path(state, "work", "library_trusted.domtbl"))
    info("search: library of %d HMMs searched" % len(state["library"]))


def search_trusted(state, hmm_file, domtbl):
    trusted_faa = path(state, "work", "input", "trusted.faa")
    if len(ks_fasta.read_fasta(trusted_faa)) == 0:
        open(domtbl, "w").close()
        return
    ks_tools.search(hmm_file, trusted_faa, 10, state["dbsize"], domtbl, "search")


# ---------------------------------------------------------------------------
# Hit collection used by phases 6, 8 and 9
# ---------------------------------------------------------------------------

def collect_hits(state, params, include_accessory):
    """Return (sequences, hits) for all candidates.

    sequences: label -> full-length sequence (trusted version wins)
    hits: label -> dict hmm -> hit (evalue, score, env_from, env_to)
    Candidate order: trusted in input order, then searchdb in file order.
    """
    trusted = ks_fasta.read_fasta(path(state, "work", "input", "trusted.faa"))
    db = ks_fasta.read_fasta(path(state, "work", "input", "searchdb.faa"))
    files = [("library_db.domtbl", params["search_evalue"], False),
             ("library_trusted.domtbl", params["search_evalue"], True)]
    if include_accessory:
        files.append(("accessory_db.domtbl", params["accessory_search_evalue"], False))
        files.append(("accessory_trusted.domtbl", params["accessory_search_evalue"], True))

    db_hits = {}
    trusted_hits = {}
    for filename, evalue, is_trusted_file in files:
        rows = ks_parse.read_domtbl(path(state, "work", filename))
        summary = ks_parse.summarise_hits(rows, evalue)
        if is_trusted_file:
            dest = trusted_hits
        else:
            dest = db_hits
        for label in summary:
            if label not in dest:
                dest[label] = {}
            for name in summary[label]:
                dest[label][name] = summary[label][name]

    sequences = {}
    hits = {}
    order = []
    for label, seq in trusted:
        sequences[label] = seq
        hits[label] = trusted_hits.get(label, {})
        order.append(label)
    for label, seq in db:
        if label in sequences:
            continue
        if label in db_hits:
            sequences[label] = seq
            hits[label] = db_hits[label]
            order.append(label)
    return order, sequences, hits


def write_assignment(state, params, order, sequences, hits, allowed, out_dir, full_length):
    """Assign each candidate to its best allowed HMM, write NAME.faa and NAME.a2m."""
    groups = {}
    group_order = []
    for label in order:
        name, hit = ks_parse.best_hmm(hits[label], allowed)
        if name is None:
            if label not in state["trusted_origin"]:
                continue
            name = "unassigned_trusted"
            seq = sequences[label]
        elif full_length:
            seq = sequences[label]
        else:
            seq = ks_fasta.extract_region(sequences[label], hit["env_from"], hit["env_to"],
                                          params["hit_flank"])
        if name not in groups:
            groups[name] = []
            group_order.append(name)
        groups[name].append((label, seq))
    for name in group_order:
        faa = os.path.join(out_dir, name + ".faa")
        ks_fasta.write_fasta(faa, groups[name])
        if name != "unassigned_trusted":
            ks_tools.hmmalign(hmm_path(state, name), faa, os.path.join(out_dir, name + ".a2m"),
                              "assign")
    return groups


# ---------------------------------------------------------------------------
# Phase 6 - provisional assignment (target HMMs only)
# ---------------------------------------------------------------------------

def phase_provisional(state, params):
    order, sequences, hits = collect_hits(state, params, include_accessory=False)
    # Full-length sequences, so that terminal extensions (neighbouring
    # domains) appear as terminal inserts for accessory-domain detection.
    groups = write_assignment(state, params, order, sequences, hits, is_target,
                              path(state, "work", "provisional"), full_length=True)
    n = 0
    for name in groups:
        n += len(groups[name])
    info("provisional: %d candidates in %d groups" % (n, len(groups)))


# ---------------------------------------------------------------------------
# Phase 7 - accessory domains
# ---------------------------------------------------------------------------

def trim_gappy_columns(records, max_gap_pct):
    if len(records) == 0:
        return records
    n_cols = len(records[0][1])
    keep = []
    for j in range(n_cols):
        gaps = 0
        for label, seq in records:
            if seq[j] == "-" or seq[j] == ".":
                gaps += 1
        if 100.0 * gaps / len(records) <= max_gap_pct:
            keep.append(j)
    out = []
    for label, seq in records:
        chars = []
        for j in keep:
            chars.append(seq[j])
        trimmed = "".join(chars)
        if trimmed.replace("-", "") != "":
            out.append((label, trimmed))
    return out


def phase_accessory(state, params):
    work = path(state, "work", "accessory")
    prov = path(state, "work", "provisional")
    acc_names = []
    summary = open(os.path.join(work, "candidates.tsv"), "w")
    summary.write("name\tsource\ttype\tpos_from\tpos_to\tnseqs\n")
    for filename in sorted(os.listdir(prov)):
        if not filename.endswith(".a2m"):
            continue
        source = filename[:-4]
        records = ks_fasta.read_fasta(os.path.join(prov, filename))
        if len(records) < params["min_subgroup_seqs"]:
            continue
        labels = []
        seqs = []
        for label, seq in records:
            labels.append(label)
            seqs.append(seq)
        results = find_accessory_domains.find_accessory_domains(
            labels, seqs, params["min_subgroup_seqs"], params["max_subgroup_pct"],
            params["min_accessory_columns"], params["max_accessory_gap_pct"],
            insert_pct_check=False)
        max_seqs = int(params["max_subgroup_pct"] * len(records) / 100.0)
        candidates = []
        for kind, pos_from, pos_to, segments in results:
            if kind != "insert_all":
                candidates.append((kind, pos_from, pos_to, segments))
                continue
            # Too many rows have a long insert here to be a subgroup by
            # presence alone: split the segments by content.
            prefix = os.path.join(work, "%s_slot%d_" % (source, pos_from))
            seg_faa = prefix + "segments.faa"
            ks_fasta.write_fasta(seg_faa, segments)
            clusters, n_edges = blast_mcl_clusters(seg_faa, prefix, params, "accessory")
            for members in clusters:
                if params["min_subgroup_seqs"] <= len(members) <= max_seqs:
                    candidates.append(("insert_split", pos_from, pos_to,
                                       select(segments, members)))
        for kind, pos_from, pos_to, segments in candidates:
            name = lib("acc%d" % len(acc_names))
            faa = os.path.join(work, name + ".faa")
            raw_afa = os.path.join(work, name + "_raw.afa")
            ks_fasta.write_fasta(faa, segments)
            ks_tools.align(faa, raw_afa, "accessory")
            trimmed = trim_gappy_columns(ks_fasta.read_fasta(raw_afa), params["trim_gap_pct"])
            if len(trimmed) < params["min_subgroup_seqs"] or len(trimmed[0][1]) < params["min_accessory_columns"]:
                continue
            afa = path(state, "msas", name + ".afa")
            ks_fasta.write_fasta(afa, trimmed)
            ks_tools.build_hmm(afa, name, hmm_path(state, name), "accessory")
            acc_names.append(name)
            if source in state["weak_names"]:
                state["weak_names"].append(name)
            summary.write("%s\t%s\t%s\t%d\t%d\t%d\n"
                          % (name, source, kind, pos_from, pos_to, len(segments)))
    summary.close()
    state["accessory"] = acc_names

    acc_hmm = path(state, "hmms", "accessory.hmm")
    concatenate_hmms(state, acc_names, acc_hmm)
    concatenate_hmms(state, state["library"] + acc_names, path(state, "hmms", "library.hmm"))
    db_domtbl = path(state, "work", "accessory_db.domtbl")
    trusted_domtbl = path(state, "work", "accessory_trusted.domtbl")
    if len(acc_names) == 0:
        open(db_domtbl, "w").close()
        open(trusted_domtbl, "w").close()
        info("accessory: no accessory domains found")
        return
    rows = ks_tools.search(acc_hmm, path(state, "work", "input", "searchdb.faa"),
                           params["accessory_search_evalue"], state["dbsize"], db_domtbl,
                           "accessory")
    search_trusted(state, acc_hmm, trusted_domtbl)

    # For the record: hits found only by accessory HMMs.
    target_hits = set()
    for row in ks_parse.read_domtbl(path(state, "work", "library_db.domtbl")):
        target_hits.add(row["target"])
    acc_only = set()
    for row in rows:
        if row["target"] not in target_hits:
            acc_only.add(row["target"])
    db = ks_fasta.read_fasta(path(state, "work", "input", "searchdb.faa"))
    ks_fasta.write_fasta(os.path.join(work, "accessory_only_hits.faa"), select(db, acc_only))
    info("accessory: %d accessory HMMs, %d searchdb hits found only by them"
         % (len(acc_names), len(acc_only)))


# ---------------------------------------------------------------------------
# Phase 8 - final assignment (all HMMs compete)
# ---------------------------------------------------------------------------

def phase_assign(state, params):
    order, sequences, hits = collect_hits(state, params, include_accessory=True)
    groups = write_assignment(state, params, order, sequences, hits, None,
                              path(state, "assigned"), full_length=False)
    info("assign: %d candidates in %d groups" % (len(order), len(groups)))


# ---------------------------------------------------------------------------
# Phase 9 - output
# ---------------------------------------------------------------------------

def fmt_evalue(x):
    return "%.3g" % x


def phase_output(state, params):
    order, sequences, hits = collect_hits(state, params, include_accessory=True)
    rows = []
    for label in order:
        h = hits[label]
        trusted_origin = state["trusted_origin"].get(label)
        if trusted_origin is not None:
            origin = trusted_origin
        else:
            origin = None
            for name in h:
                if origin is None or hmm_priority(name) < hmm_priority(origin):
                    origin = name
        best_name, best = ks_parse.best_hmm(h)
        target_name, target = ks_parse.best_hmm(h, is_target)
        if trusted_origin is not None or target_name is not None:
            kind = "target"
        else:
            kind = "accessory"
        row = {}
        row["label"] = label
        row["origin"] = origin
        row["kind"] = kind
        row["support"] = "weak"
        if trusted_origin is not None:
            row["support"] = "strong"
        for name in h:
            if name not in state["weak_names"]:
                row["support"] = "strong"
        row["seq_len"] = len(sequences[label])
        if best is None:
            row["hmm"] = "unassigned_trusted"
            row["evalue"] = "NA"
            row["sort_evalue"] = 1e99
            row["bitscore"] = "NA"
            row["env_from"] = "NA"
            row["env_to"] = "NA"
        else:
            row["hmm"] = best_name
            row["evalue"] = fmt_evalue(best["evalue"])
            row["sort_evalue"] = best["evalue"]
            row["bitscore"] = "%.1f" % best["score"]
            row["env_from"] = str(best["env_from"])
            row["env_to"] = str(best["env_to"])
        if origin == "msas":
            row["evalue"] = "0"
            row["sort_evalue"] = 0.0
        if target is None:
            row["target_hmm"] = "NA"
            row["target_evalue"] = "NA"
        else:
            row["target_hmm"] = target_name
            row["target_evalue"] = fmt_evalue(target["evalue"])
        rows.append(row)

    rows.sort(key=lambda r: (origin_priority(r["origin"]), r["sort_evalue"]))
    columns = ["label", "origin", "hmm", "kind", "support", "evalue", "bitscore", "env_from", "env_to",
               "target_hmm", "target_evalue", "seq_len"]
    f = open(path(state, "kitchen_sink.tsv"), "w")
    f.write("\t".join(columns) + "\n")
    for row in rows:
        values = []
        for c in columns:
            values.append(str(row[c]))
        f.write("\t".join(values) + "\n")
    f.close()

    fasta = []
    for row in rows:
        defline = "%s origin=%s;hmm=%s;kind=%s;support=%s;evalue=%s;target_hmm=%s;" % (
            row["label"], row["origin"], row["hmm"], row["kind"], row["support"], row["evalue"],
            row["target_hmm"])
        fasta.append((defline, sequences[row["label"]]))
    ks_fasta.write_fasta(path(state, "kitchen_sink.faa"), fasta)

    n_acc = 0
    for row in rows:
        if row["kind"] == "accessory":
            n_acc += 1
    info("output: %d sequences (%d accessory-only) written to %s"
         % (len(rows), n_acc, path(state, "kitchen_sink.tsv")))


PHASES = [
    ("prepare", phase_prepare),
    ("init", phase_init),
    ("rounds", phase_rounds),
    ("mcl", phase_mcl),
    ("jack", phase_jack),
    ("search", phase_search),
    ("provisional", phase_provisional),
    ("accessory", phase_accessory),
    ("assign", phase_assign),
    ("output", phase_output),
]
