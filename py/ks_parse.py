"""Parsers for output files of external tools."""

import os


def read_uc(path):
    """Parse a usearch UC file.

    Returns a list of clusters, each a list of labels. Clusters are listed in
    order of cluster number; members are in UC file order (centroid first).
    """
    clusters = {}
    for line in open(path):
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        rec_type = fields[0]
        if rec_type != "S" and rec_type != "H":
            continue
        cluster_nr = int(fields[1])
        label = fields[8]
        if cluster_nr not in clusters:
            clusters[cluster_nr] = []
        if rec_type == "S":
            clusters[cluster_nr].insert(0, label)
        else:
            clusters[cluster_nr].append(label)
    result = []
    for cluster_nr in sorted(clusters):
        result.append(clusters[cluster_nr])
    return result


def read_domtbl(path):
    """Parse a HMMER --domtblout file. Returns a list of dicts, one per domain."""
    rows = []
    for line in open(path):
        if line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 22:
            continue
        row = {}
        row["target"] = fields[0]
        row["tlen"] = int(fields[2])
        row["hmm"] = fields[3]
        row["qlen"] = int(fields[5])
        row["seq_evalue"] = float(fields[6])
        row["seq_score"] = float(fields[7])
        row["dom_i_evalue"] = float(fields[12])
        row["dom_score"] = float(fields[13])
        row["hmm_from"] = int(fields[15])
        row["hmm_to"] = int(fields[16])
        row["env_from"] = int(fields[19])
        row["env_to"] = int(fields[20])
        rows.append(row)
    return rows


def summarise_hits(rows, dom_evalue):
    """Combine domain rows into one hit per (target, hmm).

    Returns dict target -> dict hmm -> hit, where hit has keys
    evalue, score, env_from, env_to. The envelope spans all domains with
    i-Evalue <= dom_evalue; if there are none, the best domain is used.
    """
    grouped = {}
    for row in rows:
        key = (row["target"], row["hmm"])
        if key not in grouped:
            grouped[key] = []
        grouped[key].append(row)

    hits = {}
    for key in grouped:
        target, hmm = key
        domains = grouped[key]
        good = []
        for d in domains:
            if d["dom_i_evalue"] <= dom_evalue:
                good.append(d)
        if len(good) == 0:
            best = domains[0]
            for d in domains:
                if d["dom_i_evalue"] < best["dom_i_evalue"]:
                    best = d
            good = [best]
        env_from = good[0]["env_from"]
        env_to = good[0]["env_to"]
        for d in good:
            if d["env_from"] < env_from:
                env_from = d["env_from"]
            if d["env_to"] > env_to:
                env_to = d["env_to"]
        hit = {}
        hit["evalue"] = domains[0]["seq_evalue"]
        hit["score"] = domains[0]["seq_score"]
        hit["env_from"] = env_from
        hit["env_to"] = env_to
        if target not in hits:
            hits[target] = {}
        hits[target][hmm] = hit
    return hits


def better_hit(a_name, a, b_name, b):
    """True if hit a (to HMM a_name) is better than hit b (to HMM b_name).

    Lower E-value wins, then higher bit score, then HMM name.
    """
    if a["evalue"] != b["evalue"]:
        return a["evalue"] < b["evalue"]
    if a["score"] != b["score"]:
        return a["score"] > b["score"]
    return a_name < b_name


def best_hmm(hmm_to_hit, allowed=None):
    """Return (hmm_name, hit) for the best hit, or (None, None).

    If allowed is a function, only HMM names where allowed(name) is True count.
    """
    best_name = None
    best = None
    for name in hmm_to_hit:
        if allowed is not None and not allowed(name):
            continue
        hit = hmm_to_hit[name]
        if best is None or better_hit(name, hit, best_name, best):
            best_name = name
            best = hit
    return best_name, best


def read_blast_tab(path):
    """Parse blastp -outfmt '6 qseqid sseqid evalue bitscore'."""
    hits = []
    for line in open(path):
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 4:
            continue
        hits.append((fields[0], fields[1], float(fields[2]), float(fields[3])))
    return hits


def read_mcl_clusters(path):
    """Parse mcl --abc output: one cluster per line, labels tab-separated."""
    clusters = []
    for line in open(path):
        line = line.rstrip("\n")
        if line == "":
            continue
        clusters.append(line.split("\t"))
    return clusters


def read_hmm_names(path):
    """Return list of NAME values in an HMMER3 HMM file (one per model)."""
    names = []
    for line in open(path):
        if line.startswith("NAME "):
            names.append(line.split()[1])
    return names


def split_hmm_file(path):
    """Split a multi-model HMM file. Returns list of (name, text)."""
    models = []
    lines = []
    name = None
    for line in open(path):
        lines.append(line)
        if line.startswith("NAME "):
            name = line.split()[1]
        if line.startswith("//"):
            models.append((name, "".join(lines)))
            lines = []
            name = None
    return models


def rename_hmm_text(text, new_name):
    """Replace the NAME line of a single-model HMM text."""
    out = []
    for line in text.splitlines(True):
        if line.startswith("NAME "):
            line = "NAME  " + new_name + "\n"
        out.append(line)
    return "".join(out)


def strip_libname(name, libname):
    """HMM name without the --libname prefix (unchanged if no prefix)."""
    if libname != "" and name.startswith(libname):
        return name[len(libname):]
    return name


def read_libname(output_dir):
    """The --libname of a kitchen_sink run, from work/state.json."""
    import json
    state = json.load(open(os.path.join(output_dir, "work", "state.json")))
    return state.get("libname", "")
