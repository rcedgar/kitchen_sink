"""Thin wrappers around external tools. Each function runs one command line."""

import glob
import os
import shutil

import ks_fasta
import ks_parse
from ks_run import run, tool

# Number of threads for tools that support it, set by kitchen_sink.py.
THREADS = 1

MUSCLE_SUPER5_MIN_SEQS = 501


def cluster(in_faa, identity, centroids_faa, uc_path, step):
    """UCLUST at fractional identity. Returns list of clusters (lists of labels)."""
    run([tool("usearch"), "-cluster_fast", in_faa, "-id", identity,
         "-centroids", centroids_faa, "-uc", uc_path,
         "-threads", THREADS, "-quiet"], step)
    return ks_parse.read_uc(uc_path)


def cluster_representatives(in_faa, identity, out_faa, uc_path, step):
    """Cluster and write one representative per cluster to out_faa.

    The representative is the member with the most non-X residues,
    ties broken by order in the UC file (centroid first).
    Returns the list of representative labels.
    """
    records = ks_fasta.read_fasta(in_faa)
    seqs = ks_fasta.records_to_dict(records)
    if len(records) == 0:
        ks_fasta.write_fasta(out_faa, [])
        return []
    tmp_centroids = out_faa + ".centroids"
    clusters = cluster(in_faa, identity, tmp_centroids, uc_path, step)
    os.remove(tmp_centroids)
    rep_labels = []
    for members in clusters:
        best = members[0]
        for label in members:
            if ks_fasta.count_non_x(seqs[label]) > ks_fasta.count_non_x(seqs[best]):
                best = label
        rep_labels.append(best)
    # Write in input order so output is stable.
    rep_set = set(rep_labels)
    out = []
    for label, seq in records:
        if label in rep_set:
            out.append((label, seq))
    ks_fasta.write_fasta(out_faa, out)
    return rep_labels


def align(in_faa, out_afa, step):
    """MSA with muscle. Uses -super5 for large inputs. Single sequence is copied."""
    records = ks_fasta.read_fasta(in_faa)
    if len(records) == 1:
        shutil.copyfile(in_faa, out_afa)
        return
    if len(records) >= MUSCLE_SUPER5_MIN_SEQS:
        cmd_name = "-super5"
    else:
        cmd_name = "-align"
    run([tool("muscle"), cmd_name, in_faa, "-output", out_afa,
         "-threads", THREADS], step)


def build_hmm(in_afa, name, out_hmm, step):
    run([tool("hmmbuild"), "--amino", "--informat", "afa", "-n", name,
         out_hmm, in_afa], step)


def search(hmm_path, db_faa, evalue, dbsize, domtbl_path, step, cpus=None):
    """hmmsearch with -Z dbsize. Returns parsed domtbl rows."""
    if cpus is None:
        cpus = hmmer_cpus()
    run([tool("hmmsearch"), "-Z", dbsize, "-E", evalue, "--domE", evalue,
         "--domtblout", domtbl_path, "--noali", "--cpu", cpus,
         hmm_path, db_faa], step, stdout_path=os.devnull)
    return ks_parse.read_domtbl(domtbl_path)


def hmmalign(hmm_path, in_faa, out_a2m, step):
    run([tool("hmmalign"), "--amino", "--outformat", "A2M", "-o", out_a2m,
         hmm_path, in_faa], step)


def jackhmmer(query_faa, db_faa, iters, evalue, dbsize, chk_prefix, domtbl_path, step,
              cpus=None):
    """Run jackhmmer. Returns path of the last checkpoint HMM, or None."""
    if cpus is None:
        cpus = hmmer_cpus()
    run([tool("jackhmmer"), "-N", iters, "-E", evalue, "--incE", evalue,
         "--domE", evalue, "--incdomE", evalue, "-Z", dbsize,
         "--chkhmm", chk_prefix, "--domtblout", domtbl_path, "--noali",
         "--cpu", cpus, query_faa, db_faa], step, stdout_path=os.devnull)
    best_path = None
    best_iter = 0
    for path in glob.glob(chk_prefix + "-*.hmm"):
        suffix = path[len(chk_prefix) + 1:-4]
        if suffix.isdigit() and int(suffix) > best_iter:
            best_iter = int(suffix)
            best_path = path
    return best_path


def blast_all_vs_all(in_faa, db_prefix, evalue, out_tsv, step):
    run([tool("makeblastdb"), "-in", in_faa, "-dbtype", "prot", "-out", db_prefix], step)
    run([tool("blastp"), "-query", in_faa, "-db", db_prefix, "-evalue", evalue,
         "-outfmt", "6 qseqid sseqid evalue bitscore",
         "-max_target_seqs", 100000, "-num_threads", THREADS, "-out", out_tsv], step)
    return ks_parse.read_blast_tab(out_tsv)


# Values allowed for --diamond-effort, each is a DIAMOND sensitivity flag.
DIAMOND_EFFORTS = ["fast", "mid-sensitive", "sensitive", "more-sensitive",
                   "very-sensitive", "ultra-sensitive"]


def diamond_makedb(in_faa, db_prefix, step):
    run([tool("diamond"), "makedb", "--in", in_faa, "--db", db_prefix,
         "--threads", THREADS, "--quiet"], step)


def diamond_search(query_faa, db_prefix, effort, evalue, out_tsv, step):
    """DIAMOND blastp. Returns the set of query labels with a hit to some other label."""
    run([tool("diamond"), "blastp", "--query", query_faa, "--db", db_prefix,
         "--" + effort, "--evalue", evalue, "--max-target-seqs", 5,
         "--outfmt", 6, "qseqid", "sseqid", "evalue", "bitscore",
         "--threads", THREADS, "--out", out_tsv, "--quiet"], step)
    found = set()
    f = open(out_tsv)
    for line in f:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 2:
            continue
        if fields[0] != fields[1]:
            found.add(fields[0])
    f.close()
    return found


def run_mcl(abc_path, inflation, out_path, step):
    run([tool("mcl"), abc_path, "--abc", "-I", inflation, "-o", out_path,
         "-te", min(THREADS, 32)], step)
    return ks_parse.read_mcl_clusters(out_path)


def hmmer_cpus():
    # hmmsearch gains little beyond a few dozen worker threads.
    if THREADS > 32:
        return 32
    return THREADS
