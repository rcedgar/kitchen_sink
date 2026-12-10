#!/usr/bin/env python3
"""Dependency test: run every external command line once on dependency_test/.

Intermediate files and tool logs go to a temporary directory, which is
deleted if the test passes and kept for inspection if it fails.
Writes <tool>.version files and finally OK to dependency_test_output/.
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile

import ks_fasta
import ks_parse
import ks_run
import ks_tools

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEST_DIR = os.path.join(REPO_DIR, "dependency_test")
OUT_DIR = os.path.join(REPO_DIR, "dependency_test_output")
OK_PATH = os.path.join(OUT_DIR, "OK")

HELP = """
How to fix: install the missing tool and put it on PATH, or give its location:
  --muscle PATH      muscle v5 or later (default binary name muscle5)
  --usearch PATH     usearch v11 or later
  --hmmer-dir DIR    directory with hmmbuild, hmmsearch, hmmalign, jackhmmer (HMMER 3.x)
  --blast-dir DIR    directory with makeblastdb, blastp (BLAST+)
  --mcl PATH         mcl
  --diamond PATH     diamond (DIAMOND v2)
Then rerun with --recheck-deps.
"""


def version_of(name):
    """Return the first non-empty line of the tool's version output."""
    exe = ks_run.tool(name)
    if name == "muscle":
        cmd = [exe, "-version"]
    elif name == "usearch":
        cmd = [exe, "--version"]
    elif name in ["makeblastdb", "blastp"]:
        cmd = [exe, "-version"]
    elif name == "mcl":
        cmd = [exe, "--version"]
    elif name == "diamond":
        cmd = [exe, "version"]
    else:
        cmd = [exe, "-h"]
    cmd = ks_run.command_prefix(exe) + cmd[1:]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for line in p.stdout.splitlines():
        line = line.strip()
        if line == "":
            continue
        if name in ["hmmbuild", "hmmsearch", "hmmalign", "jackhmmer"] and "HMMER" not in line:
            continue
        return line
    return "unknown"


def fail(message):
    sys.stderr.write("\nkitchen_sink dependency test FAILED: " + message + "\n")
    if ks_run.LOG_DIR is not None:
        sys.stderr.write("Tool logs and working files kept in " + ks_run.LOG_DIR + "\n")
    sys.stderr.write(HELP + "\n")
    sys.exit(1)


def run_dependency_test():
    missing = ks_run.find_missing_tools()
    if len(missing) > 0:
        text = ""
        for name, exe in missing:
            text += "\n  %s: executable '%s' not found" % (name, exe)
        fail(text)

    if os.path.exists(OUT_DIR):
        shutil.rmtree(OUT_DIR)
    os.makedirs(OUT_DIR)
    d = tempfile.mkdtemp(prefix="kitchen_sink_deps_")
    sys.stderr.write("Dependency test working files in " + d + "\n")
    saved_log_dir = ks_run.LOG_DIR
    ks_run.init_logging(d)

    seeds = os.path.join(d, "seeds.faa")
    records = []
    for label, seq in ks_fasta.read_fasta(os.path.join(TEST_DIR, "seed_seqs.fa")):
        records.append((label, ks_fasta.normalise_seq(seq)))
    ks_fasta.write_fasta(seeds, records)
    db = os.path.join(TEST_DIR, "searchdb.fa")
    msa = os.path.join(TEST_DIR, "msas", "Nidovirales.afa")

    ks_tools.cluster(seeds, 0.9, os.path.join(d, "c90.faa"), os.path.join(d, "c90.uc"), "deps")
    ks_tools.align(seeds, os.path.join(d, "seeds.afa"), "deps")
    ks_run.run([ks_run.tool("muscle"), "-super5", seeds, "-output",
                os.path.join(d, "seeds_super5.afa")], "deps")
    ks_tools.build_hmm(os.path.join(d, "seeds.afa"), "seeds", os.path.join(d, "seeds.hmm"), "deps")
    ks_tools.build_hmm(msa, "nido", os.path.join(d, "nido.hmm"), "deps")
    rows = ks_tools.search(os.path.join(d, "seeds.hmm"), db, 1e-3, 200,
                           os.path.join(d, "seeds.domtbl"), "deps")
    if len(rows) == 0:
        fail("hmmsearch found no hits in the dependency test data")
    ks_tools.hmmalign(os.path.join(d, "seeds.hmm"), seeds, os.path.join(d, "seeds.a2m"), "deps")
    first = os.path.join(d, "first.faa")
    ks_fasta.write_fasta(first, records[:1])
    chk = ks_tools.jackhmmer(first, db, 2, 1e-3, 200, os.path.join(d, "jack"),
                             os.path.join(d, "jack.domtbl"), "deps")
    if chk is None:
        fail("jackhmmer did not write a checkpoint HMM")
    ks_parse.read_hmm_names(chk)
    hits = ks_tools.blast_all_vs_all(seeds, os.path.join(d, "blastdb"), 1e-3,
                                     os.path.join(d, "blast.tsv"), "deps")
    abc = os.path.join(d, "edges.abc")
    f = open(abc, "w")
    for q, s, evalue, score in hits:
        if q != s:
            f.write("%s\t%s\t%.1f\n" % (q, s, score))
    f.close()
    ks_tools.run_mcl(abc, 2.0, os.path.join(d, "clusters.txt"), "deps")
    ks_tools.diamond_makedb(db, os.path.join(d, "searchdb"), "deps")
    with_hit = ks_tools.diamond_search(seeds, os.path.join(d, "searchdb"), "very-sensitive",
                                       1e-2, os.path.join(d, "diamond.tsv"), "deps")
    if len(with_hit) == 0:
        fail("diamond found no hits in the dependency test data")

    for name in ks_run.TOOLS:
        f = open(os.path.join(OUT_DIR, name + ".version"), "w")
        f.write(version_of(name) + "\n")
        f.close()
    open(OK_PATH, "w").write("OK\n")
    if saved_log_dir is not None:
        ks_run.init_logging(saved_log_dir)
    else:
        ks_run.LOG_DIR = None
    shutil.rmtree(d)
    sys.stderr.write("Dependency test passed, versions and OK in " + OUT_DIR + "\n")


def tool_versions():
    versions = {}
    for name in ks_run.TOOLS:
        p = os.path.join(OUT_DIR, name + ".version")
        if os.path.exists(p):
            versions[name] = open(p).read().strip()
        else:
            versions[name] = "unknown"
    return versions


def main():
    p = argparse.ArgumentParser(description="kitchen_sink dependency test")
    p.add_argument("--recheck", action="store_true", help="ignored, the test always runs")
    p.add_argument("--muscle")
    p.add_argument("--usearch")
    p.add_argument("--hmmer-dir")
    p.add_argument("--blast-dir")
    p.add_argument("--mcl")
    p.add_argument("--diamond")
    args = p.parse_args()
    ks_run.set_tool_paths(args.muscle, args.usearch, args.hmmer_dir, args.blast_dir, args.mcl,
                          args.diamond)
    ks_tools.THREADS = 4
    run_dependency_test()


if __name__ == "__main__":
    main()
