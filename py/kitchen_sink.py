#!/usr/bin/env python3
"""kitchen_sink: throw the kitchen sink at HMM homolog recognition.

See README.md and claude_plans/claude_implementation_plan.md.
"""

import argparse
import json
import os
import re
import sys
import time

import ks_deps
import ks_fasta
import ks_phases
import ks_report
import ks_run
import ks_tools

WORK_SUBDIRS = ["hmms", "msas", "assigned", "log",
                os.path.join("work", "input"), os.path.join("work", "init"),
                os.path.join("work", "rounds"), os.path.join("work", "mcl"),
                os.path.join("work", "jack"), os.path.join("work", "provisional"),
                os.path.join("work", "accessory")]


def add_defaults_to_help(parser):
    """Append "(default: X)" to the help text of each option that has a
    meaningful default (not None, False or empty) and whose help does not
    already mention its default."""
    for action in parser._actions:
        default = action.default
        if default is None or default is False or default == "":
            continue
        if default is argparse.SUPPRESS:
            continue
        if action.help is None:
            action.help = "(default: %(default)s)"
        elif "default" not in action.help:
            action.help = action.help + " (default: %(default)s)"


def parse_args():
    p = argparse.ArgumentParser(description="kitchen_sink HMM homolog search")
    p.add_argument("--searchdb", help="FASTA, unaligned aa sequences to search")
    p.add_argument("--seed-seqs", help="FASTA, unaligned trusted homologs")
    p.add_argument("--msas", help="directory of trusted MSAs (aligned FASTA)")
    p.add_argument("--hmms", help="directory of pre-built HMMs (*.hmm)")
    p.add_argument("--output-dir", help="must be empty or not exist")
    p.add_argument("--resume", action="store_true",
                   help="continue an interrupted run in --output-dir")
    p.add_argument("--libname", default="",
                   help="prefix for all HMM names, e.g. Obelisk_")
    p.add_argument("--threads", type=int, default=os.cpu_count(),
                   help="default: number of cores")

    p.add_argument("--init-evalue", type=float, default=1.0)
    p.add_argument("--iterate-evalue", type=float, default=1e-9)
    p.add_argument("--search-evalue", type=float, default=1e-3)
    p.add_argument("--accessory-search-evalue", type=float, default=1e-3)
    p.add_argument("--weak-evalue", type=float, default=1e-3)
    p.add_argument("--max-weak-hmms", type=int, default=20)
    p.add_argument("--max-round0-seqs", type=int, default=500,
                   help="skip the round0 HMM if there are more trusted 90%% representatives")
    p.add_argument("--min-hmm-seqs", type=int, default=2)
    p.add_argument("--max-hmms", type=int, default=100,
                   help="maximum number of HMMs built from seeds (round, mcl and jack "
                   "HMMs; input and accessory HMMs not counted). Seeds left when the "
                   "cap is reached go to stragglers.faa"),
    p.add_argument("--hit-flank", type=int, default=50)
    p.add_argument("--blastp-evalue", type=float, default=1e-3)
    p.add_argument("--mcl-inflation", type=float, default=2.0)
    p.add_argument("--jack-iters", type=int, default=5)
    p.add_argument("--jack-evalue", type=float, default=1e-3)
    p.add_argument("--jack-jobs", type=int, default=0,
                   help="jackhmmer runs at a time, each with threads/jobs CPUs "
                   "(default: threads/4)")
    p.add_argument("--no-jack", action="store_true",
                   help="skip jackhmmer on singletons left after MCL")
    p.add_argument("--diamond-effort", default="very-sensitive",
                   choices=ks_tools.DIAMOND_EFFORTS + ["off"],
                   help="DIAMOND sensitivity for the jackhmmer prefilter: only singletons "
                   "with a DIAMOND hit to another searchdb sequence get jackhmmer; "
                   "off runs jackhmmer on all singletons")
    p.add_argument("--diamond-evalue", type=float, default=1e-2,
                   help="E-value for the DIAMOND prefilter")
    p.add_argument("--jack-weak-seeds", action="store_true",
                   help="also run jackhmmer on weak seeds (off by default)")
    p.add_argument("--min-subgroup-seqs", type=int, default=5)
    p.add_argument("--max-subgroup-pct", type=float, default=50.0)
    p.add_argument("--min-accessory-columns", type=int, default=20)
    p.add_argument("--max-accessory-gap-pct", type=float, default=50.0)
    p.add_argument("--trim-gap-pct", type=float, default=90.0)

    p.add_argument("--muscle", help="muscle executable (default muscle5)")
    p.add_argument("--usearch", help="usearch executable")
    p.add_argument("--hmmer-dir", help="directory containing HMMER executables")
    p.add_argument("--blast-dir", help="directory containing BLAST+ executables")
    p.add_argument("--mcl", help="mcl executable")
    p.add_argument("--diamond", help="diamond executable")
    p.add_argument("--recheck-deps", action="store_true",
                   help="rerun the dependency test; --searchdb and --output-dir are "
                   "not needed, if omitted kitchen_sink exits after the test")
    add_defaults_to_help(p)
    args = p.parse_args()
    if args.threads < 1:
        args.threads = 1

    # --recheck-deps on its own: run the dependency test only.
    args.deps_only = False
    if args.recheck_deps and not args.searchdb and not args.output_dir:
        args.deps_only = True
        return args
    if not args.searchdb:
        p.error("--searchdb is required")
    if not args.output_dir:
        p.error("--output-dir is required")
    if not args.seed_seqs and not args.msas and not args.hmms:
        p.error("at least one of --seed-seqs, --msas or --hmms is required")
    if args.min_hmm_seqs < 2:
        p.error("--min-hmm-seqs must be >= 2")
    if not re.match(r"^[A-Za-z0-9_.-]*$", args.libname):
        p.error("--libname may only contain letters, digits, '_', '.' and '-'")
    return args


def check_inputs(args):
    for name, value in [("--searchdb", args.searchdb), ("--seed-seqs", args.seed_seqs)]:
        if value and not os.path.isfile(value):
            ks_fasta.fatal("%s file not found: %s" % (name, value))
    for name, value in [("--msas", args.msas), ("--hmms", args.hmms)]:
        if value and not os.path.isdir(value):
            ks_fasta.fatal("%s directory not found: %s" % (name, value))


def save_state(state):
    f = open(os.path.join(state["out"], "work", "state.json"), "w")
    json.dump(state, f, indent=1)
    f.close()


def main():
    args = parse_args()
    if not args.deps_only:
        check_inputs(args)
    ks_run.set_tool_paths(args.muscle, args.usearch, args.hmmer_dir, args.blast_dir, args.mcl,
                          args.diamond)
    ks_tools.THREADS = args.threads

    if args.recheck_deps or not os.path.exists(ks_deps.OK_PATH):
        ks_deps.run_dependency_test()
    if args.deps_only:
        return

    out = args.output_dir
    state_path = os.path.join(out, "work", "state.json")
    if args.resume:
        if not os.path.exists(state_path):
            ks_fasta.fatal("--resume given but %s not found" % state_path)
        state = json.load(open(state_path))
        if state.get("libname", "") != args.libname:
            ks_fasta.fatal("--libname differs from the interrupted run (%s)"
                           % state.get("libname", ""))
    else:
        if os.path.exists(out) and len(os.listdir(out)) > 0:
            ks_fasta.fatal("--output-dir %s exists and is not empty (use --resume to continue "
                           "an interrupted run)" % out)
        state = {"out": out, "done": [], "library": [], "accessory": [],
                 "evidence": {}, "trusted_origin": {}, "weak_hmms": 0, "weak_names": [],
                 "dbsize": 0, "libname": args.libname, "fate": {}, "stats": {},
                 "round_qc": [], "timings": []}
    ks_phases.LIBNAME = args.libname
    for sub in WORK_SUBDIRS:
        os.makedirs(os.path.join(out, sub), exist_ok=True)
    ks_run.init_logging(os.path.join(out, "log"))

    params = {}
    for key in vars(args):
        params[key] = getattr(args, key)
    f = open(os.path.join(out, "log", "params.tsv"), "w")
    for key in sorted(params):
        f.write("%s\t%s\n" % (key, params[key]))
    versions = ks_deps.tool_versions()
    for name in sorted(versions):
        f.write("version_%s\t%s\n" % (name, versions[name]))
    f.close()

    phases = ks_phases.PHASES + [("report", ks_report.phase_report)]
    for step, function in phases:
        if step in state["done"]:
            ks_run.info("%s: already done, skipped" % step)
            continue
        ks_run.info("== phase %s" % step)
        t0 = time.time()
        function(state, params)
        state["timings"].append([step, time.time() - t0])
        state["done"].append(step)
        save_state(state)
        open(os.path.join(out, "log", "done." + step), "w").close()
    ks_run.info("kitchen_sink finished, output in " + out)


if __name__ == "__main__":
    main()
