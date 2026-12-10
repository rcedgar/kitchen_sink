# kitchen_sink

kitchen_sink throws the "kitchen sink" at HMM-based homolog recognition, pushing sensitivity as far as possible. Hits outside the family and "domain creep" into neighbouring domains are wanted, because true positives are assumed to be confirmed by an independent method. RdRp is confirmed by folding, and delta-antigen by ambisense ribozymes.

Starting from trusted sequences, MSAs and/or HMMs, it does the following:
1. Recruits candidates from a search database at a permissive E-value.
2. Repeatedly carves the largest 50%-identity group out of the candidate pool and builds an HMM for it.
3. Clusters leftover candidates with blastp + MCL, and runs jackhmmer on any confident singletons that remain. A DIAMOND prefilter skips jackhmmer for singletons with no DIAMOND hit to another searchdb sequence.
4. Builds HMMs for accessory domains found only in subgroups.
5. Assigns every hit to its best HMM.

The design is in `claude_plans/claude_implementation_plan.md`.

## Usage

```
python3 py/kitchen_sink.py \
    --searchdb FASTA        # required; unaligned aa sequences to search
    --seed-seqs FASTA       # trusted homologs, unaligned
    --msas DIR              # trusted MSAs (*.afa *.fa *.fasta *.aln)
    --hmms DIR              # pre-built HMMs (*.hmm)
    --output-dir DIR        # required; must be empty or not exist
    [--libname PREFIX]      # prefix for all HMM names, e.g. Obelisk_
    [--no-jack]             # skip jackhmmer on singletons
    [--jack-jobs N]         # concurrent jackhmmer runs, default threads/4
    [--max-hmms N]          # cap on HMMs built from seeds (round+mcl+jack), default 100
    [--diamond-effort E]    # jackhmmer prefilter sensitivity, default very-sensitive; off = no prefilter
    [--threads N] [--resume] [tuning options, see --help]
```

At least one of `--seed-seqs`, `--msas` or `--hmms` is required. With `--hmms` alone, the tool expands an existing library into the homologs present in searchdb.

Input must be amino acid. Sequences from `--seed-seqs` and `--msas` are trusted, and they always appear in the output.

`--resume` continues an interrupted run, skipping phases that already finished.

## Dependencies

| Tool | Default | Option |
|---|---|---|
| muscle v5 or later | `muscle5` | `--muscle` |
| usearch v11 or later | `usearch` | `--usearch` |
| HMMER 3.x | `hmmbuild` `hmmsearch` `hmmalign` `jackhmmer` | `--hmmer-dir` |
| BLAST+ | `makeblastdb` `blastp` | `--blast-dir` |
| mcl | `mcl` | `--mcl` |
| DIAMOND v2 | `diamond` | `--diamond` |

Python 3, core library only.

On first use, every command line is tested on `dependency_test/`. Intermediate files go to a temporary directory, which is deleted if the test passes and kept if it fails. Tool versions and an `OK` marker are written to `dependency_test_output/`. Use `--recheck-deps` (or `bash/run_dependency_test.bash`) to run the test again; `kitchen_sink.py --recheck-deps` with no `--searchdb` or `--output-dir` runs only the test and exits.

## Output

<pre>
OUTPUTDIR/
    kitchen_sink.tsv     one row per putative homolog
    kitchen_sink.faa     full-length sequences, defline annotated origin=;hmm=;kind=;support=;evalue=;target_hmm=;
    summary_report.txt   summary statistics and QC notes for review
    hmm_stats.tsv        per HMM: class, support, length, nseq, searchdb hits, best-HMM count
    stragglers.faa       seed-pool sequences that ended up in no round/MCL/jackhmmer HMM,
                         including those left when --max-hmms is reached (reason=hmm_cap:PHASE)
                         (defline: reason=;evidence=;trusted=;in_output=;)
    hmms/                one NAME.hmm per HMM, library.hmm (all), accessory.hmm
    msas/                seed MSA for each HMM built by the pipeline
    assigned/            NAME.faa (envelope +/- flank) and NAME.a2m per HMM
    work/                intermediate files, state.json
    log/                 commands.log, params.tsv, progress.log, warnings.log, tool output
</pre>

`kitchen_sink.tsv` columns:

| Column | Meaning |
|---|---|
| label | first word of the FASTA defline |
| origin | `msas` or `seed-seqs` for trusted sequences. Otherwise, the highest-priority HMM that hit the sequence, in this order: `msa_*`, `hmm_*`, `round0`, `roundN`, `mcl<k>`, `jack<k>`, `acc<k>` |
| hmm | best HMM over all HMMs (lowest E-value), including accessory HMMs |
| kind | `target` if the sequence is trusted or hit by any target HMM; `accessory` if only accessory HMMs hit it |
| support | `strong` if the sequence is trusted or hit by an HMM built with confident evidence; `weak` if only "weak" HMMs hit it. A weak HMM is one built only from sequences recruited at E > `--weak-evalue`. |
| evalue, bitscore | for the best HMM (E-value is 0 for `msas` sequences) |
| env_from, env_to | envelope for the best HMM, 1-based |
| target_hmm, target_evalue | best non-accessory HMM |
| seq_len | full sequence length |

All HMMER E-values use `-Z` set to the number of searchdb sequences, so they can be compared across HMMs and steps.

HMM names (all prefixed with `--libname` if given; the regression tests use `RdRp_` and `dAg_`):
- `msa_X` is built from input MSA X.
- `hmm_X` is input HMM X.
- `round0` is built from all trusted sequences (90% representatives). It is skipped if there are more than `--max-round0-seqs` (default 500) of them.
- `roundN` are the iteration rounds.
- `mcl<k>` come from MCL clusters.
- `jack<k>` come from jackhmmer.
- `acc<k>` are accessory domains.

## Tests and benchmarks

Run these from `bash/`:

| Script | Purpose |
|---|---|
| `run_dependency_test.bash` | test external tool command lines |
| `run_RdRp_test.bash`, `run_dAg_test.bash` | full pipeline, then regression checks against `*_test/baseline_counts.tsv` |
| `check_regression.bash RdRp\|dAg [--update]` | regression checks only; `--update` rewrites the baseline |
| `RdRp_recall.bash` | recall per viral order (every RdRp_test searchdb sequence is an RdRp) |
| `RdRp_decoy.bash` | negative control: adds a reversed and a shuffled decoy for every searchdb sequence |
| `accessory_test.bash` | accessory-domain sanity check on tyrosine kinases (see below) |

Unit tests: `cd py && python3 -m unittest test_ks`

### Results (2026-12-06, default parameters)

RdRp_test (3,634 searchdb RdRps from 29 orders):
- Recall is **99.3%** (3,607). The input Pfam RdRP_1 HMM alone finds 27.9% (1,015).
- Every order is at 100% except Reovirales (74%) and Sobelivirales (82%).
- The run takes about 3 minutes with 32 threads.

RdRp decoy control (searchdb plus 3,634 reversed and 3,634 shuffled decoys):
- **0 of 7,268 decoys** are reported.
- 3,785 true sequences are reported.

Accessory test (`accessory_test/`, 101 reviewed human proteins from UniProt, built by `py/make_accessory_test.py`):
- The seeds are kinase domains only. The search database has 22 tyrosine kinases with SH2, 43 without (RTKs, FAK), 24 SH2-only proteins with no kinase domain, and 12 unrelated proteins.
- All 65 kinases are reported as target, and none of the 12 unrelated proteins are reported.
- **22 of 24 SH2-only proteins are found**, through an accessory HMM that the UniProt annotation identifies as SH2. The misses are STAT1 and STAT3, whose SH2 domains are known to be divergent.
- Separate accessory HMMs are also built for the Ig ectodomains, the fibronectin III / Eph ligand-binding ectodomains and the kinase insert domain.
- The report is in `accessory_test_output/score.txt`. The run takes about 3 seconds.

dAg_test: 447 sequences are reported (78 trusted plus 369 searchdb), against 319 searchdb hits for the input HMM alone. The run takes about 35 seconds.
