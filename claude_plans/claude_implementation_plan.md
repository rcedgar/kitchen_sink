# kitchen_sink — implementation plan

This plan is derived from `claude_plans/claude_first_draft_plan.md` (review of `doc/first_draft_design.txt`), with the author's answers applied. It supersedes both as the working design.

## Decisions (from review Q&A)

| # | Decision |
|---|---|
| Q1 | A database hit is extracted as **envelope ± flank** (`--hit-flank 50`). The flank is clipped to the sequence ends. |
| Q2 | round0 searches at E ≤ 1, which is intended. HMMs built only from weak evidence are **capped** (see "Weak-HMM cap"). |
| Q3 | jackhmmer is the **last resort**. It runs only on seeds that no other step could put into a group of at least 2. |
| Q4 | The accessory script reads hmmalign **a2m only** in v1. Seed-MSA input may be added later. |
| Q5 | A run with only `--hmms` is allowed. It expands an existing library into the homologs found in searchdb. |
| Q6 | Minimum group size to build an HMM is **2 everywhere**: `--min-hmm-seqs 2`. |
| — | The muscle binary is `muscle5` (it reports v6.0). It can be overridden with `--muscle`. |
| — | Accessory HMMs are full library members. They are searched against searchdb, and they **compete** in the final best-HMM assignment. A hit found only by an accessory HMM is reported like any other hit. |
| — | `kitchen_sink.faa` contains **full-length** sequences, with envelope coordinates in the TSV. Independent verification (folding, ribozymes) needs the full ORF. Envelope ± flank is used only for intermediate clustering and MSAs. |

## Overview

kitchen_sink throws the "kitchen sink" at HMM-based homolog recognition, pushing sensitivity as far as possible. Hits outside the family and "domain creep" into neighbouring domains are wanted, because true positives are confirmed independently. RdRp is confirmed by folding, and delta-antigen by ambisense ribozymes.

The strategy has these steps:
1. Build HMMs from everything trusted.
2. Recruit candidates from searchdb at a permissive threshold.
3. Repeatedly carve the largest 50%-identity group out of the seed pool and build an HMM for it.
4. Cluster the leftover seeds with blastp + MCL, then run jackhmmer on any remaining singletons.
5. Search the library against searchdb and make a provisional assignment of each hit to its best target HMM.
6. Mine the provisional alignments for accessory domains, build HMMs for them, and search them against searchdb.
7. Make the final assignment of every hit to its best HMM, with accessory HMMs competing, and report the results.

Implementation is in core Python 3, written to be readable by a novice, with no numpy or pandas.

## External dependencies

| Tool | Default binary | Option | Used for |
|---|---|---|---|
| muscle (v5 or later) | `muscle5` | `--muscle` | `-align` for ≤ 500 sequences, `-super5` for > 500 |
| usearch (v11 or later) | `usearch` | `--usearch` | `-cluster_fast` |
| HMMER 3.x | `hmmbuild` `hmmsearch` `hmmalign` `jackhmmer` | `--hmmer-dir` | HMMs |
| BLAST+ | `makeblastdb` `blastp` | `--blast-dir` | all-vs-all |
| mcl | `mcl` | `--mcl` | clustering |

Command lines:

<pre>
usearch -cluster_fast IN.faa -id ID -centroids OUT.faa -uc OUT.uc -threads T -quiet
muscle5 -align IN.faa -output OUT.afa              # <= 500 seqs
muscle5 -super5 IN.faa -output OUT.afa             # >  500 seqs
hmmbuild --amino -n NAME OUT.hmm IN.afa
hmmsearch -Z DBSIZE -E EVAL --domE EVAL --domtblout OUT.domtbl --noali --cpu T IN.hmm DB.faa
hmmalign --amino --outformat A2M -o OUT.a2m IN.hmm IN.faa
jackhmmer -N ITERS -E EVAL --incE EVAL -Z DBSIZE --chkhmm PREFIX --domtblout OUT.domtbl --noali --cpu T SEQ.faa DB.faa
makeblastdb -in IN.faa -dbtype prot -out DB
blastp -query IN.faa -db DB -evalue E -outfmt "6 qseqid sseqid evalue bitscore" -max_target_seqs 100000 -num_threads T
mcl IN.abc --abc -I INFLATION -o OUT.clusters
</pre>

In each command, the stdout and stderr of the external tool are redirected to `log/<step>.out`.

### Dependency test

- `dependency_test/` is checked in. It holds about 20 seeds, about 200 searchdb sequences and 1 MSA, all taken from RdRp_test.
- `py/ks_deps.py` runs every command line above once on that data. It writes a file `<tool>.version`, and finally `OK`, to `dependency_test_output/`.
- `kitchen_sink.py` checks for `dependency_test_output/OK` at startup. If it is missing, it runs the dependency test. If that fails, the program exits with a message that names the tool, the command run and its stderr, and the PATH or option that fixes it.
- `--recheck-deps` forces a rerun.
- Add `dependency_test/` and `dependency_test_output/` to the directory list in CLAUDE.md. Add `dependency_test_output/` to `.gitignore`.

## Command line

<pre>
py/kitchen_sink.py
    --searchdb FASTA        required; unaligned aa sequences
    --seed-seqs FASTA       optional; trusted homologs, unaligned
    --msas DIR              optional; trusted MSAs (*.afa *.fa *.fasta *.aln, aligned FASTA)
    --hmms DIR              optional; pre-built HMMs (*.hmm)
    --output-dir DIR        required; must be empty or not exist
    --threads N             default: os.cpu_count()
</pre>

At least one of `--seed-seqs`, `--msas` or `--hmms` is required.

Trusted sequences are those from `--seed-seqs` and `--msas`. They always appear in the output.

### Parameters

| Option | Default | Meaning |
|---|---|---|
| `--init-evalue` | 1 | initial HMMs vs searchdb (recruiting the seed pool) |
| `--iterate-evalue` | 1e-9 | roundN HMM vs the seed pool |
| `--search-evalue` | 1e-3 | full library vs searchdb |
| `--accessory-search-evalue` | 1e-3 | accessory HMMs vs searchdb |
| `--weak-evalue` | 1e-3 | a pool sequence recruited with E above this is "weak" |
| `--max-weak-hmms` | 20 | cap on HMMs built only from weak sequences |
| `--min-hmm-seqs` | 2 | minimum group size to build an HMM (round, MCL) |
| `--max-hmms` | 100 | cap on HMMs built from seeds (round, mcl, jack); replaces `--max-rounds` (was 1000). Leftover seeds go to stragglers.faa with reason=hmm_cap:PHASE |
| `--hit-flank` | 50 | aa added on each side of the envelope |
| `--blastp-evalue` | 1e-3 | all-vs-all edge threshold |
| `--mcl-inflation` | 2.0 | MCL `-I` |
| `--jack-iters` | 5 | jackhmmer `-N` |
| `--jack-evalue` | 1e-3 | jackhmmer `-E` and `--incE` |
| `--min-subgroup-seqs` | 5 | accessory: subgroup size must be ≥ this |
| `--max-subgroup-pct` | 50 | accessory: subgroup must be ≤ this % of rows |
| `--min-accessory-columns` | 20 | accessory: minimum region length |
| `--max-accessory-gap-pct` | 50 | accessory: a column counts as occupied if its gap % within the subgroup is below this |
| `--trim-gap-pct` | 90 | accessory: drop columns with more gaps than this % after realignment |

## Conventions

- **Labels** are the first whitespace-delimited word of the defline.
- **Normalisation:**
  - Sequences are converted to uppercase.
  - A trailing `*` is removed.
  - Internal `*` and characters other than the 20 amino acids plus BJOUXZ are changed to `X`.
  - When reading an MSA as unaligned sequences, `-` and `.` are removed.
- **Nucleotide check:** if more than 90% of the residues in a file are ACGTUN, the file is fatal and is reported as nucleotide input.
- **Duplicate labels:**
  - Duplicate labels within the trusted inputs are merged if the sequences are identical. If they differ, this is a fatal error.
  - Duplicate labels within searchdb are a fatal error.
  - A searchdb sequence whose label is also trusted is treated as the trusted sequence.
- **Extensions:** `.faa` for unaligned, `.afa` for aligned, `.a2m`, `.hmm`, `.domtbl`, `.uc`.
- **E-values:** every hmmsearch and jackhmmer uses `-Z` set to the number of searchdb sequences. E-values are therefore comparable across all steps.
- **Cluster representative:** the member with the most non-`X` residues. Ties go to the first member listed in the UC file.
- **Hit extraction:** for a target hit by an HMM, take its domain rows from the domtbl whose i-Evalue is within the search threshold. If none qualify, use the best domain. The region runs from min(env_from) − flank to max(env_to) + flank, clipped to the sequence. The extracted sequence keeps the **original label**, so there is one segment per sequence and labels stay unique.
- **Evidence E-value per pool sequence:** 0 for trusted sequences. For a searchdb sequence, it is the best E-value from the Phase 1 recruiting search. This value drives the weak-HMM cap.
- Every external command line, with its exit status and wall time, is appended to `log/commands.log`. If a command exits non-zero, the run stops and the tail of the tool's stderr is printed.
- Steps are **restartable**: a step is skipped if its final output file exists and `log/done.<step>` is present.

## Output directory layout

<pre>
OUTPUTDIR/
    kitchen_sink.tsv
    kitchen_sink.faa
    hmms/               one NAME.hmm per HMM, plus library.hmm (all concatenated)
    msas/               NAME.afa seed MSA for each HMM built by the pipeline
    assigned/           NAME.faa, NAME.a2m per HMM (final assignment, all HMMs)
    work/
        input/          trusted.faa, searchdb.faa, trusted_origin.tsv
        init/           phase 1 files
        rounds/         roundN_* files
        mcl/            blast db, all_vs_all.tsv, edges.abc, clusters.txt, mcl<k>.*
        jack/           jack<k>.* files
        provisional/    NAME.faa, NAME.a2m per target HMM (phase 6)
        accessory/      candidate and acc<k>.* files
    log/
        commands.log
        params.tsv      every parameter and tool version
        warnings.log
        done.<step>
</pre>

## Weak-HMM cap (Q2)

- A pool HMM is **weak** if every sequence it was built from has an evidence E-value above `--weak-evalue`. In other words, it contains no trusted sequence and no confident recruit.
- Weak HMMs are counted across rounds, MCL clusters and jackhmmer, in the order they would be built.
- Once `--max-weak-hmms` is reached:
  - A further weak round cluster or weak MCL cluster is **not built**. Its members are still removed from the pool, so the loop makes progress, and they are recorded in `log/warnings.log` as `weak_skipped`.
  - Weak singletons are not sent to jackhmmer.
- Non-weak HMMs are never capped.

Rationale: at E ≤ 1, each initial HMM admits about one false positive per search. Without a cap, every such false positive could become its own round HMM and jackhmmer run. The cap keeps the kitchen-sink behaviour (20 speculative HMMs is generous) while limiting the cost. Rounds take the largest groups first, so the most-supported weak groups get built first.

## Algorithm

### Phase 0 — Prepare inputs (`prepare`)

1. Normalise all inputs. Write `work/input/trusted.faa`, `trusted_origin.tsv` (label → `msas` or `seed-seqs`; `msas` wins if a label is in both) and `searchdb.faa`. Record `DBSIZE`, the number of searchdb sequences.
2. For each input MSA `X`, run `hmmbuild -n msa_X` on the MSA unchanged, to make `hmms/msa_X.hmm`.
3. Copy each `--hmms/*.hmm` file into `hmms/hmm_<basename>.hmm`. A file holding several models is kept as one file, and every model name is recorded. Rename a model to `hmm_<name>` only if its name collides with another model.

### Phase 1 — Initial recruit (`init`)

1. If `trusted.faa` is not empty:
   1. Cluster it at 90% to make `trusted90.faa`.
   2. Align with muscle to make `round0.afa`, then run hmmbuild to make `hmms/round0.hmm`.
   3. If `trusted90.faa` has only one sequence, skip the alignment and build round0 from that single sequence.
2. The initial HMMs are `round0` plus every `msa_*` and `hmm_*` model.
3. Concatenate the initial HMMs into `init.hmm`. Search them against searchdb at `--init-evalue` to make `init.domtbl`.
4. Extract the hits as envelope ± flank, giving `init_hits.faa` and each hit's evidence E-value (best over the initial HMMs).
5. Cluster `init_hits.faa` at 90% to make `init_hits90.faa`.
6. The seed pool is `rounds/round1_seeds.faa = trusted90.faa + init_hits90.faa`, with duplicate labels removed. Write `pool_evidence.tsv` (label → evidence E-value).

If the run is `--hmms`-only, `trusted.faa` is empty and the pool consists of searchdb recruits only (Q5).

### Phase 2 — Iterate (`rounds`), N = 1, 2, …

1. Cluster `roundN_seeds.faa` at 50%. Parse the UC file to find the largest cluster, with ties broken by lowest cluster number. Write all of its members to `roundN_big50.faa`. If it has fewer than `--min-hmm-seqs` members, **stop**.
2. If the cluster is weak and the weak cap has been reached, skip to step 5 and log it as `weak_skipped`.
3. Align with muscle to make `roundN_big50.afa`. Run `hmmbuild -n roundN` to make `hmms/roundN.hmm`, and copy the MSA to `msas/roundN.afa`.
4. Search `roundN_seeds.faa` with `roundN.hmm` at `--iterate-evalue`, using `-Z DBSIZE`, to make `roundN_seed_hits.domtbl`. As a QC check, every big50 member that is not hit is written to `warnings.log`.
5. Write `round{N+1}_seeds.faa`, which is `roundN_seeds.faa` minus (sequences hit ∪ all big50 members).
6. If N equals `--max-rounds`, stop and log a warning.

The pool shrinks by at least `--min-hmm-seqs` (≥ 2) sequences each round, so the loop always terminates. The final pool is copied to `rounds/leftover_seeds.faa`.

### Phase 3 — MCL on leftovers (`mcl`)

Skip this phase if there are fewer than 2 leftover seeds.

1. Build a BLAST database from `leftover_seeds.faa` with makeblastdb.
2. Run blastp all-vs-all at `--blastp-evalue` to make `all_vs_all.tsv`.
3. Convert the hits to `edges.abc`:
   - Remove self-hits.
   - Keep the best line for each unordered pair.
   - The weight is −log10(E), capped at 200, with E = 0 giving 200.
4. Run `mcl --abc` to make `clusters.txt`, which has one cluster per line, tab-separated, largest first.
5. Number the clusters with k = 0, 1, … in file order. For each cluster with at least `--min-hmm-seqs` members, apply the weak-cap check. If it passes, align with muscle and build `hmms/mcl<k>.hmm`.
6. `jack_seeds.faa` contains the singletons: leftover seeds that appear in no edge, plus single-member MCL clusters. Members of clusters skipped by the weak cap are **not** included.

### Phase 4 — jackhmmer, last resort (`jack`)

For each sequence in `jack_seeds.faa`, in file order:
1. Skip the sequence if it is weak and the cap has been reached.
2. Otherwise, run jackhmmer against searchdb.
3. Take the highest-numbered `--chkhmm` file and rename the model to `jack<k>`, where k counts the HMMs kept.
4. If the final iteration included no target other than the query, discard the HMM.

Before starting, log the number of jackhmmer runs. These run one at a time, each using `--cpu T`.

### Phase 5 — Library search (`search`)

1. The library is `msa_*`, `hmm_*`, `round0`, `round*`, `mcl*` and `jack*`. Concatenate it into `hmms/library.hmm`.
2. Search the library against searchdb at `--search-evalue` to make `work/library_db.domtbl`.
3. Search the library against `trusted.faa` with `-E 10`, using `-Z DBSIZE`, to make `work/library_trusted.domtbl`. This gives trusted sequences scores and envelopes.

### Phase 6 — Provisional assignment (`provisional`)

This assignment uses target HMMs only. Its alignments are the input for accessory-domain detection. Accessory HMMs are derived from these alignments, so they cannot take part here without circularity. Phase 8 makes the final assignment.

1. The candidates are all trusted sequences plus every searchdb target in `library_db.domtbl`.
2. Each candidate's **best HMM** is the one with the lowest full-sequence E-value, with ties broken by higher bit score and then by HMM name.
   - Trusted sequences with no hit go to the group `unassigned_trusted`. They are not aligned.
3. For each HMM, write `work/provisional/NAME.faa` (envelope ± flank) and run `hmmalign --outformat A2M` to make `work/provisional/NAME.a2m`.

### Phase 7 — Accessory domains (`accessory`)

The script is `py/find_accessory_domains.py`:

<pre>
find_accessory_domains.py --a2m FILE --out-prefix PREFIX
    [--min-subgroup-seqs 5] [--max-subgroup-pct 50]
    [--min-accessory-columns 20] [--max-accessory-gap-pct 50]
</pre>

It writes `PREFIX.<i>.faa` (ungapped segments for the subgroup rows) for i = 0, 1, …. It also prints a TSV summary on stdout with these columns: i, type, start, end, nseqs.

The algorithm works as follows.

1. **Parse the a2m.** Uppercase letters and `-` are match columns. Lowercase letters and `.` are inserts. For each row, record its residues per match column. For each insert slot, record the residues between match columns j and j+1.
2. **Insert type.** For each insert slot j, the subgroup S is the set of rows with at least `--min-accessory-columns` inserted residues. The slot is reported if `--min-subgroup-seqs` ≤ |S| ≤ `--max-subgroup-pct`% of the rows.
3. **Match type.**
   1. For each match column, compute the set of occupied rows (rows with a residue).
   2. Slide over the columns and look for runs of at least `--min-accessory-columns` consecutive columns. In such a run, take as candidate S the rows that are occupied in at least 50% of the run's columns. It must satisfy:
      - the size limits on |S|;
      - the gap fraction within S is below `--max-accessory-gap-pct` in every column;
      - the rows outside S are at least 90% gaps across the run.
   3. Extend each run as far as these conditions hold.
4. Merge regions whose subgroups are identical and which overlap or touch. For each region, write the ungapped residues of each row in S.

The orchestrator then does the following:
1. Run the script on every `work/provisional/*.a2m`, excluding `unassigned_trusted`.
2. Number all candidates globally as `acc<k>`. Realign each with muscle, drop columns with more than `--trim-gap-pct` gaps, and run hmmbuild to make `hmms/acc<k>.hmm`.
3. Concatenate the accessory HMMs into `hmms/accessory.hmm` and append them to `hmms/library.hmm`.
4. Search `accessory.hmm` against searchdb at `--accessory-search-evalue` to make `work/accessory_db.domtbl`. Search it against `trusted.faa` with `-E 10` to make `work/accessory_trusted.domtbl`. Both searches use `-Z DBSIZE`.
5. For the log, write the searchdb hits not found by any target HMM to `work/accessory/accessory_only_hits.faa`. These hits enter the final assignment like any other hit.

### Phase 8 — Final assignment (`assign`)

1. The candidates are all trusted sequences plus every searchdb target in `library_db.domtbl` or `accessory_db.domtbl`. This includes hits found only by an accessory HMM.
2. Each candidate's **best HMM** is chosen over **all** HMMs, accessory included, using the same rule as Phase 6. Each candidate's **best target HMM** (the best non-`acc` HMM, if there is one) is also recorded for the TSV.
3. For each HMM, write `assigned/NAME.faa` (envelope ± flank) and run hmmalign to make `assigned/NAME.a2m`.

### Phase 9 — Output (`output`)

`kitchen_sink.tsv` has one row per Phase 8 candidate:

<pre>
label  origin  hmm  kind  evalue  bitscore  env_from  env_to  target_hmm  target_evalue  seq_len
</pre>

- **origin** is the first entry in this order that applies to the sequence:
  1. `msas`
  2. `seed-seqs`
  3. `msa_*`
  4. `hmm_*`
  5. `round0`
  6. `roundN` (lowest N)
  7. `mcl<k>`
  8. `jack<k>`
  9. `acc<k>`

  For a searchdb sequence, the origin is the highest-priority HMM that hit it at the search threshold.
- **hmm** is the best HMM over all HMMs (Phase 8). **evalue**, **bitscore**, **env_from** and **env_to** all refer to this HMM.
- **target_hmm** and **target_evalue** are the best non-accessory HMM and its E-value, or `NA` if only accessory HMMs hit the sequence.
- **kind** is `target` if the sequence is trusted or any target HMM hit it. It is `accessory` if only accessory HMMs hit it. A sequence whose best HMM is `acc<k>` but which also has a target hit is therefore `kind=target`, `hmm=acc<k>`.
- **evalue** is 0 for `msas` sequences, the best-HMM E-value for others, and `NA` for `unassigned_trusted`. The bit score and the envelope columns are also `NA` where there is no hit.
- **env_from** and **env_to** are the extracted region before the flank is added. They are 1-based and inclusive.

Rows are sorted by origin priority, then by E-value.

`kitchen_sink.faa` contains the full-length sequences in TSV order. Each defline is annotated as `>label origin=X;hmm=Y;kind=Z;evalue=E;target_hmm=T;`.

## Code layout (`py/`)

| File | Contents |
|---|---|
| `kitchen_sink.py` | argument parsing, parameter logging, runs the phases in order with restart checks |
| `ks_fasta.py` | read and write FASTA, normalise, nucleotide check, extract a region |
| `ks_run.py` | `run(cmd, step)`: logging, exit-status check, timing; tool path resolution |
| `ks_parse.py` | parsers for UC files, domtbl, blastp tabular output, mcl clusters and a2m |
| `ks_tools.py` | thin wrappers: `cluster()`, `align()` (chooses `-align` or `-super5`), `build_hmm()`, `search()`, `hmmalign()`, `jackhmmer()`, `blast_all_vs_all()`, `run_mcl()` |
| `ks_phases.py` | one function per phase, e.g. `phase_rounds(state, params)` |
| `ks_deps.py` | dependency test |
| `find_accessory_domains.py` | standalone script, also importable |

`state` is a plain dict of paths and counters, including the weak-HMM count and DBSIZE, plus the `evidence` dict. It is persisted to `work/state.json` after each phase so that restarts work.

## Testing

All scripts in `bash/` are written to run from the `bash/` directory.

| Script | What it does |
|---|---|
| `bash/run_dependency_test.bash` | runs `python ../py/ks_deps.py --recheck` |
| `bash/run_RdRp_test.bash` | runs the full pipeline with `--output-dir ../RdRp_test_output` (removed first) |
| `bash/run_dAg_test.bash` | runs the full pipeline with `--output-dir ../dAg_test_output` (removed first) |
| `bash/check_regression.bash` | runs `py/ks_check.py` on an output directory |

`py/ks_check.py` checks the following for an output directory:
1. Every trusted label is in the TSV.
2. Every searchdb sequence hit by an input `--hmms` model alone, at `--search-evalue`, is in the TSV. The library is never less sensitive than its inputs.
3. Every label in `kitchen_sink.faa` appears in the TSV, and vice versa.
4. Hit counts per origin and per kind are compared against `RdRp_test/baseline_counts.tsv` (or the dAg equivalent). Differences are reported, and with `--update` the baseline is rewritten.

Unit tests for the parsers and for `find_accessory_domains.py` use tiny hand-made files in `py/test_data/`. They run with `python -m unittest` (core library only).

## Implementation order

1. `ks_fasta`, `ks_run`, `ks_parse`, `ks_tools`, and the dependency test with `dependency_test/` data.
2. Phases 0–2, checked against RdRp_test (round counts, termination, weak cap).
3. Phases 5, 6, 8 and 9, plus `ks_check.py`, with Phase 8 run without accessory HMMs. The tool is usable at this point.
4. Phases 3–4.
5. `find_accessory_domains.py` with its unit tests, then Phase 7. Add accessory HMMs to the Phase 8 competition.
6. README.md in the repo root (usage, dependencies, output format), `.gitignore`, and the CLAUDE.md directory list.

## As built (2026-12-06): deviations and decisions made during implementation

1. **Jackhmmer skips weak seeds by default** (`--jack-weak-seeds` restores the old behaviour).
   - The decoy control (`bash/RdRp_decoy.bash`) showed why this is needed. One reversed-RdRp decoy was recruited at E ≤ 1 and left as a singleton. Jackhmmer seeded from it built `jack6`, which reported 2,717 of the 3,634 reversed decoys at E around 1e-100. Reversed RdRps are similar to each other.
   - The weak-HMM cap limits how many weak HMMs are built, not what one weak HMM finds, so it did not prevent this.
   - With the fix, 0 of 7,268 decoys are reported.
2. **New TSV column `support`** (strong/weak), placed after `kind`.
   - Weak HMMs are tracked in `state["weak_names"]`: round and MCL HMMs built under the weak cap, jackhmmer HMMs from weak seeds, and accessory HMMs whose source group is weak.
   - A sequence is `weak` if it is not trusted and only weak HMMs hit it.
3. **Provisional alignments (Phase 6) use full-length sequences**, not envelope ± flank. This lets neighbouring domains appear as terminal inserts for accessory detection, which a 50-residue flank would cut off. The final `assigned/` files use envelope ± flank, as planned.
4. **Input HMMs**: every model is renamed `hmm_<name>` and written as one file per model, not renamed only on collision. This keeps HMM classes unambiguous.
5. **Input MSAs**: letters are cleaned (uppercase, `*` → X, a trailing `*` becomes a gap) while keeping all columns, before hmmbuild.
6. **jackhmmer acceptance**: the final checkpoint HMM is searched against searchdb at `--jack-evalue`. It is kept if it hits any target other than its own query. jackhmmer HMMs have no MSA in `msas/`.
7. **`--threads`** defaults to min(cores, 32). With 128 threads, sys time was about 30 CPU-minutes per RdRp run.
8. **`--resume`** is required to reuse a non-empty `--output-dir`.
9. **`muscle5`** on this machine is a shell script with no `#!` line. `ks_run.command_prefix()` runs such scripts with `sh`.
10. **Extra scripts**:
    - `py/rdrp_recall.py` and `bash/RdRp_recall.bash`: recall per order.
    - `py/make_decoys.py` and `bash/RdRp_decoy.bash`: negative control.
    - `py/test_ks.py`: unit tests.

11. **Insert slots are split by content (accessory step).**
    - The first accessory test failed because 86% of kinases have a long N-terminal flank. The flanks are different domains (SH2, Ig ectodomain, FERM …), but the presence rule saw one subgroup that was over the 50% limit.
    - Now, if a slot fails the size rule only because too many rows have a long insert, the inserted segments are clustered with blastp + MCL (shared helper `blast_mcl_clusters`, also used by Phase 3). Each cluster that passes the subgroup size rules becomes a candidate of type `insert_split`.
    - Slots that pass the size rule by presence alone are handled as before.
    - On RdRp_test this raises the number of accessory HMMs from 34 to 112. The output is unchanged, and the run takes about 35 s longer.
12. **Accessory test** (`accessory_test/`, `bash/accessory_test.bash`): tyrosine kinases with and without SH2, SH2-only proteins and unrelated negatives, from UniProt. 22 of 24 SH2-only proteins are found through an SH2 accessory HMM, with 0 false positives.

13. **`--libname PREFIX`** is added to every HMM name. Code that classifies HMMs strips the prefix (`ks_parse.strip_libname`), and the helper scripts read it from `work/state.json`. The regression tests use `RdRp_` and `dAg_`.
14. **New final phase `report`** (`py/ks_report.py`) writes `summary_report.txt`, `hmm_stats.tsv` and `stragglers.faa`.
    - The phases record each seed-pool sequence's fate in `state["fate"]`, plus run statistics in `state["stats"]`, round QC in `state["round_qc"]` and phase timings in `state["timings"]`.
    - A straggler is a seed-pool sequence that is in no round, MCL or jackhmmer seed MSA and was not removed as a round-HMM hit. round0 does not count, because it contains every trusted representative.

Results are in README.md. Summary:
- RdRp recall is 99.3%, against 27.9% for the input Pfam HMM alone.
- 0 decoys are reported.
- Both regression tests pass.
