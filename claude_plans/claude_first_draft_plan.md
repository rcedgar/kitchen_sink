# kitchen_sink — revised design plan

Source reviewed: `doc/first_draft_design.txt` (the request named `doc/first_draft_plan.txt`, which does not exist; this is the only draft in `doc/`).

This document has three parts:
1. **Review**: problems and inconsistencies found in the draft, with references to the original sections.
2. **Revised plan**: a rewritten design that resolves them. Comments are marked **[C]**.
3. **Open questions**: decisions the author needs to make.

---

## Part 1 — Review of the draft

### 1A. Logic gaps (these would produce wrong or missing results)

| # | Section | Problem | Suggested fix |
|---|---|---|---|
| L1 | Iterate | `roundN.hmm` is searched only against `roundN_seeds.faa`, **never against searchdb**. But the output lists `roundN` as an origin, so roundN HMMs are clearly meant to find searchdb hits. | Add a step that searches every roundN HMM against searchdb. This can be done once, after the loop, in a combined search (Phase 5). |
| L2 | Align putative homologs | This step aligns `round0_unclustered.faa`, which holds only seeds and MSA sequences. **No searchdb hits are aligned.** | Assign and align the union of trusted sequences and all searchdb hits. |
| L3 | Iterate, QC check | If some `big50` sequences are not hit at 1e-9 (short fragments, X-rich sequences), they stay in the seed pool. The next round can then pick the same cluster again, and the loop **may never end**. | Always remove every `big50` member, whether or not it was hit. Report QC failures as warnings. Add a `--max-rounds` safety cap. |
| L4 | Iterate | The E-value of 1e-9 is computed against the small seed set. HMMER E-values scale with database size, so 1e-9 on about 100 sequences is far more lenient than it looks, and its meaning changes from one round to the next. | Pass `-Z <searchdb size>` to every hmmsearch so E-values are comparable everywhere. An alternative is a bit-score threshold. |
| L5 | Initialize | "append representatives to seed-seqs.faa save as round0_seeds.faa": `seed-seqs.faa` is undefined. It is probably meant to be `round0_all.faa`, the clustered seeds plus MSA sequences. | Name it explicitly (see Phase 1). |
| L6 | Jackhmmer / MCL | Both use "roundN_seeds.faa", but N is ambiguous. The leftover seeds after the loop are actually `round{N+1}_seeds.faa`. | Name the leftover set `leftover_seeds.faa`. |
| L7 | Jackhmmer + MCL | Both steps run on the same leftover seeds, and their relationship is not stated. Are they alternatives, or should both run? Every leftover seed gets its own jackhmmer run, which may be expensive. | Both run (kitchen sink), but MCL runs first. Jackhmmer runs only on singletons and on members of MCL clusters with 2 or fewer sequences. This avoids duplicate work. See Q3. |
| L8 | --msas, --hmms | The draft says the `--msas` alignments "will be used unchanged as seed MSAs for HMMs". However, the only place they appear is Initialize, where their gaps are stripped. **No HMM is ever built from them.** It also never says whether `--hmms` models are searched against searchdb. | Build an HMM from each input MSA (`msa_<name>`). Search those and all `--hmms` models against searchdb (Phase 0b). |
| L9 | Accessory domains | "Conserved within a subgroup" is never defined, and nothing says how subgroups are found. Subset enumeration is combinatorial. The column criterion only tests gap fraction, not conservation. | Define a concrete, tractable algorithm (Phase 7). |
| L10 | Accessory domains | Insert columns in hmmalign a2m output (lowercase) are **not aligned**. An accessory domain will mostly appear as inserts, so an MSA cut from those columns is not a real alignment. | Extract the accessory segments without gaps and realign them with muscle before running hmmbuild. |
| L11 | Assignment | "Assign to best HMM" happens twice, after the round/jack HMMs and after MCL. Neither says which HMMs compete. A second pass could silently change earlier assignments. | Do one final assignment pass over **all** HMMs after every HMM has been built (Phase 6). |
| L12 | Initialize / all searches | The draft does not say whether a hit is the full target sequence or the domain envelope. Metagenomic ORFs can be long and multi-domain, and full-length hits will hurt every downstream MSA. | Pick one explicitly (see Q1). The recommended default is envelope plus a flank (`--hit-flank 50`). |

### 1B. Inconsistencies (naming, files, options)

| # | Problem |
|---|---|
| I1 | Output file: the directory listing gives `kitchen_sink.fa`, while the Output section gives `kitchen_sink.afa`. The stated convention says unaligned files are `.faa`. A single aligned file across many families makes no sense. **Use `kitchen_sink.faa`.** |
| I2 | `roundN_big50.faa`, `roundN_big50.afa` and `roundN_big50.fa` (in the QC line) all appear. The extension convention is not followed consistently. |
| I3 | "MUSCLE MSA roundN_big50.afa => roundN.hmm" leaves out the hmmbuild step and mixes up the input and output names. |
| I4 | `--searchdb` is marked **required**, yet the Jackhmmer and Accessory sections say "(if specified)". Pick one. Recommended: required. Without it the tool does little. |
| I5 | The origin priority list (`msas, seed-seqs, searchdb, roundN, mclN, accN`) has no `jackN`, no `msa_*` HMMs and no `--hmms` models. "searchdb" is also not an HMM origin, because every hit comes from searchdb. It probably means round0. |
| I6 | `--min-accessory-gap-pct` is used as a **maximum** ("<50% gaps"). Rename it `--max-accessory-gap-pct`. |
| I7 | `--min-subgroup-seqs` is described as ">4". State it as ">= 5" with a default of 5, so the name and the comparison agree. |
| I8 | Cluster-size cutoffs are inconsistent. Iterate stops at "<2", MCL uses ">2", and the accessory step uses ">4". Choose them deliberately and put them in one parameter table. |
| I9 | The test inputs use `.fa` (`seed_seqs.fa`, `searchdb.fa`, `dAg_test/msas/dAg_v210114.fa`) alongside `.afa` (`RdRp_test/msas/Nidovirales.afa`). The draft does not say which extensions are accepted in `--msas` and `--hmms`. |
| I10 | `dependency_test/` is described, but it does not exist and is missing from the directory list in CLAUDE.md. |
| I11 | Markup: the opening tag before the command lines is `</pre>` and should be `<pre>`. The `--output-dir` line is indented with spaces, unlike the tab-indented lines around it. Typos: "recogntion", "propogate". |
| I12 | "--mcl-inflation 2" is shown, but a parameter for the MCL-stage hmmsearch threshold is missing. The same is true for the jackhmmer thresholds and iteration count, and for the round0 threshold (hard-coded at 1). |
| I13 | Numbering such as `mclN` collides with the `roundN` notation, where N is a round number. Use a separate index name in the text, for example `mcl<k>`. |

### 1C. Missing pieces

- **Dependency list**: `makeblastdb` (needed by blastp), the HMMER sub-tools `hmmbuild`, `hmmalign` and `jackhmmer`, and the way MCL is called (`mcl --abc` or `mcxload`) are all unlisted. The required versions are also missing. The muscle syntax shown is v5 only (`-align`, `-super5`), and HMMER must be 3.x.
- **Current environment**: `muscle` is **not on PATH** in this shell. usearch, hmmsearch, jackhmmer, blastp and mcl were found (in `/mnt/c/bin` and the conda env `std`). The dependency test will catch this, but a `--muscle` path option or a documented PATH requirement is needed.
- **Sequence hygiene**: the draft does not handle:
  - labels, which should be the first word of the defline;
  - duplicate labels across inputs;
  - a trailing `*` and internal stop codons in ORFs;
  - lowercase letters;
  - detecting non-amino-acid input.
- **Threads**: there is no `--threads` option. Passing it on to hmmsearch `--cpu`, blastp `-num_threads` and the other tools matters for large databases.
- **Logging and reproducibility**: there is no log of the exact commands run, the tool versions, or the parameters used.
- **Intermediate file layout**: the output directory lists only the final files. Round, jack, MCL and accessory files need a home.
- **Restart**: a long pipeline benefits from skipping steps whose outputs already exist. This is optional, but cheap if outputs are written to fixed names.
- **TSV content**: the TSV lacks the best HMM, the bit score, the hit coordinates and the sequence length. These are cheap to add and needed for the independent TP verification step.
- **Testing**: the plan does not say how the regression tests in `RdRp_test` and `dAg_test` are run or what counts as passing. CLAUDE.md expects a `bash/*.bash` runner.

### 1D. Design observations (not errors)

- **round0 HMM**: round0 aligns *all* trusted sequences, for example all RdRps across viral phyla, into a single MSA. That alignment will be poor in the variable regions. This is acceptable as a broad "net", but expect a weak HMM. Its job is mainly to recruit candidates at E ≤ 1, and that works. **[C]** At E ≤ 1 with `-Z` set to the searchdb size, expect roughly one false positive per search. Those false positives then enter the seed pool and can seed whole rounds of junk HMMs. That fits the kitchen-sink philosophy, but it should be a parameter (`--init-evalue`), not a hard-coded 1.
- **UCLUST at 50% protein identity** sits at the edge of where k-mer filtering is reliable. Some true 50% pairs will be missed. That is fine here, because missed sequences just fall to later rounds.
- **Why both UCLUST/HMM rounds and blastp/MCL?** The rounds peel off large coherent groups. MCL on the leftovers catches smaller, divergent groups that UCLUST at 50% cannot connect. This is reasonable, and a sentence in the Overview should say so.
- The **`--first`** option on the accessory script is a workaround for numbering across multiple calls. It is simpler for the orchestrator to collect all candidate accessory MSAs and number them itself.

---

## Part 2 — Revised plan

### Overview

kitchen_sink throws the "kitchen sink" at HMM-based homolog recognition, pushing sensitivity as far as possible. In typical HMM library construction, an E-value threshold does the heavy lifting of separating family members from false positives. Here, hits outside the family and "domain creep" into neighbouring domains are desirable, because TPs are confirmed independently. For RdRp, confirmation comes from structure prediction or folding. For delta-antigen (dAg), it comes from finding ambisense ribozymes.

Implementation is in core Python. A small C++ helper is added only if profiling shows a decisive gain.

Strategy, in one paragraph: build HMMs from everything we trust. Then repeatedly carve the largest coherent subgroup out of the seed pool and build an HMM for it. Leftover seeds go to sequence-similarity clustering (blastp + MCL) and then to jackhmmer. Next, mine the alignments for accessory domains found only in subgroups and build HMMs for those too. Finally, assign every hit to its best HMM and report.

### External dependencies

| Tool | Version | Used for |
|---|---|---|
| muscle | v5 | MSA (`-align` for ≤500 sequences, `-super5` for >500) |
| usearch | ≥ v11 | `-cluster_fast` at 90% and 50% |
| HMMER | 3.x | hmmbuild, hmmsearch, hmmalign, jackhmmer |
| BLAST+ | any recent | makeblastdb, blastp (all-vs-all) |
| mcl | any recent | `mcl <abc> --abc -I <inflation>` |

Tool paths come from PATH. Each tool can be overridden with an option such as `--muscle PATH`. **[C]** muscle is currently missing from PATH in the dev environment.

**Dependency test.** `dependency_test/` holds a small subset of RdRp_test, about 20 seeds and 200 searchdb sequences. On first run, every external command line is run once on it. Each tool's version string and a success marker are written to `dependency_test_output/` (.gitignored). Later runs check the marker and fail early, with a message naming the missing or broken tool and how to fix it. **[C]** `dependency_test/` and `dependency_test_output/` must be added to the directory list in CLAUDE.md and to `.gitignore`.

Reference command lines:

<pre>
usearch -cluster_fast IN.faa -id 0.9 -centroids OUT.faa -uc OUT.uc -threads T
muscle -align IN.faa -output OUT.afa          # <= 500 seqs
muscle -super5 IN.faa -output OUT.afa         # >  500 seqs
hmmbuild -n NAME OUT.hmm IN.afa
hmmsearch -Z DBSIZE -E EVAL --domtblout OUT.domtbl --cpu T IN.hmm DB.faa > /dev/null
hmmalign --outformat A2M -o OUT.a2m IN.hmm IN.faa
jackhmmer -N ITERS -E EVAL --incE INCE -Z DBSIZE --chkhmm PREFIX --domtblout OUT.domtbl SEQ.faa DB.faa
makeblastdb -in IN.faa -dbtype prot -out DB
blastp -query IN.faa -db DB -evalue E -outfmt "6 qseqid sseqid evalue bitscore" -num_threads T
mcl IN.abc --abc -I 2.0 -o OUT.clusters
</pre>

### Command line

<pre>
py/kitchen_sink.py
    --searchdb FASTA        # required; unaligned aa sequences to search (e.g. metagenomic ORFs)
    --seed-seqs FASTA       # optional; unaligned trusted homologs
    --msas DIR              # optional; trusted homolog MSAs (*.afa, *.fa, *.fasta, aligned FASTA)
    --hmms DIR              # optional; pre-built HMMs (*.hmm)
    --output-dir DIR        # required; must be empty or not exist
    --threads N             # default: all cores
    (tuning parameters: see table below)
</pre>

At least one of `--seed-seqs` or `--msas` is required. **[C]** Should `--hmms` alone be allowed? See Q5.

Sequences from `--seed-seqs` and `--msas` are trusted homologs and **always** appear in the output, whether or not any HMM hits them.

### Tuning parameters (single table; all names consistent)

| Option | Default | Meaning |
|---|---|---|
| `--init-evalue` | 1 | round0 HMM search of searchdb |
| `--iterate-evalue` | 1e-9 | roundN HMM search of the seed pool (with `-Z` = searchdb size) |
| `--search-evalue` | 1e-3 | every library HMM vs searchdb (final search) |
| `--accessory-search-evalue` | 1e-3 | accessory HMMs vs searchdb |
| `--jack-iters` | 5 | jackhmmer `-N` |
| `--jack-evalue` | 1e-3 | jackhmmer `-E` / `--incE` |
| `--blastp-evalue` | 1e-3 | all-vs-all edge threshold |
| `--mcl-inflation` | 2.0 | MCL `-I` |
| `--min-cluster-seqs` | 3 | minimum size of a round big50 cluster or MCL cluster to build an HMM |
| `--max-rounds` | 1000 | safety cap on the Iterate loop |
| `--hit-flank` | 50 | aa added to each side of the hit envelope when extracting hits (see Q1) |
| `--min-subgroup-seqs` | 5 | accessory: minimum subgroup size (≥) |
| `--max-subgroup-pct` | 50 | accessory: subgroup ≤ this % of rows |
| `--min-accessory-columns` | 20 | accessory: minimum run length |
| `--max-accessory-gap-pct` | 50 | accessory: column gap % within the subgroup must be below this |
| `--trim-gap-pct` | 90 | accessory: drop columns with more gaps than this % when writing the MSA |

**[C]** In the draft, iterate stopped at "<2" (so it built HMMs from 2-sequence clusters) and MCL used ">2". The revised plan uses one parameter for both. A 2-sequence HMM is close to a pairwise search and adds little that jackhmmer does not already provide.

### Conventions

- Input must be amino acid. If more than 10% of the residues in a file are ACGTUN, it is rejected as nucleotide.
- Normalisation:
  - Each label is the first whitespace-delimited word of the defline.
  - Sequences are converted to uppercase.
  - A trailing `*` is removed.
  - Internal `*` becomes `X`.
  - Gap characters `-` and `.` are removed when converting an MSA to unaligned sequences.
- Labels must be unique across seed-seqs and msas. A duplicate with an identical sequence is merged. A duplicate with a different sequence is a fatal error. A searchdb label that matches a trusted label is treated as the same sequence, and the trusted origin wins.
- Extensions: `.faa` for unaligned, `.afa` for aligned, `.a2m` for hmmalign output, `.hmm`, and `.domtbl` for HMMER `--domtblout`.
- Every hmmsearch uses `-Z <number of searchdb sequences>`, so E-values are comparable across all steps.
- "Representative" of a usearch cluster means the member with the most non-X residues. Ties go to the first member in the UC file.
- Every external command is appended to `OUTPUTDIR/log/commands.log`, along with its exit status. A non-zero exit stops the run with the tool's stderr shown.

### Output directory layout

<pre>
OUTPUTDIR/
    kitchen_sink.tsv        # one record per putative homolog (final)
    kitchen_sink.faa        # one sequence per putative homolog (final)
    hmms/                   # final HMM library, one file per HMM, plus library.hmm (concatenated)
    msas/                   # seed MSA (.afa) for each HMM built by the pipeline
    assigned/               # per-HMM NAME.faa and NAME.a2m from the final assignment
    work/
        input/              # normalised inputs: trusted.faa, searchdb.faa
        round0/ roundN/     # per-round intermediates
        mcl/                # blastp db, abc, clusters, mcl<k> files
        jack/               # per-seed jackhmmer outputs
        accessory/          # accessory candidates
    log/
        commands.log
        params.tsv          # every parameter value and tool version
</pre>

### Algorithm

#### Phase 0 — Prepare inputs

0a. Normalise `--seed-seqs`, `--msas/*` (with gaps removed) and `--searchdb` as described under Conventions. Write `work/input/trusted.faa`, the union of seed-seqs and MSA sequences, and `work/input/searchdb.faa`. Record the origin of each trusted sequence (`msas` or `seed-seqs`).

0b. For each input MSA `X`, run `hmmbuild` to create `msa_X.hmm`, using the MSA **unchanged**. Copy each `--hmms` model into the library as `hmm_<basename>`. **[C]** This fixes L8: the draft promised these would be used but never used them.

#### Phase 1 — Initialize (round0)

1. Cluster `trusted.faa` at 90% with UCLUST and pick representatives. The result is `round0_trusted90.faa`.
2. Align `round0_trusted90.faa` with muscle to make `round0.afa`, then run hmmbuild to make `round0.hmm`.
3. Search `searchdb.faa` with `round0.hmm` at `--init-evalue`. Extract the hits, envelope ± flank (Q1), into `round0_dbhits.faa`.
4. Cluster `round0_dbhits.faa` at 90% and pick representatives. The result is `round0_dbhits90.faa`.
5. Build the starting seed pool: `round1_seeds.faa = round0_trusted90.faa + round0_dbhits90.faa`, with duplicate labels removed.

**[C]** This is what the draft's "append representatives to seed-seqs.faa" most plausibly meant (L5). The pool starts at round1, so `roundN.hmm` is the HMM built from `roundN_seeds.faa`, and there is no off-by-one.

#### Phase 2 — Iterate (rounds N = 1, 2, …)

1. Cluster `roundN_seeds.faa` at 50% with UCLUST. Take all members of the largest cluster as `roundN_big50.faa`. If it has fewer than `--min-cluster-seqs` members, **stop**.
2. Align `roundN_big50.faa` with muscle to make `roundN_big50.afa`, then run `hmmbuild -n roundN` to make `roundN.hmm`.
3. Search `roundN_seeds.faa` with `roundN.hmm` at `--iterate-evalue`, using `-Z` set to the searchdb size. The output is `roundN_seed_hits.domtbl`.
4. Build `round{N+1}_seeds.faa` from `roundN_seeds.faa` by removing (hit sequences ∪ **all** big50 members).
   - QC: list any big50 members that were not hit as a warning in the log. They are removed anyway, which guarantees progress (L3).
5. If N reaches `--max-rounds`, stop with a warning.

When the loop stops, the remaining pool is `leftover_seeds.faa`.

**[C]** The pool shrinks by at least `--min-cluster-seqs` each round, so the loop always ends. The roundN HMMs are searched against searchdb in Phase 5, not here (L1).

#### Phase 3 — MCL on leftover seeds

1. Build a database from `leftover_seeds.faa` with makeblastdb, then run blastp all-vs-all at `--blastp-evalue`. Write edges in ABC format, using `-log10(evalue)` as the weight, capped at 200 for E = 0, with self-hits excluded.
2. Run `mcl --abc -I <--mcl-inflation>`.
3. For each cluster k with at least `--min-cluster-seqs` members: align with muscle, then run hmmbuild to make `mcl<k>.hmm`.
4. Leftover seeds in smaller clusters, or with no edges, are passed to Phase 4 as `jack_seeds.faa`.

#### Phase 4 — jackhmmer on remaining singletons

For each sequence in `jack_seeds.faa`, run jackhmmer against searchdb using `--jack-iters`, `--jack-evalue` and `-Z`. Save the final-iteration HMM with `--chkhmm` and rename it `jack<k>`. If no iteration includes any hit beyond the query itself, discard that HMM.

**[C]** The draft ran jackhmmer on *all* leftover seeds, overlapping with MCL (L7). Running it only on the seeds MCL could not use keeps the kitchen-sink coverage and avoids redundant HMMs. The number of runs can still be large, so log the count before starting.

#### Phase 5 — Search the library against searchdb

The library is `msa_*`, `hmm_*`, `round0`, `round*`, `mcl*` and `jack*`. Concatenate it into `library.hmm`, then run a single hmmsearch against `searchdb.faa` at `--search-evalue` with `-Z`. The output is `library.domtbl`.

**[C]** A single search over the concatenated library is simpler and faster than one search per HMM. It also yields every per-HMM score that Phase 6 needs.

#### Phase 6 — Assignment and per-HMM alignment

1. Candidates are all trusted sequences plus every searchdb sequence that has a hit in `library.domtbl`.
2. Search the trusted sequences with the library as well, so that they also receive per-HMM scores.
3. Assign each candidate to its **best HMM**: the lowest E-value at the full-sequence level, with ties broken by higher bit score. Because `-Z` is the same everywhere, E-values from different models can be compared.
4. Trusted sequences that no library HMM hits are kept under the special group `unassigned_trusted`.
5. Split the candidates by HMM into `assigned/NAME.faa` (envelope ± flank, per Q1). Run `hmmalign --outformat A2M` to make `assigned/NAME.a2m`.

**[C]** There is a single assignment pass after every non-accessory HMM exists, which fixes L11.

#### Phase 7 — Accessory domains

Script: `py/find_accessory_domains.py --a2m FILE --out-prefix PREFIX [thresholds]`. It writes `PREFIX.<i>.faa`, the unaligned accessory segments, for i = 0, 1, …. Numbering across files is handled by the orchestrator, so `--first` is no longer needed.

The algorithm must be tractable and well defined (L9). It works on residue *runs* rather than on enumerating subsets:

1. Parse the a2m. For each row, map every residue (match uppercase or insert lowercase) onto the **extended column index**. Insert positions between match states i and i+1 are pooled into one "insert slot" per i.
2. For each match column, or each insert slot, record which rows have residues there.
3. **Accessory region (insert type)**: an insert slot where at least `--min-subgroup-seqs` rows each have at least `--min-accessory-columns` inserted residues, and those rows make up at most `--max-subgroup-pct` of all rows. The subgroup is that set of rows. This captures a domain present in some members and absent in others. It is the main case, because hmmalign places such a domain in inserts.
4. **Accessory region (match type)**: a run of at least `--min-accessory-columns` consecutive match columns. In this run, a single row set S (`--min-subgroup-seqs` ≤ |S| ≤ `--max-subgroup-pct`% of rows) has gap fraction below `--max-accessory-gap-pct`, while the rows outside S are mostly gapped there (≥ 90%). To find S without enumerating subsets, group rows by their occupancy bit-vector over the run. Take the rows whose occupancy is at least 50%.
5. Merge overlapping regions that have the same subgroup. For each region, write the ungapped segment of each subgroup row.

The orchestrator then:
- realigns each `PREFIX.<i>.faa` with muscle (L10) and drops columns with more than `--trim-gap-pct` gaps;
- builds `acc<k>.hmm` with continuous k across all inputs;
- searches the accessory HMMs against searchdb at `--accessory-search-evalue`;
- writes hits not already present in any `assigned/*.faa` to `accessory_hits.faa`, and their alignments to `assigned/acc<k>.faa/.a2m`.

**[C]** The draft also accepted `--msa`, meaning the seed MSA. That input is useful too, because input MSAs may contain subfamily-specific extensions. To keep the first version simple, it should run on the a2m files only, and add `--msa` mode later if needed. See Q4.

**[C]** Accessory HMMs model *other* domains, so their hits are explicitly non-homologs of the target domain ("domain creep"). The TSV must make that obvious. See the `kind` column below.

#### Phase 8 — Output

`kitchen_sink.tsv` has one row per trusted sequence or searchdb hit, with this header:

<pre>
label  origin  hmm  kind  evalue  bitscore  env_from  env_to  seq_len
</pre>

- `origin` is the first of these that applies, in priority order:
  - `msas`
  - `seed-seqs`
  - `round0`
  - `msa_*` / `hmm_*`
  - `roundN`
  - `mcl<k>`
  - `jack<k>`
  - `acc<k>`

  For searchdb sequences, origin is the HMM class that first found the sequence in pipeline order. **[C]** The draft's "searchdb" origin is replaced by `round0` (I5), and `jack`, `msa_` and `hmm_` are added.
- `hmm` is the best HMM from Phase 6.
- `kind` is `target` for every HMM except `acc<k>`, which is `accessory`.
- `evalue` is 0 for `msas` sequences, as in the draft. For `seed-seqs` sequences, it is the best library E-value, or `NA` if none.

`kitchen_sink.faa` contains the full-length sequences in TSV order. Each defline is annotated as ` origin=X;hmm=Y;kind=Z;evalue=E;`.

### Testing

- `bash/run_dependency_test.bash` runs `kitchen_sink.py` on `../dependency_test` and writes to `../dependency_test_output`.
- `bash/run_RdRp_test.bash` and `bash/run_dAg_test.bash` run the full pipeline on the test inputs and write to `../RdRp_test_output` and `../dAg_test_output`.
- Pass criteria for regression (minimum):
  1. Every trusted sequence appears in the TSV.
  2. Every sequence matched by the supplied `--hmms` model, run alone at `--search-evalue`, also appears in the TSV. The library must never be less sensitive than its inputs.
  3. Hit counts per origin are compared against a stored baseline file, and changes are reported.

### Suggested implementation order

1. Normalisation and I/O utilities, plus the dependency test.
2. Phases 0–2, checked against RdRp_test.
3. Phase 5, Phase 6 and the output (this is already a usable tool).
4. Phases 3–4.
5. Phase 7.
6. README.md.

---

## Part 3 — Open questions for the author

- **Q1. What is a "hit"?** Options are the full-length searchdb sequence, the domain envelope, or the envelope ± flank (recommended, `--hit-flank 50`). Full-length sequences keep "domain creep", which you said you want. However, long multi-domain ORFs make MSAs and UCLUST clustering noisy. The final `kitchen_sink.faa` could still output full length. Yes, envelope +/- flank.
- **Q2. Is E ≤ 1 for round0 intended?** With `-Z` set to the searchdb size, that admits about one false positive per search into the seed pool. Each one can spawn its own round HMM. This is intended (kitchen-sink philosophy), but we should set a cap on the number of round HMMs with high E-values; you decide heuristics and defaults for this feature.
- **Q3. jackhmmer scope.** Should it run on every leftover seed, as the draft says, or only on the seeds MCL could not cluster, as proposed here? Jackhmmer is last resort after all other attempts to align >1 sequence and build an HMM have failed.
- **Q4. Accessory script inputs.** Should it use a2m only for v1, or also the seed MSAs?
- **Q5. Should `--hmms`-only runs be allowed**, with no seed-seqs or msas? That would turn the tool into "expand an existing library". Yes, it expands an existing library into homologs in the search db.
- **Q6. Minimum cluster size.** Should the minimum for building an HMM be 3, as proposed, or 2 for rounds, as in the draft? Minimum size 2 everywhere, option --min-hmm-seqs.
