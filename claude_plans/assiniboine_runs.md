# Plan: run kitchen_sink on 8 assiniboine families

## Context
The goal is a kitchen_sink HMM library and hit set for each of 8 families: obelisk, ribozy, ambi, avsun, mito, pospi, uncvir and uncsat. All 8 are searched against ROD_v1.1 (30.1M seqs, 3.3 GB). The test data used so far has at most 3.6k sequences, so there is no timing data at this scale. Runtime therefore has to be measured and watched. The user wants to be told if any family's ETA is over 24 h.

## Inputs
- Seeds: `~/rce_assiniboine/vle_genbank_plus_lit_pctid90/FAMILY.combined_orfs.pctid90.faa`. Counts: obelisk 60478, ribozy 23629, mito 9146, ambi 5964, uncvir 754, uncsat 461, pospi 116, avsun 105.
- Searchdb: `~/rce_assiniboine/big_output/ROD_v1.1_all_reorf_fixed_labels.faa`
- MSAs/HMMs: copied from `~/rce_assiniboine/hmms`, so that each family directory holds only its own files. "oblin" is taken to mean the obelisk family.
  - obelisk: msas/`Oblin1_v250407.fa`; hmms/`Oblin1_v250407.hmm`, `Oblin2_v221107.hmm`
  - ribozy: msas/`dAg_v210114.fa`; hmms/`dAg_hmms_v1-2026-12-02.hmm` (3 models; `split_hmm_file` in `py/ks_phases.py` phase_prepare handles this)
  - ambi: msas/`AmRdRp_chong.fa`; hmms/`AmRdRp_chong.hmm`
  - avsun, mito, pospi, uncvir, uncsat: seeds only

## Layout (all under repo root `assiniboine/`, gitignored)
<pre>
assiniboine/
    inputs/FAMILY/msas/  inputs/FAMILY/hmms/   (only for obelisk, ribozy, ambi)
    FAMILY_output/       kitchen_sink --output-dir
    FAMILY.stderr        kitchen_sink stderr/stdout
    benchmark.txt        hmmsearch timing on the full searchdb
</pre>

## Steps
1. `bash/assiniboine.bash` (run from bash/):
   - Creates `../assiniboine/inputs/...` and copies the MSA/HMM files listed above. It does not copy the `.h3*` index files.
   - For each family, runs `python3 ../py/kitchen_sink.py --searchdb ... --seed-seqs ... [--msas ...] [--hmms ...] --libname FAMILY_ --output-dir ../assiniboine/FAMILY_output --threads N > ../assiniboine/FAMILY.stderr 2>&1` in the background, then `wait`s.
   - Concurrency: all 8 families run at once. hmmsearch/jackhmmer are capped at 32 CPUs (`hmmer_cpus` in `py/ks_tools.py`), so one family at 128 threads would waste most of the cores. Threads: obelisk, ribozy, mito, ambi get 24 each (96); avsun, pospi, uncvir, uncsat get 8 each (32). Total 128.
   - Memory: phase_prepare/phase_init load the whole searchdb into Python (estimated ~10-15 GB per run). 754 GB RAM is plenty.
   - Disk: each run writes its own copy of searchdb to `work/input/` (8 × 3.3 GB). 14 TB is free.
   - Runs the dependency test once first (`kitchen_sink.py --recheck-deps`), so that 8 concurrent runs don't race on `dependency_test_output/`.
2. Before launching, run a benchmark: time one `hmmsearch --cpu 32 -Z 30121000` with `AmRdRp_chong.hmm` against the full searchdb and save it to `assiniboine/benchmark.txt`. This gives the cost of each full-DB search. Full-DB searches are: init (1), each jackhmmer singleton (up to `--jack-iters` 5 iterations plus a search), the final library search and the accessory search. Rounds search only the seed pool, which is much cheaper.
3. Add `assiniboine/` to `.gitignore` and to the CLAUDE.md directory list. Commit the script plus these edits.
4. Launch `bash assiniboine.bash` in the background.

## ETA monitoring
- Watch each `FAMILY_output/log/progress.log` (and `work/state.json` `timings`) with Monitor or periodic checks.
- Rough ETA for each family = phases done + (init/round rate × remaining rounds) + (number of jack singletons × jackhmmer time from the benchmark). The pool size and the number of singletons are known after the init and MCL phases.
- If any family's estimate exceeds 24 h, tell the user right away, with the bottleneck phase and options (e.g. raise `--init-evalue` strictness, cap jackhmmer, give it more threads after the small families finish). Don't kill it unless asked.
- Report when each family finishes: `kitchen_sink.tsv` row counts, number of HMMs, warnings from `summary_report.txt`.

## Verification
- Benchmark completes; the dependency test passes.
- Each `FAMILY.stderr` shows the prepare line with the expected trusted/searchdb (30121000)/input-HMM counts (obelisk 3 input HMMs incl. msa, ribozy 4, ambi 2).
- On completion each output dir has `kitchen_sink.tsv`, `kitchen_sink.faa`, `summary_report.txt`, and every trusted sequence is in the output.
