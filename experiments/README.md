# Computational experiments of the article

This directory holds everything behind Section 6 of the article and Appendix C of the Supplementary Material: the
protocols fixed before the runs (`PROTOCOL.md`; `PROTOCOL_TIMED_RUN.md` for the timed run reported in the article), the
generators, the instances, the task lists, the raw results of
the timed run, the application examples, the validation suite, and the scripts that produce every table, figure and
quoted number. All commands are run from the repository root.

## Reproduce the tables and figures from the distributed raw results

```
Rscript experiments/scripts/summarize.R            # Tables 2, 3, S4, S5, Fig. 1; experiments/tables/summary.txt and CSV files (times_by_condition.csv: all methods with quartiles)
Rscript experiments/scripts/summarize_examples.R   # Tables 1 and S1 (needs experiments/results/examples)
Rscript experiments/scripts/numbers.R              # further numbers quoted in the text (experiments/tables/numbers.txt)
```

On the distributed results these reproduce the files in `experiments/tables/` and `experiments/figures/` (the PDF up to its
time stamps). Requires R with `jsonlite`.

`SHA256SUMS` lists the checksums of the instances, the task lists and the raw results (`shasum -a 256 -c experiments/SHA256SUMS`).

## Map from the paper to the code

| paper | content | command |
|---|---|---|
| Section 6.2, Table 1; Appendix C.1, Tables S1, S2 | application examples EX1-EX5: certified enclosures, ablation on T(X) and X, attainment | `Rscript experiments/scripts/examples.R` |
| Appendix C.1 | algebraic degree of the endpoints of EX1 and EX2 (factorization with SymPy) | `python3 experiments/scripts/examples_degree.py` |
| Sections 6.1, 6.4; Appendix C.3.2 | double roots of L: a version that keeps only numerically real roots, on EX1-EX5 | `Rscript experiments/scripts/check_double_root_examples.R` |
| Appendix C.4, Table S3 | validation suite (143 instances; item-level list V1-V20 in the script and its log) | `Rscript experiments/scripts/validation.R` |
| Appendices A.4, A.5 | degree-six instances of Theorem 2(b), (c) | `python3 scripts/check_degree_six_face.py`; `python3 scripts/check_degree_six.py`; `Rscript scripts/check_degree_six_face.R` |
| Appendix C.2 | benchmarks B1 (120) and B2 (80) | `Rscript experiments/scripts/gen_bench.R generate final`, then `prepare` and `json` |
| Appendix C.5 | task list, pilot and timed run | `Rscript experiments/scripts/make_tasks.R`; `python3 -I experiments/scripts/pilot.py`; `bash experiments/scripts/launch.sh ...` (below) |
| Sections 6.3, 6.4 (Tables 2, 3, Fig. 1); Appendices C.5-C.8 (Tables S4, S5) | summaries of the timed run | `experiments/scripts/summarize.R`, `numbers.R` (above) |

`examples_round.R` documents how EX5 was obtained by rounding an instance of the wide family of
`scripts/generate_instances.R`.

## Timed run

The timed run reported in the article (15-16 December 2026) follows `PROTOCOL_TIMED_RUN.md`, which was fixed before its
pilot; everything it does not mention (instances, methods, formulations, seeds, limits, task lists) is as in
`PROTOCOL.md`. Four controllers (`experiments/scripts/control.py --blocked`), one per core of one shared Linux server
(2 x AMD EPYC 9274F), run the blocks of their task lists `experiments/config/tasks_c<core>.jsonl`: a block is one instance
with all its methods in a stored random order. There are five timed rounds, and the accuracy runs with tightened SCIP
tolerances are listed as round 6 (their times are not used). The limits are 360 s per instance and method and 180 s
per SCIP endpoint.

- Number of workers (`--worker-rule 4:8`): with L the mean number of cores used by other users over the last 60 s, a
  core starts a block only if the number n of cores of this run in use, itself included, satisfies
  n <= min{4, floor(8 - L)}; a running block is always completed. A core without pending blocks takes over unstarted
  blocks of the other cores (`--steal-peers`).
- Interference: a block during which other users exceed eight cores (3-s mean) is discarded and repeated.
- Sentinel: a fixed reference computation at the start and end of each window and every 30 minutes; results are kept
  only between two sentinels within the tolerance of the baseline of the core.
- Pilot: on the 34 pilot instances (`experiments/pilot/config`, `experiments/pilot/instances`; other seeds, not reported), the
  rules of `PROTOCOL_TIMED_RUN.md` fixed one baseline per core and a two-sided tolerance of 10 %.
  `python3 -I experiments/scripts/pilot.py` recomputes `experiments/results/pilot/decision.json` from `phaseB3.txt`
  (load-controlled baselines, `experiments/scripts/calibrate.py`) and the pilot windows.
- Launch: `bash experiments/scripts/launch.sh experiments/results/timed experiments/config experiments/instances "--sentinel-tol 0.10"
  47:0.995 44:0.997 41:0.997 38:0.998`. The launcher expects the environment variable `WORK` to point to the
  installation (a conda environment in `$WORK/env` and the repository in `$WORK/proj`).

`experiments/results/timed/c<core>/` holds the raw results (`out.jsonl`, one line per task and round, with the core that
ran it, the load of other users and the sentinel ratio), the windows (`windows.jsonl`), the controller log
(`control.log`) and the sentinel baseline of each core. The summary scripts read this directory by default; set
`TIMED_RESULTS` to read another.

## Environment

Timed run: Linux 6.8, R 4.4.3, Rcpp 1.1.2, gmp 0.7.5.1, jsonlite 2.0.0, OpenBLAS 0.3.34, GMP 6.3.0, cddlib 0.94n,
Python 3.11.18, PySCIPOpt 6.3.0 with SCIP 10.0 (conda-forge); settings and a record of the server in `experiments/environment/`. Examples,
validation suite and generation: macOS (arm64), R 4.4.3, Python 3.11 with SymPy 1.14.

## Shared scripts and validation instances

`scripts/common.R` (loader), `tasks.R` (the methods as timed tasks, the preprocessing for SCIP and the certified
ablation) and `scip_task.py` (the SCIP models) are used by all scripts above. `scripts/generate_instances.R` holds the
generators of the wide family and of the 133 instances of dataset C in `instances/validation/`, which form the main
part of the validation suite; `validation.R` uses the checks of `scripts/run_untimed.R`. Some of these generators work
in double precision before the exact conversion, and R accumulates sums in extended precision on x86_64 but not on
arm64, so a regeneration on another platform can differ in the last bits; use the distributed files (checksums in
`SHA256SUMS`).
