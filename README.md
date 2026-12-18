# Reproduction code for "Global Optimization of a Class of Rational Functions over Polytopes: A Sharp Algebraic Degree Bound"

This repository contains the implementations, the instances, the raw results and the commands that reproduce the
numerical results of the paper (Section 6 of the main text and Appendix C of the Supplementary Material) and the
computer checks of the sharpness instances (Theorem 2(b), (c); Appendices A.4–A.6). All commands are run from the
repository root. Seeds are fixed inside the scripts; apart from wall-clock times, all outputs are deterministic for
fixed software versions.

## Quick check: tables and figures from the distributed raw results

```
Rscript experiments/scripts/summarize.R
Rscript experiments/scripts/summarize_examples.R
Rscript experiments/scripts/numbers.R
```

read the raw results in `experiments/results/` and the instances in `experiments/instances/`, and write `experiments/tables/` (the rows
of Tables 1-3, S1, S2, S4 and S5 as `table_*_rows.tex` and `tabS_*_rows.tex`, `summary.txt`, `numbers.txt` and the CSV
files behind every number of Section 6 and Appendix C) and `experiments/figures/` (Fig. 1). Times are medians over the five
rounds of the timed run. On the distributed raw results these files are identical to the ones shipped in the
repository (the PDF up to its time stamps). Requires R with `jsonlite`.

## Map from the paper to the code

| paper | content | how to reproduce |
|---|---|---|
| Theorem 2(b) (Appendix A.4) | degree six in the interior of a two-dimensional face | `python3 -I scripts/check_degree_six_face.py`; `Rscript scripts/check_degree_six_face.R` |
| Theorem 2(c) (Appendix A.5) | degree six on an edge | `python3 -I scripts/check_degree_six.py` |
| Appendix A.6 | Bezout and mixed-volume counts (hexagon of area 3) | `python3 -I scripts/check_mixed_volume.py` |
| Section 6.2, Table 1; Appendix C.1, Tables S1, S2 | application examples EX1-EX5 | `Rscript experiments/scripts/examples.R`; `python3 experiments/scripts/examples_degree.py` (SymPy) |
| Section 6.3, Table 2, Fig. 1; Appendices C.2, C.5-C.7, Table S4 | sizes and times of the benchmarks B1 and B2 (all methods with quartiles in `experiments/tables/times_by_condition.csv`) | `experiments/` (generation, timed run, summary) |
| Section 6.4, Table 3; Appendix C.8, Table S5 | SCIP against the certified enclosures | `experiments/` (first round of the timed run and the accuracy runs with tightened tolerances) |
| Sections 6.1, 6.4; Appendix C.3.2 | double roots of L missed by keeping only numerically real roots | `Rscript experiments/scripts/check_double_root_examples.R` |
| Appendix C.4, Table S3 | validation suite (143 instances) | `Rscript experiments/scripts/validation.R` |

`experiments/README.md` gives the commands for the generation of the benchmarks, the task lists and the timed run.
`experiments/PROTOCOL.md` is the design of the experiments, and `experiments/PROTOCOL_TIMED_RUN.md` the protocol of
the timed run, fixed before its pilot.

## Instances

The benchmarks B1 and B2 and the pilot instances are generated from integer counts and exact rationals
(`experiments/scripts/gen_bench.R`). The 133 instances of the validation suite taken from dataset C
(`experiments/instances/validation/`) come from generators that work in double precision before the exact
conversion; R accumulates sums in extended precision on x86_64 but not on arm64, so a regeneration on another
platform can differ in the last bits. Use the distributed files (`experiments/SHA256SUMS`).

## Environment of the paper

| part | machine | software |
|---|---|---|
| timed run (`experiments/results/timed`, 15-16 December 2026) | Linux server, 2 x AMD EPYC 9274F (48 cores), Ubuntu, kernel 6.8; one pinned core per worker | R 4.4.3, Rcpp 1.1.2, gmp 0.7.5.1, jsonlite 2.0.0, OpenBLAS 0.3.34; GMP 6.3.0; cddlib 0.94n; Python 3.11.18, PySCIPOpt 6.3.0 (SCIP 10.0); all from conda-forge (micromamba) |
| generation, examples, validation suite, checks of Appendix A | Apple M4 Max, macOS 15.5 | R 4.4.3, Rcpp 1.1.1, gmp 0.7.5.1, testthat 3.3.2; Apple clang 17; GMP 6.3.0 and cddlib 0.94n (Homebrew); Python 3.11.12, PySCIPOpt 6.3.0, SymPy 1.14.0 |

`experiments/environment/server.txt` records the server environment and `experiments/environment/scip_*.set` the
SCIP settings.

## Requirements

- R 4.4 with the CRAN packages `gmp`, `Rcpp`, `jsonlite` and `testthat`.
- For the compiled kernels: a C++17 compiler, GMP and cddlib (with GMP rationals). Their prefixes are read from
  `ENUM_GMP_PREFIX` and `ENUM_CDD_PREFIX` (defaults: the Homebrew prefixes `/opt/homebrew` and
  `/opt/homebrew/opt/cddlib`). The kernels are built on first use into `cpp/build/`.
- Python 3.11 with the packages in `requirements.txt` (PySCIPOpt ships SCIP 10.0). Run Python with `-I`.
- Parallel stages use `parallel::mclapply` (Unix only); the argument of `validation.R` is the number of cores.

## Layout

| path | content |
|---|---|
| `R/` | base-R implementation: exact enumeration for the four-dimensional marker model (`exact_q.R` with `probabilities.R`, `exact.R`, `bounds.R`, `ond.R`, `solver.R`), exact polytope routines (`polytope.R`), enumeration for general polytopes (`enum_general.R`, `enum_models.R`), the wrapper of the compiled kernels (`enum_general_cpp.R`) and the certified implementation on T(X) (`exact_T.R`); `R/reference/exact_q_deg10.R` is an independent implementation through the polynomial of degree ten, used by two comparison scripts |
| `cpp/enum_kernels.cpp` | compiled kernels (Rcpp, C++17; GMP and cddlib) |
| `experiments/` | the experiments of the article: protocol, scripts, configuration, instances, raw results, examples, validation suite, tables and figures |
| `scripts/` | the checks of Appendix A and supporting checks of the implementations |
| `tests/` | unit tests: `Rscript tests/run_tests.R` |
| `results/` | frozen inputs of the supporting checks (below); scripts in `scripts/` write their outputs here |

## Inputs of the supporting checks

`results/` holds frozen inputs of exploratory studies from which application examples were taken; `scripts/` holds the
corresponding scripts. They are not needed to reproduce the article.

## Notes

- SCIP values depend on its version and tolerances; the paper compares them with the certified enclosures and
  reports the differences.
- Wall-clock times depend on the machine and on other load; the protocol of the timed run is in
  `experiments/PROTOCOL_TIMED_RUN.md` and Appendix C.5.

## License

MIT License (`LICENSE`). The compiled kernels link at build time against GMP (LGPL) and cddlib (GPL-2.0-or-later),
which are not distributed here; a binary built with cddlib is subject to the GPL.
