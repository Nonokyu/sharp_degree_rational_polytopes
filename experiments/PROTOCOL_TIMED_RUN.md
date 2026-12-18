# Protocol of the timed run

Fixed before the pilot of this protocol; the values left open below (tolerance, baselines) are fixed after the pilot
and before the main run, by the rules stated here, and are not changed once the main run has started. Everything not
mentioned here is as in `PROTOCOL.md` (instances, generators, methods, formulations, inputs, seeds, limits); the
timing rules here replace those of `PROTOCOL.md`.

## What is timed
- Timed: ENUM-X, ENUM-LP, ENUM-LEX (round 1 only), CERT, PRE-X + SCIP-X, PRE-T + SCIP-T, rounds 1-5 (default
  SCIP tolerances), and round 6 (SCIP-X and SCIP-T with both tolerances 1e-9; accuracy only, times not used).
- Not timed (deterministic): application examples EX1-EX5, certified ablation, degree checks, validation suite.
- Task list `experiments/config/tasks.jsonl` and its split `tasks_c<core>.jsonl` (blocks, random orders within
  blocks and rounds, seed 20261215); instances with hashes in `experiments/SHA256SUMS`.
- Outputs: pilot `experiments/results/pilot/`, main run `experiments/results/timed/`.

## Workers
- Cores 47, 44, 41, 38 of one shared Linux server, one controller (`experiments/scripts/control.py --blocked`) per core; one worker process
  per method family per core (R, Python/SCIP), single thread, pinned (taskset), OMP/BLAS/MKL 1.
- Dynamic number of active workers (`--worker-rule 4:8`): with L the mean number of busy cores of other users over
  the last 60 s (processes of this run excluded), a core may start a block only if the number n of cores of this run
  in a window, itself included, satisfies n <= W_target = min{4, max(0, floor(8 - L))}. The rule is checked before
  every block; a running block is always completed; a core that may not start a block closes its window (closing
  sentinel) and waits.
- Blocks not yet claimed may be taken over by a core without pending blocks (`--steal-peers 47,44,41,38`), whole
  blocks only; the result carries the core that ran it.
- No adjustment of workers based on the times or results of any method.

## Blocks
- Block = one instance, one round, all its methods, back to back in the stored random order, on one core. SCIP
  preprocessing (PRE-X, PRE-T) and SCIP are in the same block. A block that fails a quality criterion is discarded and
  rerun as a whole; no method is rerun alone.
- Interference: if other users exceed 8 busy cores (3-s mean) during a block, the block is discarded and rerun.
- Round-1 limits: a method over the limit in round 1 is not run in rounds 2-5 on that instance ("skipped_r1_limit").

## Sentinel
- Computation: the fixed reference computation of `worker.R` (unchanged), run at window opening, every 30 minutes
  between blocks, and at window closing. Results are kept only between two accepted sentinels; otherwise the blocks
  since the last accepted sentinel are requeued.
- Baseline: per core, the median of 9 sentinel runs measured in the pilot phase B (below), with the four cores
  running at once. If the pilot shows that the sentinel depends on the number n of active cores of this run by more
  than 2 % (difference of the medians for n = 1 and n = 4 on the same core), baselines per n are used instead
  (median of 9 runs at each n).
- Tolerance: two-sided 5 % (|ratio - 1| <= 0.05) is the first choice. If in pilot phase A fewer than 95 % of the
  sentinels lie within +-5 % of the baseline, the tolerance is the smallest of 7.5 % and 10 % for which at least 95 %
  do; if neither, 10 %. Two-sided in every case.

## Pilot (experiments/results/pilot/, not reported as results)
- Phase A (about 90 minutes): the 34 pilot instances (`experiments/pilot/instances`, seeds of the pilot, not the
  benchmark), the same controller and worker rule, sentinels every 10 minutes, baselines provisional (phase B).
- Phase B: baselines measured as above (9 runs per core with all four cores busy, and at n = 1 on each core).
- The pilot decides only the tolerance and the baselines by the rules above; no condition is chosen by method speed.

## Records (every result line)
Core, round, block, `block_started`, `ended`, `workers_block_start` (n), `ext_load_block_start` (L), sentinel ratio
of the window, maximum of other users' load during the task, number of discarded attempts of the block. Windows
(`windows.jsonl`): opening, checks and closing sentinels with ratios and reasons (done, load, interference,
sentinel). Controller log: rejections, discards, requeues, transfers of blocks.

## Aggregation (`experiments/scripts/summarize.R` with `TIMED_RESULTS=experiments/results/timed`)
- Times: per instance and method the median over the five rounds (times over the limit counted as 360 s and
  marked); per condition the median and IQR over the instances.
- Ratios: within blocks, R_ir = T_A / T_B (same instance and round; SCIP end to end = PRE + SCIP of that block);
  R_i = median over rounds; per condition the median over instances. An instance with a time over the limit in any
  round gives only a bound and is reported separately.
- End to end over the limit if either SCIP endpoint stops at its limit, or PRE + SCIP exceeds 360 s. Counted
  separately: not run (ENUM-X on B2a, N = 16, 32), limit, solver error, discarded for environment reasons.
