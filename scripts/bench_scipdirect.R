# bench_scipdirect.R
# Extra comparator for the frozen 276-instance benchmark: SCIP on the DIRECT joint-mass formulation
# (scripts/proj_scip.py with l == h == p, plus the per-z pi box) instead of the autobounds response-type encoding.
# Usage: Rscript scripts/bench_scipdirect.R make  -> results/benchmark/scipdirect_tasks.csv
#        python -I scripts/proj_scip.py results/benchmark/scipdirect_tasks.csv results/benchmark/scipdirect_s{k}.csv --maxtime 60 --shard k/10
#        Rscript scripts/bench_scipdirect.R eval
source("R/probabilities.R")
I <- read.csv("results/benchmark/instances.csv"); E <- read.csv("results/benchmark/exq.csv")
v4 <- function(x, p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
cn <- as.vector(t(outer(Z_LABELS, 0:1, paste0)))
if (commandArgs(TRUE)[1] == "make") {
  rows <- lapply(seq_len(nrow(I)), function(k) { x <- I[k, ]; n <- v4(x, "n"); r <- v4(x, "r")
    p <- c(rbind(n * (1 - r), n * r))
    data.frame(task = x$key, LY = x$LY, LA = x$LA, pairs = x$pairs, e = x$e,
               setNames(as.list(p), paste0("l_", cn)), setNames(as.list(p), paste0("h_", cn)),
               setNames(as.list(v4(x, "plo")), paste0("plo_", Z_LABELS)), setNames(as.list(v4(x, "phi")), paste0("phi_", Z_LABELS)),
               check.names = FALSE) })
  write.csv(do.call(rbind, rows), "results/benchmark/scipdirect_tasks.csv", row.names = FALSE)
} else {
  O <- do.call(rbind, lapply(Sys.glob("results/benchmark/scipdirect_s*.csv"), read.csv)); names(O)[1] <- "key"
  M <- merge(O, E[, c("key", "status", "lower", "upper", "secs")], by = "key")
  ok <- M$status == "ok"
  cat(sprintf("instances %d (EXQ ok %d, empty %d)\n", nrow(M), sum(ok), sum(!ok)))
  cat("SCIP statuses on EXQ-empty instances:", paste(unique(c(M$lower_status[!ok], M$upper_status[!ok])), collapse = ", "), "\n")
  Mo <- M[ok, ]
  opt <- Mo$lower_status == "optimal" & Mo$upper_status == "optimal"
  cat(sprintf("both ends 'optimal' within 60 s: %d / %d\n", sum(opt), nrow(Mo)))
  tt <- Mo$lower_secs + Mo$upper_secs
  cat(sprintf("SCIP-direct time (both ends): median %.2f s, max %.1f s; EXQ median %.1f s, max %.1f s\n", median(tt), max(tt), median(Mo$secs), max(Mo$secs)))
  err <- pmax(abs(Mo$lower_primal - Mo$lower), abs(Mo$upper_primal - Mo$upper))
  cat(sprintf("|SCIP primal - EXQ|: median %.1e, max %.1e; > 1e-6 in %d\n", median(err), max(err), sum(err > 1e-6)))
  inside <- Mo$lower_dual > Mo$lower + 1e-9 | Mo$upper_dual < Mo$upper - 1e-9
  cat(sprintf("dual bound strictly inside the exact set (> 1e-9): %d; max %.1e\n", sum(inside),
              max(c(Mo$lower_dual - Mo$lower, Mo$upper - Mo$upper_dual))))
  ex <- pmax(Mo$lower - Mo$lower_dual, Mo$upper_dual - Mo$upper)
  cat(sprintf("dual excess over truth: median %.1e, max %.1e\n", median(ex), max(ex)))
  sg <- (Mo$lower > 0 | Mo$upper < 0); sgd <- (Mo$lower_dual > 0 | Mo$upper_dual < 0)
  cat(sprintf("sign: EXQ excludes 0 in %d; SCIP-direct dual excludes 0 in %d; disagreements %d\n", sum(sg), sum(sgd), sum(sg != sgd)))
  write.csv(M, "results/benchmark/scipdirect_summary.csv", row.names = FALSE)
}
