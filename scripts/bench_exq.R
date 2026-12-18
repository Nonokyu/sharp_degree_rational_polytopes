# bench_exq.R
# Benchmark, step 1: exact enumeration (R/exact_q.R) on the frozen instances. Gives the ground truth and the
# per-instance time T_exq; the autobounds budget is max(60 s, 2 T_exq).
# Each instance runs single-threaded (instances in parallel, 6 workers). Timing is wall time of exact_bounds only.
# Usage: Rscript scripts/bench_exq.R [key1,key2,...]   (writes results/benchmark/exq.csv, or exq_smoke.csv with keys)
# The environment variable EXQ_OUT overrides the output file. results/benchmark/exq.csv is the run of 2026-12-08
# with the earlier implementation (R/reference/exact_q_deg10.R); its column "budget" fixed the autobounds budgets and must not be overwritten.
# The rerun with the degree-six eliminant is results/benchmark/exq_L.csv:
#   EXQ_OUT=results/benchmark/exq_L.csv Rscript scripts/bench_exq.R
source("R/probabilities.R"); source("R/bounds.R"); source("R/ond.R"); source("R/solver.R"); source("R/exact.R"); source("R/exact_q.R")
I <- read.csv("results/benchmark/instances.csv", stringsAsFactors = FALSE)
a <- commandArgs(TRUE); smoke <- length(a) > 0
if (smoke) I <- I[I$key %in% strsplit(a[1], ",")[[1]], ]
v4 <- function(x, p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
run <- function(k) {
  x <- I[k, ]; t0 <- Sys.time()
  q <- tryCatch(exact_bounds(v4(x, "n"), v4(x, "r"), v4(x, "plo"), v4(x, "phi"), x$LY, x$LA, x$pairs, x$e),
                error = function(err) list(status = paste("error:", conditionMessage(err))))
  secs <- as.numeric(Sys.time() - t0, units = "secs")
  ok <- q$status == "ok"
  data.frame(key = x$key, family = x$family, status = q$status,
             lower = if (ok) q$lower else NA, upper = if (ok) q$upper else NA,
             width = if (ok) max(q$lower_width, q$upper_width) else NA,
             lower_attained = if (ok) q$lower_attained else NA, upper_attained = if (ok) q$upper_attained else NA,
             secs = round(secs, 3), budget = max(60, ceiling(2 * secs)))
}
res <- do.call(rbind, parallel::mclapply(seq_len(nrow(I)), run, mc.cores = 6, mc.preschedule = FALSE))
f <- if (smoke) "results/benchmark/exq_smoke.csv" else "results/benchmark/exq.csv"
if (nzchar(Sys.getenv("EXQ_OUT"))) f <- Sys.getenv("EXQ_OUT")
if (!smoke && f == "results/benchmark/exq.csv" && file.exists(f)) stop("results/benchmark/exq.csv exists (frozen run); set EXQ_OUT")
write.csv(res, f, row.names = FALSE)
cat(sprintf("exq: %d instances; status: %s; secs median %.1f, max %.1f; budgets > 60 s: %d\n", nrow(res),
            paste(names(table(res$status)), table(res$status), collapse = ", "), median(res$secs), max(res$secs), sum(res$budget > 60)))
cat(sprintf("R %s, gmp %s\n", R.version.string, packageVersion("gmp")))
