# worker.R -- persistent R worker of the timed runs, started and supervised by experiments/scripts/control.py (pinned
# to one core, killed on interference or at the time limit, restarted). Reads one JSON task per line from stdin and
# writes one line "RESULT {...}" per task. A warm-up (all methods on one small instance) precedes "READY".
#   task: {"task_id", "id", "method", "rule"} with method in ENUM-X, ENUM-LP, ENUM-LEX, CERT, PRE-X, PRE-T, or SENTINEL
#   PRE-X  the input of SCIP-X: kappa0 without T(X) (B1: Proposition 1; B2: ranges of s_a, d_a over X) and the exact
#          box of X (scip_prep0 in experiments/scripts/tasks.R, internal name PRE-X0 there)
#   PRE-T  the input of SCIP-T: T(X), its H-representation and box, kappa (scip_prep, target "T")
#   Each PRE task checks that it reproduced the stored SCIP input exactly (field matches_instance).
# SENTINEL: CERT on B1_OS2_02 and ENUM-X on B1_FP2_01 (one run each), repeated three times; the median of the sum
# is compared by the controller with the fixed baseline of the core.
Sys.setenv(DPB_INST = Sys.getenv("DPB_INST", "experiments/instances"))
source("experiments/scripts/common.R"); source("experiments/scripts/tasks.R")
enum_cpp_load()
L <- load_instances()
run2 <- function(o, method) run_method_once(o, if (method == "PRE-X") "PRE-X0" else method)
timed_task <- function(o, method, rule) { r <- run_method_timed(o, if (method == "PRE-X") "PRE-X0" else method, rule); r }
# Warm-up and sentinel always use the benchmark instances B1_OS2_01, B1_OS2_02, B1_FP2_01: from DPB_SENTINEL_INST if set
# (the pilot of PROTOCOL_TIMED_RUN runs other instances, DPB_INST=experiments/pilot/instances), else from DPB_INST.
SI <- Sys.getenv("DPB_SENTINEL_INST", "")
S <- if (nzchar(SI)) { s <- readRDS(file.path(SI, "set_B1.rds")); names(s) <- vapply(s, `[[`, "", "id"); s } else L
w <- S[["B1_OS2_01"]]; for (m in c("ENUM-X", "ENUM-LP", "ENUM-LEX", "CERT", "PRE-X", "PRE-T")) invisible(run2(w, m))
sentinel <- function() {
  tt <- vapply(1:3, function(k) run2(S[["B1_OS2_02"]], "CERT")$total + run2(S[["B1_FP2_01"]], "ENUM-X")$total, 0)
  list(status = "ok", sentinel = stats::median(tt), sentinel_all = tt)
}
cat("READY\n"); flush(stdout())
con <- file("stdin"); open(con)
repeat {
  line <- readLines(con, n = 1); if (!length(line)) break
  t <- jsonlite::fromJSON(line)
  if (identical(t$cmd, "quit")) break
  r <- tryCatch(if (identical(t$method, "SENTINEL")) sentinel() else timed_task(L[[t$id]], t$method, if (is.null(t$rule)) "blocked" else t$rule),
                error = function(e) list(status = paste("error:", conditionMessage(e))))
  r$task_id <- t$task_id; r$id <- t$id; r$method <- t$method
  cat("RESULT ", jsonlite::toJSON(r, auto_unbox = TRUE, digits = NA, null = "null", na = "null"), "\n", sep = ""); flush(stdout())
}
