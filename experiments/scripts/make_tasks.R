# make_tasks.R -- task list of the timed run (experiments/PROTOCOL.md), experiments/config/tasks.jsonl, and its split over the
# timed workers, experiments/config/tasks_c<core>.jsonl.
#   block = one instance with all its methods back to back, in a random order drawn per block;
#   round = all 200 instances, blocks in a random order drawn per round; rounds 1-5 (default tolerances);
#   round 6 = the tightened tolerances (SCIP-X, SCIP-T only; accuracy, times not used).
#   Round 1: ENUM-X, ENUM-LP, ENUM-LEX, CERT, PRE-X, SCIP-X, PRE-T, SCIP-T; rounds 2-5 without ENUM-LEX.
#   ENUM-X is not run on B2 with N >= 16 (n_X = 2^17, 2^33).
#   Limits: R methods 360 s per instance (the controller kills the task at 360 s); SCIP 180 s per endpoint (killed at
#   420 s: two endpoints, model construction, margin). A method over the limit in round 1 is not run in rounds 2-5.
#   Repetition within a task ("rule": "blocked"): 3 runs if the first takes less than 1 s, else 1.
# Split: instances assigned to the cores stratified by condition (B1 family; B2 (n_T, N)), seed 20261216; all rounds
# of an instance on one core. Seeds: 20261215 (orders).
# Usage (project root): Rscript experiments/scripts/make_tasks.R [cores, comma-separated; default 47,44,41,38]
# Output directory: EXP2_TASKDIR (default experiments/config; the pilot of PROTOCOL_TIMED_RUN uses experiments/pilot/config with
# DPB_INST=experiments/pilot/instances).
Sys.setenv(DPB_INST = Sys.getenv("DPB_INST", "experiments/instances"))
source("experiments/scripts/common.R")
a <- commandArgs(TRUE); cores <- as.integer(strsplit(if (length(a)) a[1] else "47,44,41,38", ",")[[1]])
man <- read.csv(file.path(INST_DIR, "manifest.csv"), stringsAsFactors = FALSE)
stopifnot(all(man$status == "ok"))
M1 <- c("ENUM-X", "ENUM-LP", "ENUM-LEX", "CERT", "PRE-X", "SCIP-X", "PRE-T", "SCIP-T"); Mr <- setdiff(M1, "ENUM-LEX")
set.seed(20261215)
rows <- list()
for (r in 1:6) for (j in sample.int(nrow(man))) { x <- man[j, ]
  m <- if (r == 1L) M1 else if (r <= 5L) Mr else c("SCIP-X", "SCIP-T")
  if (x$bench == "B2" && x$N >= 16) m <- setdiff(m, "ENUM-X")
  m <- m[sample.int(length(m))]; scip <- grepl("^SCIP", m)
  rows[[length(rows) + 1]] <- data.frame(round = r, block = sprintf("r%d_%s", r, x$id), pos = seq_along(m), id = x$id, method = m,
    tol = ifelse(scip, if (r == 6L) "tight" else "default", NA), limit = ifelse(scip, 180, NA), rule = "blocked", timeout = ifelse(scip, 420, 360)) }
tk <- do.call(rbind, rows); tk$task_id <- sprintf("t%05d", seq_len(nrow(tk)))
js <- function(d) vapply(seq_len(nrow(d)), function(i) as.character(jsonlite::toJSON(as.list(d[i, , drop = FALSE]), auto_unbox = TRUE, na = "null")), "")
TD <- Sys.getenv("EXP2_TASKDIR", "experiments/config"); dir.create(TD, showWarnings = FALSE)
lines <- js(tk[, c("task_id", "round", "block", "pos", "id", "method", "tol", "limit", "rule", "timeout")])
writeLines(lines, file.path(TD, "tasks.jsonl"))
cat(sprintf("%d tasks in %d blocks\n", nrow(tk), length(unique(tk$block)))); print(table(tk$method, tk$round))
# split
g <- ifelse(man$bench == "B1", man$family, sprintf("B2_nT%s_N%d", man$nT, man$N)); names(g) <- man$id
set.seed(20261216); part <- setNames(integer(nrow(man)), man$id)
for (gg in unique(g)) { k <- man$id[g == gg]; k <- k[sample.int(length(k))]; part[k] <- rep_len(sample.int(length(cores)), length(k)) }
for (j in seq_along(cores)) writeLines(lines[part[tk$id] == j], file.path(TD, sprintf("tasks_c%d.jsonl", cores[j])))
for (j in seq_along(cores)) cat(sprintf("core %d: %d instances, %d tasks\n", cores[j], sum(part == j), sum(part[tk$id] == j)))
print(table(g, core = cores[part]))
