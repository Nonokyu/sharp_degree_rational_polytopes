# calibrate.R -- sentinel baseline of one core: the sentinel of worker.R, after the same warm-up, 9 times;
# prints the median. Run on all timed cores at once (calibrate.py), so that the baseline is measured under the same
# number of busy workers as in the timed run.
Sys.setenv(DPB_INST = Sys.getenv("DPB_INST", "experiments/instances"))
source("experiments/scripts/common.R"); source("experiments/scripts/tasks.R"); enum_cpp_load(); L <- load_instances()
run2 <- function(o, method) run_method_once(o, if (method == "PRE-X") "PRE-X0" else method)
w <- L[["B1_OS2_01"]]; for (m in c("ENUM-X", "ENUM-LP", "ENUM-LEX", "CERT", "PRE-X", "PRE-T")) invisible(run2(w, m))
s <- vapply(1:9, function(i) stats::median(vapply(1:3, function(k) run2(L[["B1_OS2_02"]], "CERT")$total + run2(L[["B1_FP2_01"]], "ENUM-X")$total, 0)), 0)
cat(sprintf("core %s: sentinel median %.4f, all %s\n", Sys.getenv("CORE"), median(s), paste(sprintf("%.4f", s), collapse = " ")))
