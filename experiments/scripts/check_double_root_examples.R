# check_double_root_examples.R -- the double-root mechanism of scripts/check_enum_general_double_root.R on the
# application examples EX1-EX5 (experiments/results/examples/examples.rds). Compares the floating-point enumeration of
# R/enum_general.R (real parts of all roots of L, L', D, E; N_e, N_e') with a direct version that keeps only the
# numerically real roots of L and N_e (|Im z| <= 1e-7 |z|), against the certified values of CERT.
# Usage: Rscript experiments/scripts/check_double_root_examples.R   (output: experiments/results/examples/double_root.csv)
suppressMessages(library(gmp))
source("R/probabilities.R"); source("R/exact_q.R"); source("R/polytope.R"); source("R/enum_general.R"); source("R/enum_models.R")
src <- deparse(gen_candidates, width.cutoff = 500L)
k1 <- grep("gp_real_roots(gp_der(L)), gp_real_roots(D), gp_real_roots(E)", src, fixed = TRUE)
k2 <- grep("c(gp_real_roots(Ne), gp_real_roots(gp_der(Ne)))", src, fixed = TRUE)
stopifnot(length(k1) == 1, length(k2) == 1)
src[k1] <- sub("c(gp_real_roots(L), gp_real_roots(gp_der(L)), gp_real_roots(D), gp_real_roots(E))", "gp_real_roots(L)", src[k1], fixed = TRUE)
src[k2] <- sub("c(gp_real_roots(Ne), gp_real_roots(gp_der(Ne)))", "gp_real_roots(Ne)", src[k2], fixed = TRUE)
gen_candidates_full <- gen_candidates; gen_candidates_roots_only <- eval(parse(text = src))
gp_real_roots_full <- gp_real_roots
gp_real_roots_direct <- function(p) {
  p0 <- gp_trim(p, 0); if (length(p0) <= 1) return(numeric(0))
  z <- polyroot(p0); re <- Re(z)[abs(Im(z)) <= 1e-7 * abs(z)]; dp <- gp_der(p0)
  vapply(re, function(x) { for (k in 1:3) { d <- gp_val(dp, x); if (is.finite(d) && d != 0) x <- x - gp_val(p0, x) / d }; x }, 0)
}
ref <- read.csv("experiments/tables/table_examples.csv", stringsAsFactors = FALSE)
# rebuild the problems exactly as experiments/scripts/examples.R does
src_ex <- readLines("experiments/scripts/examples.R"); i0 <- grep("^s4 <- function", src_ex); i1 <- grep("^one <- function", src_ex) - 1
suppressMessages({ source("experiments/scripts/common.R"); source("experiments/scripts/tasks.R") })
eval(parse(text = src_ex[i0:i1]))
rows <- lapply(names(EX), function(nm) { pr <- EX[[nm]]$pr
  gen_candidates <<- gen_candidates_full; gp_real_roots <<- gp_real_roots_full; A <- gen_bounds(pr, "faces")
  gen_candidates <<- gen_candidates_roots_only; gp_real_roots <<- gp_real_roots_direct; B <- gen_bounds(pr, "faces")
  gen_candidates <<- gen_candidates_full; gp_real_roots <<- gp_real_roots_full
  r <- ref[ref$id == nm, ]; rd <- r$rd[1]; lo <- r$value[r$end == "lower"]; up <- r$value[r$end == "upper"]
  data.frame(id = nm, status = A$status, full_lower = A$lower - lo, full_upper = A$upper - up,
             direct_lower = B$lower - lo, direct_upper = B$upper - up) })
M <- do.call(rbind, rows); print(M, digits = 3)
write.csv(M, "experiments/results/examples/double_root.csv", row.names = FALSE)
