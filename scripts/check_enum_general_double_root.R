# check_enum_general_double_root.R
# Diagnostic for the double roots of the eliminant L. At a common root of D and E (always when E == 0) L has a
# double root, which polyroot returns with about half of the digits, often as a complex pair. R/enum_general.R
# therefore (a) tries the real part of every computed root, without a test for realness, and (b) adds the roots of
# L', D and E (and of N_e' on edges). This script reruns the comparison with the certified end points of the marker
# model (276 frozen instances, results/benchmark/exq_L.csv) with a direct implementation of the candidate list:
# the roots of L and N_e only, a root being kept if |Im z| <= 1e-7 |z|, refined by Newton's method. It reports
# where the two versions differ.
# Usage: Rscript scripts/check_enum_general_double_root.R      (output: results/enum_general_double_root.csv)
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
I <- read.csv("results/benchmark/instances.csv", stringsAsFactors = FALSE); E <- read.csv("results/benchmark/exq_L.csv")
v4 <- function(x, p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
rb <- do.call(rbind, lapply(seq_len(nrow(I)), function(k) { x <- I[k, ]
  pr <- marker_problem(v4(x, "n"), v4(x, "r"), v4(x, "plo"), v4(x, "phi"), x$LY, x$LA, x$pairs, x$e); if (is.null(pr)) return(NULL)
  gen_candidates <<- gen_candidates_full; gp_real_roots <<- gp_real_roots_full; A <- gen_bounds(pr, "faces"); if (A$status != "ok") return(NULL)
  gen_candidates <<- gen_candidates_roots_only; gp_real_roots <<- gp_real_roots_direct; B <- gen_bounds(pr, "faces"); rd <- as.double(pr$rd)
  data.frame(key = x$key, family = x$family, lower = A$lower + rd, upper = A$upper + rd, lower_type = A$lower_type, upper_type = A$upper_type,
             lower_roots_only = B$lower + rd, upper_roots_only = B$upper + rd)
}))
gen_candidates <- gen_candidates_full; gp_real_roots <- gp_real_roots_full
M <- merge(rb, E[, c("key", "lower", "upper")], by = "key", suffixes = c("", "_exq"))
write.csv(M, "results/enum_general_double_root.csv", row.names = FALSE)
dl <- M$lower_roots_only - M$lower_exq; du <- M$upper_exq - M$upper_roots_only        # > 0: an optimum was missed
bad <- pmax(dl, du) > 1e-9
cat(sprintf("instances %d | R/enum_general.R (real parts of all roots of L, L', D, E; N_e, N_e'): max |general - certified| %.1e\n", nrow(M), max(abs(c(M$lower - M$lower_exq, M$upper - M$upper_exq)))))
cat(sprintf("direct version (numerically real roots of L and N_e only): max |general - certified| %.1e; shortfall above 1e-9 in %d instances (%d end points); largest shortfall %.2e; values beyond the certified end points by at most %.1e\n",
    max(abs(c(dl, du))), sum(bad), sum(dl > 1e-9) + sum(du > 1e-9), max(dl, du), max(0, -dl, -du)))
cat("families of the affected instances: "); print(table(M$family[bad]))
cat("type of the affected end points in the full version: "); print(table(c(M$lower_type[dl > 1e-9], M$upper_type[du > 1e-9])))
cat("R", R.version.string, "\n")
