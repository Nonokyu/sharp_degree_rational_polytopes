# check_exact_q_L.R
# Regression of the exact implementation after the switch to the degree-six eliminant L.
# Reference: the earlier version of R/exact_q.R, R/reference/exact_q_deg10.R (two-faces through the degree-ten
# polynomial R = -t phi_0 (t-1)^2 L; attained flag by comparison of enclosures), read into a separate environment.
# Instances:
#   bench  the 276 frozen benchmark instances (results/benchmark/instances.csv; five families);
#   wide   ids 5001..5300 of the "wide" family of scripts/check_exact_q.R (two-face optima are frequent there).
# Per end point, in exact rational arithmetic:
#   the two enclosures intersect (both enclose the same real number if both implementations are right);
#   the attained flags agree; the candidate types at the optimum agree.
# Also recorded: wall time of both versions, numbers of candidates, the degrees of L, the flag method.
# Usage: Rscript scripts/check_exact_q_L.R [bench|wide] [N]   (writes results/exact_q_L_<set>.csv)
REF <- "R/reference/exact_q_deg10.R"   # the earlier version of R/exact_q.R
source("R/probabilities.R"); source("R/exact_q.R")
old <- new.env(); sys.source("R/probabilities.R", envir = old)
eval(parse(file = REF), envir = old)
a <- commandArgs(TRUE); set <- if (length(a)) a[1] else "bench"; N <- if (length(a) >= 2) as.integer(a[2]) else Inf
if (set == "bench") {
  I <- read.csv("results/benchmark/instances.csv", stringsAsFactors = FALSE)
  v4 <- function(x, p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
  inst <- lapply(seq_len(min(N, nrow(I))), function(k) { x <- I[k, ]
    list(key = x$key, n = v4(x, "n"), r = v4(x, "r"), plo = v4(x, "plo"), phi = v4(x, "phi"), LY = x$LY, LA = x$LA, pairs = x$pairs, e = x$e) })
} else if (set == "wide") {
  gen <- function(id) {                 # identical to scripts/check_exact_q.R, family "wide"
    set.seed(1000 + id)
    n <- setNames(prop.table(rgamma(4, runif(1, 0.7, 4))), Z_LABELS)
    r <- setNames(runif(4, 0.05, 0.8), Z_LABELS)
    plo <- r; phi <- setNames(rep(1, 4), Z_LABELS)
    if (id %% 3 == 1) plo <- pmin(1, r + runif(4, 0, 0.15))
    if (id %% 3 == 2) { plo <- pmin(1, r + runif(4, 0, 0.1)); phi <- pmin(1, plo + runif(4, 0.05, 0.6)) }
    r <- setNames(runif(4, 0.01, 0.3), Z_LABELS); plo <- r
    phi <- setNames(1 - 10^runif(4, -4, -1), Z_LABELS)
    list(n = n, r = r, plo = plo, phi = phi, LY = Inf, LA = Inf, pairs = "same_y", e = sample(c(0.001, 0.01, 0.03), 1))
  }
  ids <- 5000 + seq_len(min(N, 300)); inst <- lapply(ids, function(id) c(list(key = paste0("wide_", id)), gen(id)))
} else stop("unknown set")
tm <- function(f) { t0 <- Sys.time(); x <- tryCatch(f(), error = function(err) list(status = paste("error:", conditionMessage(err))))
  list(x = x, secs = as.numeric(Sys.time() - t0, units = "secs")) }
meet <- function(u, v) max(u[1], v[1]) <= min(u[2], v[2])
ty <- function(x) paste(sort(x), collapse = "+")
run <- function(g) {
  o <- tm(function() old$exact_bounds(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e))
  w <- tm(function() exact_bounds(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e))
  x <- o$x; y <- w$x; d <- data.frame(key = g$key, status_old = x$status, status_new = y$status, secs_old = round(o$secs, 3), secs_new = round(w$secs, 3))
  if (x$status != "ok" || y$status != "ok") return(cbind(d, lower_meet = NA, upper_meet = NA, flags_equal = NA, types_equal = NA,
    lower = NA, upper = NA, width_new = NA, lower_type = NA, upper_type = NA, lower_attained = NA, upper_attained = NA,
    one_in_F = NA, lower_method = NA, upper_method = NA, cand_old = NA, cand_new = NA, faces = NA, faces_S = NA, faces_phi_zero = NA,
    faces_L_zero = NA, t(setNames(rep(NA, 7), paste0("deg", 0:6)))))
  cbind(d, lower_meet = meet(x$lower_enclosure, y$lower_enclosure), upper_meet = meet(x$upper_enclosure, y$upper_enclosure),
    flags_equal = x$lower_attained == y$lower_attained && x$upper_attained == y$upper_attained,
    types_equal = ty(x$lower_type) == ty(y$lower_type) && ty(x$upper_type) == ty(y$upper_type),
    lower = y$lower, upper = y$upper, width_new = max(y$lower_width, y$upper_width),
    lower_type = ty(y$lower_type), upper_type = ty(y$upper_type), lower_attained = y$lower_attained, upper_attained = y$upper_attained,
    one_in_F = y$one_in_F, lower_method = y$lower_flag_method, upper_method = y$upper_flag_method,
    cand_old = x$counts[["candidates"]], cand_new = y$counts[["candidates"]], faces = y$counts[["faces"]],
    faces_S = y$counts[["faces_S_injective"]], faces_phi_zero = y$counts[["faces_phi_zero"]], faces_L_zero = y$counts[["faces_L_zero"]],
    t(y$deg_L))
}
res <- do.call(rbind, parallel::mclapply(inst, run, mc.cores = 6, mc.preschedule = FALSE))
write.csv(res, sprintf("results/exact_q_L_%s.csv", set), row.names = FALSE)
ok <- res[res$status_new == "ok" & res$status_old == "ok", ]
cat(sprintf("%s: instances %d; status agrees %d; both ok %d\n", set, nrow(res), sum(res$status_old == res$status_new), nrow(ok)))
cat(sprintf("enclosures intersect: lower %d, upper %d of %d; flags equal %d; types equal %d\n", sum(ok$lower_meet), sum(ok$upper_meet),
            nrow(ok), sum(ok$flags_equal), sum(ok$types_equal)))
cat(sprintf("max enclosure width (new) %.1e; pi == 1 in F: %d instances; end points not attained: %d; flag by exact sign: %d end points\n",
            max(ok$width_new), sum(ok$one_in_F), sum(!ok$lower_attained) + sum(!ok$upper_attained),
            sum(ok$lower_method == "exact_sign") + sum(ok$upper_method == "exact_sign")))
cat(sprintf("candidates: old total %d, new total %d\n", sum(ok$cand_old), sum(ok$cand_new)))
cat(sprintf("two-faces %d; S injective %d; phi_1 or phi_0 == 0: %d; L == 0: %d; degree of L (0..6): %s\n", sum(ok$faces), sum(ok$faces_S),
            sum(ok$faces_phi_zero), sum(ok$faces_L_zero), paste(colSums(ok[paste0("deg", 0:6)]), collapse = " ")))
cat(sprintf("time per instance: old median %.2f s, max %.2f s; new median %.2f s, max %.2f s (6 workers; contention not controlled)\n",
            median(ok$secs_old), max(ok$secs_old), median(ok$secs_new), max(ok$secs_new)))
cat("types at the optimum (new):\n"); print(table(c(ok$lower_type, ok$upper_type)))
if (any(res$status_old != res$status_new)) print(res[res$status_old != res$status_new, 1:5])
bad <- ok[!(ok$lower_meet & ok$upper_meet & ok$flags_equal), ]; if (nrow(bad)) print(bad, digits = 12)
if (any(!ok$types_equal)) { cat("type differences:\n"); print(ok[!ok$types_equal, c("key", "lower_type", "upper_type")]) }
cat(sprintf("R %s, gmp %s, reference %s\n", R.version.string, packageVersion("gmp"), REF))
