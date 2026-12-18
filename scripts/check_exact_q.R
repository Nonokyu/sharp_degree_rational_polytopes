# check_exact_q.R
# Cross-check of the exact-rational enumeration against
#   (a) the stored certified BnB enclosures and the floating-point enum_bounds values in
#       results/exact_vs_bnb.csv (default family, ids 1..300) and results/exact_vs_bnb_wide.csv (ids 5001..5300);
#   (b) Example 2 (results/certified_example2.csv, 36 rows; inputs from results/example2_inputs.csv).
# Instances are regenerated with the same generator and seeds as scripts/check_exact_vs_bnb.R.
# Pass criteria (floating-point BnB values are trusted to 1e-9):
#   sound:    exact lower >= BnB lower_outer - 1e-9 and exact upper <= BnB upper_outer + 1e-9
#   complete: exact lower <= BnB lower (attained) + 1e-12 and exact upper >= BnB upper - 1e-12
# Usage: Rscript scripts/check_exact_q.R [default|wide|example2|degenerate] [N]   (writes results/exact_q_<family>.csv)
source("R/probabilities.R"); source("R/bounds.R"); source("R/ond.R"); source("R/solver.R"); source("R/exact.R"); source("R/exact_q.R")
a <- commandArgs(TRUE); family <- if (length(a)) a[1] else "default"; N <- if (length(a) >= 2) as.integer(a[2]) else 300
gen <- function(id) {                 # identical to scripts/check_exact_vs_bnb.R
  set.seed(1000 + id)
  n <- setNames(prop.table(rgamma(4, runif(1, 0.7, 4))), Z_LABELS)
  r <- setNames(runif(4, 0.05, 0.8), Z_LABELS)
  plo <- r; phi <- setNames(rep(1, 4), Z_LABELS)
  if (id %% 3 == 1) plo <- pmin(1, r + runif(4, 0, 0.15))
  if (id %% 3 == 2) { plo <- pmin(1, r + runif(4, 0, 0.1)); phi <- pmin(1, plo + runif(4, 0.05, 0.6)) }
  if (family == "wide") {
    r <- setNames(runif(4, 0.01, 0.3), Z_LABELS); plo <- r
    phi <- setNames(1 - 10^runif(4, -4, -1), Z_LABELS)
    return(list(n = n, r = r, plo = plo, phi = phi, LY = Inf, LA = Inf, pairs = "same_y",
                e = sample(c(0.001, 0.01, 0.03), 1)))
  }
  list(n = n, r = r, plo = plo, phi = phi,
       LY = sample(c(1, 1.1, 1.5, 2, 3, Inf), 1), LA = sample(c(1.5, 2, 4, Inf), 1),
       pairs = sample(c("same_y", "all"), 1), e = sample(c(0.02, 0.05, 0.1), 1))
}
if (family == "degenerate") {          # instances of scripts/check_degenerate.R (same generator and seeds)
  src <- readLines("scripts/check_degenerate.R"); i0 <- grep("^fams <- ", src); i1 <- grep("^run <- function", src) - 1
  eval(parse(text = src[i0:i1]))         # defines fams and gen() (overrides the default gen)
  ref <- read.csv("results/check_degenerate.csv"); ref <- ref[!is.na(ref$sound), ]
  inst <- lapply(seq_len(nrow(ref)), function(k) {
    g <- gen(ref$id[k]); stopifnot(g$fam == ref$fam[k], isTRUE(all.equal(g$LY, ref$LY[k])))
    c(list(id = ref$id[k]), g[c("n", "r", "plo", "phi", "LY", "LA", "pairs", "e")],
      as.list(ref[k, c("b_lower", "b_upper", "b_lower_outer", "b_upper_outer", "d_lower", "d_upper")]))
  })
} else if (family == "example2") {
  cert <- read.csv("results/certified_example2.csv"); inp <- read.csv("results/example2_inputs.csv")
  inst <- lapply(seq_len(nrow(cert)), function(k) {
    c0 <- cert[k, ]; bx <- inp[inp$G_hi == c0$G_hi, ]; bx <- bx[match(c(0, 1, 10, 11), bx$z), ]
    list(id = k, n = setNames(bx$n, Z_LABELS), r = setNames(bx$r, Z_LABELS), plo = setNames(bx$plo, Z_LABELS),
         phi = setNames(bx$phi, Z_LABELS), LY = c0$LY, LA = c0$LA, pairs = c0$pairs, e = 0.05,
         b_lower = c0$lower, b_upper = c0$upper, b_lower_outer = c0$lower_outer, b_upper_outer = c0$upper_outer,
         d_lower = NA, d_upper = NA)
  })
} else {
  ref <- read.csv(if (family == "wide") "results/exact_vs_bnb_wide.csv" else "results/exact_vs_bnb.csv")
  ref <- ref[seq_len(min(N, nrow(ref))), ]
  inst <- lapply(seq_len(nrow(ref)), function(k) {
    g <- gen(ref$id[k]); stopifnot(g$LY == ref$LY[k], g$LA == ref$LA[k], g$e == ref$e[k])
    c(list(id = ref$id[k]), g, as.list(ref[k, c("b_lower", "b_upper", "b_lower_outer", "b_upper_outer", "d_lower", "d_upper")]))
  })
}
run <- function(g) {
  t0 <- Sys.time()
  x <- tryCatch(exact_bounds(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e),
                error = function(err) list(status = paste("error:", conditionMessage(err))))
  secs <- as.numeric(Sys.time() - t0, units = "secs")
  if (x$status != "ok") return(data.frame(id = g$id, status = x$status, q_lower = NA, q_upper = NA, q_width = NA,
    lower_type = NA, upper_type = NA, b_lower = g$b_lower, b_upper = g$b_upper, b_lower_outer = g$b_lower_outer,
    b_upper_outer = g$b_upper_outer, d_lower = g$d_lower, d_upper = g$d_upper, sound = NA, complete = NA, secs = secs))
  data.frame(id = g$id, status = "ok", q_lower = x$lower, q_upper = x$upper, q_width = max(x$lower_width, x$upper_width),
    lower_type = paste(x$lower_type, collapse = "+"), upper_type = paste(x$upper_type, collapse = "+"),
    b_lower = g$b_lower, b_upper = g$b_upper, b_lower_outer = g$b_lower_outer, b_upper_outer = g$b_upper_outer,
    d_lower = g$d_lower, d_upper = g$d_upper,
    sound = x$lower >= g$b_lower_outer - 1e-9 && x$upper <= g$b_upper_outer + 1e-9,
    complete = x$lower <= g$b_lower + 1e-12 && x$upper >= g$b_upper - 1e-12, secs = round(secs, 2))
}
res <- do.call(rbind, parallel::mclapply(inst, run, mc.cores = 6))
dir.create("results", showWarnings = FALSE)
write.csv(res, sprintf("results/exact_q_%s.csv", family), row.names = FALSE)
ok <- res[res$status == "ok", ]
cat(sprintf("%s: instances %d, ok %d, sound %d, complete %d, max width %.1e\n", family, nrow(res), nrow(ok),
            sum(ok$sound), sum(ok$complete), max(ok$q_width)))
if (any(res$status != "ok")) print(table(res$status))
if (!all(is.na(ok$d_lower))) cat(sprintf("max |exact - enum_bounds| = %.2e\n", max(abs(c(ok$q_lower - ok$d_lower, ok$q_upper - ok$d_upper)), na.rm = TRUE)))
cat(sprintf("max |exact - BnB inner| = %.2e; exact time median %.1fs, max %.1fs\n",
            max(abs(c(ok$q_lower - ok$b_lower, ok$q_upper - ok$b_upper))), median(ok$secs), max(ok$secs)))
print(table(c(ok$lower_type, ok$upper_type)))
if (any(!ok$sound | !ok$complete)) print(ok[!ok$sound | !ok$complete, ], digits = 10)
