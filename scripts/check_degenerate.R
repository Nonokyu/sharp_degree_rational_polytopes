# check_degenerate.R
# Targeted cross-check of enum_bounds (R/exact.R) against the certified BnB (R/solver.R) on DEGENERATE
# polytopes F (more than 4 active constraints at a vertex, or F not full-dimensional). Families:
#   "L1"     : Lambda_Y = 1 and/or Lambda_A = 1 (pairs of opposite ratio rows = equalities; dim F < 4)
#   "point"  : plo = phi in one or two strata (pi_z fixed)
#   "corner" : a Lambda ratio plane passes exactly through a pi-box corner (L = r_i plo_j / (r_j plo_i))
#   "mixed"  : corner + point + equal r across strata
# Pass: sound (enum values inside the BnB outer bounds) and complete (enum never worse than BnB inner).
# Run from project root: Rscript scripts/check_degenerate.R [N]  (writes results/check_degenerate.csv)
source("R/probabilities.R"); source("R/bounds.R"); source("R/ond.R"); source("R/solver.R"); source("R/exact.R")
args <- commandArgs(TRUE); N <- if (length(args)) as.integer(args[1]) else 200
fams <- c("L1", "point", "corner", "mixed")
gen <- function(id) {
  set.seed(5000 + id); fam <- fams[(id %% 4) + 1]
  n <- setNames(prop.table(rgamma(4, runif(1, 0.7, 4))), Z_LABELS)
  r <- setNames(runif(4, 0.05, 0.6), Z_LABELS)
  plo <- pmin(r + runif(4, 0, 0.15), 1); phi <- setNames(rep(1, 4), Z_LABELS)
  LY <- sample(c(1.5, 2, 3, Inf), 1); LA <- sample(c(1.5, 2, 4, Inf), 1); pairs <- "same_y"
  e <- sample(c(0.02, 0.05), 1)
  if (fam == "L1") { if (runif(1) < 0.5) LY <- 1 else LA <- 1; if (runif(1) < 0.3) { LY <- 1; LA <- 1 } }
  if (fam %in% c("point", "mixed")) { k <- sample(Z_LABELS, sample(1:2, 1)); phi[k] <- plo[k] <- pmin(plo[k] + runif(length(k), 0.05, 0.3), 1) }
  if (fam %in% c("corner", "mixed")) {         # Lambda_Y plane through (plo_i, plo_j) for arm a: sigma ratio = L
    a <- sample(c("0", "1"), 1); i <- paste0(a, "1"); j <- paste0(a, "0")
    L <- (r[[i]] / plo[[i]]) / (r[[j]] / plo[[j]]); LY <- max(L, 1 / L)
    if (fam == "mixed") r[["01"]] <- r[["00"]]
    plo <- pmax(plo, r)
  }
  list(fam = fam, n = n, r = r, plo = plo, phi = phi, LY = LY, LA = LA, pairs = pairs, e = e)
}
run <- function(id) {
  g <- gen(id)
  d <- tryCatch(enum_bounds(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e), error = function(err) list(status = paste("error:", conditionMessage(err))))
  cb <- tryCatch(cert_bounds(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e, tol = 1e-7, max_iter = 3000),
                 error = function(err) list(status = paste("error:", conditionMessage(err))))
  base <- data.frame(id = id, fam = g$fam, LY = g$LY, LA = g$LA, e = g$e, d_status = d$status, b_status = cb$status)
  if (d$status != "ok" || !(cb$status %in% c("certified", "not_converged")))
    return(cbind(base, d_lower = NA, d_upper = NA, b_lower = NA, b_upper = NA, b_lower_outer = NA, b_upper_outer = NA,
                 max_active = NA, sound = NA, complete = NA))
  bb <- cert_constraints(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e)
  V <- vertices4(bb$G, bb$b); max_active <- max(colSums(abs(bb$G %*% t(V) - bb$b) <= 1e-9))
  cbind(base, d_lower = d$lower, d_upper = d$upper, b_lower = cb$lower, b_upper = cb$upper,
        b_lower_outer = cb$lower_outer, b_upper_outer = cb$upper_outer, max_active = max_active,
        sound = d$lower >= cb$lower_outer - 1e-9 && d$upper <= cb$upper_outer + 1e-9,
        complete = d$lower <= cb$lower + 1e-9 && d$upper >= cb$upper - 1e-9)
}
res <- do.call(rbind, parallel::mclapply(seq_len(N), run, mc.cores = 6))
dir.create("results", showWarnings = FALSE)
write.csv(res, "results/check_degenerate.csv", row.names = FALSE)
cat(sprintf("instances: %d\n", nrow(res))); print(table(res$fam, res$b_status, useNA = "ifany"))
ok <- !is.na(res$sound)
cat(sprintf("compared: %d; degenerate (max active > 4): %d; sound violations: %d; complete violations: %d\n",
            sum(ok), sum(res$max_active[ok] > 4), sum(!res$sound[ok]), sum(!res$complete[ok])))
print(aggregate(cbind(sound, complete, deg = max_active > 4) ~ fam, data = res[ok, ], FUN = function(x) sum(x)))
if (any(ok & !res$complete)) print(res[ok & !res$complete, ], digits = 6)
