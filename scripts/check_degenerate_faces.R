# check_degenerate_faces.R
# Numerical check of the degenerate cases of Theorem 2, which the earlier
# check scripts never exercised. Base R, double precision. Supporting evidence only.
#
# Family Z (zero eliminant).  d_1 = c_1 (1 - s_1),  d_0 = c_0 (1 - s_0).  Then phi_1 = c_1, phi_0 = -c_0 t,
#   chi = (c_0 - c_1) t, so q = -c_1 c_0 and k = c_0 - c_1 are constant, E = D = 0 and L == 0 on every two-face on
#   which these formulas hold, and  f = c_1 eta - c_0 / eta + (c_0 - c_1),  eta = s_0 / s_1.
#   If c_1 c_0 < 0, the stationary set is the line eta = eta* = sqrt(-c_0 / c_1), on which f is constant.
#   Theorem 2 lists NO candidate in the interior of such a face: the extreme values must be found on edges and
#   vertices.
# Family CZ (common zero; phi_1 == phi_0 == 0).  d_a = delta_a s_a.  Then f = delta_1 (1 - t) + delta_0 (1/t - 1)
#   depends on t = (1 - s_0)/(1 - s_1) only; if delta_0 delta_1 < 0 the stationary set is the ray t = t* through
#   (1, 1). Again no interior candidate is listed.
# Polytopes: N = 2 (s = x; a box inside (0.15, 0.85)^2 with random cuts) and, for family Z, N = 3 prisms over such
#   polygons with d_1 depending linearly on the third coordinate (L == 0 on the face z = 0 only).
# Checks: (1) the enumeration returns no two-face candidate on the degenerate faces; (2) an independent multistart
#   search never exceeds the enumeration; (3) how often the constant value on the stationary line or ray is the
#   optimum, i.e. how often the degenerate mechanism is active.
# Exact reference case: d_1 = 1 - s_1, d_0 = -4 (1 - s_0) on [0.2, 0.8] x [0.2, 0.6]: min = -1 (on
#   eta = 2), max = 22/3 at the vertex (0.2, 0.6).
# Run from the project root: Rscript scripts/check_degenerate_faces.R [n]   (writes results/degenerate_faces_check.csv)
args <- commandArgs(trailingOnly = TRUE); n <- if (length(args)) as.integer(args[1]) else 150L
src <- readLines("scripts/check_general_theorem.R")
eval(parse(text = src[grep("^TOL <- ", src):(grep("^## ---- instance generators ----", src) - 1)]))
set.seed(20261212)

polygon <- function(ncut = 3) {                      # rows G x <= h for a random polygon inside (0.15, 0.85)^2
  lo <- runif(2, 0.15, 0.35); hi <- runif(2, 0.6, 0.85)
  G <- rbind(diag(2), -diag(2)); h <- c(hi, -lo)
  for (k in seq_len(ncut)) { g <- rnorm(2); x <- lo + runif(2, 0.3, 0.7) * (hi - lo); G <- rbind(G, g); h <- c(h, sum(g * x) + runif(1, 0.03, 0.2)) }
  list(G = unname(G), h = h)
}
mk <- function(pg, d0, d1) list(G = pg$G, h = pg$h, s0 = c(0, 1, 0), s1 = c(0, 0, 1), d0 = d0, d1 = d1)
one <- function(pr, fam, id, const_val) {
  en <- enumerate(pr); if (is.null(en$V) || nrow(en$V) < 3) return(NULL)
  vals <- sapply(en$cand, `[[`, "val"); types <- sapply(en$cand, `[[`, "type")
  sdiff <- apply(en$V, 1, function(x) aff(pr$s0, x) - aff(pr$s1, x)); diag_met <- min(sdiff) <= 0 && max(sdiff) >= 0
  full <- c(vals, if (diag_met) 0)
  bmax <- search(pr, en$V, "max"); bmin <- search(pr, en$V, "min")
  data.frame(family = fam, id = id, N = ncol(pr$G), n_face = sum(types == "face"),
             enum_max = max(full), search_max = bmax, enum_min = min(full), search_min = bmin,
             viol_max = bmax - max(full), viol_min = min(full) - bmin,
             const_is_max = !is.na(const_val) && abs(max(full) - const_val) < 1e-9,
             const_is_min = !is.na(const_val) && abs(min(full) - const_val) < 1e-9)
}
res <- list()
for (i in seq_len(n)) {                              # family Z, N = 2
  pg <- polygon(); c1 <- sample(c(-1, 1), 1) * runif(1, 0.5, 2)
  active <- i %% 4 != 0                              # every fourth instance has c1 c0 > 0 (no stationary line)
  es <- runif(1, 0.6, 1.6); c0 <- if (active) -c1 * es^2 else c1 * es^2
  pr <- mk(pg, d0 = c(c0, -c0, 0), d1 = c(c1, 0, -c1))                      # d_0 = c0 (1 - s_0), d_1 = c1 (1 - s_1)
  cv <- if (active) 2 * c1 * es + (c0 - c1) else NA                        # value on eta = eta*
  res[[length(res) + 1]] <- one(pr, "Z2", i, cv)
}
for (i in seq_len(n %/% 3)) {                        # family Z, N = 3 prism; d_1 = c1 (1 - s_1) + g z
  pg <- polygon(2); c1 <- sample(c(-1, 1), 1) * runif(1, 0.5, 2); es <- runif(1, 0.6, 1.6); c0 <- -c1 * es^2; g <- rnorm(1, 0, 0.3)
  G <- rbind(cbind(pg$G, 0), c(0, 0, 1), c(0, 0, -1)); h <- c(pg$h, 1, 0)
  pr <- list(G = G, h = h, s0 = c(0, 1, 0, 0), s1 = c(0, 0, 1, 0), d0 = c(c0, -c0, 0, 0), d1 = c(c1, 0, -c1, g))
  res[[length(res) + 1]] <- one(pr, "Z3", i, NA)
}
for (i in seq_len(n)) {                              # family CZ, N = 2
  pg <- polygon(); dl1 <- sample(c(-1, 1), 1) * runif(1, 0.3, 1.5)
  active <- i %% 4 != 0; ts <- runif(1, 0.6, 1.6); dl0 <- if (active) -dl1 * ts^2 else dl1 * ts^2
  pr <- mk(pg, d0 = c(0, dl0, 0), d1 = c(0, 0, dl1))                        # d_a = delta_a s_a
  cv <- if (active) dl1 * (1 - ts) + dl0 * (1 / ts - 1) else NA
  res[[length(res) + 1]] <- one(pr, "CZ2", i, cv)
}
res <- do.call(rbind, res); write.csv(res, "results/degenerate_faces_check.csv", row.names = FALSE)
for (fam in unique(res$family)) { d <- res[res$family == fam, ]
  cat(sprintf("%-3s: %3d instances; two-face candidates returned: %d; search exceeds enumeration by > 1e-6: %d (max), %d (min); largest excess %.1e; search short by > 1e-4: %d, %d; constant value on the stationary set is the optimum: %d (max), %d (min)\n",
              fam, nrow(d), sum(d$n_face), sum(d$viol_max > 1e-6), sum(d$viol_min > 1e-6), max(d$viol_max, d$viol_min),
              sum(d$viol_max < -1e-4), sum(d$viol_min < -1e-4), sum(d$const_is_max), sum(d$const_is_min))) }
## exact reference case
pr <- list(G = rbind(diag(2), -diag(2)), h = c(0.8, 0.6, -0.2, -0.2), s0 = c(0, 1, 0), s1 = c(0, 0, 1), d0 = c(-4, 4, 0), d1 = c(1, 0, -1))
en <- enumerate(pr); v <- sapply(en$cand, `[[`, "val"); ty <- sapply(en$cand, `[[`, "type")
cat(sprintf("reference case: enumerated min %.12f (expected -1), max %.12f (expected 22/3 = %.12f); two-face candidates: %d; min attained at a candidate of type: %s\n",
            min(v), max(v), 22 / 3, sum(ty == "face"), ty[which.min(v)]))
