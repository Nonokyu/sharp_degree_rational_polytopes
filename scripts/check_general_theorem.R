# check_general_theorem.R
# Numerical check of Theorem 1 of the paper (finite characterization on a polytope). Base R only, double precision.
# It is a check, not a proof and not a certified solver.
#
# Theorem G (Level 1): P = {x in R^N : G x <= h} compact, s_0, s_1, d_0, d_1 affine,
#   f(x) = (s_0 - s_1) [ d_1 / (s_1 (1 - s_1)) + d_0 / (s_0 (1 - s_0)) ],  fbar = 0 where s = (0,0) or (1,1).
# Claim: max and min of fbar over P are in the finite list
#   (i) vertices; (ii) roots of a degree <= 6 polynomial on each edge; (iii) <= 6 points from the roots of
#   L(t) = t E^2 - a b D^2 on each two-face where s is a coordinate system; (iv) 0 if P meets {s_0 = s_1}.
# The enumeration below follows the "implementation bridge": row subsets of size N, N - 1, N - 2 instead of true
# faces. Every candidate is a feasible point, so its value is an attained value of fbar.
# Independent comparison: multistart BFGS over convex combinations of the enumerated vertices.
#
# Families:
#   A  generic: N = 5, box [0,1]^5 with random cuts, arbitrary affine d_a, s_a with range inside (0.05, 0.95).
#   B  causal (Level 2): binary A, U; Y in {0, 1, 2}; one-sided union marker; pi_{ay} in [lo, hi] (N = 6), ratio
#      rows of Lambda type, e-positivity rows; d_a = weight * Cov(Y, U | A = a). hi = 1 in half of the instances,
#      so that the singular vertex 1 (U == 1) can belong to P.
#   C  low-dimensional generic: N = 2 and N = 3 (as A). In the run of 2026-12-09 no optimum of families A-C lay in
#      the interior of a two-face; only family D exercises the candidates (iii).
#   D  constructed interior optima: N = 4, x = (y, z). On the plane N = 2 (s = y) random d_a are drawn until a
#      strict local extremum of f is found in the interior (about 1% of the stationary points; the rest are
#      saddles). P is a small box around it in y, times [0,1]^2 in z, with d_a perturbed linearly in z away from
#      one z-vertex. The optimum is then often in the relative interior of a two-face.
# Negative control: the same comparison with the two-face candidates (iii) removed.
# Level 3: the example g(t, w) = w + R(t)^2 / w + 2 R(t), R = (t - 2)^2 + 1 (zero eliminant, interior minimum).
#
# Run from the project root: Rscript scripts/check_general_theorem.R [nA] [nB] [nC] [nD]
# Output: results/general_theorem_check.csv and a printed summary. Seed 20261211.

args <- commandArgs(trailingOnly = TRUE)
nA <- if (length(args) >= 1) as.integer(args[1]) else 100L
nB <- if (length(args) >= 2) as.integer(args[2]) else 30L
nC <- if (length(args) >= 3) as.integer(args[3]) else 200L
nD <- if (length(args) >= 4) as.integer(args[4]) else 40L
set.seed(20261211)
TOL <- 1e-9

## ---- polynomials (coefficients in ascending order) ----
ptrim <- function(p) { k <- which(abs(p) > 1e-13 * max(1, max(abs(p)))); if (!length(k)) 0 else p[seq_len(max(k))] }
pmul <- function(p, q) { r <- numeric(length(p) + length(q) - 1)
  for (i in seq_along(p)) r[i + seq_along(q) - 1] <- r[i + seq_along(q) - 1] + p[i] * q; r }
padd <- function(p, q) { n <- max(length(p), length(q)); c(p, numeric(n - length(p))) + c(q, numeric(n - length(q))) }
pder <- function(p) if (length(p) <= 1) 0 else p[-1] * seq_len(length(p) - 1)
pval <- function(p, x) { v <- 0; for (k in rev(seq_along(p))) v <- v * x + p[k]; v }
preal <- function(p) { p <- ptrim(p); if (length(p) <= 1) return(numeric(0))
  z <- polyroot(p); Re(z)[abs(Im(z)) < 1e-7 * (1 + abs(Re(z)))] }

## ---- objective ----
# prob: list(G, h, s0 = c(const, coef), s1, d0, d1); aff(v, x) = v[1] + sum(v[-1] * x)
aff <- function(v, x) v[1] + sum(v[-1] * x)
fbar <- function(pr, x) {
  s0 <- aff(pr$s0, x); s1 <- aff(pr$s1, x)
  if (min(s0, s1, 1 - s0, 1 - s1) < 1e-12) return(0)
  (s0 - s1) * (aff(pr$d1, x) / (s1 * (1 - s1)) + aff(pr$d0, x) / (s0 * (1 - s0)))
}
feasible <- function(pr, x) all(pr$G %*% x <= pr$h + TOL)

## ---- enumeration ----
enumerate <- function(pr) {
  G <- pr$G; h <- pr$h; m <- nrow(G); N <- ncol(G)
  Slin <- rbind(pr$s0[-1], pr$s1[-1]); Scon <- c(pr$s0[1], pr$s1[1])
  cand <- list(); add <- function(type, x) cand[[length(cand) + 1]] <<- list(type = type, x = x, val = fbar(pr, x))
  ## (i) vertices
  V <- NULL
  cmb <- combn(m, N)
  for (j in seq_len(ncol(cmb))) {
    B <- cmb[, j]; A <- G[B, , drop = FALSE]
    if (abs(det(A)) < 1e-10) next
    x <- solve(A, h[B]); if (!feasible(pr, x)) next
    if (!is.null(V) && any(colSums(abs(t(V) - x)) < 1e-8)) next
    V <- rbind(V, x); add("vertex", x)
  }
  ## (ii) lines through N - 1 active rows
  cmb <- combn(m, N - 1)
  for (j in seq_len(ncol(cmb))) {
    B <- cmb[, j]; A <- G[B, , drop = FALSE]
    sv <- svd(A, nu = 0, nv = N); if (sv$d[N - 1] < 1e-10) next
    dir <- sv$v[, N]; x0 <- sv$v[, 1:(N - 1), drop = FALSE] %*% ((t(svd(A)$u) %*% h[B]) / sv$d[1:(N - 1)])
    x0 <- as.vector(x0); gd <- as.vector(G %*% dir); g0 <- as.vector(h - G %*% x0)   # G(x0 + u dir) <= h
    if (any(abs(gd) < 1e-12 & g0 < -TOL)) next
    ulo <- suppressWarnings(max(g0[gd < -1e-12] / gd[gd < -1e-12])); uhi <- suppressWarnings(min(g0[gd > 1e-12] / gd[gd > 1e-12]))
    if (!is.finite(ulo) || !is.finite(uhi) || uhi - ulo < 1e-9) next
    lin <- function(v) c(aff(v, x0), sum(v[-1] * dir))                # affine function of u along the line
    s0 <- lin(pr$s0); s1 <- lin(pr$s1); d0 <- lin(pr$d0); d1 <- lin(pr$d1)
    x0p <- c(1 - s0[1], -s0[2]); x1p <- c(1 - s1[1], -s1[2])
    Num <- pmul(padd(s0, -s1), padd(pmul(pmul(d1, s0), x0p), pmul(pmul(d0, s1), x1p)))
    Den <- pmul(pmul(s0, x0p), pmul(s1, x1p))
    Nn <- padd(pmul(pder(Num), Den), -pmul(Num, pder(Den)))
    for (u in preal(Nn)) if (u > ulo + 1e-9 && u < uhi - 1e-9) add("edge", x0 + u * dir)
  }
  ## (iii) planes through N - 2 active rows on which s is a coordinate system
  cmb <- combn(m, N - 2)
  for (j in seq_len(ncol(cmb))) {
    B <- cmb[, j]; A <- rbind(G[B, , drop = FALSE], Slin)
    if (abs(det(A)) < 1e-10) next
    Ai <- solve(A)                                                    # x = c0 + C s
    c0 <- as.vector(Ai %*% c(h[B], -Scon)); C <- Ai[, (N - 1):N, drop = FALSE]
    # d_a as a function of (x_0, x_1) = 1 - s:  d_a = alpha + beta x_0 + gamma x_1
    coef <- function(v) { k <- aff(v, c0); l <- as.vector(v[-1] %*% C); c(k + sum(l), -l[1], -l[2]) }
    c1 <- coef(pr$d1); c0d <- coef(pr$d0)
    a <- c(c1[1] + c1[3], c1[2])                                      # alpha_1 + h_1(t), h_a = beta t + gamma
    b <- -c(c0d[3], c0d[1] + c0d[2])                                  # -(t alpha_0 + h_0)
    cc <- padd(-pmul(c(0, 1), c(c1[3], c1[1] + c1[2])), c(c0d[1] + c0d[3], c0d[2]))
    if (max(abs(a)) < 1e-12 || max(abs(b)) < 1e-12) next
    ab <- pmul(a, b); E <- padd(pmul(c(0, 1), pder(ab)), -ab); D <- padd(pmul(c(0, 1), pder(cc)), -cc)
    L <- padd(pmul(c(0, 1), pmul(E, E)), -pmul(ab, pmul(D, D)))
    if (max(abs(L)) < 1e-12 * max(1, max(abs(ab)), max(abs(cc)))^3) next
    for (tt in preal(L)) {
      if (tt <= 1e-9 || abs(tt - 1) < 1e-9) next
      at <- pval(a, tt); bt <- pval(b, tt); if (abs(at) < 1e-12 || bt / (tt * at) <= 0) next
      eta <- sqrt(bt / (tt * at)); if (abs(tt - eta) < 1e-12) next
      s1 <- (tt - 1) / (tt - eta); s0 <- eta * s1
      if (min(s0, s1, 1 - s0, 1 - s1) <= 0) next
      x <- c0 + as.vector(C %*% c(s0, s1)); if (feasible(pr, x)) add("face", x)
    }
  }
  list(cand = cand, V = V)
}

## ---- independent search: multistart BFGS over convex combinations of the vertices ----
# Weights p_i = th_i^2 / sum(th^2), so that boundary points (some p_i = 0) are reached at finite th.
search <- function(pr, V, sense, nstart = 12, nsamp = 4000) {
  sg <- if (sense == "max") 1 else -1; nv <- nrow(V)
  val <- function(th) { p <- th^2; p <- p / sum(p); -sg * fbar(pr, as.vector(p %*% V)) }
  W <- matrix(rgamma(nsamp * nv, shape = 0.15), nsamp); W <- W / rowSums(W)
  vals <- apply(W %*% V, 1, function(x) sg * fbar(pr, x))
  starts <- order(vals, decreasing = TRUE)[seq_len(min(nstart, nsamp))]
  best <- max(vals)
  for (i in starts) {
    o <- try(optim(sqrt(W[i, ]) + 1e-3, val, method = "BFGS", control = list(maxit = 1000, reltol = 1e-14)), silent = TRUE)
    if (!inherits(o, "try-error")) best <- max(best, -o$value)
  }
  sg * best
}

## ---- instance generators ----
gen_A <- function(N = 5, ncut = 5, dscale = 1) {
  repeat {
    G <- rbind(diag(N), -diag(N)); h <- c(rep(1, N), rep(0, N))
    for (k in seq_len(ncut)) { g <- rnorm(N); x <- runif(N, 0.2, 0.8); G <- rbind(G, g); h <- c(h, sum(g * x) + runif(1, 0.02, 0.3)) }
    mk <- function() { cf <- rnorm(N); cf <- cf / sum(abs(cf)) * runif(1, 0.3, 0.9); c(0.5 - sum(cf) / 2, cf) }
    pr <- list(G = unname(G), h = h, s0 = mk(), s1 = mk(), d0 = c(rnorm(1, 0, 0.3), rnorm(N)), d1 = c(rnorm(1, 0, 0.3), rnorm(N)))
    return(pr)
  }
}
gen_B <- function(with_one) {
  # cells (a, y), a in 0:1, y in 0:2; coordinates pi_{ay}, order 00 01 02 10 11 12
  yv <- c(0, 1, 2); n <- rgamma(6, 2); n <- n / sum(n); na <- c(sum(n[1:3]), sum(n[4:6]))
  w <- c(n[1:3] / na[1], n[4:6] / na[2]); mu <- c(sum(yv * w[1:3]), sum(yv * w[4:6]))
  r <- runif(6, 0.05, 0.5); lo <- r; hi <- if (with_one) rep(1, 6) else pmin(1, r + runif(6, 0.2, 0.6))
  G <- rbind(diag(6), -diag(6)); h <- c(hi, -lo)
  # ratio rows r_i pi_j <= Lam r_j pi_i for a few random ordered pairs
  prs <- t(replicate(4, sample(6, 2))); Lam <- runif(1, 1.3, 3)
  for (k in seq_len(nrow(prs))) { g <- numeric(6); g[prs[k, 2]] <- r[prs[k, 1]]; g[prs[k, 1]] <- -Lam * r[prs[k, 2]]; G <- rbind(G, g); h <- c(h, 0) }
  # e-positivity rows (linear form), e = 0.05
  e <- 0.05; arm1 <- c(0, 0, 0, 1, 1, 1)
  G <- rbind(G, e * n - arm1 * n, arm1 * n - (1 - e) * n,                 # e P(U=1) <= P(A=1,U=1) <= (1-e) P(U=1)
             -(e * n - arm1 * n), -(arm1 * n - (1 - e) * n))             # same rows for U = 0 (pi -> 1 - pi)
  h <- c(h, 0, 0, -(e - na[2]), -(na[2] - (1 - e)))
  s0 <- c(0, w[1:3], 0, 0, 0); s1 <- c(0, 0, 0, 0, w[4:6])
  d0 <- na[2] * c(0, (yv - mu[1]) * w[1:3], 0, 0, 0)                      # n_1 Cov(Y, U | A = 0)
  d1 <- na[1] * c(0, 0, 0, 0, (yv - mu[2]) * w[4:6])                      # n_0 Cov(Y, U | A = 1)
  list(G = unname(G), h = h, s0 = s0, s1 = s1, d0 = d0, d1 = d1)
}

gen_D <- function(delta = 0.04) {
  repeat {
    pr <- list(G = rbind(diag(2), -diag(2)), h = c(0.98, 0.98, -0.02, -0.02), s0 = c(0, 1, 0), s1 = c(0, 0, 1),
               d0 = c(rnorm(1), rnorm(2)), d1 = c(rnorm(1), rnorm(2)))
    for (cd in enumerate(pr)$cand) if (cd$type == "face") {
      x <- cd$x; e <- 1e-4; f <- function(z) fbar(pr, z); H <- matrix(0, 2, 2)
      if (min(x, 1 - x) < delta + 0.03) next
      for (i in 1:2) for (j in 1:2) { ei <- e * (1:2 == i); ej <- e * (1:2 == j)
        H[i, j] <- (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * e^2) }
      gr <- c(f(x + c(e, 0)) - f(x - c(e, 0)), f(x + c(0, e)) - f(x - c(0, e))) / (2 * e)
      if (max(abs(gr)) > 1e-4 * (1 + max(abs(H)))) next
      ev <- eigen((H + t(H)) / 2)$values
      if (min(abs(ev)) < 1e-3 * max(abs(ev)) || prod(ev) < 0) next        # keep strict local extrema only
      z0 <- sample(0:1, 2, replace = TRUE); g0 <- rnorm(2, 0, 0.05); g1 <- rnorm(2, 0, 0.05)
      G <- rbind(diag(4), -diag(4)); h <- c(x + delta, 1, 1, -(x - delta), 0, 0)
      return(list(G = G, h = h, s0 = c(0, 1, 0, 0, 0), s1 = c(0, 0, 1, 0, 0),
                  d0 = c(pr$d0[1] - sum(g0 * z0), pr$d0[-1], g0), d1 = c(pr$d1[1] - sum(g1 * z0), pr$d1[-1], g1)))
    }
  }
}

## ---- run ----
run_one <- function(pr, fam, id) {
  en <- enumerate(pr); if (is.null(en$V) || nrow(en$V) < 2) return(NULL)
  vals <- sapply(en$cand, `[[`, "val"); types <- sapply(en$cand, `[[`, "type")
  sdiff <- apply(en$V, 1, function(x) aff(pr$s0, x) - aff(pr$s1, x))
  diag_met <- min(sdiff) <= 0 && max(sdiff) >= 0
  full <- c(vals, if (diag_met) 0); noface <- c(vals[types != "face"], if (diag_met) 0)
  bmax <- search(pr, en$V, "max"); bmin <- search(pr, en$V, "min")
  wmax <- if (diag_met && max(full) == 0 && !any(vals == 0)) "diagonal" else types[which.max(vals)]
  wmin <- if (diag_met && min(full) == 0 && !any(vals == 0)) "diagonal" else types[which.min(vals)]
  data.frame(family = fam, id = id, N = ncol(pr$G), rows = nrow(pr$G), vertices = nrow(en$V),
             n_edge = sum(types == "edge"), n_face = sum(types == "face"),
             enum_max = max(full), search_max = bmax, enum_min = min(full), search_min = bmin,
             where_max = wmax, where_min = wmin,
             viol_max = bmax - max(full), viol_min = min(full) - bmin,
             ctrl_viol_max = bmax - max(noface), ctrl_viol_min = min(noface) - bmin)
}
t0 <- Sys.time(); res <- list()
for (i in seq_len(nA)) res[[length(res) + 1]] <- run_one(gen_A(), "A", i)
cat(sprintf("family A done: %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
for (i in seq_len(nB)) res[[length(res) + 1]] <- run_one(gen_B(with_one = i %% 2 == 0), "B", i)
cat(sprintf("family B done: %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
for (i in seq_len(nC)) res[[length(res) + 1]] <- run_one(gen_A(N = 2 + i %% 2, ncut = 3), "C", i)
cat(sprintf("family C done: %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
for (i in seq_len(nD)) res[[length(res) + 1]] <- run_one(gen_D(), "D", i)
cat(sprintf("family D done: %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
res <- do.call(rbind, res)
dir.create("results", showWarnings = FALSE)
write.csv(res, "results/general_theorem_check.csv", row.names = FALSE)

tolv <- 1e-6
for (fam in unique(res$family)) {
  d <- res[res$family == fam, ]
  cat(sprintf("\nFamily %s: %d instances, N = %d, vertices median %d (max %d)\n", fam, nrow(d), d$N[1], median(d$vertices), max(d$vertices)))
  cat(sprintf("  search exceeds enumeration by > %g: max side %d, min side %d  (theorem predicts 0)\n", tolv, sum(d$viol_max > tolv), sum(d$viol_min > tolv)))
  cat(sprintf("  largest excess: %.2e (max side), %.2e (min side)\n", max(d$viol_max), max(d$viol_min)))
  cat(sprintf("  enumeration exceeds search by > 1e-4 (search missed the optimum): %d, %d\n", sum(d$viol_max < -1e-4), sum(d$viol_min < -1e-4)))
  cat("  location of the enumerated maximum: "); print(table(d$where_max)); cat("  location of the enumerated minimum: "); print(table(d$where_min))
  cat(sprintf("  negative control (two-face candidates removed): search exceeds by > %g in %d (max) and %d (min) instances\n",
              tolv, sum(d$ctrl_viol_max > tolv), sum(d$ctrl_viol_min > tolv)))
}

## ---- Level 3: zero eliminant with an interior isolated extremum ----
R <- function(t) (t - 2)^2 + 1; g <- function(t, w) w + R(t)^2 / w + 2 * R(t)
tg <- seq(1, 3, length.out = 801); wg <- seq(0.5, 2, length.out = 601); Z <- outer(tg, wg, g)
k <- which(Z == min(Z), arr.ind = TRUE)[1, ]
bd <- min(Z[1, ], Z[nrow(Z), ], Z[, 1], Z[, ncol(Z)])
h <- 1e-5; q <- function(t) R(t)^2; kk <- function(t) 2 * R(t); elim <- sapply(c(1.2, 1.7, 2.6), function(t)
  ((q(t + h) - q(t - h)) / (2 * h))^2 - q(t) * ((kk(t + h) - kk(t - h)) / (2 * h))^2)
cat(sprintf("\nLevel 3 example: grid minimum %.6f at (t, w) = (%.3f, %.3f); boundary minimum %.6f; (q')^2 - q (k')^2 at three t: %s\n",
            min(Z), tg[k[1]], wg[k[2]], bd, paste(signif(elim, 2), collapse = ", ")))
cat(sprintf("\ntotal time: %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
