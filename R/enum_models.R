# enum_models.R
# Problem builders for R/enum_general.R: the latent-data polytope X(P) and the affine functionals
# s_0, s_1, d_0, d_1 of the paper (Sections 2 and 4) for the two measurement models of Section 4.
# All data are converted to exact rationals (Qn of R/exact_q.R). Output: list(G, h, s0, s1, d0, d1, rd, N),
# with G a list of N bigq columns, the functionals as c(constant, coefficients), and rd = mu_1 - mu_0.

# Model with false positives (Section 4.5 of the paper): one binary marker W, outcome with K levels yv.
# P: array [a, k, w] (2 x K x 2) of observed probabilities P(A = a - 1, Y = yv[k], W = w - 1), summing to 1.
# Coordinates x[a, k, w] = m(a, y_k, U = 1, W = w), so N = 4K; m(a, y_k, U = 0, W = w) = P - x.
# Rows: 0 <= x <= P; sensitivity alo <= P(W = 1 | U = 1, z) <= ahi and specificity blo <= P(W = 0 | U = 0, z) <= bhi
# in every stratum z = (a, k), with denominators cleared; e-positivity for u = 0, 1.
fp_problem <- function(P, yv, alo, ahi, blo, bhi, e) {
  K <- length(yv); stopifnot(all(dim(P) == c(2, K, 2)))
  Pq <- Qn(as.vector(P))
  if (sum(Pq) != 1) {                     # doubles: renormalise exactly (changes P by at most a few ulp)
    if (abs(as.double(sum(Pq)) - 1) > 1e-12) stop("P must sum to 1"); Pq <- Pq / sum(Pq)
  }
  yq <- Qn(yv); alo <- Qn(alo); ahi <- Qn(ahi); blo <- Qn(blo); bhi <- Qn(bhi); e <- Qn(e)
  N <- 4L * K; ix <- function(a, k, w) a + 2L * (k - 1L) + 2L * K * (w - 1L)        # position in as.vector(P)
  z0 <- as.bigq(rep(0, N)); rows <- list(); rhs <- list()
  add <- function(g, b) { rows[[length(rows) + 1]] <<- g; rhs[[length(rhs) + 1]] <<- b }
  unit <- function(i, s = 1) { g <- z0; g[i] <- as.bigq(s); g }
  for (i in seq_len(N)) { add(unit(i, -1), as.bigq(0)); add(unit(i, 1), Pq[i]) }
  for (a in 1:2) for (k in seq_len(K)) {
    i0 <- ix(a, k, 1L); i1 <- ix(a, k, 2L); nz <- Pq[i0] + Pq[i1]
    g <- z0; g[i0] <- alo; g[i1] <- alo - 1; add(g, as.bigq(0))                    # alo (x0 + x1) <= x1
    g <- z0; g[i0] <- -ahi; g[i1] <- 1 - ahi; add(g, as.bigq(0))                   # x1 <= ahi (x0 + x1)
    g <- z0; g[i0] <- 1 - blo; g[i1] <- -blo; add(g, Pq[i0] - blo * nz)            # blo (nz - x0 - x1) <= P0 - x0
    g <- z0; g[i0] <- bhi - 1; g[i1] <- bhi; add(g, bhi * nz - Pq[i0])             # P0 - x0 <= bhi (nz - x0 - x1)
  }
  arm1 <- z0; for (k in seq_len(K)) for (w in 1:2) arm1[ix(2L, k, w)] <- as.bigq(1)
  all1 <- as.bigq(rep(1, N)); p1 <- sum(Pq[arm1 == 1]); p0 <- 1 - p1
  add(e * all1 - arm1, as.bigq(0)); add(arm1 - (1 - e) * all1, as.bigq(0))         # e M1 <= M1A <= (1 - e) M1
  add(arm1 - e * all1, p1 - e); add((1 - e) * all1 - arm1, (1 - e) - p1)           # e (1 - M1) <= p1 - M1A <= (1 - e)(1 - M1)
  G <- lapply(seq_len(N), function(j) do.call(c, lapply(rows, function(g) g[j])))
  fn <- function(a) {                                                              # s_a and D_a = Cov(Y, U | A = a)
    pa <- if (a == 2L) p1 else p0; s <- z0; yu <- z0; mu <- as.bigq(0)
    for (k in seq_len(K)) for (w in 1:2) { i <- ix(a, k, w); s[i] <- 1 / pa; yu[i] <- yq[k] / pa; mu <- mu + yq[k] * Pq[i] / pa }
    list(s = c(as.bigq(0), s), D = c(as.bigq(0), yu - mu * s), mu = mu)
  }
  f0 <- fn(1L); f1 <- fn(2L)
  list(G = G, h = do.call(c, rhs), s0 = f0$s, s1 = f1$s, d0 = p1 * f0$D, d1 = p0 * f1$D, rd = f1$mu - f0$mu, N = N)
}

# Model with one-sided markers (Section 4.4 of the paper) for a binary outcome, from the inputs of exact_bounds.
marker_problem <- function(n, r, plo, phi, LY = Inf, LA = Inf, LA_pairs = "same_y", e) {
  nq <- Qn(n); if (sum(nq) != 1) nq <- nq / sum(nq)
  cs <- qconstraints(nq, r, plo, phi, LY, LA, LA_pairs, e); if (is.null(cs)) return(NULL)
  ap <- qparts(nq); z <- as.bigq(0); S0 <- c(z, ap$S0); S1 <- c(z, ap$S1)
  list(G = lapply(1:4, function(j) do.call(c, lapply(cs$rows, function(g) g[j]))), h = cs$b, s0 = S0, s1 = S1,
       d0 = ap$C0 * (c(z, as.bigq(c(0, 1, 0, 0))) - S0), d1 = ap$C1 * (c(z, as.bigq(c(0, 0, 0, 1))) - S1), rd = ap$rd, N = 4L)
}
