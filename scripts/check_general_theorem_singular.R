# check_general_theorem_singular.R
# Second numerical check of Theorem G, written by the independent adversarial checker
# on 2026-12-09 and copied here unchanged apart from this header. It complements scripts/check_general_theorem.R:
#   - the polytope is a simplex given directly in the canonical coordinates (s_0, s_1, d_0, d_1), so every subset
#     of vertices is a face;
#   - BOTH singular vertices S = (0,0) and S = (1,1) can be present (the other script never has S = (0,0));
#   - (G3) holds because d_a = c s_a (1 - s_a) with |c| <= 3 at the vertices and s (1 - s) is concave.
# Edge candidates are found by a grid and a local refinement (not by the degree-6 polynomial); two-face candidates
# by the roots of L. Comparison: multistart BFGS / Nelder-Mead over the simplex weights.
# Supporting evidence only. Run from the project root: Rscript scripts/check_general_theorem_singular.R
set.seed(424242)
fval <- function(s0, s1, d0, d1) {
  if (s0 <= 0 || s0 >= 1 || s1 <= 0 || s1 >= 1) return(0)
  (s0 - s1) * (d1 / (s1 * (1 - s1)) + d0 / (s0 * (1 - s0)))
}
fl <- function(lam, V) { z <- as.vector(lam %*% V); fval(z[1], z[2], z[3], z[4]) }
pmul <- function(a, b) { r <- numeric(length(a) + length(b) - 1); for (i in seq_along(a)) r[i:(i + length(b) - 1)] <- r[i:(i + length(b) - 1)] + a[i] * b; r }
padd <- function(a, b) { n <- max(length(a), length(b)); c(a, numeric(n - length(a))) + c(b, numeric(n - length(b))) }
pder <- function(a) if (length(a) == 1) 0 else a[-1] * seq_len(length(a) - 1)
pev <- function(a, t) sum(a * t^(0:(length(a) - 1)))
tri_cands <- function(V3) {            # V3: 3 x 4 rows (s0,s1,d0,d1)
  X <- cbind(1, 1 - V3[, 1], 1 - V3[, 2])
  if (abs(det(X)) < 1e-10) return(numeric(0))
  c0 <- solve(X, V3[, 3]); c1 <- solve(X, V3[, 4])  # d_a = alpha + beta x0 + gamma x1
  a <- c(c1[1] + c1[3], c1[2]); b <- -c(c0[3], c0[1] + c0[2])
  cc <- padd(-c(0, c1[3], c1[1] + c1[2]), c(c0[1] + c0[3], c0[2]))
  ab <- pmul(a, b)
  D <- padd(pmul(c(0, 1), pder(cc)), -cc); E <- padd(pmul(c(0, 1), pder(ab)), -ab)
  L <- padd(pmul(c(0, 1), pmul(E, E)), -pmul(ab, pmul(D, D)))
  sc <- max(abs(L)); if (sc < 1e-13) return(numeric(0))
  L <- L / sc; while (length(L) > 1 && abs(L[length(L)]) < 1e-12) L <- L[-length(L)]
  if (length(L) < 2) return(numeric(0))
  rt <- polyroot(L); rt <- Re(rt[abs(Im(rt)) < 1e-6 * (1 + abs(rt))]); rt <- rt[rt > 1e-9 & abs(rt - 1) > 1e-7]
  out <- numeric(0)
  for (t in rt) {
    at <- pev(a, t); bt <- pev(b, t); if (abs(at) < 1e-12 || bt / (t * at) <= 0) next
    eta <- sqrt(bt / (t * at)); if (abs(t - eta) < 1e-10) next
    s1 <- (t - 1) / (t - eta); s0 <- eta * s1
    lam <- tryCatch(solve(t(cbind(1, V3[, 1], V3[, 2])), c(1, s0, s1)), error = function(e) NULL)
    if (is.null(lam) || any(lam < -1e-9)) next
    lam <- pmax(lam, 0); lam <- lam / sum(lam)
    out <- c(out, fl(lam, V3))
  }
  out
}
edge_cands <- function(V2) {
  u <- seq(0, 1, length.out = 2001); g <- function(u) fl(c(1 - u, u), V2)
  y <- vapply(u, g, 0); out <- range(y)
  for (sgn in c(1, -1)) { i <- which.max(sgn * y); lo <- u[max(1, i - 1)]; hi <- u[min(length(u), i + 1)]
    o <- optimize(function(x) -sgn * g(x), c(lo, hi), tol = 1e-12); out <- c(out, g(o$minimum)) }
  out
}
one <- function(K, sing = c(TRUE, TRUE)) {
  V <- matrix(0, K, 4); k0 <- 0
  if (sing[1]) { k0 <- k0 + 1; V[k0, ] <- c(0, 0, 0, 0) }
  if (sing[2]) { k0 <- k0 + 1; V[k0, ] <- c(1, 1, 0, 0) }
  for (i in (k0 + 1):K) { s <- runif(2, 0.03, 0.97); V[i, ] <- c(s, runif(2, -1, 1) * s * (1 - s) * 3) }
  cv <- vapply(1:K, function(i) fl(diag(K)[i, ], V), 0)
  ce <- unlist(lapply(combn(K, 2, simplify = FALSE), function(ix) edge_cands(V[ix, ])))
  cf <- unlist(lapply(combn(K, 3, simplify = FALSE), function(ix) tri_cands(V[ix, ])))
  diag0 <- 0  # (iv): diagonal met whenever a singular vertex present; else check sign change
  hasdiag <- any(sing) || (min(V[, 1] - V[, 2]) <= 0 && max(V[, 1] - V[, 2]) >= 0)
  C <- c(cv, ce, cf, if (hasdiag) 0); C2 <- c(cv, ce, if (hasdiag) 0)
  # brute-force search
  obj <- function(th, sgn) { w <- th^2; -sgn * fl(w / sum(w), V) }
  best <- c(-Inf, Inf)
  for (sgn in c(1, -1)) {
    S <- matrix(rexp(3000 * K)^sample(c(1, 3), 3000 * K, TRUE), ncol = K)
    vals <- apply(S, 1, function(w) sgn * fl(w / sum(w), V)); top <- order(vals, decreasing = TRUE)[1:8]
    b <- max(vals)
    for (j in top) { o <- optim(sqrt(S[j, ]), obj, sgn = sgn, method = "BFGS", control = list(maxit = 500, reltol = 1e-14)); b <- max(b, -o$value)
      o <- optim(o$par, obj, sgn = sgn, method = "Nelder-Mead", control = list(maxit = 3000, reltol = 1e-15)); b <- max(b, -o$value) }
    if (sgn == 1) best[1] <- b else best[2] <- -b
  }
  c(emax = max(C), emin = min(C), smax = best[1], smin = best[2], cmax = max(C2), cmin = min(C2), nf = length(cf))
}
run <- function(n, K, sing) { R <- t(replicate(n, one(K, sing)))
  cat(sprintf("K=%d sing=%s n=%d: search>enum(max) %d, search<enum(min) %d; worst excess %.2e / %.2e; search missed %d/%d; face needed (ctrl viol) %d/%d\n",
    K, paste(sing, collapse = ","), n, sum(R[, "smax"] > R[, "emax"] + 1e-7), sum(R[, "smin"] < R[, "emin"] - 1e-7),
    max(R[, "smax"] - R[, "emax"]), max(R[, "emin"] - R[, "smin"]),
    sum(R[, "emax"] > R[, "smax"] + 1e-5), sum(R[, "emin"] < R[, "smin"] - 1e-5),
    sum(R[, "emax"] > R[, "cmax"] + 1e-7), sum(R[, "emin"] < R[, "cmin"] - 1e-7))) }
run(150, 3, c(TRUE, TRUE)); run(150, 3, c(TRUE, FALSE)); run(150, 4, c(TRUE, TRUE)); run(60, 6, c(TRUE, TRUE))
