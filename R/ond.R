# ond.R
# Identified set under M0 + outcome-nondifferential sensitivity with bounded
# treatment dependence, OND(Lambda).
#
# Key reduction (candidate derivation):
#   Delta_a = kappa_a / (1 - s_a),  and  psi = RD + (alpha - beta) + beta / t - alpha * t,
#   t = (1 - s0) / (1 - s1) = P(U=0 | A=0) / P(U=0 | A=1),
#   alpha = n0 * kappa_1, beta = n1 * kappa_0,
#   kappa_a = P(Y=1 | A=a, W*=1) - P(Y=1 | A=a).
# The feasible (s0, s1) set is a convex polygon; t is linear-fractional, so its
# range is attained at polygon vertices. Hence the bounds are exact (closed form
# up to vertex enumeration), not a grid approximation.

# Per-arm observed summaries. r: P(W* = 1 | z) named by Z_LABELS.
ond_arm <- function(n, r) {
  as <- arm_summary(n)
  R0 <- (n[["00"]] * r[["00"]] + n[["01"]] * r[["01"]]) / as$n0
  R1 <- (n[["10"]] * r[["10"]] + n[["11"]] * r[["11"]]) / as$n1
  k0 <- as$eps0 * (r[["01"]] - R0) / R0
  k1 <- as$eps1 * (r[["11"]] - R1) / R1
  c(as, list(R0 = R0, R1 = R1, kappa0 = k0, kappa1 = k1,
             alpha = as$n0 * k1, beta = as$n1 * k0))
}

psi_of_t <- function(t, a) a$rd + (a$alpha - a$beta) + a$beta / t - a$alpha * t

# Vertices of a 2-D polygon {x : G x <= b} (small, dense enumeration of line pairs).
polygon_vertices <- function(G, b, tol = 1e-12) {
  V <- NULL
  m <- nrow(G)
  for (i in 1:(m - 1)) for (j in (i + 1):m) {
    M <- G[c(i, j), ]
    if (abs(det(M)) < 1e-14) next
    x <- solve(M, b[c(i, j)])
    if (all(G %*% x <= b + tol)) V <- rbind(V, x)
  }
  V
}

# Feasible region in (s0, s1).
#   hlo: per-z lower bound on h(z) (e.g. from TP2; default 0), conditional scale.
#   Lambda: bound on sigma1/sigma0 (Inf allowed).
#   e: C3e level (NULL = strict C3; the returned range is then the closure).
ond_region <- function(n, r, hlo = setNames(rep(0, 4), Z_LABELS), Lambda = Inf, e = NULL) {
  a <- ond_arm(n, r)
  if (a$R0 <= 0 || a$R1 <= 0) stop("R_a = 0 in some arm: not handled")
  lo_s <- function(z, R) if (r[[z]] > 0) R * (r[[z]] + hlo[[z]]) / r[[z]] else if (hlo[[z]] > 0) Inf else R
  s0lo <- max(lo_s("00", a$R0), lo_s("01", a$R0)); s1lo <- max(lo_s("10", a$R1), lo_s("11", a$R1))
  s0hi <- a$R0 / max(r[["00"]], r[["01"]]);         s1hi <- a$R1 / max(r[["10"]], r[["11"]])
  G <- rbind(c(-1, 0), c(1, 0), c(0, -1), c(0, 1)); b <- c(-s0lo, s0hi, -s1lo, s1hi)
  if (is.finite(Lambda)) {
    # sigma1/sigma0 = (R1/s1)/(R0/s0) = (R1 s0)/(R0 s1) in [1/Lambda, Lambda]
    G <- rbind(G, c(-a$R1, a$R0 / Lambda), c(a$R1, -Lambda * a$R0)); b <- c(b, 0, 0)
  }
  if (!is.null(e)) {
    n0 <- a$n0; n1 <- a$n1
    # U=1: e (n1 s1 + n0 s0) <= n1 s1 <= (1-e)(n1 s1 + n0 s0)
    G <- rbind(G, c(e * n0, -(1 - e) * n1), c(-(1 - e) * n0, e * n1)); b <- c(b, 0, 0)
    # U=0 with x_a = 1 - s_a: e (n1 x1 + n0 x0) <= n1 x1 <= (1-e)(...)
    #   e n0 (1-s0) - (1-e) n1 (1-s1) <= 0  ->  -e n0 s0 + (1-e) n1 s1 <= -e n0 + (1-e) n1
    G <- rbind(G, c(-e * n0, (1 - e) * n1), c((1 - e) * n0, -e * n1))
    b <- c(b, -e * n0 + (1 - e) * n1, (1 - e) * n0 - e * n1)
  }
  V <- polygon_vertices(G, b)
  list(arm = a, G = G, b = b, vertices = V, empty = is.null(V) || nrow(V) == 0,
       box = c(s0lo = s0lo, s0hi = s0hi, s1lo = s1lo, s1hi = s1hi))
}

ond_bounds <- function(n, r, hlo = setNames(rep(0, 4), Z_LABELS), Lambda = Inf, e = NULL, tol = 1e-9) {
  if (anyNA(c(n, r, hlo))) stop("NA input")
  if (Lambda < 1) stop("Lambda must be >= 1")
  if (!is.null(e) && (e <= 0 || e >= 0.5)) stop("e must be in (0, 0.5)")
  if (any(r < 0 | r > 1)) stop("r must be in [0, 1]")
  if (any(r == 0 & hlo > 0)) return(list(status = "empty", lower = NA, upper = NA))
  # Under strict C3, r(a,0) = r(a,1) (kappa_a = 0) lets s_a reach 1; the strict-C3
  # set is discontinuous there.
  flat <- c(abs(r[["00"]] - r[["01"]]) <= tol * max(r[c("00","01")]),
            abs(r[["10"]] - r[["11"]]) <= tol * max(r[c("10","11")]))
  if (is.null(e) && any(flat)) stop("strict C3 with r(a,0) = r(a,1): not covered by the closed form (use C3e)")
  reg <- ond_region(n, r, hlo, Lambda, e)
  if (reg$empty) return(list(status = "empty", lower = NA, upper = NA))
  a <- reg$arm; V <- reg$vertices
  if (any(V >= 1 - 1e-12)) stop("s_a = 1 reachable: t undefined (not handled)")
  if (abs(a$alpha) < 1e-15 && abs(a$beta) < 1e-15)
    return(list(status = "ok", lower = a$rd, upper = a$rd, t_range = NA, arm = a, vertices = V,
                method = "kappa_0 = kappa_1 = 0: psi = RD"))
  tt <- (1 - V[, 1]) / (1 - V[, 2])
  trng <- range(tt)
  cand <- trng
  if (a$alpha * a$beta < 0) {
    ts <- sqrt(-a$beta / a$alpha)
    if (ts > trng[1] && ts < trng[2]) cand <- c(cand, ts)
  }
  v <- psi_of_t(cand, a)
  list(status = "ok", lower = min(v), upper = max(v), t_range = trng,
       arm = a, vertices = V,
       method = "OND closed form: psi(t) on vertex-enumerated t-range (candidate)")
}

# ---------------------------------------------------------------------------
# TP2 among U = 1 for one stratum (candidate derivation, pending human review). q: (K1+1) x (K2+1) matrix of conditional pattern probabilities
# P(W1 = j, W2 = k | z), rows/cols indexed by level 0..K. TP2 is defined by ALL 2x2
# minors. TP2 of the U = 1 table  <=>  (T-obs) all minors not involving cell (0,0)
# are >= 0, and h >= q_j0 q_0k / q_jk for all j, k >= 1; under T-obs the binding
# pair is (1,1) at the lowest non-empty levels.
# Returns list(status = "ok" | "rejected", hlo).
tp2_stratum <- function(q, tol = 1e-12) {
  K1 <- nrow(q); K2 <- ncol(q)
  for (j in 1:(K1 - 1)) for (jp in (j + 1):K1) for (k in 1:(K2 - 1)) for (kp in (k + 1):K2) {
    if (j == 1 && k == 1) next                     # minor involving cell (0,0): constrains h
    if (q[j, k] * q[jp, kp] < q[j, kp] * q[jp, k] - tol) return(list(status = "rejected", hlo = NA))
  }
  rows <- 2:K1; cols <- 2:K2
  need <- outer(q[rows, 1], q[1, cols])            # q_j0 q_0k
  if (any(q[rows, cols] == 0 & need > 0)) return(list(status = "rejected", hlo = NA))
  ok <- q[rows, cols] > 0
  hlo <- if (any(ok)) max(need[ok] / q[rows, cols][ok]) else 0
  list(status = "ok", hlo = hlo)
}
