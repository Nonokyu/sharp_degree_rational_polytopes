# solver.R
# Certified branch-and-bound solver for the identified set of the ATE (risk difference) under
#   M0 + per-z boxes on pi (e.g. a two-sided Gamma band on the lowest-level OR among U = 1)
#   + bounded outcome dependence of sensitivity (Lambda_Y)
#   + bounded treatment dependence of sensitivity (Lambda_A)
#   + C3e (epsilon-positivity, e > 0; degenerate U excluded).
#
# Coordinates: pi = (pi_00, pi_01, pi_10, pi_11), pi_z = P(U = 1 | A = a, Y = y); sigma_z = r_z / pi_z.
# Every restriction is a linear inequality in pi, so F = feasible set is a polytope.
# psi - RD = c_1 k_1(s) d_1 + c_0 k_0(s) d_0 with
#   s_a = (1 - eps_a) pi_a0 + eps_a pi_a1,  d_a = pi_a1 - s_a  (linear in pi),
#   c_1 = n_0 eps_1, c_0 = n_1 eps_0,
#   k_1 = (s_0 - s_1) / (s_1 (1 - s_1)),  k_0 = (s_0 - s_1) / (s_0 (1 - s_0)).
#   On (0,1)^2, k_1 and k_0 are increasing in s_0 and decreasing in s_1, so their ranges over a
#   box [l0,u0] x [l1,u1] are attained at (l0,u1) (minimum) and (u0,l1) (maximum).
# Prop. S3: for a box B of (s_0, s_1), on F_B = F ∩ {s(pi) in B},
#   psi - RD <= phi_B(pi) := sum_a c_a max(kl_a d_a, ku_a d_a),
# a convex piecewise-linear function, so max over F_B is attained at a vertex of F_B. Together
# with the interval bound |Delta_a| (used near s_a = 1) this gives valid upper bounds that converge
# as boxes shrink. Vertices of F_B are feasible points and give inner values (incumbents).
# Output per endpoint: inner (attained by a feasible witness, or the closure value RD at pi == 1) and
# outer (valid bound up to floating-point rounding); gap <= tol on convergence.

# ---- constraint system in pi ------------------------------------------------
# Rows: G pi <= b. Names kept for diagnostics.
cert_constraints <- function(n, r, plo, phi, LY = Inf, LA = Inf, LA_pairs = c("same_y", "all"), e) {
  LA_pairs <- match.arg(LA_pairs)
  stopifnot(length(r) == 4, length(plo) == 4, length(phi) == 4)
  if (!is.numeric(e) || length(e) != 1 || e <= 0 || e >= 0.5) stop("e must be in (0, 0.5): the certified solver requires C3e")
  if ((is.finite(LY) || is.finite(LA)) && any(r <= 0)) stop("finite Lambda requires r_z > 0 in every stratum")
  if (LY < 1 || LA < 1) stop("Lambda must be >= 1")
  if (any(plo > phi + 1e-15)) return(NULL)               # empty per-z box
  G <- NULL; b <- NULL; nm <- NULL
  add <- function(g, bb, name) { G <<- rbind(G, g); b <<- c(b, bb); nm <<- c(nm, name) }
  I4 <- diag(4)
  for (i in 1:4) {
    add(-I4[i, ], -plo[i], paste0("lo_", Z_LABELS[i]))
    add(I4[i, ], phi[i], paste0("hi_", Z_LABELS[i]))
  }
  # sigma_i / sigma_j <= L  <=>  r_i pi_j - L r_j pi_i <= 0
  ratio <- function(i, j, L, tag) {
    g <- numeric(4); g[j] <- r[i]; g[i] <- g[i] - L * r[j]; add(g, 0, tag)
  }
  if (is.finite(LY)) for (a in 0:1) {
    i0 <- 2 * a + 1; i1 <- 2 * a + 2
    ratio(i1, i0, LY, paste0("LY_", a, "_1/0")); ratio(i0, i1, LY, paste0("LY_", a, "_0/1"))
  }
  if (is.finite(LA)) {
    pairs <- if (LA_pairs == "same_y") rbind(c(1, 3), c(2, 4)) else as.matrix(expand.grid(c(1, 2), c(3, 4)))
    for (k in seq_len(nrow(pairs))) {
      i <- pairs[k, 1]; j <- pairs[k, 2]
      ratio(j, i, LA, paste0("LA_", Z_LABELS[j], "/", Z_LABELS[i])); ratio(i, j, LA, paste0("LA_", Z_LABELS[i], "/", Z_LABELS[j]))
    }
  }
  # C3e: e <= P(A=1 | U=u) <= 1 - e, u = 1: masses n_z pi_z; u = 0: masses n_z (1 - pi_z)
  arm1 <- c(0, 0, 1, 1)
  m <- n
  # u = 1:  e * sum(m pi) - sum(arm1 m pi) <= 0 ;  sum(arm1 m pi) - (1-e) sum(m pi) <= 0
  add(e * m - arm1 * m, 0, "C3e_U1_lo"); add(arm1 * m - (1 - e) * m, 0, "C3e_U1_hi")
  # u = 0: same with (1 - pi): linear in pi with constant terms moved to b
  #   e*sum(m(1-pi)) - sum(arm1 m (1-pi)) <= 0  <=>  -(e m - arm1 m) pi <= -(e sum m - sum arm1 m)
  add(-(e * m - arm1 * m), -(e * sum(m) - sum(arm1 * m)), "C3e_U0_lo")
  add(-(arm1 * m - (1 - e) * m), -(sum(arm1 * m) - (1 - e) * sum(m)), "C3e_U0_hi")
  # normalise rows (tolerances are then absolute distances in pi)
  sc <- sqrt(rowSums(G^2)); keep <- sc > 0
  list(G = G[keep, , drop = FALSE] / sc[keep], b = b[keep] / sc[keep], names = nm[keep])
}

# s-box rows: l_a <= s_a(pi) <= u_a
sbox_rows <- function(n, box) {
  as <- arm_summary(n)
  g0 <- c(1 - as$eps0, as$eps0, 0, 0); g1 <- c(0, 0, 1 - as$eps1, as$eps1)
  G <- rbind(-g0, g0, -g1, g1); b <- c(-box[1], box[2], -box[3], box[4])
  sc <- sqrt(rowSums(G^2)); list(G = G / sc, b = b / sc)
}

# ---- vectorised vertex enumeration in R^4 ------------------------------------
.combo_cache <- new.env()
combos4 <- function(m) {
  key <- as.character(m)
  if (is.null(.combo_cache[[key]])) .combo_cache[[key]] <- t(combn(m, 4))
  .combo_cache[[key]]
}
det3v <- function(a, b, c) {   # a, b, c: K x 3 rows
  a[, 1] * (b[, 2] * c[, 3] - b[, 3] * c[, 2]) - a[, 2] * (b[, 1] * c[, 3] - b[, 3] * c[, 1]) +
    a[, 3] * (b[, 1] * c[, 2] - b[, 2] * c[, 1])
}
det4v <- function(R1, R2, R3, R4) {
  out <- 0
  for (j in 1:4) out <- out + (-1)^(j + 1) * R1[, j] * det3v(R2[, -j, drop = FALSE], R3[, -j, drop = FALSE], R4[, -j, drop = FALSE])
  out
}
# All vertices of {x : G x <= b}, G normalised, among the 4-row subsets in C (default: all).
# Returns K x 4 matrix (possibly 0 rows).
vertices4 <- function(G, b, C = NULL, tol = 1e-10, dtol = 1e-12) {
  m <- nrow(G); if (m < 4) return(matrix(numeric(0), 0, 4))
  if (is.null(C)) C <- combos4(m)
  if (nrow(C) == 0) return(matrix(numeric(0), 0, 4))
  R <- lapply(1:4, function(k) G[C[, k], , drop = FALSE]); B <- sapply(1:4, function(k) b[C[, k]])
  if (!is.matrix(B)) B <- matrix(B, 1)
  D <- det4v(R[[1]], R[[2]], R[[3]], R[[4]])
  ok <- abs(D) > dtol
  if (!any(ok)) return(matrix(numeric(0), 0, 4))
  R <- lapply(R, function(x) x[ok, , drop = FALSE]); B <- B[ok, , drop = FALSE]; D <- D[ok]
  X <- matrix(0, sum(ok), 4)
  for (j in 1:4) {
    Rj <- lapply(1:4, function(k) { x <- R[[k]]; x[, j] <- B[, k]; x })
    X[, j] <- det4v(Rj[[1]], Rj[[2]], Rj[[3]], Rj[[4]]) / D
  }
  viol <- G %*% t(X) - b
  feas <- colSums(viol > tol) == 0
  X[feas, , drop = FALSE]
}

# 4-row subsets of rbind(base (m rows), s-box (rows m+1..m+4: s0 lo, s0 hi, s1 lo, s1 hi)) that use
# at least one s-box row (at most one per arm; parallel rows of one arm never meet).
combos_sbox <- function(m) {
  key <- paste0("sb", m)
  if (is.null(.combo_cache[[key]])) {
    c3 <- t(combn(m, 3)); c2 <- t(combn(m, 2))
    one <- do.call(rbind, lapply(m + 1:4, function(j) cbind(c3, j)))
    two <- do.call(rbind, lapply(list(c(1, 3), c(1, 4), c(2, 3), c(2, 4)), function(jj) cbind(c2, m + jj[1], m + jj[2])))
    .combo_cache[[key]] <- rbind(one, two)
  }
  .combo_cache[[key]]
}

# ---- objective pieces ---------------------------------------------------------
psi_parts <- function(n, X) {   # X: K x 4 (pi rows). Returns s0, s1, d0, d1.
  as <- arm_summary(n)
  s0 <- (1 - as$eps0) * X[, 1] + as$eps0 * X[, 2]; s1 <- (1 - as$eps1) * X[, 3] + as$eps1 * X[, 4]
  list(s0 = s0, s1 = s1, d0 = X[, 2] - s0, d1 = X[, 4] - s1,
       c0 = as$n1 * as$eps0, c1 = as$n0 * as$eps1, rd = as$rd)
}
psi_rows <- function(n, X) {    # psi at pi rows; NA where s_a in {0, 1}
  p <- psi_parts(n, X)
  v <- p$rd + p$c1 * (p$s0 - p$s1) / (p$s1 * (1 - p$s1)) * p$d1 + p$c0 * (p$s0 - p$s1) / (p$s0 * (1 - p$s0)) * p$d0
  v[p$s0 >= 1 - 1e-12 | p$s1 >= 1 - 1e-12 | p$s0 <= 1e-12 | p$s1 <= 1e-12] <- NA
  v
}

# ---- bounds on a box (for maximising sgn * psi) ---------------------------------
# ---- shared helpers -------------------------------------------------------------------
is_one <- function(X) (1 - X[, 1]) <= 1e-12 & (1 - X[, 2]) <= 1e-12 & (1 - X[, 3]) <= 1e-12 & (1 - X[, 4]) <= 1e-12

# vertices of F ∩ {extra rows}: vertices of F satisfying the extra rows, plus vertices using >= 1
# extra row (at most one per arm; see combos_sbox). `extra` = list(G, b) with 4 rows ordered
# (arm 0 lo, arm 0 hi, arm 1 lo, arm 1 hi).
restricted_vertices <- function(base, extra, Vb) {
  G <- rbind(base$G, extra$G); b <- c(base$b, extra$b)
  inb <- if (nrow(Vb)) colSums((extra$G %*% t(Vb) - extra$b) > 1e-10) == 0 else logical(0)
  rbind(Vb[inb, , drop = FALSE], vertices4(G, b, combos_sbox(nrow(base$G))))
}

# incumbent from a set of feasible vertices: best sgn*psi, or the closure value RD at pi == 1
incumbent <- function(n, V, sgn) {
  vals <- sgn * psi_rows(n, V); one <- is_one(V)
  inc <- suppressWarnings(max(vals, na.rm = TRUE)); arg <- if (is.finite(inc)) V[which.max(vals), ] else NULL
  att <- TRUE
  rd <- arm_summary(n)$rd
  if (any(one) && sgn * rd > inc) { inc <- sgn * rd; arg <- V[which(one)[1], ]; att <- FALSE }
  list(inc = inc, arg = arg, attained = att)
}

# ---- s-space bounds on a box (for maximising sgn * psi) -------------------------------
box_eval <- function(base, n, box, sgn, Vb) {
  V <- restricted_vertices(base, sbox_rows(n, box), Vb)
  if (nrow(V) == 0) return(list(empty = TRUE))
  p <- psi_parts(n, V)
  as <- arm_summary(n)
  icb <- incumbent(n, V, sgn)
  # (a) interval bound valid on all of F_B
  l0 <- box[1]; u0 <- box[2]; l1 <- box[3]; u1 <- box[4]
  dl <- -as$n0 * (1 - as$eps1) / l1 - as$n1 * (1 - as$eps0) / l0
  du <- as$n0 * as$eps1 / l1 + as$n1 * as$eps0 / l0
  q <- c((l0 - u1) * dl, (l0 - u1) * du, (u0 - l1) * dl, (u0 - l1) * du)
  ub_a <- if (sgn > 0) max(q) else -min(q)
  # (b) bound via k-ranges (Prop. S4; needs u_a < 1)
  ub_b <- Inf
  if (u0 < 1 && u1 < 1) {
    k1l <- (l0 - u1) / (u1 * (1 - u1)); k1u <- (u0 - l1) / (l1 * (1 - l1))
    k0l <- (l0 - u1) / (l0 * (1 - l0)); k0u <- (u0 - l1) / (u0 * (1 - u0))
    if (sgn < 0) { t <- -k1u; k1u <- -k1l; k1l <- t; t <- -k0u; k0u <- -k0l; k0l <- t }
    ok <- !is_one(V)
    phi <- p$c1 * pmax(k1l * p$d1, k1u * p$d1) + p$c0 * pmax(k0l * p$d0, k0u * p$d0)
    ub_b <- max(phi[ok], -Inf)
  }
  c(list(empty = FALSE, ub = sgn * p$rd + min(ub_a, ub_b)), icb)
}

# ---- lambda-space bounds on a box ----
# psi - RD = (1 - t) c1 rho1 + (1/t - 1) c0 rho0,  t = (1 - s0)/(1 - s1),
# rho_a = lambda_a / ((1 - eps_a) + eps_a lambda_a) - 1 (increasing),  lambda_a = pi_a1 / pi_a0.
rho_of <- function(lam, eps) lam / ((1 - eps) + eps * lam) - 1
lam_rows <- function(box) {   # l_a pi_a0 - pi_a1 <= 0 ; pi_a1 - u_a pi_a0 <= 0
  G <- rbind(c(box[1], -1, 0, 0), c(-box[2], 1, 0, 0), c(0, 0, box[3], -1), c(0, 0, -box[4], 1))
  sc <- sqrt(rowSums(G^2)); list(G = G / sc, b = rep(0, 4))
}
o1_max <- function(a, b, tl, tu, sgn) {   # max over t in [tl, tu] of sgn*((1 - t) a + (1/t - 1) b); returns c(value, t)
  cand <- c(tl, tu)
  if (a * b < 0) { ts <- sqrt(-b / a); if (ts > tl && ts < tu) cand <- c(cand, ts) }
  v <- sgn * ((1 - cand) * a + (1 / cand - 1) * b)
  c(max(v), cand[which.max(v)])
}
lam_eval <- function(base, n, box, sgn, Vb) {
  V <- restricted_vertices(base, lam_rows(box), Vb)
  if (nrow(V) == 0) return(list(empty = TRUE))
  as <- arm_summary(n)
  one <- is_one(V)
  if (all(one)) return(list(empty = TRUE))            # only pi == 1: no point of the model here
  p <- psi_parts(n, V)
  x0 <- 1 - p$s0; x1 <- 1 - p$s1
  tt <- x0[!one] / x1[!one]; tl <- min(tt); tu <- max(tt)
  c1 <- as$n0 * as$eps1; c0 <- as$n1 * as$eps0
  A <- c1 * rho_of(box[3:4], as$eps1); B <- c0 * rho_of(box[1:2], as$eps0)
  best <- c(-Inf, NA)
  for (a in A) for (b in B) { m <- o1_max(a, b, tl, tu, sgn); if (m[1] > best[1]) best <- m }
  icb <- incumbent(n, V, sgn)
  # extra incumbent: the point with t = argmax t on the segment between the t-extreme vertices
  W <- V[!one, , drop = FALSE]; vlo <- W[which.min(tt), ]; vhi <- W[which.max(tt), ]
  T <- best[2]; x0l <- x0[!one][which.min(tt)]; x1l <- x1[!one][which.min(tt)]
  x0h <- x0[!one][which.max(tt)]; x1h <- x1[!one][which.max(tt)]
  den <- (x0h - x0l) - T * (x1h - x1l)
  if (is.finite(T) && abs(den) > 1e-15) {
    th <- min(1, max(0, (T * x1l - x0l) / den)); pt <- (1 - th) * vlo + th * vhi
    v <- sgn * psi_rows(n, matrix(pt, 1))
    if (!is.na(v) && v > icb$inc) { icb$inc <- v; icb$arg <- pt; icb$attained <- TRUE }
  }
  c(list(empty = FALSE, ub = sgn * as$rd + best[1]), icb)
}

# ---- generic best-first branch and bound -------------------------------------------------
# space = "s": boxes in (s0, s1); space = "lambda": boxes in (lambda0, lambda1).
# Returns inner (attained or closure value), outer (valid bound: max of the incumbent, open-box UBs
# and pruned-box UBs), status.
bnb <- function(base, n, V0, sgn, tol, max_iter, space, init = NULL) {
  p0 <- psi_parts(n, V0)
  if (space == "s") {
    box0 <- c(min(p0$s0), max(p0$s0), min(p0$s1), max(p0$s1)); evalf <- box_eval
  } else {
    l0 <- V0[, 2] / V0[, 1]; l1 <- V0[, 4] / V0[, 3]     # lambda range over F: attained at vertices
    box0 <- c(min(l0), max(l0), min(l1), max(l1)); evalf <- lam_eval
  }
  ev <- evalf(base, n, box0, sgn, V0)
  if (ev$empty) return(list(status = "empty"))
  boxes <- list(box0); ubs <- ev$ub
  best <- ev$inc; arg <- ev$arg; att <- ev$attained
  # warm start: a feasible value found by another search (valid incumbent)
  if (!is.null(init) && init$inner > best) { best <- init$inner; arg <- init$witness; att <- init$attained }
  pruned_max <- -Inf
  it <- 0
  repeat {
    drop <- ubs <= best + tol
    if (any(drop)) pruned_max <- max(pruned_max, ubs[drop])
    boxes <- boxes[!drop]; ubs <- ubs[!drop]
    if (length(boxes) == 0 || it >= max_iter) break
    k <- which.max(ubs); bx <- boxes[[k]]; boxes <- boxes[-k]; ubs <- ubs[-k]
    it <- it + 1
    w0 <- bx[2] - bx[1]; w1 <- bx[4] - bx[3]
    if (space == "lambda") { w0 <- log(bx[2] / bx[1]); w1 <- log(bx[4] / bx[3]) }
    kids <- if (w0 >= w1) list(c(bx[1], (bx[1] + bx[2]) / 2, bx[3:4]), c((bx[1] + bx[2]) / 2, bx[2], bx[3:4]))
            else list(c(bx[1:2], bx[3], (bx[3] + bx[4]) / 2), c(bx[1:2], (bx[3] + bx[4]) / 2, bx[4]))
    for (kb in kids) {
      ev <- evalf(base, n, kb, sgn, V0)
      if (ev$empty) next
      if (ev$inc > best) { best <- ev$inc; arg <- ev$arg; att <- ev$attained }
      boxes[[length(boxes) + 1]] <- kb; ubs <- c(ubs, ev$ub)
    }
  }
  outer <- max(best, pruned_max, if (length(ubs)) max(ubs) else -Inf)
  list(status = if (length(boxes) == 0) "certified" else "not_converged",
       inner = best, outer = outer, witness = setNames(arg, Z_LABELS), attained = att, iterations = it)
}

# ---- main entry --------------------------------------------------------------------------
# plo/phi: per-z bounds on pi (named by Z_LABELS), r <= plo <= phi <= 1.
# method "hybrid" (default): lambda-space search, then s-space search if needed; the endpoint
# enclosure is [max of inners, min of outers].
# Returns the closure of the identified set psi(F minus pi==1) as [lower, upper] (inner values,
# attained unless *_attained is FALSE) with outer bounds lower_outer, upper_outer.
# "certified" = outer - inner <= tol at both ends: a numerically certified enclosure
# (floating point, feasibility tolerance 1e-10, no interval arithmetic).
cert_bounds <- function(n, r, plo, phi, LY = Inf, LA = Inf, LA_pairs = c("same_y", "all"), e = 0.05,
                        tol = 1e-6, max_iter = 20000, method = c("hybrid", "s", "lambda")) {
  LA_pairs <- match.arg(LA_pairs); method <- match.arg(method)
  if (anyNA(c(n, r, plo, phi))) stop("NA input")
  if (any(n <= 0) || abs(sum(n) - 1) > 1e-9) stop("n must be positive and sum to 1")
  if (any(r <= 0)) stop("solver requires r_z > 0 in every stratum")
  if (any(plo < r - 1e-12) || any(phi > 1 + 1e-12)) stop("need r <= plo and phi <= 1")
  base <- cert_constraints(n, r, plo, phi, LY, LA, LA_pairs, e)
  if (is.null(base)) return(list(status = "empty", lower = NA, upper = NA))
  V0 <- vertices4(base$G, base$b)
  if (nrow(V0) == 0) return(list(status = "empty", lower = NA, upper = NA))
  if (all(is_one(V0))) return(list(status = "degenerate_only", lower = NA, upper = NA))
  one_end <- function(sgn) {
    res <- list()
    if (method %in% c("hybrid", "lambda")) res$lambda <- bnb(base, n, V0, sgn, tol, max_iter, "lambda")
    if (method == "s" || (method == "hybrid" && res$lambda$status != "certified"))
      res$s <- bnb(base, n, V0, sgn, tol, max_iter, "s", init = res$lambda)
    inn <- sapply(res, `[[`, "inner"); out <- sapply(res, `[[`, "outer")
    k <- which.max(inn)
    list(inner = sgn * max(inn), outer = sgn * min(out), certified = min(out) - max(inn) <= tol,
         witness = res[[k]]$witness, attained = res[[k]]$attained,
         iterations = sapply(res, `[[`, "iterations"))
  }
  up <- one_end(+1); lo <- one_end(-1)
  list(status = if (up$certified && lo$certified) "certified" else "not_converged",
       lower = lo$inner, upper = up$inner, lower_outer = lo$outer, upper_outer = up$outer,
       lower_attained = lo$attained, upper_attained = up$attained,
       witness_lower = lo$witness, witness_upper = up$witness,
       iterations = list(lower = lo$iterations, upper = up$iterations))
}

# Per-z pi bounds from a two-sided band on the lowest-level OR among U = 1, in cross-product form:
#   G_lo q_10 q_01 <= q_11 h <= G_hi q_10 q_01.
# q: list of (K1+1) x (K2+1) observed pattern tables per z (conditional on z), in Z_LABELS order.
# zero = "drop": if q_10, q_01 or q_11 is zero the restriction is dropped for that z (h free).
# zero = "strict": cross-product form as in pi_box (q_11 = 0 with q_10 q_01 > 0 and G_lo > 0 is
# incompatible; q_11 > 0 with q_10 q_01 = 0 pins h at 0 when G_hi < Inf).
gamma_pi_bounds <- function(r, q, G_lo = 1, G_hi = Inf, zero = c("drop", "strict")) {
  zero <- match.arg(zero)
  if (G_lo < 0 || G_hi < G_lo) stop("need 0 <= G_lo <= G_hi")
  plo <- r; phi <- setNames(rep(1, 4), Z_LABELS); note <- setNames(rep("", 4), Z_LABELS)
  for (i in 1:4) {
    qq <- q[[i]]; num <- qq[2, 1] * qq[1, 2]; den <- qq[2, 2]
    if (num > 0 && den > 0) {
      cz <- num / den
      plo[i] <- r[i] + G_lo * cz
      phi[i] <- if (is.finite(G_hi)) min(1, r[i] + G_hi * cz) else 1
    } else if (zero == "drop") {
      note[i] <- "zero cell: Gamma restriction dropped"
    } else if (den == 0) {
      if (num > 0 && G_lo > 0) { plo[i] <- 1; phi[i] <- 0; note[i] <- "incompatible" }
    } else {                      # den > 0, num == 0: h q11 <= 0
      if (is.finite(G_hi)) phi[i] <- r[i]
      note[i] <- "discordant cell empty: h pinned at 0"
    }
  }
  list(plo = plo, phi = phi, note = note)
}
