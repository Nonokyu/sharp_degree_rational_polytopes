# bounds.R
# g-formula, closed-form bias decomposition, per-stratum box restrictions on
# pi(z) = P(U = 1 | A = a, Y = y), and numerical identified-set computation.
#
# Status labels:
#   ate_bounds_reduced(): grid evaluation of the 2-D reduction (Prop. R1). It
#     evaluates feasible (closure) values only, so it is an INNER approximation:
#     reported lower may be too high and upper too low. Not certified.
#   ate_bounds_m0_closed(): closed form for u = 1 boxes (candidate derivation).
#   ate_bounds_brute(): 4-D grid over pi; feasible points only, therefore an
#     INNER approximation of the identified set.

# ---------------------------------------------------------------------------
# g-formula
# ---------------------------------------------------------------------------

# Core g-formula on latent (A, Y, U) masses m[a, y, u] (index 1 = value 0).
# Returns list(ate, status, diag). Zero-mass U strata contribute zero; a U
# stratum with positive mass but an empty treatment arm is a positivity failure.
gformula_ayu <- function(m, tol = 0) {
  ey <- c(EY0 = 0, EY1 = 0)
  diag <- list()
  status <- "ok"
  for (u in 1:2) {
    t_u <- sum(m[, , u])
    if (t_u <= tol) next
    t0u <- sum(m[1, , u]); t1u <- sum(m[2, , u])
    diag[[paste0("PA1_given_U", u - 1)]] <- t1u / t_u
    if (t0u <= tol || t1u <= tol) {
      status <- "positivity_violation"
      next
    }
    ey["EY1"] <- ey["EY1"] + t_u * m[2, 2, u] / t1u
    ey["EY0"] <- ey["EY0"] + t_u * m[1, 2, u] / t0u
  }
  ate <- if (status == "ok") unname(ey["EY1"] - ey["EY0"]) else NA_real_
  list(ate = ate, EY1 = unname(ey["EY1"]), EY0 = unname(ey["EY0"]),
       status = status, diag = diag)
}

ate_from_latent <- function(latent, tol = 0) {
  gformula_ayu(ayu_masses(latent), tol)
}

# n: named vector P(A=a, Y=y) over Z_LABELS; pi: named vector P(U=1 | z).
ayu_from_pi <- function(n, pi) {
  m <- array(0, dim = c(2, 2, 2))
  for (i in 1:4) {
    a <- Z_A[i] + 1L; y <- Z_Y[i] + 1L
    m[a, y, 2] <- n[[i]] * pi[[i]]
    m[a, y, 1] <- n[[i]] * (1 - pi[[i]])
  }
  m
}

ate_from_pi <- function(n, pi, tol = 0) gformula_ayu(ayu_from_pi(n, pi), tol)

# Closed-form decomposition (Lemma B1):
#   ATE = RD + (s0 - s1) * (n0 * Delta1 + n1 * Delta0),
#   s_a = P(U=1 | A=a),  Delta_a = P(Y=1|A=a,U=1) - P(Y=1|A=a,U=0)
#       = eps_a * (pi_a1 - s_a) / (s_a (1 - s_a)).
# Valid when 0 < s_a < 1 for a = 0, 1.
arm_s_delta <- function(n, pi) {
  as <- arm_summary(n)
  s0 <- as$eps0 * pi[["01"]] + (1 - as$eps0) * pi[["00"]]
  s1 <- as$eps1 * pi[["11"]] + (1 - as$eps1) * pi[["10"]]
  d0 <- as$eps0 * (pi[["01"]] - s0) / (s0 * (1 - s0))
  d1 <- as$eps1 * (pi[["11"]] - s1) / (s1 * (1 - s1))
  list(s0 = s0, s1 = s1, delta0 = d0, delta1 = d1)
}

ate_bias_form <- function(n, pi) {
  as <- arm_summary(n)
  sd <- arm_s_delta(n, pi)
  as$rd + (sd$s0 - sd$s1) * (as$n0 * sd$delta1 + as$n1 * sd$delta0)
}

# ---------------------------------------------------------------------------
# Per-stratum box restrictions on pi(z)
# ---------------------------------------------------------------------------

# Returns per-z lower/upper bounds for h(z) and pi(z) and a status.
#   M0 only:            h in [0, q00]
#   M1 (L, H given):    L q10 q01 <= q11 h <= H q10 q01   (cross-product form)
#   sens_min (optional): combined sensitivity P(W != 00 | U=1, z) >= sens_min,
#                        i.e. r / pi >= sens_min  <=>  pi <= r / sens_min.
pi_box <- function(obs, L = NULL, H = NULL, sens_min = NULL, tol = 1e-12) {
  s <- obs_summary(obs, tol)
  h_lo <- h_hi <- rep(NA_real_, 4); names(h_lo) <- names(h_hi) <- Z_LABELS
  note <- rep("", 4); names(note) <- Z_LABELS
  for (i in 1:4) {
    if (s$p[i] == 0) { note[i] <- "empty_stratum"; next }
    lo <- 0; hi <- s$q00[i]
    if (!is.null(L)) {
      if (is.null(H)) stop("give both L and H")
      prod_disc <- s$q10[i] * s$q01[i]
      if (s$q11[i] > 0) {
        lo <- max(lo, L * prod_disc / s$q11[i])
        hi <- min(hi, H * prod_disc / s$q11[i])
        if (prod_disc == 0) note[i] <- "q11>0, discordant cell empty: h forced to 0"
      } else if (prod_disc > 0 && L > 0) {
        lo <- 1; hi <- 0
        note[i] <- "q11=0 with q10*q01>0 and L>0: incompatible"
      } else {
        note[i] <- "q11=0 and q10*q01=0: no information from M1"
      }
    }
    if (!is.null(sens_min)) {
      if (sens_min <= 0 || sens_min > 1) stop("sens_min must be in (0, 1]")
      hi <- min(hi, s$r[i] / sens_min - s$r[i])
    }
    h_lo[i] <- lo; h_hi[i] <- hi
  }
  feasible <- all(is.na(h_lo) | h_lo <= h_hi + tol)
  list(h_lo = h_lo, h_hi = h_hi, pi_lo = s$r + h_lo, pi_hi = s$r + h_hi,
       n = s$p, status = if (feasible) "feasible" else "empty", note = note)
}

# ---------------------------------------------------------------------------
# Inner problem: range of Delta_a at fixed s_a (Lemma R0)
# ---------------------------------------------------------------------------

# Arm with outcome prevalence eps in (0,1); pi_{a1} in [lo1, up1] (Y=1 cell),
# pi_{a0} in [lo0, up0] (Y=0 cell). For s in the feasible range returns
# c(min, max) of Delta = eps (pi1 - s) / (s (1 - s)); at s in {0, 1} returns the
# one-sided limits (closure values).
delta_range <- function(eps, s, lo1, up1, lo0, up0, tol = 1e-12) {
  if (eps <= 0 || eps >= 1) return(c(0, 0))  # Delta_a = 0 if arm has no variation in Y
  s_lo <- eps * lo1 + (1 - eps) * lo0
  s_hi <- eps * up1 + (1 - eps) * up0
  if (s < s_lo - tol || s > s_hi + tol) return(c(NA_real_, NA_real_))
  # Closure limits: they depend on whether a cell is
  # pinned at its bound. s -> 1 requires up1 = up0 = 1; s -> 0 requires lo1 = lo0 = 0.
  if (s >= 1 - tol) {
    d_max <- if (lo0 < 1) eps else -(1 - eps)      # pi(a0) pinned at 1 => Delta = -(1-eps)/s
    d_min <- if (lo1 < 1) -(1 - eps) else eps      # pi(a1) pinned at 1 => Delta = eps/s
    return(c(d_min, d_max))
  }
  if (s <= tol) {
    d_max <- if (up1 > 0) 1 - eps else -eps        # pi(a1) pinned at 0 => Delta = -eps/(1-s)
    d_min <- if (up0 > 0) -eps else 1 - eps        # pi(a0) pinned at 0 => Delta = (1-eps)/(1-s)
    return(c(d_min, d_max))
  }
  p1_min <- max(lo1, (s - (1 - eps) * up0) / eps)
  p1_max <- min(up1, (s - (1 - eps) * lo0) / eps)
  f <- function(p1) eps * (p1 - s) / (s * (1 - s))
  c(f(p1_min), f(p1_max))
}

# ---------------------------------------------------------------------------
# Outer problem
# ---------------------------------------------------------------------------

# Objective over the closure in (s0, s1) after the inner problem is solved.
# side = +1 (upper) or -1 (lower).
reduced_objective <- function(s0, s1, n, lo, up, side) {
  as <- arm_summary(n)
  r0 <- delta_range(as$eps0, s0, lo[["01"]], up[["01"]], lo[["00"]], up[["00"]])
  r1 <- delta_range(as$eps1, s1, lo[["11"]], up[["11"]], lo[["10"]], up[["10"]])
  if (anyNA(r0) || anyNA(r1)) return(NA_real_)
  d <- s0 - s1
  if (d == 0) return(as$rd)
  pick <- if (side * d > 0) 2L else 1L   # maximise side * d * (...)
  as$rd + d * (as$n0 * r1[pick] + as$n1 * r0[pick])
}

# epsilon-positivity in (s0, s1): e <= P(A=1 | U=u) <= 1 - e for both u; both U strata
# must have positive mass.
eps_positive <- function(s0, s1, n, e) {
  as <- arm_summary(n)
  m1 <- as$n1 * s1 + as$n0 * s0
  m0 <- as$n1 * (1 - s1) + as$n0 * (1 - s0)
  # degenerate U (a U stratum with zero mass) is not allowed under C3e
  if (m1 <= 0 || m0 <= 0) return(FALSE)
  ok1 <- as$n1 * s1 / m1 >= e && as$n1 * s1 / m1 <= 1 - e
  ok0 <- as$n1 * (1 - s1) / m0 >= e && as$n1 * (1 - s1) / m0 <= 1 - e
  ok1 && ok0
}

# Inner approximation of the closure endpoints via the 2-D reduction (strict
# positivity: endpoints may be unattained; see Prop. R2).
ate_bounds_reduced <- function(n, lo, up, ngrid = 401, e = NULL, refine = TRUE) {
  if (anyNA(c(n, lo, up)) || any(lo > up)) stop("invalid box (NA or lo > up)")
  as <- arm_summary(n)
  st <- box_c3_status(n, lo, up)
  if (st$status == "degenerate_RD_only") {
    return(list(lower = as$rd, upper = as$rd, argmin_s = c(1, 1), argmax_s = c(1, 1),
                method = "C empty: only degenerate U is C3-feasible; I = {RD}"))
  }
  if (st$status == "empty") stop("no C3-feasible law in the box")
  rng <- function(eps, lo1, up1, lo0, up0) c(eps * lo1 + (1 - eps) * lo0, eps * up1 + (1 - eps) * up0)
  S0 <- rng(as$eps0, lo[["01"]], up[["01"]], lo[["00"]], up[["00"]])
  S1 <- rng(as$eps1, lo[["11"]], up[["11"]], lo[["10"]], up[["10"]])
  g0 <- seq(S0[1], S0[2], length.out = ngrid)
  g1 <- seq(S1[1], S1[2], length.out = ngrid)
  out <- list()
  for (side in c(1, -1)) {
    best <- -Inf; arg <- c(NA, NA)
    for (a in g0) for (b in g1) {
      if (!is.null(e) && !eps_positive(a, b, n, e)) next
      v <- side * reduced_objective(a, b, n, lo, up, side)
      if (!is.na(v) && v > best) { best <- v; arg <- c(a, b) }
    }
    if (refine && is.finite(best)) {
      # zoom grid: objective has kinks (piecewise inner solution), so use
      # repeated local grids rather than a gradient method
      w0 <- diff(S0) / (ngrid - 1); w1 <- diff(S1) / (ngrid - 1)
      for (it in 1:6) {
        z0 <- seq(max(S0[1], arg[1] - 2 * w0), min(S0[2], arg[1] + 2 * w0), length.out = 41)
        z1 <- seq(max(S1[1], arg[2] - 2 * w1), min(S1[2], arg[2] + 2 * w1), length.out = 41)
        for (a in z0) for (b in z1) {
          if (!is.null(e) && !eps_positive(a, b, n, e)) next
          v <- side * reduced_objective(a, b, n, lo, up, side)
          if (!is.na(v) && v > best) { best <- v; arg <- c(a, b) }
        }
        w0 <- w0 / 10; w1 <- w1 / 10
      }
    }
    out[[if (side == 1) "upper" else "lower"]] <- list(value = side * best, s = arg)
  }
  list(lower = out$lower$value, upper = out$upper$value,
       argmin_s = out$lower$s, argmax_s = out$upper$s,
       method = "2-D reduction, grid + zoom-grid search: INNER approximation (reported interval may be too narrow)")
}

# Brute force over a 4-D grid of pi (feasible points only; inner approximation).
ate_bounds_brute <- function(n, lo, up, ngrid = 31, e = NULL) {
  grids <- lapply(Z_LABELS, function(z) seq(lo[[z]], up[[z]], length.out = ngrid))
  G <- as.matrix(expand.grid(grids))
  colnames(G) <- Z_LABELS
  as <- arm_summary(n)
  s0 <- as$eps0 * G[, "01"] + (1 - as$eps0) * G[, "00"]
  s1 <- as$eps1 * G[, "11"] + (1 - as$eps1) * G[, "10"]
  interior <- s0 > 0 & s0 < 1 & s1 > 0 & s1 < 1
  G <- G[interior, , drop = FALSE]
  vals <- apply(G, 1, function(p) {
    if (!is.null(e)) {
      sd <- arm_s_delta(n, p)
      if (!eps_positive(sd$s0, sd$s1, n, e)) return(NA_real_)
    }
    ate_from_pi(n, p)$ate
  })
  list(lower = min(vals, na.rm = TRUE), upper = max(vals, na.rm = TRUE),
       n_points = sum(!is.na(vals)), method = "4-D grid over pi (inner approximation)")
}

# ---------------------------------------------------------------------------
# Feasibility guard for the C3 set
# ---------------------------------------------------------------------------

# C = B ∩ {0 < s0, s1 < 1} is non-empty iff S_a^- < 1 and S_a^+ > 0 for both arms.
# Otherwise the only C3-feasible laws are degenerate (U ≡ 1 or U ≡ 0), giving {RD},
# or there are none.
box_c3_status <- function(n, lo, up) {
  as <- arm_summary(n)
  S0 <- c(as$eps0 * lo[["01"]] + (1 - as$eps0) * lo[["00"]], as$eps0 * up[["01"]] + (1 - as$eps0) * up[["00"]])
  S1 <- c(as$eps1 * lo[["11"]] + (1 - as$eps1) * lo[["10"]], as$eps1 * up[["11"]] + (1 - as$eps1) * up[["10"]])
  if (S0[1] < 1 && S0[2] > 0 && S1[1] < 1 && S1[2] > 0) return(list(status = "interior", S0 = S0, S1 = S1))
  deg1 <- S0[2] == 1 && S1[2] == 1   # U ≡ 1 attainable
  deg0 <- S0[1] == 0 && S1[1] == 0   # U ≡ 0 attainable
  list(status = if (deg1 || deg0) "degenerate_RD_only" else "empty", S0 = S0, S1 = S1)
}

# ---------------------------------------------------------------------------
# Closed-form endpoints for boxes with u ≡ 1 (M0 and one-sided bands).
# Status: candidate derivation, pending human review. Requires
# (R), u ≡ 1, r_z < 1 in every cell (lo < 1), C non-empty. Values are closure
# values (sup / inf), not attained under strict C3.
# ---------------------------------------------------------------------------
phi_edge <- function(a, b, r, lo, hi) {
  t <- if (b > 0) sqrt(a * r / b) else hi
  t <- min(hi, max(lo, t))
  a * (1 - r / t) + b * (1 - t)
}

ate_bounds_m0_closed <- function(n, lo) {
  if (any(lo >= 1)) stop("closed form not established when some lo = 1")
  as <- arm_summary(n)
  up <- setNames(rep(1, 4), Z_LABELS)
  st <- box_c3_status(n, lo, up)
  if (st$status != "interior") stop("C3 set not interior: ", st$status)
  e0 <- as$eps0; e1 <- as$eps1
  A <- as$n0 * (1 - e1); B <- as$n1 * e0
  Ap <- as$n0 * e1; Bp <- as$n1 * (1 - e0)
  sup <- as$rd + max(phi_edge(A, B, lo[["10"]], st$S1[1], e1 + (1 - e1) * lo[["10"]]),
                     phi_edge(B, A, lo[["01"]], st$S0[1], 1 - e0 + e0 * lo[["01"]]))
  inf <- as$rd - max(phi_edge(Ap, Bp, lo[["11"]], st$S1[1], 1 - e1 + e1 * lo[["11"]]),
                     phi_edge(Bp, Ap, lo[["00"]], st$S0[1], e0 + (1 - e0) * lo[["00"]]))
  list(lower = inf, upper = sup, attained = FALSE,
       method = "closed form for u = 1 boxes (candidate derivation, pending human review)")
}
