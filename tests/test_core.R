# Deterministic tests for the Phase 1 core.
# Run from the project root:  Rscript tests/run_tests.R
library(testthat)

mk_obs <- function(n, qc_list) {
  o <- array(0, rep(2L, 4L), dimnames = obs_dimnames())
  for (i in 1:4) o[Z_A[i] + 1, Z_Y[i] + 1, , ] <- n[i] * qc_list[[i]]
  o
}
# conditional pattern matrix [W1, W2]: q00, q01 (W1=0,W2=1), q10, q11
qmat <- function(q00, q01, q10, q11) matrix(c(q00, q10, q01, q11), 2, 2)

ce_n <- c("00" = 3/10, "01" = 1/5, "10" = 1/5, "11" = 3/10)
ce_q <- qmat(5/8, 1/8, 1/8, 1/8)
ce_obs <- mk_obs(ce_n, rep(list(ce_q), 4))
ce_h <- list(T1 = c(1/8, 1/8, 1/8, 1/8),
             T2 = c(1/4, 1/4, 1/16, 1/4),
             T3 = c(1/16, 1/16, 1/4, 1/16))

test_that("validation rejects non-normalised and negative tables", {
  bad <- ce_obs; bad[1, 1, 1, 1] <- bad[1, 1, 1, 1] + 0.01
  expect_error(obs_summary(bad), "sum to 1")
  bad2 <- ce_obs; bad2[1, 1, 1, 1] <- -0.01; bad2[2, 2, 2, 2] <- bad2[2, 2, 2, 2] + 0.01
  expect_error(obs_summary(bad2), "negative")
})

test_that("latent round trip reproduces every observed cell and satisfies M0", {
  for (h in ce_h) {
    lat <- complete_latent(ce_obs, h)
    expect_true(satisfies_m0(lat))
    expect_equal(latent_to_observed(lat), ce_obs, tolerance = 1e-15)
  }
})

test_that("complete_latent refuses h outside [0, q00] (no clipping)", {
  expect_error(complete_latent(ce_obs, c(0.7, 0.1, 0.1, 0.1)), "outside")
  expect_error(complete_latent(ce_obs, c(-0.01, 0.1, 0.1, 0.1)), "outside")
})

test_that("observational-equivalence counterexample (Gamma = 2): same law, different ATE", {
  ates <- sapply(ce_h, function(h) ate_from_latent(complete_latent(ce_obs, h))$ate)
  expect_equal(unname(ates), c(1/5, 91/440, 551/2665), tolerance = 1e-14)
  box <- pi_box(ce_obs, L = 1/2, H = 2)
  for (h in ce_h) {
    expect_true(all(h >= box$h_lo - 1e-15 & h <= box$h_hi + 1e-15))
  }
})

test_that("closed-form decomposition equals the g-formula", {
  set.seed(101)
  for (k in 1:500) {
    n <- prop.table(runif(4)); names(n) <- Z_LABELS
    p <- runif(4); names(p) <- Z_LABELS
    expect_equal(ate_from_pi(n, p)$ate, ate_bias_form(n, p), tolerance = 1e-12)
  }
})

test_that("positivity failures are flagged, zero-mass U strata are allowed", {
  n <- ce_n
  expect_equal(ate_from_pi(n, c("00" = 1, "01" = 1, "10" = 0.5, "11" = 0.5))$status,
               "positivity_violation")
  r <- ate_from_pi(n, c("00" = 1, "01" = 1, "10" = 1, "11" = 1))
  expect_equal(r$status, "ok")
  expect_equal(r$ate, 0.6 - 0.4)
})

test_that("Gamma = 1 recovers the capture-recapture value; sets are nested in Gamma", {
  b1 <- pi_box(ce_obs, L = 1, H = 1)
  expect_equal(unname(b1$pi_lo), rep((2/8) * (2/8) / (1/8), 4))
  expect_equal(unname(b1$pi_lo), unname(b1$pi_hi))
  prev <- NULL
  for (G in c(1, 1.5, 2, 5)) {
    b <- pi_box(ce_obs, L = 1/G, H = G)
    if (!is.null(prev)) {
      expect_true(all(b$pi_lo <= prev$pi_lo + 1e-15 & b$pi_hi >= prev$pi_hi - 1e-15))
    }
    prev <- b
  }
  b0 <- pi_box(ce_obs)
  expect_true(all(b0$pi_lo <= prev$pi_lo & b0$pi_hi >= prev$pi_hi))
})

test_that("zero-cell rules of the cross-product restriction", {
  q_inc <- qmat(0.5, 0.25, 0.25, 0)        # q11 = 0, q10 q01 > 0
  o <- mk_obs(ce_n, list(ce_q, ce_q, ce_q, q_inc))
  expect_equal(pi_box(o, L = 1/2, H = 2)$status, "empty")
  q_force <- qmat(0.5, 0, 0.25, 0.25)      # q11 > 0, q01 = 0 => h forced to 0
  o2 <- mk_obs(ce_n, list(ce_q, ce_q, ce_q, q_force))
  b <- pi_box(o2, L = 1/2, H = 2)
  expect_equal(b$status, "feasible")
  expect_equal(unname(b$h_hi["11"]), 0)
  q_none <- qmat(0.75, 0, 0.25, 0)         # q11 = 0 and q01 = 0: no information
  o3 <- mk_obs(ce_n, list(ce_q, ce_q, ce_q, q_none))
  b3 <- pi_box(o3, L = 1/2, H = 2)
  expect_equal(unname(c(b3$h_lo["11"], b3$h_hi["11"])), c(0, 0.75))
})

test_that("no-proxy box [0,1]^4 reproduces the Manski bounds (closure)", {
  n <- c("00" = .3, "01" = .2, "10" = .15, "11" = .35)
  R <- ate_bounds_reduced(n, setNames(rep(0, 4), Z_LABELS), setNames(rep(1, 4), Z_LABELS), ngrid = 101)
  n1 <- .5; n0 <- .5
  expect_equal(R$upper, n[["11"]] + n0 - n[["01"]], tolerance = 1e-9)
  expect_equal(R$lower, n[["11"]] - n[["01"]] - n1, tolerance = 1e-9)
})

test_that("2-D reduction (inner approx.) approximately matches 4-D grid (inner approx.)", {
  set.seed(2026)
  for (k in 1:4) {
    n <- prop.table(runif(4)); names(n) <- Z_LABELS
    lo <- runif(4, 0, 0.5); up <- pmin(1, lo + runif(4, 0.05, 0.8))
    names(lo) <- names(up) <- Z_LABELS
    R <- ate_bounds_reduced(n, lo, up, ngrid = 61)
    B <- ate_bounds_brute(n, lo, up, ngrid = 13)
    # both are inner approximations, so no dominance is guaranteed
    expect_lt(R$upper - B$upper, 0.05)
    expect_lt(B$lower - R$lower, 0.05)
  }
})

test_that("Prop. P3: under M0 the crude RD lies strictly inside the identified set", {
  b <- pi_box(ce_obs)
  R <- ate_bounds_reduced(b$n, b$pi_lo, b$pi_hi, ngrid = 81)
  rd <- arm_summary(b$n)$rd
  expect_lt(R$lower, rd); expect_gt(R$upper, rd)
})

test_that("Conjecture C1g (edge optimum for general boxes) is false: interior witness", {
  n  <- c("00" = 0.19, "01" = 0.28, "10" = 0.27, "11" = 0.26)
  lo <- c("00" = 0.19, "01" = 0.10, "10" = 0.02, "11" = 0.024)
  up <- c("00" = 0.45, "01" = 0.40, "10" = 0.27, "11" = 0.05)
  as <- arm_summary(n)
  S0 <- c(as$eps0 * lo[["01"]] + (1 - as$eps0) * lo[["00"]], as$eps0 * up[["01"]] + (1 - as$eps0) * up[["00"]])
  S1 <- c(as$eps1 * lo[["11"]] + (1 - as$eps1) * lo[["10"]], as$eps1 * up[["11"]] + (1 - as$eps1) * up[["10"]])
  edge <- max(c(
    sapply(seq(S0[1], S0[2], length.out = 4001), function(x) reduced_objective(x, S1[1], n, lo, up, 1)),
    sapply(seq(S0[1], S0[2], length.out = 4001), function(x) reduced_objective(x, S1[2], n, lo, up, 1)),
    sapply(seq(S1[1], S1[2], length.out = 4001), function(x) reduced_objective(S0[1], x, n, lo, up, 1)),
    sapply(seq(S1[1], S1[2], length.out = 4001), function(x) reduced_objective(S0[2], x, n, lo, up, 1))), na.rm = TRUE)
  R <- ate_bounds_reduced(n, lo, up, ngrid = 81)
  # rebuild a feasible pi witness at the interior argmax (s0 > s1 => Delta max)
  s0 <- R$argmax_s[1]; s1 <- R$argmax_s[2]
  expect_true(s0 > s1)
  pi01 <- min(up[["01"]], (s0 - (1 - as$eps0) * lo[["00"]]) / as$eps0); pi00 <- (s0 - as$eps0 * pi01) / (1 - as$eps0)
  pi11 <- min(up[["11"]], (s1 - (1 - as$eps1) * lo[["10"]]) / as$eps1); pi10 <- (s1 - as$eps1 * pi11) / (1 - as$eps1)
  w <- c("00" = pi00, "01" = pi01, "10" = pi10, "11" = pi11)
  expect_true(all(w >= lo - 1e-12 & w <= up + 1e-12))
  wa <- ate_from_pi(n, w)$ate
  expect_gt(wa, edge + 0.005)
})

test_that("Conjecture V is false: lower endpoint beats every pi-box vertex", {
  n  <- c("00" = 0.19, "01" = 0.28, "10" = 0.27, "11" = 0.26)
  lo <- c("00" = 0.19, "01" = 0.10, "10" = 0.02, "11" = 0.024)
  up <- c("00" = 0.45, "01" = 0.40, "10" = 0.27, "11" = 0.05)
  V <- as.matrix(expand.grid(lapply(Z_LABELS, function(z) c(lo[[z]], up[[z]]))))
  colnames(V) <- Z_LABELS
  vmin <- min(apply(V, 1, function(p) ate_from_pi(n, p)$ate))
  w <- c("00" = 0.45, "01" = 0.25581, "10" = 0.13411, "11" = 0.024)
  expect_true(all(w >= lo & w <= up))
  expect_lt(ate_from_pi(n, w)$ate, vmin - 0.004)
})

test_that("delta_range closure limits respect pinned cells", {
  # lo0 = 1 pins pi(a0) = 1: Delta = -(1-eps)/s on the whole range
  expect_equal(delta_range(0.5, 1, 0.3, 1, 1, 1), c(-0.5, -0.5))
  expect_equal(delta_range(0.5, 1 - 1e-6, 0.3, 1, 1, 1), c(-0.5, -0.5) / (1 - 1e-6), tolerance = 1e-9)
  # lo1 = 1 pins pi(a1) = 1: Delta = eps/s
  expect_equal(delta_range(0.4, 1, 1, 1, 0.3, 1), c(0.4, 0.4))
  # unpinned
  expect_equal(delta_range(0.4, 1, 0.2, 1, 0.3, 1), c(-0.6, 0.4))
})

test_that("examples: pinned cells give the corrected bounds", {
  n <- c("00" = .5, "01" = .3, "10" = .1, "11" = .1); up <- setNames(rep(1, 4), Z_LABELS)
  R1 <- ate_bounds_reduced(n, c("00" = .05, "01" = .05, "10" = 1, "11" = .3), up, ngrid = 201)
  expect_equal(R1$lower, -0.1341, tolerance = 2e-3)
  R2 <- ate_bounds_reduced(n, c("00" = .05, "01" = .05, "10" = .3, "11" = 1), up, ngrid = 201)
  expect_equal(R2$upper, 0.3666, tolerance = 2e-3)
})

test_that("one arm entirely marker-positive => I = {RD}", {
  n <- c("00" = .3, "01" = .2, "10" = .2, "11" = .3)
  lo <- c("00" = 1, "01" = 1, "10" = .375, "11" = .375); up <- setNames(rep(1, 4), Z_LABELS)
  expect_equal(box_c3_status(n, lo, up)$status, "degenerate_RD_only")
  R <- ate_bounds_reduced(n, lo, up, ngrid = 21)
  expect_equal(c(R$lower, R$upper), c(0.2, 0.2))
  expect_equal(ate_from_pi(n, c("00" = 1, "01" = 1, "10" = .5, "11" = .6))$status, "positivity_violation")
})

test_that("closed-form u = 1 endpoints: known value and containment of feasible laws", {
  n <- c("00" = .3, "01" = .2, "10" = .2, "11" = .3)
  cf <- ate_bounds_m0_closed(n, setNames(rep(3/8, 4), Z_LABELS))
  expect_equal(cf$upper, 3/5 - (2/5) * sqrt(3/8), tolerance = 1e-12)
  expect_equal(ate_from_pi(n, c("00" = 1 - 1e-6, "01" = 1, "10" = 3/8, "11" = 37/48))$ate, cf$upper, tolerance = 1e-6)
  set.seed(77)
  for (k in 1:50) {
    nn <- prop.table(runif(4)); names(nn) <- Z_LABELS
    lo <- runif(4, 0, 0.9); names(lo) <- Z_LABELS
    c2 <- ate_bounds_m0_closed(nn, lo)
    P <- matrix(runif(4 * 200, rep(lo, each = 200), 1), ncol = 4); colnames(P) <- Z_LABELS
    v <- apply(P, 1, function(p) ate_from_pi(nn, p)$ate)
    expect_true(all(v <= c2$upper + 1e-12 & v >= c2$lower - 1e-12))
  }
})

test_that("sens_min gives pi <= r / sens_min; C3e bounds lie inside C3 closure", {
  b <- pi_box(ce_obs, sens_min = 0.5)
  expect_equal(unname(b$pi_hi), rep((3/8) / 0.5, 4))
  b0 <- pi_box(ce_obs)
  cf <- ate_bounds_m0_closed(b0$n, b0$pi_lo)
  Re <- ate_bounds_reduced(b0$n, b0$pi_lo, b0$pi_hi, ngrid = 61, e = 0.05)
  expect_true(Re$lower >= cf$lower && Re$upper <= cf$upper)
  # an explicit C3e-feasible law lies inside the C3 closure
  w <- c("00" = 0.74910365, "01" = 0.375, "10" = 1, "11" = 0.9648651)
  sd <- arm_s_delta(b0$n, w)
  expect_true(eps_positive(sd$s0, sd$s1, b0$n, 0.05 - 1e-6))
  expect_lte(ate_from_pi(b0$n, w)$ate, cf$upper)
})

test_that("degenerate U is not C3e-feasible", {
  n <- c("00" = .3, "01" = .2, "10" = .2, "11" = .3)
  expect_false(eps_positive(1, 1, n, 0.05))
  expect_false(eps_positive(0, 0, n, 0.05))
  expect_true(eps_positive(0.5, 0.5, n, 0.05))
})

test_that("OND closed form: psi(t) formula equals the g-formula", {
  set.seed(31)
  for (k in 1:300) {
    n <- prop.table(runif(4)); names(n) <- Z_LABELS
    sg <- runif(2, .2, 1); p <- setNames(runif(4), Z_LABELS); r <- p * sg[c(1, 1, 2, 2)]
    a <- ond_arm(n, r)
    sd <- arm_s_delta(n, p)
    t <- (1 - sd$s0) / (1 - sd$s1)
    expect_equal(psi_of_t(t, a), ate_from_pi(n, p)$ate, tolerance = 1e-12)
  }
})

test_that("OND closed form contains every feasible law on a sigma grid", {
  set.seed(32)
  for (k in 1:15) {
    n <- prop.table(runif(4)); names(n) <- Z_LABELS
    r <- setNames(runif(4, .05, .9), Z_LABELS); hlo <- setNames(runif(4, 0, .2), Z_LABELS)
    L <- sample(c(1.5, 3, Inf), 1)
    cf <- tryCatch(ond_bounds(n, r, hlo, L, 0.05), error = function(e) NULL)
    if (is.null(cf) || cf$status != "ok") next
    for (x in seq(max(r[1:2]), 1, length.out = 40)) for (y in seq(max(r[3:4]), 1, length.out = 40)) {
      if (is.finite(L) && (y / x > L || x / y > L)) next
      p <- r / c(x, x, y, y)
      if (any(p > 1) || any(p - r < hlo)) next
      sd <- arm_s_delta(n, p)
      if (!eps_positive(sd$s0, sd$s1, n, 0.05)) next
      v <- ate_from_pi(n, p)$ate
      expect_true(v >= cf$lower - 1e-10 && v <= cf$upper + 1e-10)
    }
  }
})

test_that("strict C3 with r(a,0) = r(a,1) is refused; C3e works", {
  n <- c("00" = .23, "01" = .17, "10" = .41, "11" = .19)
  r <- c("00" = .3, "01" = .3, "10" = .2, "11" = .4)
  expect_error(ond_bounds(n, r), "not covered")
  o <- ond_bounds(n, r, e = 0.05)
  expect_true(o$status %in% c("ok", "empty"))
  if (o$status == "ok") expect_true(is.finite(o$lower) && is.finite(o$upper))
  expect_equal(ond_bounds(n, c("00" = .3, "01" = 0, "10" = .2, "11" = .4),
                          hlo = c("00" = 0, "01" = .1, "10" = 0, "11" = 0))$status, "empty")
})

test_that("TP2 check rejects observed-cell violations and binds at (1,1)", {
  p <- outer(c(1, .8, .5), c(1, .7, .6)) * exp(0.6 * outer(0:2, 0:2)); p <- p / sum(p)   # TP2 (lin-by-lin)
  q <- 0.6 * p; q[1, 1] <- q[1, 1] + 0.4                                                    # add U = 0 mass at (0,0)
  t1 <- tp2_stratum(q)
  expect_equal(t1$status, "ok")
  expect_equal(t1$hlo, q[2, 1] * q[1, 2] / q[2, 2])
  qbad <- q; qbad[2, 3] <- qbad[2, 3] + qbad[3, 3] * 0.9; qbad[3, 3] <- qbad[3, 3] * 0.1   # breaks an observed-cell minor
  expect_equal(tp2_stratum(qbad)$status, "rejected")
  qz <- q; qz[2, 2] <- 0                            # q11 = 0 with q10 q01 > 0: OR infinite => reject
  expect_equal(tp2_stratum(qz)$status, "rejected")
})
