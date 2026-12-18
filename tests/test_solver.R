# Tests for the certified branch-and-bound solver R/solver.R.
up1 <- setNames(rep(1, 4), Z_LABELS)

rand_instance <- function(seed) {
  set.seed(seed)
  n <- setNames(prop.table(rgamma(4, 3)), Z_LABELS)
  r <- setNames(runif(4, 0.15, 0.7), Z_LABELS)
  list(n = n, r = r)
}

# Independent, definition-level feasibility (does NOT use cert_constraints): sigma = r / pi,
# ratio bounds, P(A = 1 | U = u) from the latent masses, per-z box.
feasible_def <- function(n, r, pi, plo, phi, LY, LA, pairs, e, tol = 1e-9) {
  if (any(pi < plo - tol | pi > phi + tol)) return(FALSE)
  sg <- r / pi
  ok <- TRUE
  if (is.finite(LY)) for (a in 0:1) {
    q <- sg[2 * a + 2] / sg[2 * a + 1]; ok <- ok && q <= LY * (1 + tol) && q >= (1 - tol) / LY
  }
  if (is.finite(LA)) {
    pr <- if (pairs == "same_y") list(c("00", "10"), c("01", "11")) else
      list(c("00", "10"), c("00", "11"), c("01", "10"), c("01", "11"))
    for (p in pr) { q <- sg[[p[2]]] / sg[[p[1]]]; ok <- ok && q <= LA * (1 + tol) && q >= (1 - tol) / LA }
  }
  m1 <- n * pi; m0 <- n * (1 - pi)
  for (m in list(m1, m0)) {
    if (sum(m) <= 0) return(FALSE)
    pa <- sum(m[c("10", "11")]) / sum(m); ok <- ok && pa >= e - tol && pa <= 1 - e + tol
  }
  ok
}

# Points of F: vertices of F and random convex combinations of pairs of vertices (boundary-heavy)
sample_F <- function(n, r, plo, phi, LY, LA, pairs, e, N = 4000) {
  cs <- cert_constraints(n, r, plo, phi, LY, LA, pairs, e)
  V <- vertices4(cs$G, cs$b); V <- V[!is_one(V), , drop = FALSE]
  i <- sample(nrow(V), N, TRUE); j <- sample(nrow(V), N, TRUE); th <- runif(N)
  rbind(V, th * V[i, , drop = FALSE] + (1 - th) * V[j, , drop = FALSE])
}

check_enclosure <- function(cb, vals, exact = NULL) {
  expect_true(all(vals >= cb$lower_outer - 1e-9 & vals <= cb$upper_outer + 1e-9, na.rm = TRUE))
  expect_true(cb$lower_outer <= cb$lower + 1e-12 && cb$upper <= cb$upper_outer + 1e-12)
  if (!is.null(exact)) {
    expect_true(cb$lower_outer <= exact[1] + 1e-9 && exact[1] <= cb$lower + 1e-9)
    expect_true(cb$upper <= exact[2] + 1e-9 && exact[2] <= cb$upper_outer + 1e-9)
  }
}

test_that("the bias formula and the (t, lambda) form both equal the g-formula", {
  P <- rand_instance(1)
  X <- t(replicate(50, runif(4, P$r, 1)))
  g <- apply(X, 1, function(x) ate_from_pi(P$n, setNames(x, Z_LABELS))$ate)
  expect_lt(max(abs(psi_rows(P$n, X) - g)), 1e-12)
  as <- arm_summary(P$n); p <- psi_parts(P$n, X); t <- (1 - p$s0) / (1 - p$s1)
  tl <- as$rd + (1 - t) * as$n0 * as$eps1 * rho_of(X[, 4] / X[, 3], as$eps1) +
    (1 / t - 1) * as$n1 * as$eps0 * rho_of(X[, 2] / X[, 1], as$eps0)
  expect_lt(max(abs(tl - g)), 1e-12)
})

test_that("vertex enumeration: unit cube; shortcut equals full enumeration on random s- and lambda-boxes", {
  G <- rbind(diag(4), -diag(4)); b <- c(rep(1, 4), rep(0, 4))
  expect_equal(nrow(unique(round(vertices4(G, b), 12))), 16)
  set.seed(5)
  for (seed in 1:4) {
    P <- rand_instance(seed)
    base <- cert_constraints(P$n, P$r, P$r, up1, LY = 1.5, LA = 2, "same_y", e = 0.05)
    V0 <- vertices4(base$G, base$b)
    p0 <- psi_parts(P$n, V0)
    for (k in 1:10) {
      for (space in c("s", "lambda")) {
        if (space == "s") { a <- sort(runif(2, min(p0$s0), max(p0$s0))); c <- sort(runif(2, min(p0$s1), max(p0$s1)))
                            extra <- sbox_rows(P$n, c(a, c)) }
        else { l0 <- V0[, 2] / V0[, 1]; l1 <- V0[, 4] / V0[, 3]
               a <- sort(runif(2, min(l0), max(l0))); c <- sort(runif(2, min(l1), max(l1))); extra <- lam_rows(c(a, c)) }
        Vs <- restricted_vertices(base, extra, V0)
        Vf <- vertices4(rbind(base$G, extra$G), c(base$b, extra$b))
        expect_equal(nrow(Vs) == 0, nrow(Vf) == 0)
        if (nrow(Vf)) { D <- matrix(rnorm(40), 4)
                        expect_lt(max(abs(apply(Vs %*% D, 2, max) - apply(Vf %*% D, 2, max))), 1e-9) }
      }
    }
  }
})

test_that("acceptance (a): Lambda_Y = 1 equals the OND closed form, including interior stationary points", {
  for (seed in c(1:4, 6, 7, 8)) for (LA in c(Inf, 2)) {
    P <- rand_instance(seed)
    o <- ond_bounds(P$n, P$r, setNames(rep(0, 4), Z_LABELS), LA, 0.05)
    cb <- cert_bounds(P$n, P$r, P$r, up1, LY = 1, LA = LA, e = 0.05, tol = 1e-8, max_iter = 2000)
    if (o$status == "empty") { expect_equal(cb$status, "empty"); next }
    expect_equal(cb$status, "certified")
    check_enclosure(cb, numeric(0), c(o$lower, o$upper))
  }
})

test_that("F1 regression: a certified outer bound is a bound (outer >= every feasible value)", {
  P <- rand_instance(4)
  for (method in c("s", "lambda")) {
    cb <- cert_bounds(P$n, P$r, P$r, up1, LY = 1.2, LA = Inf, e = 0.05, tol = 1e-3, max_iter = 3000, method = method)
    set.seed(9); X <- sample_F(P$n, P$r, P$r, up1, 1.2, Inf, "same_y", 0.05)
    check_enclosure(cb, psi_rows(P$n, X))
  }
})

test_that("containment and witnesses: s-, lambda- and hybrid search, both pair definitions", {
  for (seed in 11:13) {
    P <- rand_instance(seed)
    for (cfg in list(list(Inf, 1.5, "same_y"), list(2, 2, "same_y"), list(2, 3, "all"), list(Inf, Inf, "same_y"))) {
      set.seed(seed)
      X <- sample_F(P$n, P$r, P$r, up1, cfg[[2]], cfg[[1]], cfg[[3]], 0.05)
      expect_true(all(apply(X[1:50, , drop = FALSE], 1, function(x)
        feasible_def(P$n, P$r, setNames(x, Z_LABELS), P$r, up1, cfg[[2]], cfg[[1]], cfg[[3]], 0.05))))
      v <- psi_rows(P$n, X)
      for (method in c("s", "lambda", "hybrid")) {
        cb <- cert_bounds(P$n, P$r, P$r, up1, LY = cfg[[2]], LA = cfg[[1]], LA_pairs = cfg[[3]], e = 0.05,
                          tol = 1e-5, max_iter = 300, method = method)
        check_enclosure(cb, v)
        for (w in list(list(cb$witness_lower, cb$lower, cb$lower_attained), list(cb$witness_upper, cb$upper, cb$upper_attained))) {
          if (!w[[3]]) next
          expect_true(feasible_def(P$n, P$r, w[[1]], P$r, up1, cfg[[2]], cfg[[1]], cfg[[3]], 0.05))
          expect_lt(abs(ate_from_pi(P$n, w[[1]])$ate - w[[2]]), 1e-10)
        }
      }
    }
  }
})

test_that("nesting in Lambda_Y, Lambda_A, pair definition, Gamma box and e (two-sided, converged ends)", {
  P <- rand_instance(6)
  f <- function(LY, LA, e, pairs = "same_y", plo = P$r, phi = up1)
    cert_bounds(P$n, P$r, plo, phi, LY = LY, LA = LA, LA_pairs = pairs, e = e, tol = 1e-6, max_iter = 3000)
  nested <- function(small, big) {
    expect_true(big$lower_outer <= small$lower + 1e-9 && small$upper <= big$upper_outer + 1e-9)
  }
  a <- f(1.2, 2, 0.05); b <- f(2, 2, 0.05); c <- f(2, Inf, 0.05); d <- f(2, Inf, 0.03)
  nested(a, b); nested(b, c); nested(c, d)
  nested(f(2, 2, 0.05, "all"), b)                       # "all" is the stronger restriction
  nested(f(2, 2, 0.05, plo = P$r + 0.02, phi = pmin(1, P$r + 0.4)), b)
})

test_that("acceptance (b): M0 corner, inner values approach C1 from inside as e -> 0", {
  P <- rand_instance(31)
  c1 <- ate_bounds_m0_closed(P$n, P$r)
  prev <- c(Inf, -Inf)
  for (e in c(0.05, 0.01, 0.001)) {
    cb <- cert_bounds(P$n, P$r, P$r, up1, e = e, tol = 1e-6, max_iter = 300)
    expect_true(cb$lower >= c1$lower - 1e-9 && cb$upper <= c1$upper + 1e-9)
    expect_true(cb$lower <= prev[1] + 1e-12 && cb$upper >= prev[2] - 1e-12)   # widening in e
    prev <- c(cb$lower, cb$upper)
    re <- ate_bounds_reduced(P$n, P$r, up1, ngrid = 41, e = e)
    expect_true(cb$lower_outer <= re$lower + 1e-9 && cb$upper_outer >= re$upper - 1e-9)
  }
  expect_lt(abs(prev[1] - c1$lower), 0.005); expect_lt(abs(prev[2] - c1$upper), 0.005)
})

test_that("Example 2 regression values", {
  P2 <- example2_population()
  gb <- gamma_pi_bounds(P2$r, P2$tabs)
  ref <- list(list(2, Inf, "all", "upper", 0.025621), list(2, Inf, "same_y", "upper", 0.116153),
              list(Inf, 1.02, "same_y", "upper", -0.103156), list(2, 2, "same_y", "upper", -0.186989),
              list(Inf, 1, "same_y", "lower", -0.325068))
  for (x in ref) {
    cb <- cert_bounds(P2$n, P2$r, gb$plo, gb$phi, LY = x[[2]], LA = x[[1]], LA_pairs = x[[3]], e = 0.05,
                      tol = 1e-6, max_iter = 1500)
    v <- if (x[[4]] == "upper") c(cb$upper, cb$upper_outer) else c(cb$lower, cb$lower_outer)
    expect_lt(abs(v[1] - x[[5]]), 1e-6)
    expect_true(if (x[[4]] == "upper") v[2] >= x[[5]] - 1e-6 else v[2] <= x[[5]] + 1e-6)
  }
  # witness: strictly feasible law with ATE +0.00487 at (Lambda_A, Lambda_Y) = (2, Inf), "all"
  sg <- c(0.416329, 0.600703, 0.301459, 0.828093); pw <- setNames(P2$r / sg, Z_LABELS)
  expect_true(feasible_def(P2$n, P2$r, pw, gb$plo, gb$phi, Inf, 2, "all", 0.05))
  expect_gt(ate_from_pi(P2$n, pw)$ate, 0)
})

test_that("Gamma band: zero cells, pinning and monotonicity", {
  r3 <- function(q) 1 - q[1, 1]
  qa <- matrix(c(0.7, 0.1, 0.2, 0), 2, 2)       # q11 = 0, q10 q01 > 0
  qb <- matrix(c(0.8, 0, 0.2, 0), 2, 2)         # q11 = 0, q10 q01 = 0
  qc <- matrix(c(0.7, 0, 0.1, 0.2), 2, 2)       # q11 > 0, discordant cell empty
  q <- list(qa, qb, qc, qc); r <- setNames(sapply(q, r3), Z_LABELS)
  d <- gamma_pi_bounds(r, q, 0, 5, zero = "drop")
  expect_equal(unname(d$plo), unname(r)); expect_equal(unname(d$phi), rep(1, 4))
  s <- gamma_pi_bounds(r, q, 0, 5, zero = "strict")
  expect_equal(unname(s$phi[1:2]), c(1, 1)); expect_equal(unname(s$phi[3]), unname(r[3]))
  s1 <- gamma_pi_bounds(r, q, 1, 5, zero = "strict"); expect_true(s1$plo[1] > s1$phi[1])   # incompatible
  set.seed(41); q <- list(); r <- setNames(numeric(4), Z_LABELS)
  for (i in 1:4) { m <- matrix(c(0, runif(2, 0.05, 0.15), runif(1, 0.3, 0.5)), 2, 2); m <- m / sum(m) * runif(1, 0.4, 0.7)
                   m[1, 1] <- 1 - sum(m); q[[i]] <- m; r[i] <- 1 - m[1, 1] }
  g1 <- gamma_pi_bounds(r, q, 1, 1); expect_true(all(g1$plo < 1)); expect_equal(unname(g1$plo), unname(g1$phi))
  g2 <- gamma_pi_bounds(r, q, 1, 3); g3 <- gamma_pi_bounds(r, q, 0.5, 6)
  expect_true(all(g3$plo <= g2$plo & g2$phi <= g3$phi))
})

test_that("input validation", {
  P <- rand_instance(1)
  expect_error(cert_bounds(P$n, P$r, P$r / 2, up1), "plo")
  expect_error(cert_bounds(P$n, P$r, P$r, up1 * 1.2), "phi")
  expect_error(cert_bounds(P$n * 2, P$r, P$r, up1), "sum to 1")
  expect_error(cert_bounds(P$n, P$r, P$r, up1, e = 0), "e must be")
})
