# Tests for the floating-point candidate enumeration R/exact.R.
up1 <- setNames(rep(1, 4), Z_LABELS)
rand_instance <- function(seed) {
  set.seed(seed); n <- setNames(prop.table(rgamma(4, 3)), Z_LABELS); r <- setNames(runif(4, 0.15, 0.7), Z_LABELS)
  list(n = n, r = r)
}

test_that("mu*(t) from P s0^2 = Q s1^2 is a stationary point in mu", {
  set.seed(3)
  for (k in 1:20) {
    C1 <- runif(1, 0.05, 0.4); C0 <- runif(1, 0.05, 0.4); al <- runif(2, -0.3, 0.3); be <- runif(2, -1, 1); ga <- runif(2, -1, 1)
    t <- runif(1, 0.3, 3)
    f <- function(mu) (1 - t) * C1 * (al[2] + mu * (be[2] * t + ga[2])) / (1 - mu) +
      (1 / t - 1) * C0 * (al[1] + mu * (be[1] * t + ga[1])) / (1 - t * mu)
    P <- C1 * t * (be[2] * t + ga[2] + al[2]); Q <- -C0 * (be[1] * t + ga[1] + t * al[1])
    if (Q / P <= 0) next
    sg <- sqrt(Q / P); mu <- (sg - 1) / (sg - t)
    if (mu <= 0 || mu >= min(1, 1 / t)) next
    h <- 1e-6; expect_lt(abs((f(mu + h) - f(mu - h)) / (2 * h)), 1e-6)
  }
})

test_that("edge polynomial derivative matches the numerical derivative of psi", {
  P <- rand_instance(2)
  v <- c(0.5, 0.7, 0.4, 0.9); w <- c(0.8, 0.6, 0.9, 0.5)
  as <- arm_summary(P$n); C1 <- as$n0 * as$eps1; C0 <- as$n1 * as$eps0
  pv <- psi_parts(P$n, rbind(v, w)); lin <- function(x) c(x[1], x[2] - x[1]); om <- function(p) poly_add(c(1), -p)
  s0 <- lin(pv$s0); s1 <- lin(pv$s1); d0 <- lin(pv$d0); d1 <- lin(pv$d1)
  Num <- poly_mul(poly_add(s0, -s1), poly_add(C1 * poly_mul(d1, poly_mul(s0, om(s0))), C0 * poly_mul(d0, poly_mul(s1, om(s1)))))
  Den <- poly_mul(poly_mul(s0, om(s0)), poly_mul(s1, om(s1)))
  ev <- function(p, x) sum(p * x^(seq_along(p) - 1))
  for (tau in c(0.1, 0.4, 0.8)) {
    psi <- function(x) psi_rows(P$n, matrix(v + x * (w - v), 1))
    expect_lt(abs(psi(tau) - (as$rd + ev(Num, tau) / ev(Den, tau))), 1e-12)
    dn <- ev(poly_add(poly_mul(poly_der(Num), Den), -poly_mul(Num, poly_der(Den))), tau) / ev(Den, tau)^2
    expect_lt(abs(dn - (psi(tau + 1e-6) - psi(tau - 1e-6)) / 2e-6), 1e-5)
  }
})

test_that("Option D equals the closed form of R/ond.R at Lambda_Y = 1 (incl. interior stationary points)", {
  for (seed in 1:8) for (LA in c(Inf, 2)) {
    P <- rand_instance(seed)
    o <- ond_bounds(P$n, P$r, setNames(rep(0, 4), Z_LABELS), LA, 0.05)
    d <- enum_bounds(P$n, P$r, P$r, up1, LY = 1, LA = LA, e = 0.05)
    if (o$status == "empty") { expect_equal(d$status, "empty"); next }
    expect_lt(abs(d$lower - o$lower), 1e-9); expect_lt(abs(d$upper - o$upper), 1e-9)
  }
})

test_that("Option D on Example 2 matches the certified BnB values and lies in every enclosure", {
  P2 <- example2_population()
  ref <- list(list(2, 2, "same_y", Inf, -0.39167501, -0.18698919), list(Inf, Inf, "same_y", Inf, -0.45695067, 0.14821219),
              list(2, Inf, "all", Inf, -0.39893480, 0.02562142), list(Inf, Inf, "same_y", 5, -0.35455889, -0.23367324))
  for (x in ref) {
    g <- gamma_pi_bounds(P2$r, P2$tabs, 1, x[[4]])
    d <- enum_bounds(P2$n, P2$r, g$plo, g$phi, LY = x[[2]], LA = x[[1]], LA_pairs = x[[3]], e = 0.05)
    expect_lt(abs(d$lower - x[[5]]), 1e-7); expect_lt(abs(d$upper - x[[6]]), 1e-7)
    expect_true(abs(ate_from_pi(P2$n, d$witness_upper)$ate - d$upper) < 1e-10 || d$upper_type == "closure_RD")
  }
})

test_that("Option D is sound and complete against BnB enclosures on random instances", {
  for (seed in 51:56) {
    set.seed(seed); P <- rand_instance(seed); plo <- pmin(1, P$r + runif(4, 0, 0.1)); phi <- pmin(1, plo + runif(4, 0.1, 0.6))
    LY <- sample(c(1.5, 2, Inf), 1); LA <- sample(c(2, Inf), 1)
    d <- enum_bounds(P$n, P$r, plo, phi, LY = LY, LA = LA, e = 0.05)
    cb <- cert_bounds(P$n, P$r, plo, phi, LY = LY, LA = LA, e = 0.05, tol = 1e-7, max_iter = 200)
    if (d$status != "ok") { expect_equal(d$status, cb$status); next }
    expect_true(d$lower >= cb$lower_outer - 1e-9 && d$upper <= cb$upper_outer + 1e-9)   # sound
    expect_true(d$lower <= cb$lower + 1e-9 && d$upper >= cb$upper - 1e-9)               # complete vs BnB inner
  }
})

# reference values from an independent exact-rational enumeration, not from this code
s4 <- function(x) setNames(x, Z_LABELS)
test_that("regression: 2-face dimension test (formerly qr rank) does not drop the optimum", {
  r <- s4(c(0.173, 0.276, 0.269, 0.042))
  for (nt in c(0, 201)) {
    d <- enum_bounds(s4(c(0.1, 0.015, 0.779, 0.106)), r, r, s4(c(0.984, 1, 0.998, 1)), e = 0.03, nt = nt)
    expect_equal(d$upper, 0.084307656270, tolerance = 1e-10)
  }
})
test_that("regression: face stationary points come from roots of R(t), not the t-grid", {
  d <- enum_bounds(s4(c(0.695534, 0.014493, 0.137356, 0.152617)), s4(rep(0.001, 4)),
                   s4(c(0.047741, 0.359521, 0.998866, 0.028257)), s4(c(0.052485, 0.359521, 0.998866, 1)), e = 1e-4, nt = 0)
  expect_equal(d$upper, 0.792271385164, tolerance = 1e-10)
  expect_equal(d$upper_type, "face_stationary")
})
test_that("enum_bounds: validation and point identification", {
  expect_error(enum_bounds(s4(rep(.25, 4)), s4(c(0, .3, .3, .3)), s4(rep(.3, 4)), s4(rep(1, 4))))
  expect_error(enum_bounds(s4(rep(.25, 4)), s4(rep(.3, 4)), s4(rep(.2, 4)), s4(rep(1, 4))))
  expect_error(enum_bounds(s4(c(.25, .25, .25, NA)), s4(rep(.3, 4)), s4(rep(.3, 4)), s4(rep(1, 4))))
  p <- s4(c(.4, .5, .6, .7))
  d <- enum_bounds(s4(rep(.25, 4)), s4(rep(.3, 4)), p, p, e = 0.05)
  expect_equal(d$lower, d$upper)
  expect_equal(d$lower, psi_rows(s4(rep(.25, 4)), matrix(p, 1)), tolerance = 1e-12)
})
test_that("edge-interior optimum (kills the 'no edge roots' mutant; reference = this code, within BnB [outer, inner])", {
  n <- s4(c(0.430337, 0.085123, 0.335986, 0.148555)); n <- n / sum(n)
  d <- enum_bounds(n, s4(c(0.104913, 0.372502, 0.081492, 0.345922)), s4(c(0.252385, 0.424088, 0.193056, 0.398963)),
                   s4(c(0.687143, 0.998966, 0.997626, 0.982055)), e = 0.01, nt = 0)
  expect_equal(c(d$lower, d$upper), c(-0.046827282985, 0.346377104302), tolerance = 1e-9)
  expect_equal(c(d$lower_type, d$upper_type), c("edge_stationary", "edge_stationary"))
})
test_that("closed form nu* on edges at pi == 1 is a stationary point of psi along the edge", {
  set.seed(11); found <- 0
  for (k in 1:400) {
    n <- s4(prop.table(runif(4, 0.2, 1))); w <- s4(runif(4, 0.05, 0.95)); e <- runif(1, 0.01, 0.3)
    as <- arm_summary(n); C1 <- as$n0 * as$eps1; C0 <- as$n1 * as$eps0
    pq <- psi_parts(n, matrix(w, 1)); x0 <- 1 - pq$s0; x1 <- 1 - pq$s1; t0 <- x0 / x1
    A <- (1 - t0) * C1 * pq$d1; B <- (1 / t0 - 1) * C0 * pq$d0
    if (A * B >= 0) next
    rho <- sqrt(-B / A); nu <- (rho - 1) / (rho * x1 - x0); if (!(nu > 0.01 && nu < 0.99)) next
    f <- function(v) psi_rows(n, matrix(1 - v * (1 - w), 1))
    h <- 1e-6; expect_lt(abs((f(nu + h) - f(nu - h)) / (2 * h)), 1e-6 * max(1, abs(f(nu)))); found <- found + 1
  }
  expect_gt(found, 10)
})
