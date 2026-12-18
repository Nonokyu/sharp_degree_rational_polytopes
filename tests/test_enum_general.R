# Tests for the general-dimension enumeration.
s4 <- function(x) setNames(x, Z_LABELS)

test_that("the instances of Corollary 1(b) and 1(c) are reproduced by both routes", {
  pe <- list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c("1/2", "-2/5"), s1 = c("4/5", "-1/2"), d0 = c(1, 0), d1 = c(1, 0))
  x <- gen_bounds(pe, "faces"); expect_equal(x$upper, -2.197302101, tolerance = 1e-9); expect_equal(x$upper_type, "edge")
  pf <- list(G = rbind(c("1", "-5/4"), c("-1", "2"), c("-1", "1/2"), c("1", "-4/5")), h = c("-1/4", "1", "0", "0"), s0 = c(0, 1, 0), s1 = c(0, 0, 1),
             d1 = c(-4, 3, 3), d0 = c(3, -4, -1))
  for (rt in c("faces", "projection")) {
    x <- gen_bounds(pf, rt); expect_equal(x$upper, 0.173956649555, tolerance = 1e-11); expect_equal(x$upper_type, "face")
    expect_equal(x$lower, -0.525); expect_equal(unname(x$sizes[c("vertices", "edges", "faces2")]), c(4, 4, 1))
  }
})

test_that("marker model: agreement with the certified end points, including two-face optima with a double root of L", {
  set.seed(4); n <- s4(prop.table(rgamma(4, 3))); r <- s4(runif(4, 0.15, 0.7)); up <- s4(rep(1, 4))
  for (cfg in list(c(Inf, Inf), c(1.5, 2))) {
    q <- exact_bounds(n, r, r, up, cfg[1], cfg[2], "same_y", e = 0.05); pr <- marker_problem(n, r, r, up, cfg[1], cfg[2], "same_y", 0.05)
    for (rt in c("faces", "projection")) { x <- gen_bounds(pr, rt)
      expect_equal(c(x$lower, x$upper) + as.double(pr$rd), c(q$lower, q$upper), tolerance = 1e-12) }
    x <- gen_bounds(pr, "faces"); expect_equal(unname(x$sizes[c("vertices", "edges", "faces2")]), unname(q$counts[c("vertices", "edges", "faces")]))
  }
  # two instances in which the optimum is a two-face candidate with E(t) = D(t) = 0, a double root of L
  r <- s4(c("0.173", "0.276", "0.269", "0.042"))
  pr <- marker_problem(s4(c("0.1", "0.015", "0.779", "0.106")), r, r, s4(c("0.984", "1", "0.998", "1")), e = "0.03")
  x <- gen_bounds(pr, "faces"); expect_equal(x$upper + as.double(pr$rd), 0.084307656270, tolerance = 1e-10); expect_equal(x$upper_type, "face")
  pr <- marker_problem(s4(c("0.695534", "0.014493", "0.137356", "0.152617")), s4(rep("0.001", 4)),
                       s4(c("0.047741", "0.359521", "0.998866", "0.028257")), s4(c("0.052485", "0.359521", "0.998866", "1")), e = "0.0001")
  x <- gen_bounds(pr, "projection"); expect_equal(x$upper + as.double(pr$rd), 0.792271385164, tolerance = 1e-10)
})

test_that("model with false positives: the builder reproduces the causal contrast and the rows hold at a compatible law", {
  set.seed(8); K <- 3; yv <- c(0, 1, 3); e <- 0.1
  for (it in 1:5) {
    # a latent law m(a, k, u, w) with A depending on U, Y on (A, U), W on (U, a, k)
    pu <- runif(1, 0.3, 0.7); pa <- c(runif(1, 0.3, 0.7), runif(1, 0.3, 0.7)); al <- array(runif(2 * K, 0.6, 0.9), c(2, K)); be <- array(runif(2 * K, 0.8, 0.95), c(2, K))
    py <- array(0, c(2, 2, K)); for (a in 1:2) for (u in 1:2) py[a, u, ] <- prop.table(rgamma(K, 2))
    m <- array(0, c(2, K, 2, 2))                                             # [a, k, u, w], u = 1: U = 0, u = 2: U = 1
    for (a in 1:2) for (k in 1:K) for (u in 1:2) { pau <- c(1 - pu, pu)[u] * (if (a == 2) pa[u] else 1 - pa[u]); pw1 <- if (u == 2) al[a, k] else 1 - be[a, k]
      m[a, k, u, ] <- pau * py[a, u, k] * c(1 - pw1, pw1) }
    P <- apply(m, c(1, 2, 4), sum); x <- as.vector(m[, , 2, ])              # x[a, k, w] = m(a, k, U = 1, w)
    psi <- sum(c(1 - pu, pu) * sapply(1:2, function(u) sum(yv * py[2, u, ]) - sum(yv * py[1, u, ])))   # E{Y(1) - Y(0)} by standardisation over U
    pr <- fp_problem(P, yv, 0.55, 0.95, 0.75, 0.99, e)
    expect_equal(as.double(pr$rd) + gen_fbar(pr, x), psi, tolerance = 1e-10)
    Gd <- qcols_double(pr$G); expect_lte(max(Gd %*% x - as.double(pr$h)), 1e-12)   # the true law satisfies every row
    expect_equal(c(length(pr$h), pr$N), c(4 * K * 2 + 4 * 2 * K + 4, 4 * K))
  }
})

test_that("model with false positives, N = 8: the two routes agree; product structure of the polytope", {
  P <- array(sprintf("%d/1000", c(236, 192, 286, 154, 49, 42, 28, 13)), c(2, 2, 2))   # [a, k, w]
  pr <- fp_problem(P, c(0, 1), "0.55", "0.95", "0.80", "0.99", "0.05")
  a <- gen_bounds(pr, "faces"); b <- gen_bounds(pr, "projection")
  expect_equal(c(a$lower, a$upper), c(b$lower, b$upper), tolerance = 1e-12); expect_lt(a$lower, a$upper)
  expect_lte(b$sizes[["vertices"]], a$sizes[["vertices"]]); expect_equal(unname(b$sizes["dim"]), 4)
  # in a polytope of dimension 8 every vertex has at least eight neighbours
  expect_equal(unname(a$sizes["dim"]), 8); expect_gte(2 * a$sizes[["edges"]], 8 * a$sizes[["vertices"]])
})

# ---- regression tests for the scale dependence found by an independent adversarial check -----------------------------
# Reference values are computed here from the definition of f (gen_fbar), not by the routine under test.
ref_planar <- function(pr, sense = 1, n = 400L) {
  vr <- poly_vrep(pr$G, pr$h); V <- vr$Vd; f <- function(x) sense * gen_fbar(pr, x); best <- -Inf
  ctr <- colMeans(V)
  for (i in seq_len(nrow(V))) for (j in seq_len(nrow(V))) if (i < j) {        # all segments between vertices (includes edges)
    g <- function(l) f(V[i, ] + l * (V[j, ] - V[i, ])); ls <- seq(0, 1, length.out = n); v <- vapply(ls, g, 0); k <- which.max(v)
    o <- optimize(g, c(ls[max(1, k - 1)], ls[min(n, k + 1)]), maximum = TRUE, tol = 1e-14); best <- max(best, v[k], o$objective)
  }
  for (st in seq_len(12)) { set.seed(st); w <- rexp(nrow(V)); x0 <- colSums(w / sum(w) * V)
    inside <- function(x) all(qcols_double(vr$G) %*% x <= as.double(vr$h) + 0)
    o <- optim(x0, function(x) if (inside(x)) -f(x) else Inf, control = list(reltol = 1e-15, maxit = 4000)); best <- max(best, -o$value) }
  sense * best
}

test_that("edges are not skipped when s is small (relative test for N_e = 0)", {
  pr <- list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c("0.001", "0.001"), s1 = c("0.002", "-0.0005"), d0 = c("0", "0"), d1 = c("-0.0003", "0.001"))
  o <- optimize(function(x) gen_fbar(pr, x), c(0, 1), tol = 1e-12)
  x <- gen_bounds(pr, "faces"); expect_lt(o$objective, -2.8e-5); expect_equal(x$lower, o$objective, tolerance = 1e-9); expect_equal(x$lower_type, "edge")
  # rare markers: against the certified end points
  n <- s4(c(0.078, 0.288, 0.294, 0.34)); r <- s4(c(0.000989, 0.000498, 0.000845, 0.000484)); up <- s4(c(0.00552, 0.0028, 0.00364, 0.00126))
  q <- exact_bounds(n, r, r, up, Inf, Inf, "same_y", e = 0.05); pr <- marker_problem(n, r, r, up, Inf, Inf, "same_y", 0.05)
  for (rt in c("faces", "projection")) { x <- gen_bounds(pr, rt)
    expect_equal(c(x$lower, x$upper) + as.double(pr$rd), c(q$lower, q$upper), tolerance = 1e-11) }
})

test_that("the face candidates are invariant under rescaling of d and survive s close to 0 or 1", {
  G <- rbind(c("1", "-5/4"), c("-1", "2"), c("-1", "1/2"), c("1", "-4/5")); h <- c("-1/4", "1", "0", "0")
  for (k in c(1e-4, 1e-8, 1e6)) {                              # the instance of Corollary 1(c) with d scaled
    pf <- list(G = G, h = h, s0 = c(0, 1, 0), s1 = c(0, 0, 1), d1 = k * c(-4, 3, 3), d0 = k * c(3, -4, -1))
    x <- gen_bounds(pf, "faces"); expect_equal(x$upper / k, 0.173956649555, tolerance = 1e-10); expect_equal(x$upper_type, "face")
  }
  # U rare in one arm (s1 of order 1e-3): interior stationary maximum; and its reflection s -> 1 - s, d -> -d,
  # an exact symmetry of f, for which t is of order 500 at the optimum
  G <- matrix(c("-289", "-53", "-50", "33", "359", "12", "-6", "-53", "-49", "96"), 5, 2)
  h <- c("-164865/1000", "-35475/1000", "-61208/1000", "-4616/1000", "307719/1000")
  pa <- list(G = G, h = h, s0 = c("1", "-1", "0"), s1 = c("0", "0", "1/1000"), d0 = c("2/10", "15/10", "-3/10"), d1 = c("-18/10000", "17/10000", "18/10000"))
  pb <- list(G = G, h = h, s0 = c("0", "1", "0"), s1 = c("1", "0", "-1/1000"), d0 = c("-2/10", "-15/10", "3/10"), d1 = c("18/10000", "-17/10000", "-18/10000"))
  ref <- ref_planar(pa); expect_equal(ref, 1.764159443653, tolerance = 1e-9)
  for (pr in list(pa, pb)) for (rt in c("faces", "projection")) {
    x <- gen_bounds(pr, rt); expect_equal(x$upper, ref, tolerance = 1e-9); expect_equal(x$upper_type, "face") }
})

test_that("no value is reported from outside a small face, and thin faces do not stop the routine", {
  # triangle of side 1e-6 next to the stationary point of Corollary 1(c), which lies outside it
  pr <- list(G = rbind(c("-1", "0"), c("0", "-1"), c("1", "1")), h = c("-0.4336", "-0.6188", "1.052401"), s0 = c(0, 1, 0), s1 = c(0, 0, 1),
             d1 = c(-4, 3, 3), d0 = c(3, -4, -1))
  V <- poly_vrep(pr$G, pr$h)$Vd; vmax <- max(apply(V, 1, function(v) gen_fbar(pr, v)))
  for (rt in c("faces", "projection")) { x <- gen_bounds(pr, rt); expect_lte(x$upper, ref_planar(pr) + 1e-13); expect_equal(x$upper, vmax, tolerance = 1e-12) }
  # every face candidate of a larger instance is a value at a point of the polygon: none exceeds the reference
  # squares of side 1e-8 (relative spread of S between 1e-10 and 1e-7)
  for (side in c("1/100000000", "1/10000000", "1/1000000000")) {
    pr <- list(G = rbind(c(1, 0), c(-1, 0), c(0, 1), c(0, -1)), h = c(Qn("3/10") + Qn(side), -Qn("3/10"), Qn("4/10") + Qn(side), -Qn("4/10")),
               s0 = c(0, 1, 0), s1 = c(0, 0, 1), d0 = c(3, -4, -1), d1 = c(-4, 3, 3))
    x <- gen_bounds(pr, "faces"); expect_equal(x$status, "ok")
    V <- poly_vrep(pr$G, pr$h)$Vd; fv <- apply(V, 1, function(v) gen_fbar(pr, v))
    expect_lte(x$upper, max(fv) + 1e-7); expect_gte(x$lower, min(fv) - 1e-7); expect_gte(x$upper, max(fv) - 1e-14); expect_lte(x$lower, min(fv) + 1e-14)   # fv is rounded differently
  }
})

test_that("a polytope whose vertices are all singular, of both kinds, has the interval [0, 0]", {
  x <- gen_bounds(list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c(0, 1), s1 = c(0, 1), d0 = c(0, 0), d1 = c(0, 0)), "faces")
  expect_equal(x$status, "ok"); expect_equal(c(x$lower, x$upper), c(0, 0))
  x <- gen_bounds(list(G = rbind(c(1, 0), c(-1, 0), c(0, 1), c(0, -1)), h = c(1, 0, 1, 0), s0 = c(1, 0, 0), s1 = c(1, 0, 0), d0 = c(0, 0, 0), d1 = c(0, 0, 0)), "faces")
  expect_equal(x$status, "degenerate_only")
})

# ---- second round of the adversarial check: edges next to an end with small s; classification of L == 0 ---------
# one-dimensional problem on [0, 1] with given values of (s0, s1, d0, d1) at x = 0 and x = 1 (character rationals)
seg_problem <- function(at0, at1) { f <- function(k) c(Qn(at0[k]), Qn(at1[k]) - Qn(at0[k]))
  list(G = rbind("1", "-1"), h = c("1", "0"), s0 = f(1), s1 = f(2), d0 = f(3), d1 = f(4)) }
seg_ref <- function(at0, at1) {                                 # f on a grid that is fine near both ends, sums of nonnegative terms
  a <- as.double(Qn(at0)); b <- as.double(Qn(at1)); e <- 10^seq(-15, log10(0.5), length.out = 40001)
  g <- function(w, p, q) { s <- (1 - w) * p[1:2] + w * q[1:2]; x <- (1 - w) * (1 - p[1:2]) + w * (1 - q[1:2]); d <- (1 - w) * p[3:4] + w * q[3:4]
    ((1 - w) * (p[1] - p[2]) + w * (q[1] - q[2])) * (d[2] / (s[2] * x[2]) + d[1] / (s[1] * x[1])) }
  v <- c(vapply(e, g, 0, p = a, q = b), vapply(e, g, 0, p = b, q = a)); range(v)
}

test_that("edge candidates next to an end with small s are values of f and are not missed", {
  cases <- list(list(c("41/100", "34/100", "1", "-4/10"), c("8/10000000000", "3/10000000000", "2/10000000000", "-5/10000000000")),
                list(c("26/100", "35/100", "11/10", "1/10"), c("6/1000000000000", "9/1000000000000", "-2/1000000000000", "1/1000000000000")),
                list(c("49/100", "31/100", "1", "-6/10"), c("8/10000", "3/10000", "2/10000", "-2/10000")))
  for (cs in cases) for (flip in c(FALSE, TRUE)) {
    at0 <- if (flip) cs[[2]] else cs[[1]]; at1 <- if (flip) cs[[1]] else cs[[2]]
    x <- gen_bounds(seg_problem(at0, at1), "faces"); ref <- seg_ref(at0, at1); sc <- max(abs(ref))
    expect_lte(x$upper, ref[2] + 1e-9 * sc); expect_gte(x$lower, ref[1] - 1e-9 * sc)            # the grid only bounds from inside
    expect_gte(x$upper, ref[2] - 1e-12 * sc); expect_lte(x$lower, ref[1] + 1e-12 * sc)
  }
  x <- gen_bounds(seg_problem(cases[[3]][[1]], cases[[3]][[2]]), "faces"); expect_equal(x$lower, -0.0002588373567, tolerance = 1e-9)
})

test_that("a face with L == 0 is classified as such and yields no face candidate", {
  pr <- list(G = rbind(c(1, 0), c(-1, 0), c(0, 1), c(0, -1)), h = c("0.52", "-0.16", "0.76", "-0.37"), s0 = c(0, 1, 0), s1 = c(0, 0, 1),
             d1 = c(-7, 0, 7), d0 = c(3, -3, 0))
  x <- gen_bounds(pr, "faces"); expect_equal(x$counts[["faces_L_zero"]], 1); expect_false(any(x$cand$type == "face"))
  expect_equal(x$upper, 0.8348486100883, tolerance = 1e-12)
})

test_that("f is evaluated without loss of digits when s is close to 1, and candidates do not depend on the scale of d", {
  pr <- list(G = rbind("1", "-1"), h = c("1", "-1"), s0 = c("1/2", "0"), s1 = c("1", "-1/3000000000000"), d0 = c("1", "0"), d1 = c("0", "1/3000000000000"))
  s1 <- 1 - Qn("1/3000000000000"); ex <- (Qn("1/2") - s1) * (Qn("1/3000000000000") / (s1 * (1 - s1)) + 4)
  x <- gen_bounds(pr, "faces"); expect_equal(x$upper / as.double(ex), 1, tolerance = 1e-14); expect_equal(x$lower, x$upper)
  G <- rbind(c("1", "-5/4"), c("-1", "2"), c("-1", "1/2"), c("1", "-4/5")); h <- c("-1/4", "1", "0", "0")
  for (k in c(1e-80, 1e80)) {
    pf <- list(G = G, h = h, s0 = c(0, 1, 0), s1 = c(0, 0, 1), d1 = k * c(-4, 3, 3), d0 = k * c(3, -4, -1))
    x <- gen_bounds(pf, "projection"); expect_equal(x$upper / k, 0.173956649555, tolerance = 1e-10); expect_equal(x$upper_type, "face")
  }
})
