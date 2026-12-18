# Tests for the exact-rational enumeration.
s4 <- function(x) setNames(x, Z_LABELS)

test_that("rational parsing and polynomial arithmetic are exact", {
  expect_true(all(Qn(c("0.05", "1/20", "-0.0125", "010")) == as.bigq(c(1, 1, -1, 10), c(20, 20, 80, 1))))
  a <- qp_mul(qp(-2, 0, 1), qp(5, 1))                        # (x^2 - 2)(x + 5)
  dr <- qp_divrem(a, qp(-2, 0, 1)); expect_true(all(dr$q == qp(5, 1))); expect_true(qp_zero(dr$r))
  expect_true(all(qp_gcd(a, qp_mul(qp(-2, 0, 1), qp(1, 1))) == qp(-2, 0, 1)))
  expect_true(all(qp_sqfree(qp_mul(a, qp(5, 1))) == qp_monic(a)))
})

test_that("Sturm isolation: counts, exact end roots, refinement to sqrt(2)", {
  r <- isolate_roots(qp(-2, 0, 1), q0, as.bigq(2)); expect_length(r, 1)
  for (k in 1:70) root_refine(r[[1]]); I <- root_iv(r[[1]])
  expect_true(I[1] * I[1] < 2 && I[2] * I[2] > 2 && as.double(I[2] - I[1]) < 1e-20)
  p <- qp_mul(qp_mul(qp("-1/3", 1), qp("-1/2", 1)), qp("-2/3", 1))
  expect_length(isolate_roots(p, q0, q1), 3)
  expect_length(isolate_roots(p, as.bigq(1, 3), as.bigq(2, 3)), 3)      # two exact end roots + one inside
  expect_length(isolate_roots(p, as.bigq(2, 5), as.bigq(3, 5)), 1)
  expect_length(isolate_roots(qp_mul(qp(-2, 0, 1), qp(-3, 0, 1)), q0, as.bigq(2)), 2)
})

test_that("exact signs at algebraic numbers, including exact zeros", {
  rt <- isolate_roots(qp(-2, 0, 1), q0, as.bigq(2))[[1]]
  expect_equal(sign_at(qp_mul(qp(-2, 0, 1), qp(5, 1)), rt), 0L)           # shares the root
  expect_equal(sign_at(qp("-1.4142135623730951", 1), rt), -1L)            # sqrt(2) - 1.41421356237309510 < 0
  expect_equal(sign_at(qp("-1.4142135623730950", 1), rt), 1L)
  expect_equal(sign_xy_c(q1, -q1, as.bigq(2)), -1L); expect_equal(sign_xy_c(-q1, q1, as.bigq(2)), 1L)
  expect_equal(sign_xy_c(as.bigq(-2), q1, as.bigq(4)), 0L)                # -2 + sqrt(4) = 0
  I <- iv_sqrt(c(as.bigq(2), as.bigq(2)), 80); expect_true(I[1]^2 <= 2 && I[2]^2 >= 2 && as.double(I[2] - I[1]) < 1e-20)
})

test_that("qinv pivots (gmp solve.bigq fails on this nonsingular matrix)", {
  M <- matrix.bigq(as.bigq(c(3, 2, 0, 0, 0, 0, 5, 7, -1, 0, 0, 0, 0, 0, -1, 0)), nrow = 4, byrow = TRUE)
  Mi <- qinv(M); P <- Mi %*% M
  expect_true(all(qv(P) == qv(matrix.bigq(as.bigq(diag(4)), nrow = 4))))
})

test_that("exact_bounds agrees with enum_bounds and lies in the BnB enclosure (seeded instances)", {
  for (sd in c(4, 11)) {
    set.seed(sd); n <- s4(prop.table(rgamma(4, 3))); r <- s4(runif(4, 0.15, 0.7)); up <- s4(rep(1, 4))
    for (cfg in list(c(Inf, Inf), c(2, Inf), c(1.5, 2))) {
      x <- exact_bounds(n, r, r, up, cfg[1], cfg[2], "same_y", e = 0.05)
      d <- enum_bounds(n, r, r, up, cfg[1], cfg[2], "same_y", 0.05)
      expect_equal(c(x$lower, x$upper), c(d$lower, d$upper), tolerance = 1e-10)
      expect_lt(max(x$lower_width, x$upper_width), 1e-35)
    }
  }
})

test_that("exact_bounds reproduces two reference values at 2-face optima", {
  r <- s4(c("0.173", "0.276", "0.269", "0.042"))
  x <- exact_bounds(s4(c("0.1", "0.015", "0.779", "0.106")), r, r, s4(c("0.984", "1", "0.998", "1")), e = "0.03")
  expect_equal(x$upper, 0.084307656270, tolerance = 1e-10)
  x <- exact_bounds(s4(c("0.695534", "0.014493", "0.137356", "0.152617")), s4(rep("0.001", 4)),
                    s4(c("0.047741", "0.359521", "0.998866", "0.028257")), s4(c("0.052485", "0.359521", "0.998866", "1")), e = "0.0001")
  expect_equal(x$upper, 0.792271385164, tolerance = 1e-10)
  expect_true(any(grepl("face_stationary", x$upper_type)))
})

test_that("exact_bounds: validation", {
  expect_error(exact_bounds(s4(rep(.25, 4)), s4(c(0, .3, .3, .3)), s4(c(0, .3, .3, .3)), s4(rep(1, 4))))
  expect_error(exact_bounds(s4(rep(.25, 4)), s4(rep(.3, 4)), s4(rep(.2, 4)), s4(rep(1, 4))))
  expect_error(exact_bounds(s4(rep(.25, 4)), s4(rep(.3, 4)), s4(rep(.3, 4)), s4(rep(1, 4)), e = 0))
})

# ---- degree-six eliminant L on two-faces; exact attained flag -------------------------------------------
test_that("two-face polynomials: L has degree <= 6 and the old degree-ten polynomial equals -t phi0 (t-1)^2 L", {
  set.seed(42); rq <- function() as.bigq(sample(-30:30, 1), sample(1:12, 1)); tp <- qp(0, 1)
  for (k in 1:40) {
    C1 <- abs(rq()) + 1; C0 <- abs(rq()) + 1; al0 <- rq(); al1 <- rq(); h1 <- c(rq(), rq()); h0 <- c(rq(), rq())
    phi1 <- C1 * qp_add(h1, al1); phi0 <- -C0 * qp_add(h0, c(q0, al0))
    chi <- qp_add(-C1 * qp_mul(tp, qp_add(c(q0, al1), h1)), C0 * qp_add(h0, al0))
    pp <- qp_mul(phi1, phi0); E <- qp_sub(qp_mul(tp, qp_der(pp)), pp); D <- qp_sub(qp_mul(tp, qp_der(chi)), chi)
    L <- qp_sub(qp_mul(tp, qp_mul(E, E)), qp_mul(pp, qp_mul(D, D)))
    expect_lte(qp_deg(L), 6)
    # rev-3 objects: U = (t-1) phi0 D, V = (t-1) t E, R = P U^2 - Q V^2 with P = t phi1, Q = phi0
    tm1 <- qp(-1, 1); U <- qp_mul(tm1, qp_mul(phi0, D)); V <- qp_mul(tm1, qp_mul(tp, E))
    R <- qp_sub(qp_mul(qp_mul(tp, phi1), qp_mul(U, U)), qp_mul(phi0, qp_mul(V, V)))
    expect_true(qp_zero(qp_add(R, qp_mul(qp_mul(tp, phi0), qp_mul(qp_mul(tm1, tm1), L)))))
  }
})

test_that("select_end: the attained flag is exact when the enclosures cannot separate a candidate from RD", {
  rd <- as.bigq(1, 3); eps <- as.bigq(1, as.bigz(2)^200); slack <- as.bigq(1, as.bigz(2)^130)
  mk <- function(val) { force(val); list(type = "synthetic", desc = "synthetic", enc = function(bits) c(val - slack, val + slack),
                                         sgn = function() qsign(val - rd)) }
  for (sg in c(1, -1)) {
    # best candidate strictly inside RD by 2^-200: RD is the end point and is not attained
    x <- select_end(list(mk(rd - sg * 1), mk(rd - sg * eps)), sg, rd, TRUE)
    expect_false(x$attained); expect_true(all(x$enclosure == rd)); expect_equal(x$method, "exact_sign"); expect_equal(x$type, "closure_RD")
    # best candidate strictly beyond RD by 2^-200: attained, and the enclosure excludes the inner side of RD
    x <- select_end(list(mk(rd - sg * 1), mk(rd + sg * eps)), sg, rd, TRUE)
    expect_true(x$attained); expect_equal(x$method, "exact_sign")
    expect_true(x$enclosure[1] <= rd + sg * eps && rd + sg * eps <= x$enclosure[2])
    expect_true(if (sg > 0) x$enclosure[1] >= rd else x$enclosure[2] <= rd)
    # candidates on both sides of RD and one equal to it: only the one beyond RD is reported
    x <- select_end(list(mk(rd + sg * eps), mk(rd), mk(rd - sg * eps)), sg, rd, TRUE)
    expect_true(x$attained); expect_length(x$desc, 1)
    # best candidate equal to RD: attained, and the end point is returned as the exact rational RD
    x <- select_end(list(mk(rd - sg * eps), mk(rd)), sg, rd, TRUE)
    expect_true(x$attained); expect_true(all(x$enclosure == rd)); expect_length(x$desc, 1)
    # settled by the enclosures alone
    x <- select_end(list(mk(rd - sg * 1)), sg, rd, TRUE); expect_false(x$attained); expect_equal(x$method, "enclosure")
    x <- select_end(list(mk(rd + sg * 1)), sg, rd, TRUE); expect_true(x$attained); expect_equal(x$method, "enclosure")
    # pi == 1 not in F: the closure value plays no role
    x <- select_end(list(mk(rd - sg * eps)), sg, rd, FALSE); expect_true(x$attained); expect_equal(x$method, "enclosure")
  }
})

test_that("exact signs of (value - RD) agree with 200-bit enclosures for every candidate type; face candidates are stationary", {
  seen <- character(0)
  chk <- function(x) for (cd in x$cand) {
    I <- cd$enc(200) - x$rd; s <- cd$sgn(); seen <<- union(seen, cd$type)
    if (I[1] > 0) expect_equal(s, 1L) else if (I[2] < 0) expect_equal(s, -1L) else expect_equal(s, 0L)
  }
  # Independent check of the two-face candidates (both branches): a stationary point of psi restricted to the face
  # plane, found by a numerical search that uses neither the normal form nor L, has the candidate's value and is feasible.
  n_face <- c(face_stationary = 0L, face_stationary_sqrt = 0L)
  chk_face <- function(x, n, r, LY, LA) {
    nq <- Qn(n); nq <- nq / sum(nq); cs <- qconstraints(nq, r, r, s4(rep(1, 4)), LY, LA, "same_y", Qn(0.05)); ap <- qparts(nq)
    G <- t(sapply(cs$rows, as.double)); b <- as.double(cs$b); S0 <- as.double(ap$S0); S1 <- as.double(ap$S1)
    C1 <- as.double(ap$C1); C0 <- as.double(ap$C0)
    for (cd in x$cand) if (cd$type %in% names(n_face)) {
      nm <- regmatches(cd$desc, regexec("rows \\(([^,]+), ([^)]+)\\)", cd$desc))[[1]]; i <- match(nm[2], cs$names); j <- match(nm[3], cs$names)
      val <- as.double(cd$enc(100)[1] - x$rd)
      Mi <- solve(rbind(S0, S1, G[i, ], G[j, ])); cc <- Mi[, 3] * b[i] + Mi[, 4] * b[j]
      f <- function(s) { p <- Mi[, 1] * s[1] + Mi[, 2] * s[2] + cc; s0 <- sum(S0 * p); s1 <- sum(S1 * p)
        (s0 - s1) * (C1 * (p[4] - s1) / (s1 * (1 - s1)) + C0 * (p[2] - s0) / (s0 * (1 - s0))) }
      gr <- function(s) c(f(s + c(1e-7, 0)) - f(s - c(1e-7, 0)), f(s + c(0, 1e-7)) - f(s - c(0, 1e-7))) / 2e-7
      set.seed(1); hit <- FALSE
      for (st in 1:60) {
        o <- optim(runif(2, .05, .98), function(s) if (min(s) < .01 || max(s) > .995) 1e6 else sum(gr(s)^2), control = list(reltol = 1e-18, maxit = 3000))
        if (o$value < 1e-10 && abs(f(o$par) - val) < 1e-6 && max(G %*% (Mi[, 1] * o$par[1] + Mi[, 2] * o$par[2] + cc) - b) < 1e-7) { hit <- TRUE; break }
      }
      expect_true(hit); n_face[cd$type] <<- n_face[cd$type] + 1L
    }
  }
  set.seed(2); n <- s4(prop.table(rgamma(4, 3))); r <- s4(runif(4, 0.15, 0.7))
  x <- exact_bounds(n, r, r, s4(rep(1, 4)), e = 0.05, keep_cand = TRUE); chk(x); chk_face(x, n, r, Inf, Inf)
  chk(exact_bounds(s4(c("0.695534", "0.014493", "0.137356", "0.152617")), s4(rep("0.001", 4)),
                   s4(c("0.047741", "0.359521", "0.998866", "0.028257")), s4(c("0.052485", "0.359521", "0.998866", "1")), e = "0.0001", keep_cand = TRUE))
  set.seed(9); n <- s4(prop.table(rgamma(4, 3))); r <- s4(runif(4, 0.15, 0.7))            # has a rational-branch face candidate
  x <- exact_bounds(n, r, r, s4(rep(1, 4)), 1.5, 2, "same_y", e = 0.05, keep_cand = TRUE); chk(x); chk_face(x, n, r, 1.5, 2)
  expect_true(all(n_face >= 1L))
  expect_true(all(c("vertex", "edge_stationary", "edge_stationary_at_one", "face_stationary", "face_stationary_sqrt", "t_equals_1") %in% seen))
})

test_that("end point equal to RD: attained on the diagonal (exact tie), or not attained when the diagonal is cut off", {
  # r chosen on the boundary of the Lambda rows, so that pi_00 <= pi_01, pi_10 <= pi_11, pi_00 <= pi_10, pi_01 <= pi_11 on F;
  # with e1 >= e0 this gives s0 <= s1 and d_a >= 0, hence psi <= RD on F \ {1}.
  n <- s4(c("3/10", "2/10", "2/10", "3/10")); r <- s4(c("1/10", "2/10", "3/20", "3/10")); rd <- as.bigq(3, 5) - as.bigq(2, 5)
  x <- exact_bounds(n, r, r, s4(rep("1", 4)), LY = 2, LA = "3/2", LA_pairs = "same_y", e = "1/20")
  expect_true(x$one_in_F); expect_true(x$upper_attained); expect_true(all(x$upper_enclosure == rd))
  expect_equal(x$upper_flag_method, "exact_sign"); expect_true("t_equals_1" %in% x$upper_type)
  expect_true(x$lower_attained); expect_true(x$lower_enclosure[2] < rd)
  # pi_11 pinned at 1: no point of F \ {1} has s0 = s1, psi < RD there, and RD is approached only at pi == 1
  x <- exact_bounds(n, r, s4(c("1/10", "2/10", "3/20", "1")), s4(rep("1", 4)), LY = 2, LA = "3/2", LA_pairs = "same_y", e = "1/20")
  expect_true(x$one_in_F); expect_false(x$upper_attained); expect_true(all(x$upper_enclosure == rd)); expect_equal(x$upper_type, "closure_RD")
  expect_true(x$lower_attained)
  # same answers when the candidate enclosures are coarse (bits = 0)
  y <- exact_bounds(n, r, s4(c("1/10", "2/10", "3/20", "1")), s4(rep("1", 4)), LY = 2, LA = "3/2", LA_pairs = "same_y", e = "1/20", bits = 0)
  expect_false(y$upper_attained); expect_true(y$lower_attained)
  expect_true(y$lower_enclosure[1] <= x$lower_enclosure[1] && x$lower_enclosure[2] <= y$lower_enclosure[2])
})

test_that("cand_pibox: a box that is unusable at low resolution (NULL or NA intervals) is refined, not an error", {
  ap <- qparts(s4(c("3/10", "2/10", "2/10", "3/10"))); calls <- 0L
  # pi = 1 - nu (1 - q) with nu = (rho - 1)/(x1 rho - x0), rho = sqrt(2); x0 is within 2^-20 of x1 sqrt(2),
  # so the denominator interval contains 0 until the resolution is fine enough
  x1 <- as.bigq(1, 2); x0 <- x1 * as.bigq(1482910, 1048576); q <- Qn(c("1/2", "3/5", "2/5", "7/10"))
  box <- function(K, null_ok) { calls <<- calls + 1L
    rho <- iv_sqrt(c(as.bigq(2), as.bigq(2)), K); nu <- iv_div(iv_sub(rho, iv(1)), iv_sub(iv_scal(x1, rho), iv(x0)))
    if (is.null(nu) && null_ok) return(NULL)
    lapply(1:4, function(k) iv_sub(iv(1), iv_scal(1 - q[k], nu))) }                    # NA intervals if nu is NULL
  for (null_ok in c(TRUE, FALSE)) {
    calls <- 0L; cd <- cand_pibox(ap, function(K) box(K, null_ok), function() 0L, "synthetic", "synthetic")
    I <- cd$enc(0); expect_false(any(is.na(I))); expect_true(I[2] - I[1] <= 1); expect_gt(calls, 1L)
  }
})

# ---- optimum at a rational-branch two-face candidate (E(t) != 0) ------------------------------------------
test_that("optimum at a rational-branch face candidate: the end point is a root of the quintic computed independently", {
  # Family RB of scripts/check_rational_branch.R, ids 57 and 467. The minimal polynomials of (end point - RD) come
  # from scripts/check_rational_branch_degree.py (SymPy; results/rational_branch_degree.csv), coefficients high -> low.
  chk <- function(n, r, phi, e, end, rd, mp) {
    x <- exact_bounds(s4(n), s4(r), s4(r), s4(phi), LA = "1.5", LA_pairs = "same_y", e = e)
    expect_equal(x[[paste0(end, "_type")]], "face_stationary"); expect_true(x[[paste0(end, "_attained")]])
    I <- x[[paste0(end, "_enclosure")]] - Qn(rd); p <- rev(do.call(c, lapply(mp, as.bigq)))
    expect_true(I[2] - I[1] > 0 && I[2] - I[1] < as.bigq(1, as.bigz(2)^120))
    expect_equal(qsign(qp_eval(p, I[1])) * qsign(qp_eval(p, I[2])), -1L)          # exactly one sign change across the enclosure
    as.double((I[1] + I[2]) / 2)
  }
  v <- chk(c("0.270", "0.310", "0.288", "0.132"), c("0.585", "0.501", "0.253", "0.068"), c("0.999", "1.000", "0.872", "0.465"), "0.05",
           "lower", "-447/2030",
           c("25496719899876137757128180792008972167968750000000000", "44690772002923457106484993425981576337841796875000000",
             "30479193254257714016275786828554207197328515625000000", "10112593684180101575233557290814842359872388748000000",
             "1636460957492701259128844828067551883664482063263000", "103639631632438770519753676338728759042129281077477"))
  expect_equal(v, -0.2559368365741626, tolerance = 1e-13)
  v <- chk(c("0.403", "0.435", "0.065", "0.097"), c("0.494", "0.025", "0.040", "0.022"), c("1.000", "0.901", "0.677", "0.872"), "0.001",
           "upper", "2704/33939",
           c("23441636731244608733770415588558490196768980000000000000000000", "-44294019727315349627176539026441623746939082746300000000000000",
             "32221414516967093600576263423356696853945883436333600000000000", "-11279276495082688510019360041925088050838104750680108716000000",
             "1899525800898118495211750407549486059277680215222596946856000", "-123282574000004913840727677598435386098464894778038804171007"))
  expect_equal(v, 0.2469050815695854, tolerance = 1e-13)
})
