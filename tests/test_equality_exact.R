# Exact equality test of candidate values used by the certified ablation (experiments/scripts/tasks.R:
# cand_value_poly, sqrt_value_poly, cand_equal_exact), including the square-root branch D(t) = E(t) = 0.
# Run by tests/run_tests.R only if the compiled kernels can be built.
library(testthat)
source(file.path(if (exists("ROOT")) ROOT else ".", "experiments/scripts/tasks.R"))

sq_cand <- function(sp, I) list(type = "face_stationary_sqrt", sqrt_poly = sp, enc = function(bits) I)
rat_cand <- function(v) list(enc = local({ val <- v; function(bits) c(val, val) }))

test_that("square-root branch with rational t: R(z) = 4 z (z - 4), equality with 4 decided exactly", {
  # t = 2, phi1 = t - 1, phi0 = 4 - t, chi = t^2: q(2) = phi1 phi0 / t = 1, w = 1, M = 2w + chi/t = 4 (w = -1 gives 0)
  sp <- list(rt = new_root(qp(-2, 1), as.bigq(2), as.bigq(2), as.bigq(2)), phi1 = qp(-1, 1), phi0 = qp(4, -1), chi = qp(0, 0, 1))
  expect_equal(as.character(sqrt_value_poly(sp)$poly), c("0", "-16", "4"))
  I <- c(as.bigq(39, 10), as.bigq(41, 10)); four <- as.bigq(4)
  expect_true(cand_equal_exact(sq_cand(sp, I), rat_cand(four), I, c(four, four)))
  near <- four + as.bigq(1, as.bigz(2)^200)
  expect_false(cand_equal_exact(sq_cand(sp, I), rat_cand(near), I, c(near, near)))
})

test_that("square-root candidates of EX5: R has degree <= 4 and one root in the enclosure; equality across representations", {
  s4 <- function(x) setNames(x, Z_LABELS)
  pr <- marker_problem(s4(c("0.326", "0.244", "0.141", "0.289")), s4(c("0.280", "0.155", "0.109", "0.106")),
                       s4(c("0.280", "0.155", "0.109", "0.106")), s4(c("0.98", "0.995", "0.95", "0.97")), Inf, Inf, "same_y", "0.01")
  ce <- certified_bounds(pr, keep_cand = TRUE)
  sq <- Filter(function(cd) cd$type == "face_stationary_sqrt", ce$cand)
  expect_true(length(sq) >= 1)
  for (cd in sq) {
    I <- cd$enc(1024); R <- cand_value_poly(cd)$poly
    expect_true(qp_deg(R) >= 1 && qp_deg(R) <= 4)
    expect_equal(length(isolate_roots(R, I[1], I[2])), 1L)
    expect_true(cand_equal_exact(cd, cd, I, I))
    # the same value with t given by a defining polynomial with an extra root (t - 7): a different R, same value
    rt <- cd$sqrt_poly$rt; rt2 <- new_root(qp_mul(rt$p, qp(-7, 1)), rt$c, rt$d, rt$x)
    cd2 <- sq_cand(modifyList(cd$sqrt_poly, list(rt = rt2)), I)
    expect_true(cand_equal_exact(cd, cd2, I, I))
    z <- (I[1] + I[2]) / 2
    expect_false(cand_equal_exact(cd, rat_cand(z), I, c(z, z)))
  }
})
