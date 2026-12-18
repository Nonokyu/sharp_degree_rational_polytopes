# Tests specific to the compiled kernels. Run by tests/run_tests.R
# only if the kernels can be built. The inputs below were found by an independent adversarial check.
library(testthat)

test_that("a stationary point next to an end of an edge with s of order 1e-30 is found (roots of the reversed polynomial)", {
  z <- strrep("0", 30)
  pr <- list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c(sprintf("15/1%s", z), "47/100"), s1 = c(sprintf("1/1%s", z), "84/100"),
             d0 = c("89/100", "-123/100"), d1 = c("-38/100", "122/100"))
  x <- gen_bounds(pr, "faces")
  for (rt in c("faces", "projection")) { y <- gen_bounds_cpp(pr, rt)
    expect_equal(y$upper, 0.106900692116, tolerance = 1e-9); expect_equal(y$upper, x$upper, tolerance = 1e-12); expect_equal(y$lower, x$lower, tolerance = 1e-12)
    expect_equal(y$upper_type, "edge") }
  for (k in c(20, 26, 28, 40)) { z <- strrep("0", k)
    pr$s0 <- c(sprintf("15/1%s", z), "47/100"); pr$s1 <- c(sprintf("1/1%s", z), "84/100")
    expect_equal(gen_bounds_cpp(pr, "faces")$upper, gen_bounds(pr, "faces")$upper, tolerance = 1e-12) }
})

test_that("malformed input stops with an error instead of returning a value", {
  big <- paste0("1", strrep("0", 400))
  pr <- list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c("1/4", "1/2"), s1 = c("1/2", "-1/4"), d0 = c(big, paste0("-", big)), d1 = c("1", "1"))
  expect_error(gen_bounds_cpp(pr, "faces"), "range of double precision")
  cube3 <- list(G = rbind(diag(3), -diag(3)), h = c(1, 1, 1, 0, 0, 0), s0 = c("1/4", "1/4", "1/4", "0"), s1 = c("1/5", "0", "1/4", "1/4"), d0 = c(1, 2), d1 = c(1, 0, 0, 0))
  expect_error(gen_bounds_cpp(cube3, "faces"), "length N \\+ 1")
  expect_error(k_vrep(matrix(c("1", "0", "-1", "1"), 2, 2), 99L), "horder")
  expect_error(k_vrep(matrix(c("1/0", "1", "1", "-1"), 2, 2)), "zero denominator")
})

test_that("the projection route with a single distinct image returns complete output", {
  pr <- list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c("1/2", "0"), s1 = c("1/3", "0"), d0 = c(1, 0), d1 = c(2, 0))
  x <- gen_bounds_cpp(pr, "projection"); expect_equal(x$status, "ok"); expect_equal(x$lower, x$upper)
  expect_true(all(c("hull_sign_evaluations", "hull_peak_rays") %in% names(x$work)))
  expect_equal(x$upper, gen_bounds(pr, "projection")$upper, tolerance = 1e-14)
})

# ---- direct projection (k_project) and the certified implementation for general polytopes (R/exact_T.R) ----------
test_that("the direct route computes the same T(X) and extreme values as the projection of the vertices", {
  cube3 <- list(G = rbind(diag(3), -diag(3)), h = c(1, 1, 1, 0, 0, 0), s0 = c("1/4", "1/4", "1/4", "0"), s1 = c("1/5", "0", "1/4", "1/4"),
                d0 = c("1/10", "1/20", "0", "-1/20"), d1 = c("0", "1/20", "1/20", "0"))
  a <- gen_bounds_cpp(cube3, "projection", check = TRUE); b <- gen_bounds_cpp(cube3, "direct", check = TRUE)
  expect_equal(b$status, "ok"); expect_equal(b$lower, a$lower, tolerance = 1e-14); expect_equal(b$upper, a$upper, tolerance = 1e-14)
  expect_setequal(k_tpoints(b$ptr)[b$hull$vert], k_tpoints(a$ptr)[a$hull$vert])   # a$ptr holds the T-values of X
  expect_true(b$projection$lps > 0)
})
test_that("the direct route handles a lower-dimensional T(X), a single point and an empty X", {
  flat <- list(G = rbind(diag(2), -diag(2)), h = c(1, 1, 0, 0), s0 = c("1/4", "1/2", "0"), s1 = c("1/4", "1/2", "0"), d0 = c("0", "0", "0"), d1 = c("0", "0", "0"))
  x <- gen_bounds_cpp(flat, "direct"); expect_equal(x$projection$dim, 1L); expect_equal(c(x$lower, x$upper), c(0, 0))
  pt <- list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c("1/2", "0"), s1 = c("1/3", "0"), d0 = c(1, 0), d1 = c(2, 0))
  y <- gen_bounds_cpp(pt, "direct"); expect_equal(y$projection$dim, 0L); expect_equal(y$upper, gen_bounds(pt, "faces")$upper, tolerance = 1e-14)
  empty <- list(G = rbind("1", "-1"), h = c("0", "-1"), s0 = c("1/2", "0"), s1 = c("1/3", "0"), d0 = c(1, 0), d1 = c(2, 0))
  expect_equal(gen_bounds_cpp(empty, "direct")$status, "empty")
})
test_that("certified enclosures reproduce Corollary 1(b), (c) and contain the floating-point values", {
  pe <- list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c("1/2", "-2/5"), s1 = c("4/5", "-1/2"), d0 = c(1, 0), d1 = c(1, 0), N = 1L)
  pf <- list(G = rbind(c("1", "-5/4"), c("-1", "2"), c("-1", "1/2"), c("1", "-4/5")), h = c("-1/4", "1", "0", "0"), s0 = c(0, 1, 0), s1 = c(0, 0, 1), d1 = c(-4, 3, 3), d0 = c(3, -4, -1), N = 2L)
  a <- certified_bounds(pe); b <- certified_bounds(pf)
  expect_equal(a$upper, -2.197302100969, tolerance = 1e-12); expect_equal(a$upper_type, "edge_stationary")
  expect_equal(b$upper, 0.173956649555, tolerance = 1e-12); expect_equal(b$upper_type, "face_stationary")
  expect_true(as.double(a$upper_enclosure[2] - a$upper_enclosure[1]) < 2^-120)
  pfm <- pf; pfm$d0 <- -pf$d0; pfm$d1 <- -pf$d1; bm <- certified_bounds(pfm)                # sign reversal
  expect_equal(bm$lower, -b$upper, tolerance = 1e-14); expect_equal(bm$lower_type, "face_stationary")
})
test_that("certified enclosures agree with those of exact_q on a marker-model instance with a square-root face optimum", {
  I <- read.csv(file.path(ROOT, "results/benchmark/instances.csv"), stringsAsFactors = FALSE); x <- I[I$key == "wide_5001", ]
  v4 <- function(p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
  ex <- exact_bounds(v4("n"), v4("r"), v4("plo"), v4("phi"), x$LY, x$LA, x$pairs, x$e)
  pr <- marker_problem(v4("n"), v4("r"), v4("plo"), v4("phi"), x$LY, x$LA, x$pairs, x$e)
  cb <- certified_bounds(pr); rd <- Qn(pr$rd)
  expect_true("face_stationary_sqrt" %in% c(cb$lower_type, cb$upper_type))
  expect_true(ex$lower_enclosure[1] - rd <= cb$lower_enclosure[2] && cb$lower_enclosure[1] <= ex$lower_enclosure[2] - rd)
  expect_true(ex$upper_enclosure[1] - rd <= cb$upper_enclosure[2] && cb$upper_enclosure[1] <= ex$upper_enclosure[2] - rd)
})
