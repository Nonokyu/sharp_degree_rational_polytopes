# Tests for the exact vertex and face enumeration.
fv <- function(G, h) { v <- poly_vrep(G, h); if (v$status != "ok") return(v$status); d <- poly_dim(v); g <- face_graph(v$inc, d)
  list(v = v, d = d, g = g, f = c(nrow(v$Vd), nrow(g$edges), length(g$faces))) }

test_that("cubes, simplices and degenerate polytopes have the right numbers of vertices, edges and two-faces", {
  for (N in 2:5) {
    x <- fv(rbind(diag(N), -diag(N)), c(rep(1, N), rep(0, N)))
    expect_equal(x$f, c(2^N, N * 2^(N - 1), choose(N, 2) * 2^(N - 2))); expect_true(all(lengths(x$g$faces) == 4)); expect_equal(x$d, N)
    x <- fv(rbind(-diag(N), rep(1, N)), c(rep(0, N), 1))
    expect_equal(x$f, c(N + 1, choose(N + 1, 2), choose(N + 1, 3))); expect_true(all(lengths(x$g$faces) == 3))
  }
  s <- as.matrix(expand.grid(c(-1, 1), c(-1, 1), c(-1, 1)))                  # octahedron: every vertex is degenerate
  expect_equal(fv(s, rep(1, 8))$f, c(6, 12, 8))
  G <- rbind(c(0, 0, -1), c(1, 0, 1), c(-1, 0, 1), c(0, 1, 1), c(0, -1, 1), c(0, 0, 1), c(0, 0, -1))   # pyramid, a redundant and a repeated row
  x <- fv(G, c(0, 1, 1, 1, 1, 5, 0)); expect_equal(x$f, c(5, 8, 5)); expect_equal(sort(lengths(x$g$faces)), c(3, 3, 3, 3, 4))
  x <- fv(rbind(-diag(3), rep(1, 3), -rep(1, 3)), c(0, 0, 0, 1, -1))         # a triangle in R^3 (an equality as two rows)
  expect_equal(x$f, c(3, 3, 1)); expect_equal(x$d, 2)
})

test_that("empty and unbounded sets are reported; vertices are exact rationals", {
  expect_equal(fv(rbind(c(1, 0), c(-1, 0), c(0, 1), c(0, -1)), c(1, -2, 1, 0)), "empty")
  expect_equal(fv(rbind(c(-1, 0), c(0, -1), c(0, 1)), c(0, 0, 1)), "unbounded")
  v <- poly_vrep(rbind(c("-1", "0"), c("0", "-1"), c("3", "2")), c("0", "0", "1"))
  key <- sort(paste(as.character(v$V[[1]]), as.character(v$V[[2]])))
  expect_equal(key, sort(c("0 0", "1/3 0", "0 1/2")))
})

test_that("vertices agree with exact enumeration of all row subsets; faces are closed cycles; Euler's relation in R^3", {
  set.seed(5)
  for (it in 1:12) {
    N <- 3; m <- 9; G <- rbind(diag(N), -diag(N), matrix(sample(-4:4, 3 * N, TRUE), 3)); h <- c(rep(3, N), rep(2, N), sample(2:6, 3, TRUE))
    x <- fv(G, h); Gq <- qcols(G); hq <- Qn(h); keys <- character(0)
    for (cb in asplit(combn(m, N), 2)) {
      M <- matrix.bigq(do.call(c, lapply(cb, function(i) row_of(Gq, i))), nrow = N, byrow = TRUE)
      if (qrank(lapply(cb, function(i) row_of(Gq, i))) < N) next
      xx <- qv(qinv(M) %*% matrix.bigq(hq[cb], ncol = 1)); lhs <- do.call(c, lapply(seq_len(m), function(i) sum(row_of(Gq, i) * xx)))
      if (all(lhs <= hq)) keys <- c(keys, paste(as.character(xx), collapse = " "))
    }
    mine <- do.call(paste, lapply(x$v$V, as.character))
    expect_setequal(mine, unique(keys))
    expect_equal(x$f[1] - x$f[2] + x$f[3], 2)                                # V - E + F = 2 for a 3-polytope
    for (Fv in x$g$faces) { nx <- c(Fv[-1], Fv[1]); expect_true(all(x$g$adj[cbind(Fv, nx)])) }
    # incidence is exact: row i is active at vertex v iff G_i v = h_i
    act <- sapply(seq_len(m), function(i) as.logical(Reduce(`+`, lapply(seq_len(N), function(k) Gq[[k]][i] * x$v$V[[k]])) == hq[i]))
    expect_true(all(act == x$v$inc))
  }
})

test_that("convex hull of rational points: extra points, duplicates and a proper affine subspace", {
  P <- as.matrix(expand.grid(0:1, 0:1, 0:1, 0:1)); P <- rbind(P, c(.5, .5, .5, .5), c(0, .5, .5, 1), P[3, ], c(0, 0, 0, .25))
  hh <- poly_hrep_hull(qcols(P)); g <- face_graph(hh$inc, hh$dim)
  expect_equal(c(hh$dim, hh$nfacets, length(hh$vert), nrow(g$edges), length(g$faces)), c(4, 8, 16, 32, 24)); expect_setequal(hh$vert, 1:16)
  set.seed(3); U <- cbind(sample(0:1000, 40), sample(0:1000, 40)); B <- matrix(c(1, 2, -1, 3, 0, 1, 2, -2), 2)   # a plane in R^4
  hh <- poly_hrep_hull(qcols(U %*% B)); g <- face_graph(hh$inc, hh$dim)
  expect_equal(hh$dim, 2); expect_setequal(hh$vert, chull(U)); expect_equal(nrow(g$edges), length(hh$vert)); expect_length(g$faces, 1)
})
