# enum_general.R
# Enumeration of the candidates of the finite algebraic characterization (Theorem 1 of the paper) on a compact
# polytope X = {x in R^N : G x <= h} of any dimension, for affine s_0, s_1, d_0, d_1.
# Requires R/exact_q.R and R/polytope.R.
#
# What is exact and what is not.
#   Exact (rational arithmetic, R/polytope.R): the vertices of X, the vertex-by-row incidence, the edges and the
#   two-dimensional faces, the values T(v) = (s_0, s_1, d_0, d_1)(v) at the vertices, the singular vertices, and,
#   in the projection route, the convex hull of the points T(v) in R^4 and its faces.
#   Floating point (double precision): the candidates on edges and on two-dimensional faces, i.e. the real roots
#   of N_e and L (polyroot with Newton polishing), the reconstructed points and the values of f.
# Validity and completeness are separated. Every value that is reported is f evaluated at a vertex or at a convex
# combination, with nonnegative weights, of two vertices of an edge or of three vertices of a two-face. The
# evaluation uses the seven affine quantities (s_0, s_1, d_0, d_1, 1 - s_0, 1 - s_1, s_0 - s_1), each converted to
# double precision from its exact value at the vertices and interpolated with the same weights, so that
# s_a (1 - s_a) is a product of sums of nonnegative terms and loses no digits when s_a is close to 0 or 1. The
# value is therefore that of f at a point of X up to rounding, i.e. with an absolute error of the order of machine
# precision times |s_0 - s_1| (|d_1| / (s_1 (1 - s_1)) + |d_0| / (s_0 (1 - s_0))); the relative error of f is
# larger where its two terms cancel. The polynomials and all thresholds below only decide
# WHERE f is evaluated. The computed maximum can be too small and the computed minimum too large (a missed or
# inaccurate root, a face skipped by a threshold), but not the reverse, up to rounding.
# The output is not certified; R/exact_q.R remains the certified implementation for N = 4.
# Thresholds (all relative; none is an absolute tolerance): N_e == 0 if max|N_e| <= 1e-13 max|Num| max|Den|;
# S(face) degenerate if the ratio of its singular values is <= 1e-10; phi_a == 0 if max|phi_a| <= 1e-12 times the
# largest fitted coefficient of d_a; L == 0 if E == 0 and D == 0, i.e. if the coefficients of E are <= 1e-12
# max|phi_1 phi_0| and those of D are <= 1e-12 max|chi| (L == 0 is equivalent to E == D == 0 when phi_1 phi_0 != 0).
# The counts of faces with phi_a == 0 or L == 0 are indicative only: on a small face the fitted coefficients carry
# noise of about 1e-16 divided by the spread of S, and a degenerate face may then be processed as a regular one,
# which costs time but yields only further valid trial points;
# a point belongs to a triangle if its barycentric coordinates are >= -1e-12 (then clamped at 0). No test decides
# whether a computed root is real: the real part of every root is tried.
# d_0 and d_1 are divided by their largest absolute value on the edge or face before the polynomials are formed,
# so the candidates do not depend on the scale of d. On an edge the roots are sought twice, once from each end,
# and only parameters up to 1/2 are used from each, so that a cluster of roots next to an end at which s_a or
# 1 - s_a is small is resolved in the parametrisation in which it is next to 0.
# Known limits. (1) A stationary point is located through t = (1 - s_0)/(1 - s_1) and eta = s_0/s_1; on a two-face
# within distance delta of S = (0, 0) or (1, 1) its position has relative accuracy of about 1e-16/delta, which
# changes the value at second order only. (2) Clusters of three or more roots are not treated specially.
# Requires a bounded X: a polyhedron that contains a line stops with an error in dd_cone.
#
# Two routes (Remark 3 of the paper).
#   "faces":       vertices, edges and two-faces of X in R^N.
#   "projection":  the polytope T(X) in R^4 is computed as the convex hull of the images of the vertices of X, and
#                  its vertices, edges and two-faces are enumerated. Both routes then call the same candidate
#                  routine, which uses only the T-values of the vertices: on an edge all four functionals are
#                  affine in the edge parameter, and on a two-face on which S = (s_0, s_1) is injective the face is
#                  affinely isomorphic to the polygon S(face), on which d_0 and d_1 are affine.
#
# Problem format: list(G, h, s0, s1, d0, d1); G an m x N matrix (numeric or character) or a list of N bigq columns;
# each functional a vector c(constant, coefficients) of length N + 1 (numeric, character or bigq).

# ---- floating-point polynomials (coefficients in ascending order) ---------------------------------------------
# trailing coefficients that are zero (rel = 0) or below rel * max|p| are removed; no absolute threshold
gp_trim <- function(p, rel = 0) { k <- which(abs(p) > rel * max(abs(p))); if (!length(k)) 0 else p[seq_len(max(k))] }
gp_scale <- function(p, tau) p * tau^(seq_along(p) - 1)        # coefficients of p(tau u) in u
gp_mul <- function(p, q) { r <- numeric(length(p) + length(q) - 1); for (i in seq_along(p)) r[i:(i + length(q) - 1)] <- r[i:(i + length(q) - 1)] + p[i] * q; r }
gp_add <- function(p, q) { n <- max(length(p), length(q)); c(p, numeric(n - length(p))) + c(q, numeric(n - length(q))) }
gp_der <- function(p) if (length(p) <= 1) 0 else p[-1] * seq_len(length(p) - 1)
gp_val <- function(p, x) { v <- 0; for (k in rev(seq_along(p))) v <- v * x + p[k]; v }
# Trial values from the roots of p: the real part of every root, and its refinement by Newton's method on p. The
# polynomial is solved twice when this makes a difference: as it is (exact zeros removed), so that small leading
# coefficients, which belong to large roots, are kept; and with leading coefficients below 1e-13 max|p| removed, in
# case these are rounding noise. No root is discarded for having an imaginary part: a real root in a cluster is
# returned with one, and additional trial values are harmless for the caller, missing ones are not.
gp_real_roots <- function(p) {
  p0 <- gp_trim(p, 0); if (length(p0) <= 1) return(numeric(0))
  dp <- gp_der(p0); out <- numeric(0)
  for (q in unique(list(p0, gp_trim(p0, 1e-13)))) {
    if (length(q) <= 1) next
    # normalised: polyroot does not return for some polynomials with subnormal coefficients
    z <- tryCatch(polyroot(q / max(abs(q))), error = function(err) complex(0)); if (!length(z)) next
    re <- Re(z); re <- re[is.finite(re)]
    pol <- vapply(re, function(x) { for (k in 1:3) { d <- gp_val(dp, x); if (is.finite(d) && d != 0) x <- x - gp_val(p0, x) / d }; x }, 0)
    out <- c(out, re, pol[is.finite(pol)])
  }
  out
}

# ---- candidates from the T-values of the vertices ----------------------------------------------------------------
# Tx: nv x 7 double matrix (s0, s1, d0, d1, 1 - s0, 1 - s1, s0 - s1), each column converted from exact values;
# sing: 0 (regular), 1 (S = (1,1)), -1 (S = (0,0)) per vertex (exact); edges: two-column matrix; faces: list of
# vertex cycles. Returns a data frame (type, value) and counts.
gen_candidates <- function(Tx, sing, edges, faces) {
  # f at a point given by the seven quantities; NA outside the regular set
  f_x <- function(p) if (min(p[1], p[2], p[5], p[6]) > 0) p[7] * (p[4] / (p[2] * p[6]) + p[3] / (p[1] * p[5])) else NA_real_
  val <- numeric(0); typ <- character(0)
  add <- function(v, t) { v <- v[is.finite(v)]; if (length(v)) { val <<- c(val, v); typ <<- c(typ, rep(t, length(v))) } }
  reg <- sing == 0
  add(ifelse(reg, Tx[, 7] * (Tx[, 4] / (Tx[, 2] * Tx[, 6]) + Tx[, 3] / (Tx[, 1] * Tx[, 5])), 0), "vertex")
  # (ii) edges. Trial parameters in (0, 1/2] for the parametrisation a + tau (b - a) that starts at the end a:
  # roots of N_e and of N_e' (the latter guards against a double root of N_e). If a is singular, Num and Den have
  # the exact factor tau^2, which is removed. Returns NULL if N_e == 0 (f is constant on the edge).
  edge_trials <- function(a, b, sing_a, dm) {
    e <- b - a; pl <- function(k) c(a[k], e[k])
    s0 <- pl(1); s1 <- pl(2); d0 <- pl(3) / dm; d1 <- pl(4) / dm; x0 <- pl(5); x1 <- pl(6); ds <- pl(7)
    Num <- gp_mul(ds, gp_add(gp_mul(d1, gp_mul(s0, x0)), gp_mul(d0, gp_mul(s1, x1)))); Den <- gp_mul(gp_mul(s0, x0), gp_mul(s1, x1))
    if (sing_a != 0) { Num <- Num[-(1:2)]; Den <- Den[-(1:2)] }   # these coefficients are exact zeros: a holds exact zeros
    Ne <- gp_add(gp_mul(gp_der(Num), Den), -gp_mul(Num, gp_der(Den)))
    if (max(abs(Ne)) <= 1e-13 * max(abs(Num)) * max(abs(Den))) return(NULL)
    r <- c(gp_real_roots(Ne), gp_real_roots(gp_der(Ne))); r[r > 0 & r <= 0.5 + 1e-9]
  }
  n_edge_used <- 0L
  for (k in seq_len(nrow(edges))) {
    u <- edges[k, 1]; v <- edges[k, 2]
    if (sing[u] != 0 && sing[v] != 0) next                    # inside Sigma, or s0 = s1 and f = 0 along the edge
    a <- Tx[u, ]; b <- Tx[v, ]; dm <- max(abs(c(a[3:4], b[3:4]))); if (dm == 0) next    # d == 0 and f == 0 on the edge
    ru <- edge_trials(a, b, sing[u], dm); rv <- edge_trials(b, a, sing[v], dm)
    if (is.null(ru) && is.null(rv)) next                      # N_e == 0 in both parametrisations
    n_edge_used <- n_edge_used + 1L
    if (length(ru)) add(vapply(ru, function(r) f_x((1 - r) * a + r * b), 0), "edge")
    if (length(rv)) add(vapply(rv, function(r) f_x((1 - r) * b + r * a), 0), "edge")
  }
  # (iii) two-dimensional faces on which S is injective
  n_face_S <- 0L; n_phi0 <- 0L; n_L0 <- 0L; n_fit <- 0L; degL <- integer(7)
  for (Fv in faces) {
    nF <- length(Fv); if (nF < 3L) next
    S <- Tx[Fv, 1:2, drop = FALSE]; ctr <- colMeans(S); Sc <- sweep(S, 2, ctr); sv <- svd(Sc, nu = 0, nv = 0)$d
    if (sv[1] == 0 || sv[2] <= 1e-10 * sv[1]) next             # S(face) is a segment or a point: S is not injective
    n_face_S <- n_face_S + 1L
    # d_a / dm = cf[1, a] + cf[2, a] s0 + cf[3, a] s1 on the face; fitted in centred and scaled coordinates
    dm <- max(abs(Tx[Fv, 3:4])); if (dm == 0) { n_phi0 <- n_phi0 + 1L; next }                 # d == 0 and f == 0 on the face
    hs <- sv[1] / sqrt(nF)
    cc <- tryCatch(qr.solve(cbind(1, Sc / hs), Tx[Fv, 3:4, drop = FALSE] / dm, tol = 1e-13), error = function(err) NULL)
    if (is.null(cc)) { n_fit <- n_fit + 1L; next }
    cf <- rbind(cc[1, ] - (cc[2, ] * ctr[1] + cc[3, ] * ctr[2]) / hs, cc[2, ] / hs, cc[3, ] / hs)
    de0 <- sum(cf[, 1]); t00 <- -cf[2, 1]; t01 <- -cf[3, 1]; de1 <- sum(cf[, 2]); t10 <- -cf[2, 2]; t11 <- -cf[3, 2]
    phi1 <- c(de1 + t11, t10); phi0 <- -c(t01, de0 + t00); chi <- c(de0 + t01, t00 - t11, -(de1 + t10))
    if (max(abs(phi1)) <= 1e-12 * max(abs(cf[, 2])) || max(abs(phi0)) <= 1e-12 * max(abs(cf[, 1]))) { n_phi0 <- n_phi0 + 1L; next }
    # the variable t is scaled by the geometric centre tau of its range on the face (the range of the vertex
    # ratios, Lemma S7 of the Supplementary Material), so that the roots of interest are of order one when the range is moderate
    tv <- Tx[Fv, 5] / Tx[Fv, 6]; tv <- tv[is.finite(tv) & tv > 0]
    tau <- if (length(tv)) exp(mean(range(log(tv)))) else 1
    p1 <- gp_scale(phi1, tau); p0 <- gp_scale(phi0, tau); ch <- gp_scale(chi, tau)
    pp <- gp_mul(p1, p0); E <- gp_add(gp_mul(c(0, 1), gp_der(pp)), -pp); D <- gp_add(gp_mul(c(0, 1), gp_der(ch)), -ch)
    L <- gp_add(tau * gp_mul(c(0, 1), gp_mul(E, E)), -gp_mul(pp, gp_mul(D, D)))                 # L(tau u), in u (t = tau u)
    # L == 0 iff E == 0 and D == 0, given pp = phi_1 phi_0 != 0. If t E^2 = pp D^2 with D != 0, the degrees
    # (1 + 2 deg E odd, deg E and deg D in {0, 2}) force deg pp = 1, E = -pp(0) and D constant, and the constant
    # terms then give pp(0) = 0, so E = 0 and hence D = 0, a contradiction. The coefficients of E are -pp[1], 0,
    # pp[3] and those of D are -ch[1], 0, ch[3], formed without cancellation.
    if (max(abs(E)) <= 1e-12 * max(abs(pp)) && max(abs(D)) <= 1e-12 * max(abs(ch))) { n_L0 <- n_L0 + 1L; next }
    dg <- length(gp_trim(L, 1e-11)) - 1L; degL[min(dg, 6L) + 1L] <- degL[min(dg, 6L) + 1L] + 1L   # numerical degree
    # Multiple roots. At a common root of D and E the eliminant L has a double root (in particular when E == 0 or
    # D == 0 identically, where L = -phi1 phi0 D^2 or t E^2), and a general-purpose root finder loses about half
    # of the digits there. The real roots of D, E and L' are therefore added to those of L.
    tcand <- tau * c(gp_real_roots(L), gp_real_roots(gp_der(L)), gp_real_roots(D), gp_real_roots(E))
    # fan triangulation of the convex polygon S(face) from its first vertex, for the membership test and for the
    # evaluation of f at a convex combination of three vertices of the face
    b1 <- S[2:(nF - 1L), 1] - S[1, 1]; b2 <- S[2:(nF - 1L), 2] - S[1, 2]; c1 <- S[3:nF, 1] - S[1, 1]; c2 <- S[3:nF, 2] - S[1, 2]
    det <- b1 * c2 - b2 * c1; okT <- abs(det) > 1e-13 * max(abs(det))
    for (tt in tcand) {
      if (!is.finite(tt) || tt <= 0) next
      at <- gp_val(phi1, tt); bt <- gp_val(phi0, tt); q <- bt / (tt * at); if (!is.finite(q) || q <= 0) next
      eta <- sqrt(q); s1 <- (tt - 1) / (tt - eta); s0 <- eta * s1
      if (!is.finite(s1) || !is.finite(s0) || min(s0, s1, 1 - s0, 1 - s1) <= 0) next
      q1 <- s0 - S[1, 1]; q2 <- s1 - S[1, 2]
      w2 <- (q1 * c2 - q2 * c1) / det; w3 <- (b1 * q2 - b2 * q1) / det; w1 <- 1 - w2 - w3
      m <- pmin(w1, w2, w3); m[!okT] <- -Inf; k <- which.max(m); if (m[k] < -1e-12) next        # outside the polygon
      w <- pmax(c(w1[k], w2[k], w3[k]), 0); w <- w / sum(w)
      add(f_x(colSums(w * Tx[Fv[c(1L, k + 1L, k + 2L)], , drop = FALSE])), "face")             # f at a point of the face
    }
  }
  # (iv) the diagonal
  if (min(Tx[, 7]) <= 0 && max(Tx[, 7]) >= 0) add(0, "diagonal")
  list(cand = data.frame(type = typ, value = val), counts = c(edges_used = n_edge_used, faces_S_injective = n_face_S,
       faces_phi_zero = n_phi0, faces_L_zero = n_L0, faces_fit_failed = n_fit), deg_L = setNames(degL, paste0("deg", 0:6)))
}

# ---- driver -------------------------------------------------------------------------------------------------------
gen_bounds <- function(pr, route = c("faces", "projection"), verbose = FALSE) {
  route <- match.arg(route); t0 <- proc.time()[["elapsed"]]
  vr <- poly_vrep(pr$G, pr$h); t1 <- proc.time()[["elapsed"]]
  if (vr$status != "ok") return(list(status = vr$status))
  N <- length(vr$V); nv <- nrow(vr$Vd)
  aff_q <- function(cf) { cf <- Qn(cf); v <- rep(cf[1], nv); for (k in seq_len(N)) if (cf[k + 1] != 0) v <- v + cf[k + 1] * vr$V[[k]]; v }
  TV <- list(aff_q(pr$s0), aff_q(pr$s1), aff_q(pr$d0), aff_q(pr$d1))
  s0 <- TV[[1]]; s1 <- TV[[2]]
  if (any(s0 < 0 | s0 > 1 | s1 < 0 | s1 > 1)) stop("(G1) fails at a vertex")
  one <- as.logical(s0 == 1 & s1 == 1); zero <- as.logical(s0 == 0 & s1 == 0)
  if (any((as.logical(s0 == 0 | s0 == 1 | s1 == 0 | s1 == 1)) & !(one | zero))) stop("(G2) fails at a vertex")
  if (any(as.logical((one | zero) & (TV[[3]] != 0 | TV[[4]] != 0)))) stop("(G3) fails at a singular vertex")
  if (all(one) || all(zero)) return(list(status = "degenerate_only"))   # X lies in one singular face: X° is empty
  sing <- ifelse(one, 1L, ifelse(zero, -1L, 0L))
  Td <- qcols_double(c(TV, list(1 - s0, 1 - s1, s0 - s1)))              # the seven quantities, each from its exact value
  if (route == "faces") {
    dimX <- poly_dim(vr); fg <- face_graph(vr$inc, dimX); t2 <- proc.time()[["elapsed"]]
    cd <- gen_candidates(Td, sing, fg$edges, fg$faces)
    sizes <- c(vertices = nv, edges = nrow(fg$edges), faces2 = length(fg$faces), dim = dimX, rows = length(vr$h), N = N)
  } else {
    hh <- poly_hrep_hull(TV); fg <- face_graph(hh$inc, hh$dim); t2 <- proc.time()[["elapsed"]]
    cd <- gen_candidates(Td[hh$vert, , drop = FALSE], sing[hh$vert], fg$edges, fg$faces)
    sizes <- c(vertices = length(hh$vert), edges = nrow(fg$edges), faces2 = length(fg$faces), dim = hh$dim, rows = hh$nfacets, N = N,
               vertices_X = nv, distinct_images = length(hh$pts))
  }
  t3 <- proc.time()[["elapsed"]]; C <- cd$cand; iu <- which.max(C$value); il <- which.min(C$value)
  list(status = "ok", route = route, lower = C$value[il], upper = C$value[iu], lower_type = C$type[il], upper_type = C$type[iu],
       sizes = sizes, counts = c(cd$counts, candidates = nrow(C)), deg_L = cd$deg_L, has_singular = c(one = any(one), zero = any(zero)),
       secs = c(vertices = t1 - t0, faces = t2 - t1, candidates = t3 - t2, total = t3 - t0), cand = C, Vd = vr$Vd, peak = vr$peak)
}
# the objective at a point x (double), with the continuous extension 0 on the singular set
gen_fbar <- function(pr, x) {
  af <- function(cf) { cf <- as.numeric(as.double(Qn(cf))); cf[1] + sum(cf[-1] * x) }
  s0 <- af(pr$s0); s1 <- af(pr$s1)
  if (min(s0, s1, 1 - s0, 1 - s1) < 1e-12) return(0)
  (s0 - s1) * (af(pr$d1) / (s1 * (1 - s1)) + af(pr$d0) / (s0 * (1 - s0)))
}
