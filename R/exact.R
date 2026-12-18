# exact.R
# Option D: candidate enumeration for the end points of the identified set under
# M(Gamma, Lambda_A, Lambda_Y; e), in floating point (an earlier, uncertified implementation; the certified one is
# R/exact_q.R).
#
# Function name: `enum_bounds`. The candidate list is
# complete by Theorem 1 of the paper; roots are found in floating point (polyroot), NOT by certified isolation.
# Every reported value is psi at a feasible point (an attained inner value) unless *_attained = FALSE
# (closure value RD at pi == 1). Pair it with the BnB outer bound (R/solver.R) for a certified enclosure.
#
# Candidates: (i) vertices of F, closure value RD at pi == 1; (ii) stationary points on edges:
#   - edges avoiding pi == 1: real roots in (0,1) of Num' Den - Num Den' (degree <= 6);
#   - edges incident to pi == 1: closed form nu* = (rho - 1)/(rho x1 - x0), rho = sqrt(-B/A);
# (iii) stationary points inside 2-faces with coordinate s: real roots t of R = P U^2 - Q V^2 (
#   degree <= 10), sigma = -U/V or +sqrt(Q/P), mu = (1 - sigma)/(t - sigma); a t-grid is kept as a
#   supplementary (harmless) source; (iv) RD on {s0 = s1}.

poly_mul <- function(a, b) { out <- numeric(length(a) + length(b) - 1)
  for (i in seq_along(a)) out[i:(i + length(b) - 1)] <- out[i:(i + length(b) - 1)] + a[i] * b; out }
poly_add <- function(a, b) { n <- max(length(a), length(b)); c(a, rep(0, n - length(a))) + c(b, rep(0, n - length(b))) }
poly_der <- function(a) if (length(a) <= 1) 0 else a[-1] * seq_len(length(a) - 1)
poly_eval <- function(a, x) { v <- 0; for (k in rev(seq_along(a))) v <- v * x + a[k]; v }
poly_trim <- function(a, rel = 1e-12) {
  m <- max(abs(a), 0); if (m == 0) return(0)
  while (length(a) > 1 && abs(a[length(a)]) <= rel * m) a <- a[-length(a)]
  a
}
# real roots of a polynomial in [lo, hi] (floating point; Newton-polished)
poly_real_roots <- function(a, lo, hi, tol = 1e-7) {
  a <- poly_trim(a); if (length(a) <= 1) return(numeric(0))
  z <- polyroot(a)
  re <- Re(z)[abs(Im(z)) <= tol * pmax(1, abs(z))]
  da <- poly_der(a)
  re <- sapply(re, function(x) { for (k in 1:3) { d <- poly_eval(da, x); if (d != 0) x <- x - poly_eval(a, x) / d }; x })
  re[re >= lo - 1e-9 & re <= hi + 1e-9]
}
poly_real_roots01 <- function(a) poly_real_roots(a, 0, 1)

enum_bounds <- function(n, r, plo, phi, LY = Inf, LA = Inf, LA_pairs = c("same_y", "all"), e = 0.05,
                        nt = 201, vtol = 1e-9) {
  LA_pairs <- match.arg(LA_pairs)
  # validation shared with cert_bounds
  if (anyNA(c(n, r, plo, phi))) stop("NA input")
  if (any(n <= 0) || abs(sum(n) - 1) > 1e-9) stop("n must be positive and sum to 1")
  if (any(r <= 0)) stop("requires r_z > 0 in every stratum")
  if (any(plo < r - 1e-12) || any(phi > 1 + 1e-12)) stop("need r <= plo and phi <= 1")
  base <- cert_constraints(n, r, plo, phi, LY, LA, LA_pairs, e)
  if (is.null(base)) return(list(status = "empty"))
  G <- base$G; b <- base$b
  V <- vertices4(G, b)
  if (nrow(V) == 0) return(list(status = "empty"))
  V <- V[!duplicated(round(V, 9)), , drop = FALSE]
  one <- is_one(V)
  if (all(one)) return(list(status = "degenerate_only"))
  as <- arm_summary(n); C1 <- as$n0 * as$eps1; C0 <- as$n1 * as$eps0
  Srow <- rbind(c(1 - as$eps0, as$eps0, 0, 0), c(0, 0, 1 - as$eps1, as$eps1))
  feas <- function(P) colSums(G %*% t(P) - b > 1e-10) == 0
  cand <- list()
  add <- function(P, type) {
    P <- matrix(P, ncol = 4); if (!nrow(P)) return()
    P <- P[is.finite(rowSums(P)), , drop = FALSE]; if (!nrow(P)) return()
    ok <- feas(P) & !is_one(P)
    if (!any(ok)) return()
    v <- psi_rows(n, P[ok, , drop = FALSE]); keep <- !is.na(v)
    if (any(keep)) cand[[length(cand) + 1]] <<- data.frame(psi = v[keep], type = type,
      I = I(split(P[ok, , drop = FALSE][keep, , drop = FALSE], seq_len(sum(keep)))))
  }
  # (i) vertices; pi == 1 contributes the closure value RD (not attained)
  add(V, "vertex")
  closure_rd <- any(one)
  act <- abs(G %*% t(V) - b) <= vtol                       # rows x vertices
  nv <- nrow(V); n_edges <- 0
  # (ii) edges: vertex pairs whose common active rows have rank 3
  if (nv >= 2) for (v in 1:(nv - 1)) for (w in (v + 1):nv) {
    cm <- act[, v] & act[, w]
    if (sum(cm) < 3 || qr(G[cm, , drop = FALSE])$rank != 3) next
    n_edges <- n_edges + 1
    if (one[v] || one[w]) {                               # edge incident to pi == 1
      q <- if (one[v]) V[w, ] else V[v, ]
      pq <- psi_parts(n, matrix(q, 1)); x0 <- 1 - pq$s0; x1 <- 1 - pq$s1
      if (x1 <= 0 || x0 <= 0) next
      t0 <- x0 / x1; A <- (1 - t0) * C1 * pq$d1; B <- (1 / t0 - 1) * C0 * pq$d0
      if (A * B < 0) {
        rho <- sqrt(-B / A); den <- rho * x1 - x0
        if (abs(den) > 1e-15) { nu <- (rho - 1) / den
          if (nu > 0 && nu < 1) add(1 - nu * (1 - q), "edge_stationary_at_one") }
      }
      next
    }
    pv <- psi_parts(n, V[c(v, w), ])
    lin <- function(x) c(x[1], x[2] - x[1])
    s0 <- lin(pv$s0); s1 <- lin(pv$s1); d0 <- lin(pv$d0); d1 <- lin(pv$d1)
    om <- function(p) poly_add(c(1), -p)
    Num <- poly_mul(poly_add(s0, -s1), poly_add(C1 * poly_mul(d1, poly_mul(s0, om(s0))), C0 * poly_mul(d0, poly_mul(s1, om(s1)))))
    Den <- poly_mul(poly_mul(s0, om(s0)), poly_mul(s1, om(s1)))
    Dn <- poly_add(poly_mul(poly_der(Num), Den), -poly_mul(Num, poly_der(Den)))
    tau <- pmin(1, pmax(0, poly_real_roots01(Dn)))
    if (length(tau)) add(t(sapply(tau, function(x) V[v, ] + x * (V[w, ] - V[v, ]))), "edge_stationary")
  }
  # (iii) 2-faces
  m <- nrow(G); seen <- character(0); n_faces <- 0
  for (i in 1:(m - 1)) for (j in (i + 1):m) {
    vs <- which(act[i, ] & act[j, ]); if (length(vs) < 3) next
    if (qr(G[c(i, j), , drop = FALSE])$rank < 2) next
    # dimension test by singular values;
    # searching a lower-dimensional F_ij would be harmless anyway (all candidates are feasibility-checked)
    sv <- svd(sweep(V[vs, , drop = FALSE], 2, V[vs[1], ]))$d
    if (length(sv) < 2 || sv[2] <= 1e-9 * max(1, sv[1])) next
    key <- paste(vs, collapse = ","); if (key %in% seen) next; seen <- c(seen, key)
    n_faces <- n_faces + 1
    M <- rbind(Srow, G[i, ], G[j, ])
    if (abs(det(M)) < 1e-10 * prod(sqrt(rowSums(M^2)))) next   # s is not a coordinate (relative test)
    Mi <- solve(M); A <- unname(Mi[, 1:2]); cc <- unname(drop(Mi[, 3:4] %*% c(b[i], b[j])))
    k1 <- c(cc[4], A[4, 1], A[4, 2] - 1); k0 <- c(cc[2], A[2, 1] - 1, A[2, 2])
    al1 <- sum(k1); be1 <- -k1[2]; ga1 <- -k1[3]; al0 <- sum(k0); be0 <- -k0[2]; ga0 <- -k0[3]
    W <- V[vs, , drop = FALSE]; W <- W[!is_one(W), , drop = FALSE]; if (!nrow(W)) next
    pw <- psi_parts(n, W); tt <- (1 - pw$s0) / (1 - pw$s1); tl <- min(tt); tu <- max(tt)
    point <- function(t, sg) {                              # pi at (t, sigma) on the face plane
      if (!is.finite(sg) || sg <= 0 || abs(sg - t) < 1e-14) return(NULL)
      mu <- (sg - 1) / (sg - t); s <- c(1 - t * mu, 1 - mu)
      drop(A %*% s + cc)
    }
    Pf <- function(t) C1 * t * (be1 * t + ga1 + al1); Qf <- function(t) -C0 * (be0 * t + ga0 + t * al0)
    # polynomials in t (coefficient vectors, low -> high)
    h1 <- c(ga1, be1); h0 <- c(ga0, be0)
    P <- C1 * poly_mul(c(0, 1), poly_add(h1, al1)); Q <- -C0 * poly_add(h0, c(0, al0))
    w0 <- poly_add(c(0, al0), h0); w1 <- poly_add(be0 * c(-1, 1), -poly_add(al0, h0))
    c1p <- poly_add(h1, -be1 * c(1, -1))
    t2 <- c(0, 0, 1)
    H0 <- -C0 * poly_mul(c(0, 1), w0)
    H1 <- -C0 * poly_add(w0, poly_mul(c(0, 1), poly_add(w1, -w0)))
    H2 <- poly_add(-C1 * poly_mul(t2, poly_add(c(0, al1), c1p)), C0 * poly_add(al0, poly_add(h0, poly_mul(c(0, 1), w1))))
    H3 <- C1 * poly_mul(t2, poly_add(al1, c1p))
    U <- poly_add(poly_mul(P, H0), poly_mul(Q, H2)); Vp <- poly_add(poly_mul(P, H1), poly_mul(Q, H3))
    R <- poly_add(poly_mul(P, poly_mul(U, U)), -poly_mul(Q, poly_mul(Vp, Vp)))
    pts <- NULL
    if (max(abs(poly_trim(R))) > 0) for (t in poly_real_roots(R, tl, tu)) {
      if (abs(t - 1) < 1e-12 || t <= 0) next
      vv <- poly_eval(Vp, t); pp <- Pf(t); qq <- Qf(t)
      sgs <- c(if (abs(vv) > 1e-300) -poly_eval(U, t) / vv, if (pp != 0 && qq / pp > 0) sqrt(qq / pp))
      for (sg in sgs) pts <- rbind(pts, point(t, sg))
    }
    # roots of V with sigma = +sqrt(Q/P): covers roots of gcd(U, V), incl. the case R == 0 with U, V != 0
    # extra non-stationary points are harmless (feasibility-checked)
    if (max(abs(poly_trim(Vp))) > 0) for (t in poly_real_roots(Vp, tl, tu)) {
      pp <- Pf(t); qq <- Qf(t); if (t > 0 && pp != 0 && qq / pp > 0) pts <- rbind(pts, point(t, sqrt(qq / pp)))
    }
    # roots of U with sigma = +sqrt(Q/P): needed when V == 0 identically (D4 step 4: gcd(U, 0) = U); in floating
    # point V may only be ~0, so both root sets are scanned (extra feasible points are harmless). Found by the
    # exact implementation (R/exact_q.R) on the face (lo_01, hi_10), 2026-12-08.
    if (max(abs(poly_trim(U))) > 0) for (t in poly_real_roots(U, tl, tu)) {
      pp <- Pf(t); qq <- Qf(t); if (t > 0 && pp != 0 && qq / pp > 0) pts <- rbind(pts, point(t, sqrt(qq / pp)))
    }
    if (!is.null(pts)) add(pts, "face_stationary")
    # supplementary grid on the stationary curve (harmless: only adds feasible points)
    if (tu - tl > 1e-12 && nt > 0) {
      tg <- exp(seq(log(tl), log(tu), length.out = nt))
      g <- NULL
      for (t in tg) { pp <- Pf(t); qq <- Qf(t); if (pp != 0 && qq / pp > 0) g <- rbind(g, point(t, sqrt(qq / pp))) }
      if (!is.null(g)) add(g, "face_grid")
    }
  }
  # (iv) psi = RD on {s0 = s1}: attained if F* meets it (mediant argument)
  Wn <- V[!one, , drop = FALSE]; pn <- psi_parts(n, Wn); tv <- (1 - pn$s0) / (1 - pn$s1)
  if (min(tv) <= 1 && max(tv) >= 1) {
    a <- Wn[which.min(tv), ]; z <- Wn[which.max(tv), ]
    pz <- psi_parts(n, rbind(a, z)); xa <- 1 - pz$s0; ya <- 1 - pz$s1
    th <- if (abs((xa[2] - xa[1]) - (ya[2] - ya[1])) > 1e-15) (ya[1] - xa[1]) / ((xa[2] - xa[1]) - (ya[2] - ya[1])) else 0
    add((1 - th) * a + th * z, "t_equals_1")
  }
  C <- do.call(rbind, cand)
  iu <- which.max(C$psi); il <- which.min(C$psi)
  up <- C$psi[iu]; lo <- C$psi[il]; up_att <- lo_att <- TRUE
  if (closure_rd && as$rd > up) { up <- as$rd; up_att <- FALSE }
  if (closure_rd && as$rd < lo) { lo <- as$rd; lo_att <- FALSE }
  list(status = "ok", lower = lo, upper = up, lower_attained = lo_att, upper_attained = up_att,
       lower_type = if (lo_att) C$type[il] else "closure_RD", upper_type = if (up_att) C$type[iu] else "closure_RD",
       witness_lower = if (lo_att) setNames(C$I[[il]], Z_LABELS) else NULL,
       witness_upper = if (up_att) setNames(C$I[[iu]], Z_LABELS) else NULL,
       counts = c(vertices = nv, edges = n_edges, faces = n_faces, candidates = nrow(C)))
}
