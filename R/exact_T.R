# exact_T.R
# Certified extreme values of fbar over a general rational polytope, computed on its image T(X) in R^4
# (manuscript Theorem 1, Algorithm 1 and Remark 3). Generalizes R/exact_q.R, which is specific to the polytope F of
# the one-sided marker model, to any polytope given with its exact vertices, edges and two-dimensional faces in the
# coordinates (s0, s1, d0, d1), in which f = (s0 - s1) {d1 / [s1 (1 - s1)] + d0 / [s0 (1 - s0)]}.
#
# Arithmetic: the same as R/exact_q.R, whose primitives are reused (exact rationals, Sturm sequences, exact signs at
# real algebraic numbers, rational interval enclosures). The combinatorial input (T(X), its vertices, edges and
# two-dimensional faces) is exact as well: T(X) is computed by k_project (exact linear programs, cddlib with GMP) and
# k_hull (exact double description on integers), and the faces by k_face_graph from the exact incidence.
#
# Candidates (Theorem 1):
#   (i)   fbar at every vertex (an exact rational; 0 at the singular points (0,0,0,0) and (1,1,0,0));
#   (ii)  on every edge, the roots in (0, 1) of N_e = Num' Den - Num Den', at which Den != 0;
#   (iii) on every two-dimensional face on whose affine hull S = (s0, s1) is injective: the roots t of L in the range
#         of t on the face, t != 1, with phi_1(t) != 0 and phi_0(t) / (t phi_1(t)) > 0; rational branch (E(t) != 0)
#         eta = -phi_0 D / (t E) > 0, square-root branch (E(t) = D(t) = 0) eta = sqrt(phi_0 / (t phi_1)); the point
#         s1 = (t - 1)/(t - eta), s0 = eta s1 is kept if eta != t and it lies in the face, which is decided exactly
#         against the edges of the face as a convex polygon in the coordinates S;
#   (iv)  0 if s0 - s1 takes both signs, or the value 0, at the vertices.
# Output per end point: a certified enclosure [lo, hi] (bigq) of width <= 2^-bits, and the type of the candidate(s)
# that attain it. Completeness of the candidate list rests on Theorem 1 (proof pending human review).
# Requires R/exact_q.R (sourced before this file).

q_fbar_T <- function(v) {               # exact fbar at a rational point (s0, s1, d0, d1)
  s0 <- v[1]; s1 <- v[2]
  if ((s0 == 0 && s1 == 0) || (s0 == 1 && s1 == 1)) return(q0)
  (s0 - s1) * (v[4] / (s1 * (1 - s1)) + v[3] / (s0 * (1 - s0)))
}
iv_f_T <- function(B) {                 # enclosure of f over a box list(s0, s1, d0, d1); NULL if a denominator meets 0
  s0 <- B[[1]]; s1 <- B[[2]]; ds <- iv_sub(s0, s1)
  a1 <- iv_div(iv_mul(ds, B[[4]]), iv_mul(s1, iv_sub(iv(1), s1)))
  a0 <- iv_div(iv_mul(ds, B[[3]]), iv_mul(s0, iv_sub(iv(1), s0)))
  if (is.null(a1) || is.null(a0)) return(NULL)
  iv_add(a1, a0)
}
cand_box_T <- function(boxfun, type, desc) {   # boxfun(K) -> list of 4 intervals, tighter as K grows
  force(boxfun); force(type)
  list(type = type, desc = desc, sgn = function() NA_integer_, enc = function(bits) {
    tgt <- as.bigq(1, as.bigz(2)^bits); K <- bits + 16
    repeat {
      v <- tryCatch({ bx <- boxfun(K); if (is.null(bx)) NULL else iv_f_T(bx) }, error = function(err) NULL)
      if (!is.null(v) && !any(is.na(v)) && iv_width(v) <= tgt) return(v)
      K <- K + 32; if (K > 4096) stop("cand_box_T: no convergence (", type, ")")
    }
  })
}

# V: character vector "s0|s1|d0|d1" (exact rationals); edges: two-column matrix of indices into V; faces: list of
# vertex cycles (indices into V), each the boundary of a two-dimensional face in cyclic order.
exact_bounds_T <- function(V, edges, faces, bits = 128, verbose = FALSE, keep_cand = FALSE) {
  tg0 <- proc.time()[["elapsed"]]
  V <- lapply(strsplit(V, "|", fixed = TRUE), function(p) do.call(c, lapply(p, q_parse)))
  nv <- length(V); ap <- list(C1 = q1, C0 = q1, rd = q0)
  sing <- vapply(V, function(v) (v[1] == 0 && v[2] == 0) || (v[1] == 1 && v[2] == 1), TRUE)
  one <- vapply(V, function(v) v[1] == 1 && v[2] == 1, TRUE)
  cand <- list(); addc <- function(x) cand[[length(cand) + 1]] <<- x
  vdesc <- function(v) paste(as.character(v), collapse = ", ")
  # (i) vertices
  for (k in seq_len(nv)) addc(cand_rational(q_fbar_T(V[[k]]), q0, "vertex", paste("vertex", vdesc(V[[k]]))))
  # (iv) the diagonal
  dsg <- vapply(V, function(v) qsign(v[1] - v[2]), 1L)
  if (any(dsg == 0) || (any(dsg > 0) && any(dsg < 0))) addc(cand_rational(q0, q0, "t_equals_1", "fbar = 0 on {s0 = s1}"))
  # (ii) edges
  n_edge_poly <- 0L
  for (k in seq_len(nrow(edges))) {
    u <- V[[edges[k, 1]]]; w <- V[[edges[k, 2]]]
    S0 <- qp_lin(u[1], w[1]); S1 <- qp_lin(u[2], w[2]); D0 <- qp_lin(u[3], w[3]); D1 <- qp_lin(u[4], w[4])
    nd <- q_numden(ap, S0, S1, D0, D1, qp(1))
    Dn <- qp_sub(qp_mul(qp_der(nd$Num), nd$Den), qp_mul(nd$Num, qp_der(nd$Den)))
    if (qp_zero(Dn)) next
    n_edge_poly <- n_edge_poly + 1L
    for (rt in isolate_roots(Dn, q0, q1)) {
      if (!is.null(rt$x) && (rt$x == 0 || rt$x == 1)) next
      if (sign_at(nd$Den, rt) == 0) next
      addc(cand_numden(ap, nd$Num, nd$Den, rt, "edge_stationary", paste0("edge (", vdesc(u), ") -> (", vdesc(w), "), tau = ", root_desc(rt))))
    }
  }
  # (iii) two-dimensional faces
  n_faces_S <- 0L; n_skip <- c(S = 0L, phi = 0L, L = 0L); deg_L <- setNames(integer(7), paste0("deg", 0:6))
  tpol <- qp(0, 1)
  for (fc in faces) {
    P <- V[fc]; np <- length(P)
    a <- P[[1]]; e1 <- P[[2]] - a; e2 <- P[[3]] - a                  # three consecutive vertices: not collinear
    detS <- e1[1] * e2[2] - e1[2] * e2[1]
    if (detS == 0) { n_skip["S"] <- n_skip["S"] + 1L; next }        # S not injective on the affine hull
    n_faces_S <- n_faces_S + 1L
    # d_a = alpha_a + beta_a s0 + gamma_a s1 on the affine hull: solve with the three vertices (Cramer)
    fit <- function(j) { b <- (e1[j] * e2[2] - e1[2] * e2[j]) / detS; g <- (e1[1] * e2[j] - e1[j] * e2[1]) / detS
      c(alpha = a[j] - b * a[1] - g * a[2], beta = b, gamma = g) }
    c0 <- fit(3); c1 <- fit(4)
    for (p in P) for (j in 3:4) { cf <- if (j == 3) c0 else c1          # every vertex of the face is on the plane
      if (cf[1] + cf[2] * p[1] + cf[3] * p[2] != p[j]) stop("exact_bounds_T: the face is not planar") }
    # d_a = delta_a + theta_a0 (1 - s0) + theta_a1 (1 - s1)
    al0 <- c0[1] + c0[2] + c0[3]; be0 <- -c0[2]; ga0 <- -c0[3]
    al1 <- c1[1] + c1[2] + c1[3]; be1 <- -c1[2]; ga1 <- -c1[3]
    h1 <- c(ga1, be1); h0 <- c(ga0, be0)
    phi1 <- qp_add(h1, al1); phi0 <- -qp_add(h0, c(q0, al0))
    chi <- qp_add(-qp_mul(tpol, qp_add(c(q0, al1), h1)), qp_add(h0, al0))
    if (qp_zero(phi1) || qp_zero(phi0)) { n_skip["phi"] <- n_skip["phi"] + 1L; next }
    pp <- qp_mul(phi1, phi0)
    E <- qp_sub(qp_mul(tpol, qp_der(pp)), pp); D <- qp_sub(qp_mul(tpol, qp_der(chi)), chi)
    L <- qp_sub(qp_mul(tpol, qp_mul(E, E)), qp_mul(pp, qp_mul(D, D)))
    if (qp_zero(L)) { n_skip["L"] <- n_skip["L"] + 1L; next }
    if (qp_deg(L) > 6) stop("internal error: deg L > 6")
    deg_L[qp_deg(L) + 1L] <- deg_L[qp_deg(L) + 1L] + 1L
    W <- P[!vapply(P, function(v) v[1] == 1 && v[2] == 1, TRUE)]; if (!length(W)) next
    tt <- do.call(c, lapply(W, function(v) (1 - v[1]) / (1 - v[2]))); tl <- min(tt); tu <- max(tt)
    # the face as a convex polygon in the coordinates S: row k is <= 0 inside (orientation of the cycle)
    sgo <- qsign(detS)
    gA <- lapply(seq_len(np), function(k) { p <- P[[k]]; q <- P[[if (k == np) 1 else k + 1]]
      o <- c(-(q[2] - p[2]), q[1] - p[1], (q[2] - p[2]) * p[1] - (q[1] - p[1]) * p[2])   # orient(p, q, s), linear in s
      if (sgo > 0) -o else o })
    fdesc <- paste0("2-face (", paste(fc, collapse = ","), ")")
    Pw <- qp_mul(tpol, phi1)
    for (rt in isolate_roots(L, tl, tu)) {
      if (sign_at(qp(-1, 1), rt) == 0) next                         # t == 1: covered by (iv)
      sp1 <- sign_at(phi1, rt); sp0 <- sign_at(phi0, rt)
      if (sp1 == 0 || sp1 * sp0 <= 0) next                          # phi_1 != 0 and phi_0/(t phi_1) > 0
      sE <- sign_at(E, rt); sD <- sign_at(D, rt)
      if (sE != 0) {
        if (sD == 0) stop("internal error: L(t) = 0, E(t) != 0, D(t) = 0 with phi_1 phi_0 != 0")
        if (sp0 * sD * sE >= 0) next                                # eta = -phi0 D/(t E) <= 0
        Un <- qp_mul(phi0, D); Vn <- qp_mul(tpol, E)
        Dt <- qp_add(Un, qp_mul(tpol, Vn)); S0p <- qp_mul(Un, qp(1, -1)); S1p <- qp_mul(Vn, qp(-1, 1))
        sDt <- sign_at(Dt, rt); if (sDt == 0) next                  # eta == t
        ok <- TRUE; onbd <- FALSE
        for (g in gA) { h <- qp_add(qp_add(g[1] * S0p, g[2] * S1p), g[3] * Dt); sh <- sign_at(h, rt); if (sh * sDt > 0) { ok <- FALSE; break }; if (sh == 0) onbd <- TRUE }
        if (!ok) next
        D0h <- qp_add(qp_add(al0 * Dt, be0 * qp_sub(Dt, S0p)), ga0 * qp_sub(Dt, S1p))
        D1h <- qp_add(qp_add(al1 * Dt, be1 * qp_sub(Dt, S0p)), ga1 * qp_sub(Dt, S1p))
        nd <- q_numden(ap, S0p, S1p, D0h, D1h, Dt)
        if (sign_at(nd$Den, rt) == 0) next                          # a singular point
        cc <- cand_numden(ap, nd$Num, nd$Den, rt, "face_stationary", paste0(fdesc, ", eta = -phi0 D/(t E), t = ", root_desc(rt))); cc$onbd <- onbd; addc(cc)
      } else {
        if (sD != 0) stop("internal error: L(t) = 0, E(t) = 0, D(t) != 0 with phi_1 phi_0 != 0")
        seta_t <- sign_xy(-tpol, qp(1), phi0, Pw, rt); if (seta_t == 0) next        # eta == t
        if (sign_xy(qp(-1), qp(1), phi0, Pw, rt) == 0) next                       # eta == 1: the point (1, 1)
        ok <- TRUE; onbd <- FALSE
        for (g in gA) {                                              # row value = (x + y eta)/(eta - t)
          Kc <- g[1] + g[2] + g[3]; Lk <- qp(g[2], g[1])
          x <- qp_sub(Lk, Kc * tpol); y <- qp_sub(qp(Kc), Lk)
          sh <- sign_xy(x, y, phi0, Pw, rt); if (sh * seta_t > 0) { ok <- FALSE; break }; if (sh == 0) onbd <- TRUE
        }
        if (!ok) next
        local({ rr <- rt; PP <- Pw; QQ <- phi0; A0 <- c(al0, be0, ga0); A1 <- c(al1, be1, ga1); ob <- onbd
          cc <- (cand_box_T(function(K) {
            while (iv_width(root_iv(rr)) > as.bigq(1, as.bigz(2)^K)) root_refine(rr, 8)
            I <- root_iv(rr); sg <- iv_sqrt(iv_div(iv_poly(QQ, I), iv_poly(PP, I)), K)
            mu <- iv_div(iv_sub(sg, iv(1)), iv_sub(sg, I)); if (is.null(mu)) return(NULL)   # mu = 1 - s1
            om0 <- iv_mul(I, mu); s <- list(iv_sub(iv(1), om0), iv_sub(iv(1), mu))
            dd <- lapply(list(A0, A1), function(A) iv_add(iv_add(iv(A[1]), iv_scal(A[2], om0)), iv_scal(A[3], mu)))
            list(s[[1]], s[[2]], dd[[1]], dd[[2]])
          }, "face_stationary_sqrt", paste0(fdesc, ", eta = sqrt(phi0/(t phi1)), t = ", root_desc(rr)))); cc$onbd <- ob
          cc$sqrt_poly <- list(rt = rr, phi1 = phi1, phi0 = phi0, chi = chi)   # value 2w + chi/t, w^2 = phi1 phi0/t (exact equality test)
          addc(cc)
        })
      }
    }
  }
  tg1 <- proc.time()[["elapsed"]]
  up <- select_end(cand, +1, q0, FALSE, bits); lo <- select_end(cand, -1, q0, FALSE, bits)
  tg2 <- proc.time()[["elapsed"]]
  list(status = "ok", secs_generate = tg1 - tg0, secs_select = tg2 - tg1, cand = if (keep_cand) cand else NULL, lower = lo$value, upper = up$value, lower_enclosure = lo$enclosure, upper_enclosure = up$enclosure,
       lower_width = lo$width, upper_width = up$width, lower_type = lo$type, upper_type = up$type,
       lower_desc = lo$desc, upper_desc = up$desc,
       counts = c(vertices = nv, edges = nrow(edges), faces = length(faces), faces_S_injective = n_faces_S,
                  faces_S_not_injective = n_skip[["S"]], faces_phi_zero = n_skip[["phi"]], faces_L_zero = n_skip[["L"]],
                  edge_polynomials = n_edge_poly, candidates = length(cand)),
       deg_L = deg_L, gmp = as.character(packageVersion("gmp")))
}

# Certified extreme values of fbar over X = {x : G x <= h} for a problem in the format of R/enum_general.R: T(X) by
# exact linear programs (k_project), its hull and faces exactly (k_hull, k_face_graph), then exact_bounds_T.
# Requires R/enum_general_cpp.R (enum_cpp_load).
certified_bounds <- function(pr, bits = 128, check = TRUE, keep_cand = FALSE, lex = FALSE) {
  enum_cpp_load(); inp <- enum_cpp_input(pr)
  t0 <- proc.time()[["elapsed"]]
  pj <- k_project(inp$A, inp$F, lex = lex); if (pj$status != "ok") return(list(status = pj$status))
  tp <- proc.time()[["elapsed"]]
  tv <- k_tcheck(pj$ptr)
  if (!tv$g1) stop("(G1) fails"); if (!tv$g2) stop("(G2) fails"); if (!tv$g3) stop("(G3) fails")
  if (tv$n_one == pj$npts || tv$n_zero == pj$npts) return(list(status = "degenerate_only"))
  hh <- k_hull(pj$ptr); fg <- k_face_graph(hh$inc, hh$dim, check)
  if (check && fg$check_bad > 0) stop("face tracing and face scan disagree")
  t1 <- proc.time()[["elapsed"]]
  Vt <- k_tpoints(pj$ptr)[hh$vert]
  ex <- exact_bounds_T(Vt, fg$edges, fg$faces, bits, keep_cand = keep_cand)
  t2 <- proc.time()[["elapsed"]]
  ex$secs <- c(projection = t1 - t0, lp_projection = tp - t0, hull_faces = t1 - tp, candidates = t2 - t1,
               generate = ex$secs_generate, select = ex$secs_select, total = t2 - t0)
  ex$Vt <- Vt; ex$fg <- fg
  ex$sizes <- c(dim = hh$dim, vertices = length(hh$vert), facets = hh$nfacets, edges = nrow(fg$edges), faces2 = length(fg$faces),
                lps = pj$lps, rounds = pj$rounds)
  ex
}
