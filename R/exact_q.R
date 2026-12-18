# exact_q.R
# Exact-rational enumeration of the candidates of the finite algebraic characterization (Theorem 1 of the paper)
# for the end points of the identified set under M(Gamma, Lambda_A,
# Lambda_Y; e), i.e. on the four-dimensional polytope F of the one-sided marker model.
# History: the earlier version (R/reference/exact_q_deg10.R) used the degree-ten polynomial
# R = -t phi_0 (t-1)^2 L on two-faces; this version uses the separable normal form and the degree-six eliminant L
# directly, and decides the attained flag by an exact sign test.
#
# Arithmetic: every input is converted to an exact rational (gmp::bigq; a double is taken at its exact binary
# value; a character such as "1/20" is parsed exactly). Vertices, active sets, ranks, face tests and all
# polynomial coefficients are exact rationals. Real roots are isolated by Sturm sequences (Basu, Pollack & Roy
# 2006, Thm 2.50) with bisection at non-root rational points. A real algebraic number is represented by
# (square-free polynomial, isolating interval) or by an exact rational. Signs of polynomials at such a number
# are decided exactly: zero iff the gcd with the defining polynomial vanishes there (BPR Alg 10.6 style),
# otherwise by refining the interval until an interval evaluation excludes 0. Square roots of rationals or of
# algebraic numbers (edges incident to pi == 1; common roots of D and E on a two-face) are handled by exact
# sign rules for x + y sqrt(w) and by rational interval enclosures for values.
#
# Two-faces (Section 2.2 of the paper). With t = (1 - s0)/(1 - s1) and eta = s0/s1,
#   psi - RD = phi_1(t) eta + phi_0(t)/(t eta) + chi(t)/t,
#   E = t (phi_1 phi_0)' - phi_1 phi_0,  D = t chi' - chi,  L = t E^2 - phi_1 phi_0 D^2  (degree <= 6).
# Faces with phi_1 == 0, phi_0 == 0 or L == 0 give no candidates. At a root t of L in the t-range of the face,
# t != 1, with phi_1(t) != 0 and phi_0(t)/(t phi_1(t)) > 0:
#   E(t) != 0:  eta = -phi_0 D/(t E) (rational in t), kept if eta > 0 (the stationary sign of w = phi_1 eta);
#   E(t) == 0:  then D(t) == 0, and eta = sqrt(phi_0/(t phi_1)).
# The point is s1 = (t - 1)/(t - eta), s0 = eta s1; it is kept if it satisfies every row exactly.
#
# Output per end point: a certified enclosure [lo, hi] (bigq) of width <= 2^-bits, the candidate(s) attaining
# it with their algebraic description, and the attained flag (FALSE only for the closure value RD at pi == 1).
# The flag is exact: every candidate carries the exact sign of (value - RD), and the end point is "not attained"
# iff pi == 1 is in F and every candidate in F \ {1} is strictly on the inner side of RD. When that comparison
# is settled by the enclosures alone no sign is computed (flag_method "enclosure", otherwise "exact_sign").
# Completeness of the candidate list rests on Theorem 1 of the paper (proof pending human review).
# Requires the CRAN package gmp.

suppressMessages(library(gmp))

q_parse <- function(s) {                 # "3/20", "-0.0125", "7" -> exact bigq
  s <- trimws(s)
  if (grepl("^[-+]?[0-9]+(/[0-9]+)?$", s)) {
    s2 <- sub("^([-+]?)0+([0-9])", "\\1\\2", s); s2 <- sub("/0+([0-9])", "/\\1", s2); return(as.bigq(s2))
  }
  m <- regmatches(s, regexec("^([-+]?)([0-9]*)\\.([0-9]+)$", s))[[1]]
  if (length(m) != 4) stop("cannot parse rational: ", s)
  digs <- sub("^0+", "", paste0(m[3], m[4])); if (digs == "") digs <- "0"   # no leading 0 (gmp reads it as octal)
  v <- as.bigq(as.bigz(digs), as.bigz(10)^nchar(m[4]))
  if (m[2] == "-") -v else v
}
Qn <- function(x) {                       # exact rational
  if (is.bigq(x)) return(x)
  if (is.character(x)) return(do.call(c, lapply(x, q_parse)))
  if (any(!is.finite(x))) stop("non-finite input to Qn")
  as.bigq(x)
}
q0 <- as.bigq(0); q1 <- as.bigq(1)
qv <- function(x) { dim(x) <- NULL; x }   # drop bigq matrix dims
qsign <- function(x) as.integer(sign(x))  # sign of a bigq scalar, exact

# ---- polynomials over Q (bigq vectors, coefficients low -> high) -------------------------------------
qp <- function(...) Qn(c(...))
qp_trim <- function(a) { while (length(a) > 1 && a[length(a)] == 0) a <- a[-length(a)]; a }
qp_zero <- function(a) { a <- qp_trim(a); length(a) == 1 && a[1] == 0 }
qp_deg <- function(a) { a <- qp_trim(a); if (length(a) == 1 && a[1] == 0) -1L else length(a) - 1L }
qp_pad <- function(a, n) if (length(a) < n) c(a, as.bigq(rep(0, n - length(a)))) else a
qp_add <- function(a, b) { n <- max(length(a), length(b)); qp_trim(qp_pad(a, n) + qp_pad(b, n)) }
qp_sub <- function(a, b) qp_add(a, -b)
qp_mul <- function(a, b) {
  a <- qp_trim(a); b <- qp_trim(b)
  out <- as.bigq(rep(0, length(a) + length(b) - 1))
  for (i in seq_along(a)) if (a[i] != 0) { idx <- i:(i + length(b) - 1); out[idx] <- out[idx] + a[i] * b }
  qp_trim(out)
}
qp_der <- function(a) { a <- qp_trim(a); if (length(a) <= 1) return(q0); qp_trim(a[-1] * as.bigq(seq_len(length(a) - 1))) }
qp_eval <- function(a, x) { v <- q0; for (k in rev(seq_along(a))) v <- v * x + a[k]; v }
qp_divrem <- function(a, b) {
  a <- qp_trim(a); b <- qp_trim(b); if (qp_zero(b)) stop("division by zero polynomial")
  db <- length(b) - 1; q <- as.bigq(rep(0, max(1, length(a) - db))); lb <- b[length(b)]
  while (!qp_zero(a) && length(a) - 1 >= db) {
    k <- length(a) - 1 - db; cf <- a[length(a)] / lb; q[k + 1] <- cf
    a <- qp_trim(qp_sub(a, c(as.bigq(rep(0, k)), cf * b)))
    if (length(a) - 1 >= db + k + 1) stop("divrem: degree did not drop")
  }
  list(q = qp_trim(q), r = qp_trim(a))
}
qp_monic <- function(a) { a <- qp_trim(a); if (qp_zero(a)) a else a / a[length(a)] }
qp_gcd <- function(a, b) {
  a <- qp_trim(a); b <- qp_trim(b)
  while (!qp_zero(b)) { r <- qp_divrem(a, b)$r; a <- b; b <- r }
  qp_monic(a)
}
qp_sqfree <- function(a) { a <- qp_trim(a); g <- qp_gcd(a, qp_der(a)); if (qp_deg(g) <= 0) qp_monic(a) else qp_monic(qp_divrem(a, g)$q) }
qp_lin <- function(x0, x1) qp_trim(c(x0, x1 - x0))  # value x0 at 0, x1 at 1 (as polynomial in tau)

# ---- Sturm sequences and root isolation ---------------------------------------------------------------
qp_sturm <- function(p) {
  S <- list(p, qp_der(p))
  repeat {
    k <- length(S); if (qp_deg(S[[k]]) <= 0) break
    r <- qp_divrem(S[[k - 1]], S[[k]])$r; if (qp_zero(r)) break
    S[[k + 1]] <- -r
  }
  S
}
sturm_var <- function(S, x) {
  s <- vapply(S, function(p) qsign(qp_eval(p, x)), 1L); s <- s[s != 0]
  if (length(s) < 2) 0L else sum(s[-1] != s[-length(s)])
}
# a non-root rational in (a, b), near the midpoint (p has finitely many roots)
nonroot_mid <- function(p, a, b) {
  for (k in 2:400) for (j in c(k %/% 2, k %/% 2 + 1)) {
    if (j <= 0 || j >= k) next
    m <- a + (b - a) * as.bigq(j, k); if (qp_eval(p, m) != 0) return(m)
  }
  stop("nonroot_mid failed")
}
# Real roots of p in the closed interval [lo, hi]. Returns a list of root environments
# (p: square-free defining polynomial with p(c), p(d) != 0 and exactly one root in (c, d); or x: exact rational).
new_root <- function(p, c, d, x = NULL) { e <- new.env(); e$p <- p; e$c <- c; e$d <- d; e$x <- x; e }
isolate_roots <- function(p, lo, hi) {
  p <- qp_sqfree(p); out <- list()
  if (qp_deg(p) < 1 || hi < lo) return(out)
  for (z in unique(as.character(c(lo, hi)))) {             # exact end roots, then deflate them
    z <- as.bigq(z)
    if (qp_eval(p, z) == 0) { out[[length(out) + 1]] <- new_root(p, z, z, z); p <- qp_monic(qp_divrem(p, qp(-z, 1))$q) }
  }
  if (qp_deg(p) < 1 || hi == lo) return(out)
  S <- qp_sturm(p)                                          # p(lo), p(hi) != 0 now
  stack <- list(list(lo, hi, sturm_var(S, lo) - sturm_var(S, hi)))
  while (length(stack)) {
    it <- stack[[length(stack)]]; stack[[length(stack)]] <- NULL
    l <- it[[1]]; r <- it[[2]]; cnt <- it[[3]]
    if (cnt == 0) next
    if (cnt == 1) { out[[length(out) + 1]] <- new_root(p, l, r); next }
    m <- nonroot_mid(p, l, r); vm <- sturm_var(S, m)
    stack[[length(stack) + 1]] <- list(l, m, sturm_var(S, l) - vm)
    stack[[length(stack) + 1]] <- list(m, r, vm - sturm_var(S, r))
  }
  out
}
root_refine <- function(rt, k = 1) {
  for (i in seq_len(k)) {
    if (!is.null(rt$x)) return(invisible(rt))
    m <- (rt$c + rt$d) / 2; v <- qp_eval(rt$p, m)
    if (v == 0) { rt$x <- m; rt$c <- m; rt$d <- m; return(invisible(rt)) }
    if (qsign(v) == qsign(qp_eval(rt$p, rt$c))) rt$c <- m else rt$d <- m
  }
  invisible(rt)
}
root_iv <- function(rt) if (!is.null(rt$x)) c(rt$x, rt$x) else c(rt$c, rt$d)
root_desc <- function(rt) {
  if (!is.null(rt$x)) return(paste0("rational root ", as.character(rt$x)))
  paste0("root of [", paste(as.character(rt$p), collapse = ", "), "] (low->high) in (",
         as.character(rt$c), ", ", as.character(rt$d), ")")
}

# ---- interval arithmetic with bigq ends -------------------------------------------------------------
iv <- function(lo, hi = lo) c(Qn(lo), Qn(hi))
iv_add <- function(x, y) c(x[1] + y[1], x[2] + y[2])
iv_neg <- function(x) c(-x[2], -x[1])
iv_sub <- function(x, y) iv_add(x, iv_neg(y))
iv_mul <- function(x, y) { p <- c(x[1] * y[1], x[1] * y[2], x[2] * y[1], x[2] * y[2]); c(min(p), max(p)) }
iv_scal <- function(k, x) if (k >= 0) c(k * x[1], k * x[2]) else c(k * x[2], k * x[1])
iv_div <- function(x, y) { if (y[1] <= 0 && y[2] >= 0) return(NULL); iv_mul(x, c(1 / y[2], 1 / y[1])) }
iv_poly <- function(a, x) { v <- iv(0); for (k in rev(seq_along(a))) v <- iv_add(iv_mul(v, x), iv(a[k])); v }
iv_width <- function(x) x[2] - x[1]
isqrt_z <- function(N) {                 # floor(sqrt(N)) for a bigz N >= 0
  if (N == 0) return(as.bigz(0))
  x <- as.bigz(2)^(ceiling(sizeinbase(N, 2) / 2) + 1)
  repeat { y <- (x + N %/% x) %/% 2; if (y >= x) break; x <- y }
  while (x * x > N) x <- x - 1
  while ((x + 1) * (x + 1) <= N) x <- x + 1
  x
}
q_floor <- function(x) numerator(x) %/% denominator(x)
q_ceil <- function(x) -((-numerator(x)) %/% denominator(x))
iv_sqrt <- function(x, K) {              # enclosure of sqrt over x (x[1] >= 0), resolution 2^-K
  if (x[1] < 0) stop("iv_sqrt of a negative interval")
  S <- as.bigz(4)^K; T <- as.bigq(as.bigz(2)^K)
  c(as.bigq(isqrt_z(q_floor(x[1] * S))) / T, as.bigq(isqrt_z(q_ceil(x[2] * S)) + 1) / T)
}

# ---- exact signs at algebraic numbers ------------------------------------------------------------------
# sign of polynomial h at the root rt (exact)
sign_at <- function(h, rt) {
  h <- qp_trim(h); if (qp_zero(h)) return(0L)
  if (!is.null(rt$x)) return(qsign(qp_eval(h, rt$x)))
  g <- qp_gcd(h, rt$p)
  if (qp_deg(g) >= 1 && qsign(qp_eval(g, rt$c)) != qsign(qp_eval(g, rt$d))) return(0L)
  repeat {
    v <- iv_poly(h, root_iv(rt))
    if (v[1] > 0) return(1L); if (v[2] < 0) return(-1L)
    root_refine(rt, 4)
    if (!is.null(rt$x)) return(qsign(qp_eval(h, rt$x)))
  }
}
# sign of x + y sqrt(Qw/Pw) at rt (x, y, Qw, Pw polynomials; Qw/Pw > 0 at rt)
sign_xy <- function(x, y, Qw, Pw, rt) {
  sx <- sign_at(x, rt); sy <- sign_at(y, rt)
  if (sy == 0) return(sx); if (sx == 0) return(sy); if (sx == sy) return(sx)
  sx * sign_at(qp_sub(qp_mul(qp_mul(x, x), Pw), qp_mul(qp_mul(y, y), Qw)), rt) * sign_at(Pw, rt)
}
# same for rational constants x, y, w (w > 0)
sign_xy_c <- function(x, y, w) {
  sx <- qsign(x); sy <- qsign(y)
  if (sy == 0) return(sx); if (sx == 0) return(sy); if (sx == sy) return(sx)
  sx * qsign(x * x - y * y * w)
}

# ---- model: exact constraints, vertices, psi ------------------------------------------------------------
# Rows G pi <= b (no normalisation). Inputs: n, r, plo, phi length-4 (order 00, 01, 10, 11); LY, LA numeric
# Inf or a finite value (double, character or bigq); e in (0, 1/2).
qconstraints <- function(n, r, plo, phi, LY = Inf, LA = Inf, LA_pairs = c("same_y", "all"), e) {
  LA_pairs <- match.arg(LA_pairs)
  n <- Qn(n); r <- Qn(r); plo <- Qn(plo); phi <- Qn(phi); e <- Qn(e)
  if (e <= 0 || e >= as.bigq(1, 2)) stop("e must be in (0, 1/2)")
  fin <- function(L) !(is.numeric(L) && !is.finite(L))
  if (fin(LY) && Qn(LY) < 1) stop("Lambda must be >= 1"); if (fin(LA) && Qn(LA) < 1) stop("Lambda must be >= 1")
  if (any(plo > phi)) return(NULL)
  rows <- list(); bb <- list(); nm <- character(0)
  add <- function(g, b0, name) { rows[[length(rows) + 1]] <<- g; bb[[length(bb) + 1]] <<- Qn(b0); nm <<- c(nm, name) }
  unit <- function(i, s = 1) { g <- as.bigq(rep(0, 4)); g[i] <- as.bigq(s); g }
  for (i in 1:4) { add(unit(i, -1), -plo[i], paste0("lo_", i)); add(unit(i, 1), phi[i], paste0("hi_", i)) }
  ratio <- function(i, j, L, tag) { g <- as.bigq(rep(0, 4)); g[j] <- r[i]; g[i] <- g[i] - L * r[j]; add(g, 0, tag) }
  if (fin(LY)) { L <- Qn(LY); for (a in 0:1) { i0 <- 2 * a + 1; i1 <- 2 * a + 2
    ratio(i1, i0, L, paste0("LY_", a, "_1/0")); ratio(i0, i1, L, paste0("LY_", a, "_0/1")) } }
  if (fin(LA)) { L <- Qn(LA)
    prs <- if (LA_pairs == "same_y") rbind(c(1, 3), c(2, 4)) else as.matrix(expand.grid(c(1, 2), c(3, 4)))
    for (k in seq_len(nrow(prs))) { i <- prs[k, 1]; j <- prs[k, 2]
      ratio(j, i, L, paste0("LA_", j, "/", i)); ratio(i, j, L, paste0("LA_", i, "/", j)) } }
  arm1 <- as.bigq(c(0, 0, 1, 1)); m <- n
  add(e * m - arm1 * m, 0, "C3e_U1_lo"); add(arm1 * m - (1 - e) * m, 0, "C3e_U1_hi")
  add(-(e * m - arm1 * m), -(e * sum(m) - sum(arm1 * m)), "C3e_U0_lo")
  add(-(arm1 * m - (1 - e) * m), -(sum(arm1 * m) - (1 - e) * sum(m)), "C3e_U0_hi")
  keep <- vapply(rows, function(g) any(g != 0), TRUE)
  rows <- rows[keep]; bb <- bb[keep]; nm <- nm[keep]
  list(rows = rows, b = do.call(c, bb), names = nm,
       cols = lapply(1:4, function(j) do.call(c, lapply(rows, function(g) g[j]))))
}
qdet3 <- function(a, b, c) a[[1]] * (b[[2]] * c[[3]] - b[[3]] * c[[2]]) - a[[2]] * (b[[1]] * c[[3]] - b[[3]] * c[[1]]) +
  a[[3]] * (b[[1]] * c[[2]] - b[[2]] * c[[1]])
qdet4 <- function(R) {                  # R[[k]][[j]]: row k, column j (bigq vectors over subsets)
  out <- NULL
  for (j in 1:4) {
    minor <- lapply(2:4, function(k) R[[k]][-j])
    t <- R[[1]][[j]] * qdet3(minor[[1]], minor[[2]], minor[[3]])
    out <- if (is.null(out)) (if (j %% 2) t else -t) else (if (j %% 2) out + t else out - t)
  }
  out
}
qvertices <- function(cs) {
  m <- length(cs$b); C <- t(combn(m, 4))
  R <- lapply(1:4, function(k) lapply(1:4, function(j) cs$cols[[j]][C[, k]]))
  B <- lapply(1:4, function(k) cs$b[C[, k]])
  D <- qdet4(R); ok <- which(D != 0)
  if (!length(ok)) return(list())
  R <- lapply(R, function(rk) lapply(rk, function(v) v[ok])); B <- lapply(B, function(v) v[ok]); D <- D[ok]
  X <- lapply(1:4, function(j) { Rj <- lapply(1:4, function(k) { x <- R[[k]]; x[[j]] <- B[[k]]; x }); qdet4(Rj) / D })
  feas <- rep(TRUE, length(D))
  for (i in seq_len(m)) {
    gi <- lapply(1:4, function(j) cs$cols[[j]][i])
    lhs <- gi[[1]] * X[[1]] + gi[[2]] * X[[2]] + gi[[3]] * X[[3]] + gi[[4]] * X[[4]]
    feas <- feas & as.logical(lhs <= cs$b[i])
  }
  idx <- which(feas); if (!length(idx)) return(list())
  V <- lapply(idx, function(k) do.call(c, lapply(1:4, function(j) X[[j]][k])))
  key <- vapply(V, function(v) paste(as.character(v), collapse = "|"), "")
  V[!duplicated(key)]
}
qrank <- function(rows) {               # exact rank of a list of bigq vectors (length 4)
  if (!length(rows)) return(0L)
  M <- rows; rk <- 0L; ncol <- length(M[[1]]); used <- rep(FALSE, length(M))
  for (j in seq_len(ncol)) {
    piv <- which(!used & vapply(M, function(v) v[j] != 0, TRUE))[1]
    if (is.na(piv)) next
    used[piv] <- TRUE; rk <- rk + 1L
    for (i in which(!used)) if (M[[i]][j] != 0) M[[i]] <- M[[i]] - M[[i]][j] / M[[piv]][j] * M[[piv]]
  }
  rk
}
qinv <- function(M) {                   # exact inverse with row pivoting (gmp's solve.bigq does not pivot)
  k <- nrow(M); A <- lapply(1:k, function(i) qv(M[i, ])); I <- lapply(1:k, function(i) { e <- as.bigq(rep(0, k)); e[i] <- q1; e })
  for (j in 1:k) {
    piv <- j - 1 + which(vapply(A[j:k], function(v) v[j] != 0, TRUE))[1]
    if (is.na(piv)) stop("qinv: singular")
    if (piv != j) { tmp <- A[[j]]; A[[j]] <- A[[piv]]; A[[piv]] <- tmp; tmp <- I[[j]]; I[[j]] <- I[[piv]]; I[[piv]] <- tmp }
    pv <- A[[j]][j]; A[[j]] <- A[[j]] / pv; I[[j]] <- I[[j]] / pv
    for (i in setdiff(1:k, j)) if (A[[i]][j] != 0) { f <- A[[i]][j]; A[[i]] <- A[[i]] - f * A[[j]]; I[[i]] <- I[[i]] - f * I[[j]] }
  }
  matrix.bigq(do.call(c, I), nrow = k, byrow = TRUE)
}
qdot <- function(g, x) g[1] * x[1] + g[2] * x[2] + g[3] * x[3] + g[4] * x[4]
q_is_one <- function(v) all(v == 1)
qparts <- function(n) {                 # arm summaries, exact
  n <- Qn(n); n0 <- n[1] + n[2]; n1 <- n[3] + n[4]; e0 <- n[2] / n0; e1 <- n[4] / n1
  list(n = n, e0 = e0, e1 = e1, C1 = n0 * e1, C0 = n1 * e0, rd = e1 - e0,
       S0 = c(1 - e0, e0, q0, q0), S1 = c(q0, q0, 1 - e1, e1))
}
q_sd <- function(ap, v) { s0 <- qdot(ap$S0, v); s1 <- qdot(ap$S1, v); list(s0 = s0, s1 = s1, d0 = v[2] - s0, d1 = v[4] - s1) }
q_psi <- function(ap, v) {              # exact psi at a rational point with s_a in (0,1)
  p <- q_sd(ap, v)
  ap$rd + ap$C1 * (p$s0 - p$s1) / (p$s1 * (1 - p$s1)) * p$d1 + ap$C0 * (p$s0 - p$s1) / (p$s0 * (1 - p$s0)) * p$d0
}
# psi - RD = Num/Den from (S0, S1, D0, D1) given as polynomials (homogeneous form, common denominator D):
# s_a = S_a / D, d_a = D_a / D  =>  psi - RD = (S0 - S1)[C1 D1 S0 (D - S0) + C0 D0 S1 (D - S1)] / (S0 (D - S0) S1 (D - S1))
q_numden <- function(ap, S0, S1, D0, D1, D) {
  oS0 <- qp_sub(D, S0); oS1 <- qp_sub(D, S1)
  Num <- qp_mul(qp_sub(S0, S1), qp_add(ap$C1 * qp_mul(D1, qp_mul(S0, oS0)), ap$C0 * qp_mul(D0, qp_mul(S1, oS1))))
  Den <- qp_mul(qp_mul(S0, oS0), qp_mul(S1, oS1))
  list(Num = Num, Den = Den)
}
iv_psi_pi <- function(ap, P) {          # psi over a box of pi (list of 4 intervals)
  s0 <- iv_add(iv_scal(ap$S0[1], P[[1]]), iv_scal(ap$S0[2], P[[2]])); s1 <- iv_add(iv_scal(ap$S1[3], P[[3]]), iv_scal(ap$S1[4], P[[4]]))
  d0 <- iv_scal(1 - ap$e0, iv_sub(P[[2]], P[[1]])); d1 <- iv_scal(1 - ap$e1, iv_sub(P[[4]], P[[3]]))
  ds <- iv_sub(s0, s1)
  a1 <- iv_div(iv_mul(ds, d1), iv_mul(s1, iv_sub(iv(1), s1))); a0 <- iv_div(iv_mul(ds, d0), iv_mul(s0, iv_sub(iv(1), s0)))
  if (is.null(a1) || is.null(a0)) return(NULL)
  iv_add(iv(ap$rd), iv_add(iv_scal(ap$C1, a1), iv_scal(ap$C0, a0)))
}

# ---- candidates -----------------------------------------------------------------------------------------
# Each candidate: list(type, desc, enc = function(bits) -> interval, sgn = function() -> exact sign of value - RD)
cand_rational <- function(val, rd, type, desc) {
  force(val); force(rd); list(type = type, desc = desc, enc = function(bits) c(val, val), sgn = function() qsign(val - rd))
}
cand_numden <- function(ap, Num, Den, rt, type, desc) {
  force(ap); force(Num); force(Den); force(rt); force(type)
  list(type = type, desc = desc, sgn = function() sign_at(Num, rt) * sign_at(Den, rt), enc = function(bits) {
    tgt <- as.bigq(1, as.bigz(2)^bits)
    repeat {
      I <- root_iv(rt); v <- iv_div(iv_poly(Num, I), iv_poly(Den, I))
      if (!is.null(v)) { v <- iv_add(iv(ap$rd), v); if (iv_width(v) <= tgt) return(v) }
      root_refine(rt, 8)
    }
  })
}
cand_pibox <- function(ap, pibox_fun, sgn_fun, type, desc) {   # pibox_fun(K) -> list of 4 intervals, tighter as K grows
  force(ap); force(pibox_fun); force(sgn_fun); force(type)
  list(type = type, desc = desc, sgn = sgn_fun, enc = function(bits) {
    tgt <- as.bigq(1, as.bigz(2)^bits); K <- bits + 16
    repeat {
      # NULL when the box is not yet usable at resolution K (an interval division by an interval containing 0)
      v <- tryCatch({
        bx <- pibox_fun(K)
        bad <- is.null(bx) || any(vapply(bx, function(b) is.null(b) || length(b) != 2 || any(is.na(b)), TRUE))
        if (bad) NULL else iv_psi_pi(ap, bx)
      }, error = function(err) NULL)
      if (!is.null(v) && !any(is.na(v)) && iv_width(v) <= tgt) return(v)
      K <- K + 32; if (K > 4096) stop("cand_pibox: no convergence (", type, ")")
    }
  })
}

# ---- selection of an end point ---------------------------------------------------------------------------
# cand: list of candidates in F \ {1}; sg = +1 for the upper end, -1 for the lower end (oriented values sg * psi);
# rd: the closure value at pi == 1, used only if closure_rd (pi == 1 in F). Certified enclosures; exact flag.
select_end <- function(cand, sg, rd, closure_rd, bits = 128) {
  e0 <- lapply(cand, function(cd) cd$enc(min(48, bits)))
  lo <- do.call(c, lapply(e0, function(x) if (sg > 0) x[1] else -x[2]))
  hi <- do.call(c, lapply(e0, function(x) if (sg > 0) x[2] else -x[1]))
  best_lo <- max(lo); live <- which(hi >= best_lo)
  ef <- lapply(cand[live], function(cd) cd$enc(bits))
  lo2 <- do.call(c, lapply(ef, function(x) if (sg > 0) x[1] else -x[2]))
  hi2 <- do.call(c, lapply(ef, function(x) if (sg > 0) x[2] else -x[1]))
  L <- max(lo2); H <- max(hi2); arg <- live[which(hi2 >= L)]
  att <- TRUE; method <- "enclosure"
  # Closure value at pi == 1 (oriented v1). The end point is the larger of v1 and the best candidate value in
  # F \ {1}; it is attained in F \ {1} iff some candidate there has oriented value >= v1.
  if (closure_rd) {
    v1 <- sg * rd
    if (v1 > H) { att <- FALSE }                                   # every candidate is certified below v1
    else if (v1 >= L) {                                           # not settled by the enclosures: exact signs
      method <- "exact_sign"
      near <- which(hi2 >= v1)                                    # the others are certified below v1
      ss <- sg * vapply(cand[live[near]], function(cd) cd$sgn(), 1L)
      if (max(ss) < 0) att <- FALSE
      else if (max(ss) == 0) { L <- v1; H <- v1; arg <- live[near[ss == 0]] }     # the end point is exactly RD, attained
      else { L <- max(L, v1); arg <- live[near[ss > 0 & hi2[near] >= L]] }           # only candidates strictly beyond RD
    }
    if (!att) { L <- v1; H <- v1; arg <- integer(0) }
  }
  enc <- if (sg > 0) c(L, H) else c(-H, -L)
  list(enclosure = enc, value = as.double((enc[1] + enc[2]) / 2), width = as.double(enc[2] - enc[1]), attained = att,
       method = method,
       type = if (att) unique(vapply(cand[arg], `[[`, "", "type")) else "closure_RD",
       desc = if (att) vapply(cand[arg], `[[`, "", "desc") else "closure value RD at pi == 1")
}

exact_bounds <- function(n, r, plo, phi, LY = Inf, LA = Inf, LA_pairs = c("same_y", "all"), e = "1/20",
                         bits = 128, verbose = FALSE, keep_cand = FALSE) {
  LA_pairs <- match.arg(LA_pairs)
  n <- Qn(n); if (any(n <= 0)) stop("n must be positive")
  if (sum(n) != 1) {                      # doubles: renormalise exactly (changes n by at most a few ulp)
    if (abs(as.double(sum(n)) - 1) > 1e-12) stop("n must sum to 1"); n <- n / sum(n)
  }
  if (any(Qn(r) <= 0)) stop("requires r_z > 0 in every stratum")
  if (any(Qn(plo) < Qn(r)) || any(Qn(phi) > 1)) stop("need r <= plo and phi <= 1")
  cs <- qconstraints(n, r, plo, phi, LY, LA, LA_pairs, e)
  if (is.null(cs)) return(list(status = "empty"))
  V <- qvertices(cs); if (!length(V)) return(list(status = "empty"))
  one <- vapply(V, q_is_one, TRUE); if (all(one)) return(list(status = "degenerate_only"))
  ap <- qparts(n); m <- length(cs$b); nv <- length(V)
  act <- matrix(FALSE, m, nv); for (v in seq_len(nv)) for (i in seq_len(m)) act[i, v] <- qdot(cs$rows[[i]], V[[v]]) == cs$b[i]
  cand <- list(); addc <- function(x) cand[[length(cand) + 1]] <<- x
  # (i) vertices (exact rational values); closure RD if pi == 1 in F
  for (v in which(!one)) addc(cand_rational(q_psi(ap, V[[v]]), ap$rd, "vertex", paste("vertex", paste(as.character(V[[v]]), collapse = ", "))))
  closure_rd <- any(one)
  # (ii) edges
  n_edges <- 0L
  if (nv >= 2) for (v in 1:(nv - 1)) for (w in (v + 1):nv) {
    cm <- which(act[, v] & act[, w]); if (length(cm) < 3 || qrank(cs$rows[cm]) != 3) next
    n_edges <- n_edges + 1L
    if (one[v] || one[w]) {                               # edge incident to pi == 1
      q <- if (one[v]) V[[w]] else V[[v]]; pq <- q_sd(ap, q); x0 <- 1 - pq$s0; x1 <- 1 - pq$s1
      if (x1 <= 0 || x0 <= 0) next
      t0 <- x0 / x1; A <- (1 - t0) * ap$C1 * pq$d1; B <- (1 / t0 - 1) * ap$C0 * pq$d0
      if (A * B < 0) {
        wq <- -B / A                                       # rho = sqrt(wq); nu = (rho - 1)/(x1 rho - x0)
        sden <- sign_xy_c(-x0, x1, wq); snum <- sign_xy_c(-1, 1, wq); s1m <- sign_xy_c(1 - x0, x1 - 1, wq)
        if (sden != 0 && snum * sden > 0 && s1m * sden > 0) {
          # on this edge psi - RD = nu (A/s1 + B/s0); at the stationary point it equals (B - A + 2 A rho)/(x1 - x0)
          local({ qq <- q; ww <- wq; xx0 <- x0; xx1 <- x1; AA <- A; BB <- B
            addc(cand_pibox(ap, function(K) {
              rho <- iv_sqrt(c(ww, ww), K); nu <- iv_div(iv_sub(rho, iv(1)), iv_sub(iv_scal(xx1, rho), iv(xx0)))
              if (is.null(nu)) return(NULL)
              lapply(1:4, function(k) iv_sub(iv(1), iv_scal(1 - qq[k], nu)))
            }, function() sign_xy_c(BB - AA, 2 * AA, ww) * qsign(xx1 - xx0),
            "edge_stationary_at_one", paste0("edge to pi==1 from (", paste(as.character(qq), collapse = ", "),
                                               "), rho = sqrt(", as.character(ww), ")")))
          })
        }
      }
      next
    }
    pv <- q_sd(ap, V[[v]]); pw <- q_sd(ap, V[[w]])
    S0 <- qp_lin(pv$s0, pw$s0); S1 <- qp_lin(pv$s1, pw$s1); D0 <- qp_lin(pv$d0, pw$d0); D1 <- qp_lin(pv$d1, pw$d1)
    nd <- q_numden(ap, S0, S1, D0, D1, qp(1))
    Dn <- qp_sub(qp_mul(qp_der(nd$Num), nd$Den), qp_mul(nd$Num, qp_der(nd$Den)))
    if (qp_zero(Dn)) next
    for (rt in isolate_roots(Dn, q0, q1)) {
      if (!is.null(rt$x) && (rt$x == 0 || rt$x == 1)) next
      if (sign_at(nd$Den, rt) == 0) next
      addc(cand_numden(ap, nd$Num, nd$Den, rt, "edge_stationary",
                       paste0("edge (", paste(as.character(V[[v]]), collapse = ", "), ") -> (", paste(as.character(V[[w]]), collapse = ", "),
                              "), tau = ", root_desc(rt))))
    }
  }
  # (iii) 2-faces
  n_faces <- 0L; n_faces_S <- 0L; seen <- character(0)
  n_skip <- c(phi = 0L, L = 0L); deg_L <- setNames(integer(7), paste0("deg", 0:6))
  Srow <- list(ap$S0, ap$S1)
  for (i in 1:(m - 1)) for (j in (i + 1):m) {
    vs <- which(act[i, ] & act[j, ]); if (length(vs) < 3) next
    if (qrank(cs$rows[c(i, j)]) < 2) next
    if (qrank(lapply(vs[-1], function(k) V[[k]] - V[[vs[1]]])) < 2) next
    key <- paste(vs, collapse = ","); if (key %in% seen) next; seen <- c(seen, key)
    n_faces <- n_faces + 1L
    M <- matrix.bigq(do.call(c, c(Srow, list(cs$rows[[i]], cs$rows[[j]]))), nrow = 4, byrow = TRUE)
    if (qrank(list(ap$S0, ap$S1, cs$rows[[i]], cs$rows[[j]])) < 4) next   # s is not a coordinate
    Mi <- qinv(M)
    cc <- qv(Mi[, 3] * cs$b[i] + Mi[, 4] * cs$b[j])
    A41 <- qv(Mi[4, 1]); A42 <- qv(Mi[4, 2]); A21 <- qv(Mi[2, 1]); A22 <- qv(Mi[2, 2])
    k1 <- c(cc[4], A41, A42 - 1); k0 <- c(cc[2], A21 - 1, A22)
    al1 <- sum(k1); be1 <- -k1[2]; ga1 <- -k1[3]; al0 <- sum(k0); be0 <- -k0[2]; ga0 <- -k0[3]
    W <- V[vs]; W <- W[!vapply(W, q_is_one, TRUE)]; if (!length(W)) next
    tt <- do.call(c, lapply(W, function(x) { p <- q_sd(ap, x); (1 - p$s0) / (1 - p$s1) })); tl <- min(tt); tu <- max(tt)
    C1 <- ap$C1; C0 <- ap$C0
    h1 <- c(ga1, be1); h0 <- c(ga0, be0); tpol <- qp(0, 1)
    # normal form: d_a (scale of the paper) = C_a (al_a + be_a (1 - s0) + ga_a (1 - s1)), g_a(t) = C_a h_a(t)
    phi1 <- C1 * qp_add(h1, al1)                                   # delta_1 + g_1
    phi0 <- -C0 * qp_add(h0, c(q0, al0))                           # -(t delta_0 + g_0)
    chi <- qp_add(-C1 * qp_mul(tpol, qp_add(c(q0, al1), h1)), C0 * qp_add(h0, al0))
    n_faces_S <- n_faces_S + 1L
    if (qp_zero(phi1) || qp_zero(phi0)) { n_skip["phi"] <- n_skip["phi"] + 1L; next }
    pp <- qp_mul(phi1, phi0)
    E <- qp_sub(qp_mul(tpol, qp_der(pp)), pp); D <- qp_sub(qp_mul(tpol, qp_der(chi)), chi)
    L <- qp_sub(qp_mul(tpol, qp_mul(E, E)), qp_mul(pp, qp_mul(D, D)))
    if (qp_zero(L)) { n_skip["L"] <- n_skip["L"] + 1L; next }
    if (qp_deg(L) > 6) stop("internal error: deg L > 6")
    deg_L[qp_deg(L) + 1L] <- deg_L[qp_deg(L) + 1L] + 1L
    # row data on the face plane: g.pi - b = (gA)_1 s0 + (gA)_2 s1 + (g.cc - b)
    gA <- lapply(seq_len(m), function(k) { g <- cs$rows[[k]]
      c(qdot(g, qv(Mi[, 1])), qdot(g, qv(Mi[, 2])), qdot(g, cc) - cs$b[k]) })
    fdesc <- paste0("2-face rows (", cs$names[i], ", ", cs$names[j], ")")
    Pw <- qp_mul(tpol, phi1)                                       # eta^2 = phi0/Pw at a stationary point
    rts <- isolate_roots(L, tl, tu)
    if (verbose) cat(fdesc, ": deg L", qp_deg(L), ", t in [", as.double(tl), ",", as.double(tu), "], roots", length(rts), "\n")
    for (rt in rts) {
      if (sign_at(qp(-1, 1), rt) == 0) next                         # t == 1: covered by (iv)
      sp1 <- sign_at(phi1, rt); sp0 <- sign_at(phi0, rt)
      if (sp1 == 0 || sp1 * sp0 <= 0) next                             # need phi_1 != 0 and phi_0/(t phi_1) > 0 (t > 0)
      sE <- sign_at(E, rt); sD <- sign_at(D, rt)
      if (verbose) cat("  t ~", as.double(root_iv(rt)[1]), "s(phi1)", sp1, "s(phi0)", sp0, "sE", sE, "sD", sD, "\n")
      if (sE != 0) {
        # rational branch: eta = -Un/Vn, Un = phi0 D, Vn = t E; s0 = Un (1 - t)/Dt, s1 = Vn (t - 1)/Dt, Dt = Un + t Vn
        if (sD == 0) stop("internal error: L(t) = 0, E(t) != 0, D(t) = 0 with phi_1 phi_0 != 0")
        if (sp0 * sD * sE >= 0) next                                 # eta = -phi0 D/(t E) <= 0: not the stationary sign
        Un <- qp_mul(phi0, D); Vn <- qp_mul(tpol, E)
        Dt <- qp_add(Un, qp_mul(tpol, Vn)); S0p <- qp_mul(Un, qp(1, -1)); S1p <- qp_mul(Vn, qp(-1, 1))
        sDt <- sign_at(Dt, rt); if (sDt == 0) next                   # eta == t
        ok <- TRUE
        for (k in seq_len(m)) {
          h <- qp_add(qp_add(gA[[k]][1] * S0p, gA[[k]][2] * S1p), gA[[k]][3] * Dt)
          if (sign_at(h, rt) * sDt > 0) { ok <- FALSE; if (verbose) cat("   infeasible row", cs$names[k], "\n"); break }
        }
        if (!ok) next
        # pi = A s + cc in homogeneous form: pi_k = (A_k1 S0 + A_k2 S1 + cc_k Dt) / Dt
        pin <- lapply(1:4, function(k) qp_add(qp_add(qv(Mi[k, 1]) * S0p, qv(Mi[k, 2]) * S1p), cc[k] * Dt))
        D0 <- qp_sub(pin[[2]], qp_add(ap$S0[1] * pin[[1]], ap$S0[2] * pin[[2]]))
        D1 <- qp_sub(pin[[4]], qp_add(ap$S1[3] * pin[[3]], ap$S1[4] * pin[[4]]))
        nd <- q_numden(ap, S0p, S1p, D0, D1, Dt)
        if (sign_at(nd$Den, rt) == 0) next                           # s_a in {0, 1}: only at the point 1 (rows C3e_U0)
        addc(cand_numden(ap, nd$Num, nd$Den, rt, "face_stationary", paste0(fdesc, ", eta = -phi0 D/(t E), t = ", root_desc(rt))))
      } else {
        # square-root branch: E(t) = D(t) = 0, eta = sqrt(phi0/(t phi1))
        if (sD != 0) stop("internal error: L(t) = 0, E(t) = 0, D(t) != 0 with phi_1 phi_0 != 0")
        seta_t <- sign_xy(-tpol, qp(1), phi0, Pw, rt); if (seta_t == 0) next        # eta == t
        if (sign_xy(qp(-1), qp(1), phi0, Pw, rt) == 0) next                       # eta == 1: the point 1 (closure RD)
        ok <- TRUE
        for (k in seq_len(m)) {                                      # row value = (x + y eta)/(eta - t)
          Kc <- gA[[k]][1] + gA[[k]][2] + gA[[k]][3]; Lk <- qp(gA[[k]][2], gA[[k]][1])
          x <- qp_sub(Lk, Kc * tpol); y <- qp_sub(qp(Kc), Lk)
          if (sign_xy(x, y, phi0, Pw, rt) * seta_t > 0) { ok <- FALSE; if (verbose) cat("   sqrt branch infeasible row", cs$names[k], "\n"); break }
        }
        if (!ok) next
        local({ rr <- rt; PP <- Pw; QQ <- phi0; AA <- Mi; ccc <- cc; ch <- chi
          addc(cand_pibox(ap, function(K) {
            while (iv_width(root_iv(rr)) > as.bigq(1, as.bigz(2)^K)) root_refine(rr, 8)
            I <- root_iv(rr); sg <- iv_sqrt(iv_div(iv_poly(QQ, I), iv_poly(PP, I)), K)
            mu <- iv_div(iv_sub(sg, iv(1)), iv_sub(sg, I)); if (is.null(mu)) return(NULL)
            s <- list(iv_sub(iv(1), iv_mul(I, mu)), iv_sub(iv(1), mu))
            lapply(1:4, function(k) iv_add(iv_add(iv_scal(qv(AA[k, 1]), s[[1]]), iv_scal(qv(AA[k, 2]), s[[2]])), iv(ccc[k])))
          }, function() sign_xy(2 * QQ, ch, QQ, PP, rr),               # psi - RD = (2 phi0 + chi eta)/(t eta) there
          "face_stationary_sqrt", paste0(fdesc, ", eta = sqrt(phi0/(t phi1)), t = ", root_desc(rr))))
        })
      }
    }
  }
  # (iv) RD on {s0 = s1} if F* meets it
  Wn <- V[!one]; tv <- do.call(c, lapply(Wn, function(x) { p <- q_sd(ap, x); (1 - p$s0) / (1 - p$s1) }))
  if (min(tv) <= 1 && max(tv) >= 1) addc(cand_rational(ap$rd, ap$rd, "t_equals_1", "psi = RD on {s0 = s1}"))
  up <- select_end(cand, +1, ap$rd, closure_rd, bits); lo <- select_end(cand, -1, ap$rd, closure_rd, bits)
  list(status = "ok", lower = lo$value, upper = up$value, lower_enclosure = lo$enclosure, upper_enclosure = up$enclosure,
       lower_width = lo$width, upper_width = up$width, lower_attained = lo$attained, upper_attained = up$attained,
       lower_flag_method = lo$method, upper_flag_method = up$method,
       lower_type = lo$type, upper_type = up$type, lower_desc = lo$desc, upper_desc = up$desc,
       counts = c(vertices = nv, edges = n_edges, faces = n_faces, faces_S_injective = n_faces_S,
                  faces_phi_zero = n_skip[["phi"]], faces_L_zero = n_skip[["L"]], candidates = length(cand)),
       one_in_F = closure_rd, deg_L = deg_L, rd = ap$rd, cand = if (keep_cand) cand else NULL,
       gmp = as.character(packageVersion("gmp")))
}
