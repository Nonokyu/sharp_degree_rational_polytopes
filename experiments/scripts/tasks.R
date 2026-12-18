# tasks.R -- the computations of the formal experiments, shared by the timed worker (worker.R) and the untimed
# parallel driver (run_untimed.R). Requires experiments/scripts/common.R.
#
# Methods (names as in the revision plan):
#   ENUM-X    enumeration over the faces of X (vertices of X by cddlib)            floating-point candidates
#   ENUM-V    faces of T(X), T(X) as the hull of the images of the vertices of X     floating-point candidates
#   ENUM-LP   faces of T(X), T(X) by linear programs over X (convex hull method)     floating-point candidates
#   ENUM-LEX  as ENUM-LP with lexicographic tie-breaking (Proposition S1)           floating-point candidates
#   CERT      as ENUM-LP, candidates in exact arithmetic (R/exact_T.R), enclosures of width <= 2^-128
#   PRE-X     the preprocessing given to SCIP-X (kappa, exact box of X); end-to-end SCIP-X = PRE-X + SCIP-X
#   PRE-X0    the preprocessing of SCIP-X without T(X): kappa0 from Proposition 1 or a box of (s_a, d_a); box of X
#   PRE-T     the preprocessing given to SCIP-T (T(X), its H-representation and box, kappa); end-to-end SCIP-T = PRE-T + SCIP-T
# In all ENUM methods the decisions whether N_e, phi_1, phi_0, L vanish identically and whether S is injective on a
# face are exact (k_exact_flags). Times exclude the conversion of the input to character rationals and include
# everything else (vertex enumeration or projection, faces, candidates).

ENUM_ROUTE <- c("ENUM-X" = "faces", "ENUM-V" = "projection", "ENUM-LP" = "direct", "ENUM-LEX" = "direct")

# ---- preprocessing given to SCIP ------------------------------------------------------------------------------
# The SCIP formulations need, per instance: the constant kappa of (G3), from the vertices of T(X) (Remark 1: max
# |d_a| / (s_a (1 - s_a)) over the regular vertices, rounded up to two significant digits); for SCIP-X the exact box of
# X (2N linear programs); for SCIP-T the exact H-representation of T(X) and its box. This one function computes them,
# both for the instance files (generate_instances.R prepare) and for the timed tasks PRE-X and PRE-T, so that the time
# reported is the time of exactly the computation whose output SCIP received. As for the enumeration, the conversion
# of the input to character rationals and the conversion of the output to double precision (JSON) are not timed.
up2 <- function(x) { if (x <= 0) return(0); e <- 10^(floor(log10(x)) - 1); ceiling(x / e * (1 + 1e-12)) * e }
scip_prep <- function(pr, target = c("X", "T", "both")) {
  target <- match.arg(target); inp <- enum_cpp_input(pr)
  t0 <- proc.time()[["elapsed"]]
  pj <- k_project(inp$A, inp$F); if (pj$status != "ok") return(list(status = pj$status))
  tv <- k_tcheck(pj$ptr); hh <- k_hull(pj$ptr)
  Tk <- k_tpoints(pj$ptr)[hh$vert]; TQ <- lapply(strsplit(Tk, "|", fixed = TRUE), Qn)
  reg <- vapply(TQ, function(v) !((v[1] == 0 && v[2] == 0) || (v[1] == 1 && v[2] == 1)), TRUE)
  kap <- 0
  for (v in TQ[reg]) for (a in 1:2) { den <- v[a] * (1 - v[a]); if (den > 0) kap <- max(kap, as.double(abs(v[2 + a]) / den)) }
  out <- list(status = "ok", tv = tv, npts = pj$npts, kappa = if (kap > 0) up2(kap) else 1, nT = length(hh$vert), dimT = hh$dim)
  if (target %in% c("X", "both")) { bx <- k_lp_box(inp$A); out$X_lo <- bx$lo; out$X_hi <- bx$hi }
  if (target %in% c("T", "both")) {
    out$T_hrep <- k_hrep(k_from_points(Tk))                                             # b + a . t >= 0 (eq: equations)
    out$T_lo <- vapply(1:4, function(a) qchr(min(do.call(c, lapply(TQ, `[`, a)))), "")
    out$T_hi <- vapply(1:4, function(a) qchr(max(do.call(c, lapply(TQ, `[`, a)))), "")
  }
  out$total <- proc.time()[["elapsed"]] - t0
  out
}
# does a preprocessing result reproduce what the instance file (and hence the SCIP input) holds?
scip_prep_matches <- function(o, p, target) {
  ok <- isTRUE(all.equal(o$kappa, p$kappa))
  if (target == "X") ok <- ok && identical(as.character(o$X_lo), as.character(p$X_lo)) && identical(as.character(o$X_hi), as.character(p$X_hi))
  if (target == "T") ok <- ok && identical(o$T_hrep, p$T_hrep) && identical(o$T_lo, p$T_lo) && identical(o$T_hi, p$T_hi)
  ok
}

# ---- preprocessing without projection: PRE-X0 -------------------------------------------------------------------
# SCIP-X needs only a valid constant of (G3) and a variable box; T(X) is not needed. PRE-X0 computes:
#   dataset A: kappa0 = max Y - min Y = 1 (Proposition 1; every outcome of dataset A takes values in [0, 1] with
#              0 and 1 attained), no computation;
#   dataset B: the exact ranges [lo_a, hi_a] of s_a and of d_a over X, then
#              kappa0 = max_a max(|d_a|) / min(lo_a (1 - lo_a), hi_a (1 - hi_a)), valid when 0 < lo_a and hi_a < 1
#              (s (1 - s) is concave, so its minimum over [lo_a, hi_a] is at an end point), rounded up as kappa;
#   both:      the exact box of X.
# The box of X and the ranges of s_a, d_a come from one call of k_lp_box on the lifted polytope
# {(x, t) : x in X, t = F(x)} (2N + 8 exact linear programs; for dataset A only the 2N of the box of X are solved).
lift_input <- function(inp) {
  A <- inp$A; Fm <- inp$F; m <- nrow(A); d <- ncol(A)
  z <- matrix("0", m, 4); top <- cbind(A, z)
  rows <- do.call(rbind, lapply(1:4, function(a) { e <- rep("0", 4); e[a] <- "1"; ne <- rep("0", 4); ne[a] <- "-1"
    c0 <- Qn(Fm[a, ]); rbind(c(as.character(-c0), e), c(as.character(c0), ne)) }))
  rbind(top, rows)
}
scip_prep0 <- function(pr, dataset) {
  inp <- enum_cpp_input(pr); N <- ncol(inp$A) - 1L
  t0 <- proc.time()[["elapsed"]]
  if (dataset == "B") {
    bx <- k_lp_box(lift_input(inp)); lo <- Qn(bx$lo[N + 1:4]); hi <- Qn(bx$hi[N + 1:4])
    if (all(lo[1:2] > 0) && all(hi[1:2] < 1)) {
      den <- min(c(lo[1:2] * (1 - lo[1:2]), hi[1:2] * (1 - hi[1:2]))); num <- max(abs(c(lo[3:4], hi[3:4])))
      k0 <- as.double(num / den); kap <- if (k0 > 0) up2(k0) else 1; rule <- "box"
    } else { kap <- 1; rule <- "fallback" }
    out <- list(status = "ok", kappa0 = kap, rule = rule, X_lo = bx$lo[1:N], X_hi = bx$hi[1:N],
                range_lo = as.character(lo), range_hi = as.character(hi))
  } else {
    bx <- k_lp_box(inp$A); out <- list(status = "ok", kappa0 = 1, rule = "prop1", X_lo = bx$lo, X_hi = bx$hi)
  }
  out$total <- proc.time()[["elapsed"]] - t0
  out
}

peak_reset <- function() if (file.exists("/proc/self/clear_refs")) try(writeLines("5", "/proc/self/clear_refs"), silent = TRUE)
peak_rss_mb <- function() { if (!file.exists("/proc/self/status")) return(NA_real_)
  l <- grep("^VmHWM", readLines("/proc/self/status"), value = TRUE); if (!length(l)) NA_real_ else as.numeric(gsub("[^0-9]", "", l)) / 1024 }

run_method_once <- function(o, method) {
  pr <- pr_from_char(o$pc)
  if (method %in% names(ENUM_ROUTE)) {
    g <- gen_bounds_cpp(pr, ENUM_ROUTE[[method]], lex = method == "ENUM-LEX")
    if (g$status != "ok") return(list(status = g$status, total = g$secs[["total"]] %||% NA_real_))
    out <- list(status = "ok", lower = g$lower, upper = g$upper, lower_type = g$lower_type, upper_type = g$upper_type,
                total = g$secs[["total"]], t_vertices_or_projection = g$secs[["vertices"]], t_hull_faces = g$secs[["faces"]],
                t_flags = g$secs[["flags"]], t_candidates = g$secs[["candidates"]],
                n_vertices = g$sizes[["vertices"]], n_edges = g$sizes[["edges"]], n_faces2 = g$sizes[["faces2"]], dim = g$sizes[["dim"]],
                n_rows_or_facets = g$sizes[["rows"]], n_candidates = g$counts[["candidates"]],
                lps = if (!is.null(g$projection)) g$projection$lps else NA_real_,
                rounds = if (!is.null(g$projection)) g$projection$rounds else NA_real_,
                faces_S = g$counts[["faces_S_injective"]], faces_phi0 = g$counts[["faces_phi_zero"]], faces_L0 = g$counts[["faces_L_zero"]],
                faces_flat_double = g$counts[["faces_flat_double"]], faces_fit_failed = g$counts[["faces_fit_failed"]])
    if (method == "ENUM-LEX" || method == "ENUM-LP") out$projection_points <- g$projection$npts
    return(out)
  }
  if (method == "PRE-X0") {
    p <- scip_prep0(pr, o$dataset); if (p$status != "ok") return(list(status = p$status))
    ok <- identical(as.character(o$X_lo), as.character(p$X_lo)) && identical(as.character(o$X_hi), as.character(p$X_hi)) &&
          (is.null(o$kappa0) || isTRUE(all.equal(o$kappa0, p$kappa0)))
    return(list(status = "ok", total = p$total, kappa0 = p$kappa0, rule = p$rule, matches_instance = ok))
  }
  if (method %in% c("PRE-X", "PRE-T")) {
    tg <- sub("PRE-", "", method); p <- scip_prep(pr, tg)
    if (p$status != "ok") return(list(status = p$status))
    return(list(status = "ok", total = p$total, kappa = p$kappa, nT = p$nT, matches_instance = scip_prep_matches(o, p, tg)))
  }
  if (method == "CERT") {
    ex <- certified_bounds(pr)
    if (ex$status != "ok") return(list(status = ex$status))
    e2 <- function(x) as.character(x)
    return(list(status = "ok", lower = ex$lower, upper = ex$upper, lower_type = paste(ex$lower_type, collapse = "+"),
                upper_type = paste(ex$upper_type, collapse = "+"),
                lower_lo = e2(ex$lower_enclosure[1]), lower_hi = e2(ex$lower_enclosure[2]),
                upper_lo = e2(ex$upper_enclosure[1]), upper_hi = e2(ex$upper_enclosure[2]),
                total = ex$secs[["total"]], t_lp_projection = ex$secs[["lp_projection"]], t_hull_faces = ex$secs[["hull_faces"]],
                t_generate = ex$secs[["generate"]], t_select = ex$secs[["select"]],
                n_vertices = ex$sizes[["vertices"]], n_edges = ex$sizes[["edges"]], n_faces2 = ex$sizes[["faces2"]], n_facets = ex$sizes[["facets"]],
                dim = ex$sizes[["dim"]], lps = ex$sizes[["lps"]], rounds = ex$sizes[["rounds"]], n_candidates = ex$counts[["candidates"]],
                faces_S = ex$counts[["faces_S_injective"]], faces_phi0 = ex$counts[["faces_phi_zero"]], faces_L0 = ex$counts[["faces_L_zero"]]))
  }
  stop("unknown method ", method)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# repetition rule of the protocol (fixed before the formal runs): first run t; t < 1 s: 7 runs; 1 s <= t < 30 s: 3; else 1
# blocked design: the repetition is across rounds; within a task only runs under 1 s are repeated (3 runs)
n_reps <- function(t, rule = "protocol") if (is.na(t)) 1L else if (rule == "blocked") { if (t < 1) 3L else 1L } else if (t < 1) 7L else if (t < 30) 3L else 1L
run_method_timed <- function(o, method, rule = "protocol") {
  peak_reset(); c0 <- proc.time()
  runs <- list(run_method_once(o, method)); n <- n_reps(runs[[1]]$total, rule)
  if (identical(runs[[1]]$status, "ok")) while (length(runs) < n) runs[[length(runs) + 1]] <- run_method_once(o, method)
  c1 <- proc.time()
  tt <- vapply(runs, function(r) r$total %||% NA_real_, 0); k <- if (all(is.na(tt))) 1L else order(tt)[(length(tt) + 1) %/% 2]
  out <- runs[[k]]; out$reps <- length(runs); out$total_all <- tt; out$total_median <- stats::median(tt)
  out$cpu_all_reps <- (c1 - c0)[["user.self"]] + (c1 - c0)[["sys.self"]]; out$peak_rss_mb <- peak_rss_mb()
  out
}

# ---- E2: certified ablation of the two-dimensional faces ---------------------------------------------------------------
# On T(X): M = max over all candidates; M_{<=1} = max over the vertices and edges of T(X) (candidate types vertex,
# edge_stationary and the value 0 of (iv), which is attained on an edge). Face candidates on the relative boundary of
# their face are points of edges and are counted with the edges. Delta_max = M - M_{<=1} >= 0, Delta_min = m_{<=1} - m.
# Certification: with enclosures [lF, uF] of the best interior face candidate and [l1, u1] of M_{<=1} (oriented),
#   lF > u1  => Delta > 0, with Delta in [lF - u1, uF - l1];   uF < l1 => Delta = 0 exactly (no face candidate reaches
#   M_{<=1});   otherwise the enclosures are refined (2^-256, 2^-512, 2^-1024) and the end point is "unresolved".
# ---- exact equality of two candidate values ---------------------------------------------------------------------------
# A candidate value is rational (cand_rational) or Num(u)/Den(u) at a root u of a square-free polynomial p (cand_numden;
# root isolated by a Sturm sequence). Its value is then a root of R(z) = Res_u(p(u), z Den(u) - Num(u)), computed by
# exact Sylvester determinants at deg p + 1 points and interpolation. Two values v1, v2 with enclosures I1, I2 are
# equal if g = gcd(R1, R2) has exactly one root in I1 (which is then v1, the only root of R1 in I1), exactly one in
# I2, and exactly one in the hull of I1 and I2. Square-root candidates (D = E = 0) use sqrt_value_poly.
q_det <- function(A) { n <- length(A); if (!n) return(q1); d <- q1   # A: list of rows (bigq vectors)
  for (k in seq_len(n)) { piv <- which(vapply(k:n, function(i) A[[i]][k] != 0, TRUE))[1]; if (is.na(piv)) return(q0); piv <- piv + k - 1
    if (piv != k) { tmp <- A[[k]]; A[[k]] <- A[[piv]]; A[[piv]] <- tmp; d <- -d }
    d <- d * A[[k]][k]; if (k < n) for (i in (k + 1):n) if (A[[i]][k] != 0) A[[i]] <- A[[i]] - A[[i]][k] / A[[k]][k] * A[[k]] }
  d }
q_res <- function(p, q) {                         # resultant with formal degrees length - 1
  m <- length(p) - 1L; n <- length(q) - 1L; sz <- m + n; if (sz == 0) return(q1)
  rows <- list(); z <- as.bigq(rep(0, sz))
  for (i in seq_len(n)) { r <- z; r[i:(i + m)] <- rev(p); rows[[length(rows) + 1]] <- r }
  for (i in seq_len(m)) { r <- z; r[i:(i + n)] <- rev(q); rows[[length(rows) + 1]] <- r }
  q_det(rows) }
q_interp <- function(zs, vals) {                  # Lagrange interpolation through (zs, vals), coefficients low -> high
  R <- q0
  for (k in seq_along(zs)) { b <- qp(1); den <- q1
    for (j in seq_along(zs)) if (j != k) { b <- qp_mul(b, qp(-zs[j], 1)); den <- den * (zs[k] - zs[j]) }
    R <- qp_add(R, (vals[k] / den) * b) }
  R }
# Square-root branch D(t) = E(t) = 0 on a two-dimensional face: the value is M = 2w + chi(t)/t with w^2 = phi1 phi0/t, so
# (t M - chi(t))^2 - 4 t phi1(t) phi0(t) = 0 at the root t, and M is a root of R(z) = Res_t(p(t), (t z - chi)^2 - 4 t phi1 phi0),
# with p the defining polynomial of t reduced by gcd with D and E (degree <= 2) and without the factor t (t > 0);
# deg R <= 2 deg p <= 4, and both signs of w give roots of R.
sqrt_value_poly <- function(sp) {
  tp <- qp(0, 1); pp4 <- qp_mul(qp(0, 4), qp_mul(sp$phi1, sp$phi0))
  G <- function(z) qp_sub(qp_mul(qp_sub(z * tp, sp$chi), qp_sub(z * tp, sp$chi)), pp4)
  rt <- sp$rt
  if (!is.null(rt$x)) { x <- rt$x; cx <- qp_eval(sp$chi, x)
    R <- qp_trim(c(cx * cx - 4 * x * qp_eval(sp$phi1, x) * qp_eval(sp$phi0, x), -2 * x * cx, x * x))
    return(if (qp_zero(R)) NULL else list(poly = R)) }
  p <- qp_trim(rt$p); g <- qp_gcd(p, tp); if (qp_deg(g) >= 1) p <- qp_trim(qp_divrem(p, g)$q)
  pp <- qp_mul(sp$phi1, sp$phi0); E <- qp_sub(qp_mul(tp, qp_der(pp)), pp); D <- qp_sub(qp_mul(tp, qp_der(sp$chi)), sp$chi)
  for (h in list(D, E)) if (!qp_zero(h)) { g <- qp_gcd(p, h); if (qp_deg(g) >= 1) p <- qp_trim(g) }   # t is a common root of D and E
  m <- qp_deg(p); n <- max(2L * length(sp$chi) - 1L, 3L, length(pp4))
  zs <- as.bigq(0:(2 * m)); vals <- do.call(c, lapply(zs, function(zk) q_res(p, qp_pad(G(zk), n))))
  R <- qp_trim(q_interp(zs, vals)); if (qp_zero(R)) NULL else list(poly = R)
}
cand_value_poly <- function(cd) {
  if (!is.null(cd$sqrt_poly)) return(sqrt_value_poly(cd$sqrt_poly))
  e <- environment(cd$enc)
  if (exists("val", envir = e, inherits = FALSE)) return(list(rat = e$val))
  if (!exists("Num", envir = e, inherits = FALSE)) return(NULL)
  rd <- e$ap$rd; rt <- e$rt; Num <- e$Num; Den <- e$Den
  if (!is.null(rt$x)) return(list(rat = qp_eval(Num, rt$x) / qp_eval(Den, rt$x) + rd))
  p <- qp_trim(rt$p); gd <- qp_gcd(p, Den)                       # roots of Den are not this candidate (Den(u) != 0)
  if (qp_deg(gd) >= 1) p <- qp_trim(qp_divrem(p, gd)$q)
  m <- length(p) - 1L; n <- max(length(Num), length(Den))
  Nn <- qp_pad(qp_add(Num, rd * Den), n); Dn <- qp_pad(Den, n)
  zs <- as.bigq(0:m); vals <- do.call(c, lapply(zs, function(zk) q_res(p, zk * Dn - Nn)))
  R <- q_interp(zs, vals)
  if (qp_zero(R)) NULL else list(poly = R)
}
cand_equal_exact <- function(c1, c2, I1, I2) {
  P1 <- cand_value_poly(c1); P2 <- cand_value_poly(c2); if (is.null(P1) || is.null(P2)) return(FALSE)
  if (!is.null(P1$rat) && !is.null(P2$rat)) return(P1$rat == P2$rat)
  pol <- function(P) if (!is.null(P$rat)) qp(-P$rat, 1) else P$poly
  R1 <- pol(P1); R2 <- pol(P2); g <- qp_gcd(R1, R2); if (qp_deg(g) < 1) return(FALSE)
  cnt <- function(p, I) length(isolate_roots(p, I[1], I[2]))
  J <- c(min(I1[1], I2[1]), max(I1[2], I2[2]))
  cnt(R1, I1) == 1 && cnt(R2, I2) == 1 && cnt(g, I1) == 1 && cnt(g, I2) == 1 && cnt(g, J) == 1
}

abl_compare <- function(c_low, c_hi_set, sg) {
  if (!length(c_hi_set)) { r1 <- select_end(c_low, sg, q0, FALSE, 128); return(list(verdict = "equal_no_candidates", d_lo = "0", d_hi = "0", bits = 128,
    low_lo = as.character(r1$enclosure[1]), low_hi = as.character(r1$enclosure[2]), low_type = paste(r1$type, collapse = "+"))) }
  for (bits in c(128, 256, 512, 1024)) {
    r1 <- select_end(c_low, sg, q0, FALSE, bits); rF <- select_end(c_hi_set, sg, q0, FALSE, bits)
    o1 <- if (sg > 0) r1$enclosure else -rev(r1$enclosure); oF <- if (sg > 0) rF$enclosure else -rev(rF$enclosure)   # oriented
    res <- list(bits = bits, low_lo = as.character(r1$enclosure[1]), low_hi = as.character(r1$enclosure[2]), low_type = paste(r1$type, collapse = "+"),
                hi_lo = as.character(rF$enclosure[1]), hi_hi = as.character(rF$enclosure[2]), hi_type = paste(rF$type, collapse = "+"))
    if (oF[1] > o1[2]) return(c(res, verdict = "positive", d_lo = as.character(oF[1] - o1[2]), d_hi = as.character(oF[2] - o1[1]),
                                d_lo_num = as.double(oF[1] - o1[2]), d_hi_num = as.double(oF[2] - o1[1])))
    if (oF[2] < o1[1]) return(c(res, verdict = "equal", d_lo = "0", d_hi = "0"))
  }
  # not separated at 2^-1024: every face candidate that may exceed the best low candidate must equal a low candidate
  E1 <- lapply(c_low, function(cd) cd$enc(1024)); EH <- lapply(c_hi_set, function(cd) cd$enc(1024))
  ori <- function(I) if (sg > 0) I else -rev(I)
  l1 <- max(do.call(c, lapply(E1, function(I) ori(I)[1])))
  need <- which(vapply(EH, function(I) ori(I)[2] >= l1, TRUE))
  ovl <- function(I, J) max(I[1], J[1]) <= min(I[2], J[2])
  ok <- all(vapply(need, function(i) any(vapply(seq_along(E1), function(j) ovl(EH[[i]], E1[[j]]) && cand_equal_exact(c_hi_set[[i]], c_low[[j]], EH[[i]], E1[[j]]), TRUE)), TRUE))
  if (ok) return(c(res, verdict = "equal_exact", d_lo = "0", d_hi = "0"))
  c(res, verdict = "unresolved", d_lo = NA, d_hi = NA)
}
ablation_T <- function(o) {
  pr <- pr_from_char(o$pc); t0 <- proc.time()[["elapsed"]]
  ex <- certified_bounds(pr, keep_cand = TRUE); if (ex$status != "ok") return(list(status = ex$status))
  ty <- vapply(ex$cand, `[[`, "", "type"); onbd <- vapply(ex$cand, function(cd) isTRUE(cd$onbd), TRUE)
  face <- ty %in% c("face_stationary", "face_stationary_sqrt") & !onbd
  out <- list(status = "ok", n_face_candidates = sum(face), n_face_on_boundary = sum(onbd),
              upper_type = paste(ex$upper_type, collapse = "+"), lower_type = paste(ex$lower_type, collapse = "+"),
              upper_lo = as.character(ex$upper_enclosure[1]), upper_hi = as.character(ex$upper_enclosure[2]),
              lower_lo = as.character(ex$lower_enclosure[1]), lower_hi = as.character(ex$lower_enclosure[2]))
  out$max <- abl_compare(ex$cand[!face], ex$cand[face], +1); out$min <- abl_compare(ex$cand[!face], ex$cand[face], -1)
  out$secs <- proc.time()[["elapsed"]] - t0; out
}
# On X (supplement): M_{<=1}(X) over the vertices and edges of X, against the candidates of T(X) that are not values at
# vertices of T(X) or the value 0 (both are attained at vertices or edges of X).
ablation_X <- function(o, max_edges = 2e5) {
  pr <- pr_from_char(o$pc); t0 <- proc.time()[["elapsed"]]; inp <- enum_cpp_input(pr)
  vr <- k_vrep(inp$A); if (vr$status != "ok") return(list(status = vr$status))
  k_tvalues(vr$ptr, inp$F); dX <- k_dim(vr$ptr, vr$inc); fg <- k_face_graph(vr$inc, dX, FALSE)
  if (nrow(fg$edges) > max_edges) return(list(status = "skipped_too_many_edges", n_edges_X = nrow(fg$edges)))
  exX <- exact_bounds_T(k_tpoints(vr$ptr), fg$edges, list(), keep_cand = TRUE)
  ex <- certified_bounds(pr, keep_cand = TRUE)
  ty <- vapply(ex$cand, `[[`, "", "type"); other <- !(ty %in% c("vertex", "t_equals_1"))
  out <- list(status = "ok", n_vertices_X = vr$nv, n_edges_X = nrow(fg$edges), dim_X = dX, n_other_T = sum(other))
  out$max <- abl_compare(exX$cand, ex$cand[other], +1); out$min <- abl_compare(exX$cand, ex$cand[other], -1)
  out$secs <- proc.time()[["elapsed"]] - t0; out
}
