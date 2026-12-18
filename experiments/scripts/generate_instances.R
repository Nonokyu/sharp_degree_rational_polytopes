# generate_instances.R -- instances of the formal experiments. Deterministic: every instance is generated from
# a fixed seed; experiments/instances/manifest.csv records an MD5 hash of each instance's exact data, so that a
# regeneration on another machine can be checked against it.
#
# Usage: Rscript experiments/scripts/generate_instances.R [generate|prepare [cores]|json]
#   generate  writes experiments/instances/set_<name>.rds (exact problems as character data) and manifest.csv
#   prepare   per instance, exactly: emptiness, the conditions (G1)-(G4), and the preprocessing given to SCIP
#             (scip_prep in tasks.R: kappa of (G3), the box of X, the H-representation and box of T(X)); adds them to
#             the .rds files and to manifest.csv. The same function is timed as the tasks PRE-X and PRE-T.
#   json      writes experiments/instances/scip_X.json and scip_T.json (the formulations given to SCIP)
#
# Datasets (see experiments/README.md):
#   A  causal models: marker (the 276 frozen instances of the earlier study, N = 4), wide (ids 5001-5300 of the wide
#      family, N = 4; ids 5001-5050 are also in "marker"), os6/os8/os10 (one-sided marker model with K = 3, 4, 5 outcome
#      levels, ids 1-20), fp8 (false positives, binary outcome, 4 families x 25), fp12 (three-level outcome, families
#      tight and both, 10 each)
#   B  controlled: B1 (T(X) fixed: 4 polytopes with 32 vertices; N = 4, 8, 16, 32), B2 (N = 8; T(X) with
#      n_T = 16, 32, 64, 128, 256 vertices, 4 polytopes each). T(X) is the convex hull of rational points on the unit
#      3-sphere (inverse stereographic projection of rational points), mapped to s_a in [1/5, 4/5], d_a in [-1/20, 1/20];
#      all points are vertices. X = M (T(X) x [0,1]^(N-4)) with a random unimodular integer matrix M, so that the
#      product structure is hidden from the solvers.
#   C  degenerate and singular cases: cor (Theorem 2(b), (c), formerly Corollary 1), Lzero (d_a = c_a (1 - s_a): L == 0), phizero
#      (d_a = delta_a s_a: phi_1 == phi_0 == 0), near (Lzero perturbed by 10^-k, k = 6, 9, 12, 15), multi (wide
#      instances whose optimum is a square-root-branch candidate, E(t) = D(t) = 0, a double root of L), sing (singular
#      sets of positive dimension, scripts/check_singular_faces.R), nonsimple (the degenerate family of the marker
#      instances: more than four active rows or lower-dimensional X), both (4-simplices with both singular vertices).
source("experiments/scripts/common.R"); source("experiments/scripts/tasks.R")
stage <- commandArgs(TRUE)[1]; if (is.na(stage)) stage <- "generate"
cores <- if (length(commandArgs(TRUE)) >= 2) as.integer(commandArgs(TRUE)[2]) else 4L
dir.create(INST_DIR, showWarnings = FALSE, recursive = TRUE)

inst <- function(id, dataset, family, seed, pr, known = NULL, note = "") {
  pc <- if (is.null(pr)) NULL else pr_char(pr)
  list(id = id, dataset = dataset, family = family, seed = seed, pc = pc, known = known, note = note,
       hash = if (is.null(pc)) NA_character_ else pr_hash(pc))
}
v4 <- function(x, p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
gen_wide <- function(id) {              # identical to scripts/check_exact_q.R and scripts/check_exact_q_L.R, family "wide"
  # The first draws of r, plo and phi are overwritten below; they are kept so that the random stream, and hence the
  # instances, are those of the earlier scripts.
  set.seed(1000 + id)
  n <- setNames(prop.table(rgamma(4, runif(1, 0.7, 4))), Z_LABELS)
  r <- setNames(runif(4, 0.05, 0.8), Z_LABELS)
  plo <- r; phi <- setNames(rep(1, 4), Z_LABELS)
  if (id %% 3 == 1) plo <- pmin(1, r + runif(4, 0, 0.15))
  if (id %% 3 == 2) { plo <- pmin(1, r + runif(4, 0, 0.1)); phi <- pmin(1, plo + runif(4, 0.05, 0.6)) }
  r <- setNames(runif(4, 0.01, 0.3), Z_LABELS); plo <- r
  phi <- setNames(1 - 10^runif(4, -4, -1), Z_LABELS)
  list(n = n, r = r, plo = plo, phi = phi, LY = Inf, LA = Inf, pairs = "same_y", e = sample(c(0.001, 0.01, 0.03), 1))
}

# ---- dataset B -------------------------------------------------------------------------------------------------------
sphere_points <- function(n, seed) {    # n distinct rational points on the unit 3-sphere, mapped into the T-coordinates
  set.seed(seed); keys <- character(0)
  while (length(keys) < n) {
    u <- as.bigq(sample(-30:30, 3, replace = TRUE), 10); nn <- sum(u^2)
    p <- c(2 * u, nn - 1) / (nn + 1)
    t <- c(as.bigq(1, 2) + as.bigq(3, 10) * p[1], as.bigq(1, 2) + as.bigq(3, 10) * p[2], as.bigq(1, 20) * p[3], as.bigq(1, 20) * p[4])
    k <- paste(as.character(t), collapse = "|"); if (!(k %in% keys)) keys <- c(keys, k)
  }
  keys
}
unimodular <- function(N, seed) {       # random unimodular integer matrix M and its inverse W (row operations)
  set.seed(seed); M <- diag(N); W <- diag(N); ops <- 0L; tries <- 0L
  while (ops < 3L * N && tries < 100L * N) {
    tries <- tries + 1L; ij <- sample.int(N, 2); cc <- sample(c(-1L, 1L), 1)
    M2 <- M; M2[ij[1], ] <- M2[ij[1], ] + cc * M2[ij[2], ]
    W2 <- W; W2[, ij[2]] <- W2[, ij[2]] - cc * W2[, ij[1]]
    if (max(abs(M2)) > 3 || max(abs(W2)) > 3) next
    M <- M2; W <- W2; ops <- ops + 1L
  }
  stopifnot(all(M %*% W == diag(N)))
  list(M = M, W = W)
}
b_problem <- function(keys, N, seed) {  # X = M (P x [0,1]^(N-4)), P = conv(keys); variables y = M (x, z)
  enum_cpp_load(); H <- k_hrep(k_from_points(keys)); if (any(H$eq)) stop("P is not full-dimensional")
  R <- do.call(rbind, strsplit(H$rows, "|", fixed = TRUE))                 # b + a . x >= 0
  b <- Qn(R[, 1]); A <- lapply(2:5, function(j) Qn(R[, j]))
  U <- unimodular(N, seed); W <- U$W                                       # (x, z) = W y
  nr <- length(b); zr <- N - 4
  # rows G y <= h: -a . W[1:4, ] y <= b;  -z_k <= 0;  z_k <= 1
  Gcol <- lapply(seq_len(N), function(j) {
    cP <- -(A[[1]] * W[1, j] + A[[2]] * W[2, j] + A[[3]] * W[3, j] + A[[4]] * W[4, j])
    cZ <- if (zr > 0) as.bigq(c(-W[4 + seq_len(zr), j], W[4 + seq_len(zr), j])) else as.bigq(numeric(0))
    c(cP, cZ) })
  h <- c(b, as.bigq(rep(0, zr)), as.bigq(rep(1, zr)))
  fun <- function(k) as.bigq(c(0, W[k, ]))
  list(G = Gcol, h = h, s0 = fun(1), s1 = fun(2), d0 = fun(3), d1 = fun(4), N = as.integer(N))
}

# ---- dataset C -------------------------------------------------------------------------------------------------------
rq100 <- function(lo, hi) as.bigq(sample(lo:hi, 1), 100)
polygon_q <- function(ncut = 3, prism = FALSE) {   # random rational polygon inside (0.15, 0.85)^2; optionally x [0,1]
  repeat {
    lo <- c(rq100(15, 35), rq100(15, 35)); hi <- c(rq100(60, 85), rq100(60, 85)); N <- if (prism) 3L else 2L
    rows <- list(); rhs <- list(); add <- function(g, b) { rows[[length(rows) + 1]] <<- as.bigq(g); rhs[[length(rhs) + 1]] <<- b }
    for (k in 1:2) { g <- rep(0, N); g[k] <- 1; add(g, hi[k]); g[k] <- -1; add(g, -lo[k]) }
    if (prism) { add(c(0, 0, 1), as.bigq(1)); add(c(0, 0, -1), as.bigq(0)) }
    for (k in seq_len(ncut)) {
      g <- sample(c(-3:-1, 1:3), N, replace = TRUE); if (prism && k > 1) g[3] <- 0
      x <- lo + as.bigq(sample(30:70, 2), 100) * (hi - lo); xx <- if (prism) c(x, as.bigq(1, 2)) else x
      add(g, sum(as.bigq(g) * xx) + rq100(3, 20))
    }
    pr <- list(G = lapply(seq_len(N), function(j) do.call(c, lapply(rows, function(g) g[j]))), h = do.call(c, rhs), N = N)
    inp <- enum_cpp_input(c(pr, list(s0 = c(0, 1, rep(0, N - 1)), s1 = c(0, 0, 1, rep(0, N - 2)), d0 = rep(0, N + 1), d1 = rep(0, N + 1))))
    if (k_vrep(inp$A)$status == "ok") return(pr)
  }
}
c_problem <- function(pg, kind, eps = NULL) {
  N <- pg$N; z <- rep(0, N - 2); s0 <- as.bigq(c(0, 1, 0, z)); s1 <- as.bigq(c(0, 0, 1, z))
  if (kind %in% c("Lzero", "near")) {
    repeat { c1 <- rq100(-90, 90); c0 <- rq100(-90, 90); if (c1 != 0 && c0 != 0) break }
    e1 <- as.bigq(c(1, 0, 0, z)); d1 <- c1 * (e1 - s1); d0 <- c0 * (e1 - s0)
    if (kind == "near") { d0 <- d0 + eps * as.bigq(c(sample(-9:9, 3), z), 10); d1 <- d1 + eps * as.bigq(c(sample(-9:9, 3), z), 10) }
  } else if (kind == "phizero") {
    repeat { c1 <- rq100(-90, 90); c0 <- rq100(-90, 90); if (c1 != 0 && c0 != 0) break }
    d1 <- c1 * s1; d0 <- c0 * s0
  }
  c(pg, list(s0 = s0, s1 = s1, d0 = d0, d1 = d1))
}
simplex_both <- function(seed) {        # 4-simplex in barycentric coordinates lambda in R^4, vertices T = 0, (1,1,0,0), 3 random
  set.seed(seed)
  V <- list(c(0, 0, 0, 0), c(1, 1, 0, 0))
  for (i in 1:3) { s <- as.bigq(sample(3:97, 2), 100); cc <- as.bigq(sample(-300:300, 2), 100)
    V[[length(V) + 1]] <- c(s, cc * s * (1 - s)) }
  V <- lapply(V, as.bigq)
  G <- lapply(1:4, function(j) { g <- as.bigq(rep(0, 5)); g[j] <- as.bigq(-1); g[5] <- as.bigq(1); g })   # -lambda_j <= 0, sum <= 1
  h <- as.bigq(c(0, 0, 0, 0, 1))
  fun <- function(a) c(as.bigq(0), do.call(c, lapply(2:5, function(i) V[[i]][a])))
  list(G = G, h = h, s0 = fun(1), s1 = fun(2), d0 = fun(3), d1 = fun(4), N = 4L)
}

if (stage == "generate") {
  S <- list()
  # ---- A
  I <- read.csv("results/benchmark/instances.csv", stringsAsFactors = FALSE)
  S$A_marker <- lapply(seq_len(nrow(I)), function(k) { x <- I[k, ]
    inst(paste0("A_marker_", x$key), "A", "marker", NA, marker_problem(v4(x, "n"), v4(x, "r"), v4(x, "plo"), v4(x, "phi"), x$LY, x$LA, x$pairs, x$e),
         note = if (x$family == "wide") "also in A_wide" else "") })
  S$A_wide <- lapply(5001:5300, function(id) { g <- gen_wide(id)
    inst(sprintf("A_wide_%d", id), "A", "wide", 1000 + id, marker_problem(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e),
         note = if (id <= 5050) "also in A_marker" else "") })
  for (K in 3:5) S[[sprintf("A_os%d", 2 * K)]] <- lapply(1:20, function(i) inst(sprintf("A_os%d_%d", 2 * K, i), "A", sprintf("os%d", 2 * K), 95000 + 100 * K + i, gen_os(i, K)))
  S$A_fp8 <- unlist(lapply(c("tight", "pos", "spec", "both"), function(f) lapply(1:25, function(i) { g <- gen_fp(i, 2, f)
    inst(sprintf("A_fp8_%s_%d", f, i), "A", "fp8", 90000 + i, fp_problem(g$P, g$yv, g$alo, g$ahi, g$blo, g$bhi, g$e), note = f) })), recursive = FALSE)
  S$A_fp12 <- unlist(lapply(c("tight", "both"), function(f) lapply(1:10, function(i) { g <- gen_fp(i, 3, f)
    inst(sprintf("A_fp12_%s_%d", f, i), "A", "fp12", 90000 + i, fp_problem(g$P, g$yv, g$alo, g$ahi, g$blo, g$bhi, g$e), note = f) })), recursive = FALSE)
  # ---- B
  S$B1 <- unlist(lapply(1:4, function(k) { keys <- sphere_points(32, 81000 + k)
    lapply(c(4L, 8L, 16L, 32L), function(N) inst(sprintf("B1_P%d_N%d", k, N), "B", "B1", 81000 + k, b_problem(keys, N, 82000 + 100 * k + N), note = "nT=32")) }), recursive = FALSE)
  S$B2 <- unlist(lapply(c(16L, 32L, 64L, 128L, 256L), function(nT) lapply(1:4, function(k) { keys <- sphere_points(nT, 83000 + 1000 * k + nT)
    inst(sprintf("B2_nT%d_%d", nT, k), "B", "B2", 83000 + 1000 * k + nT, b_problem(keys, 8L, 84000 + 1000 * k + nT), note = sprintf("nT=%d", nT)) })), recursive = FALSE)
  # ---- C
  pe <- list(G = list(Qn(c("1", "-1"))), h = Qn(c("1", "0")), s0 = Qn(c("1/2", "-2/5")), s1 = Qn(c("4/5", "-1/2")), d0 = Qn(c(1, 0)), d1 = Qn(c(1, 0)), N = 1L)
  pf <- list(G = list(Qn(c("1", "-1", "-1", "1")), Qn(c("-5/4", "2", "1/2", "-4/5"))), h = Qn(c("-1/4", "1", "0", "0")), s0 = Qn(c(0, 1, 0)), s1 = Qn(c(0, 0, 1)),
             d1 = Qn(c(-4, 3, 3)), d0 = Qn(c(3, -4, -1)), N = 2L)
  pd <- list(G = list(Qn(c(1, -1, 0, 0)), Qn(c(0, 0, 1, -1))), h = Qn(c("4/5", "-1/5", "3/5", "-1/5")), s0 = Qn(c(0, 1, 0)), s1 = Qn(c(0, 0, 1)),
             d1 = Qn(c(1, 0, -1)), d0 = Qn(c(-4, 4, 0)), N = 2L)
  S$C_cor <- list(inst("C_cor_b", "C", "cor", NA, pf, known = list(upper_approx = 0.173956649555, upper_type = "face_stationary")),
                  inst("C_cor_c", "C", "cor", NA, pe, known = list(upper_approx = -2.197302101, upper_type = "edge_stationary")),
                  inst("C_cor_deg", "C", "Lzero", NA, pd, known = list(lower = "-1", upper = "22/3")))
  set.seed(68001); S$C_Lzero <- lapply(1:20, function(i) inst(sprintf("C_Lzero_%d", i), "C", "Lzero", 68001, c_problem(polygon_q(3, prism = i > 15), "Lzero")))
  set.seed(68002); S$C_phizero <- lapply(1:20, function(i) inst(sprintf("C_phizero_%d", i), "C", "phizero", 68002, c_problem(polygon_q(3, prism = i > 15), "phizero")))
  set.seed(68003); S$C_near <- lapply(1:20, function(i) { k <- c(6L, 9L, 12L, 15L)[(i - 1) %% 4 + 1]
    inst(sprintf("C_near_e%d_%d", k, i), "C", "near", 68003, c_problem(polygon_q(3), "near", eps = as.bigq(1, as.bigz(10)^k)), note = sprintf("eps=1e-%d", k)) })
  W <- read.csv("results/exact_q_wide.csv", stringsAsFactors = FALSE)
  mids <- W$id[W$status == "ok" & (W$lower_type == "face_stationary_sqrt" | W$upper_type == "face_stationary_sqrt")][1:20]
  S$C_multi <- lapply(mids, function(id) { g <- gen_wide(id); inst(sprintf("C_multi_%d", id), "C", "multi", 1000 + id,
    marker_problem(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e), note = "also A_wide") })
  srs <- readLines("scripts/check_singular_faces.R"); i0 <- grep("^rq <- function", srs); i1 <- grep("^res <- list\\(\\)", srs) - 1
  eval(parse(text = srs[i0:i1]))
  S$C_sing <- c(lapply(1:10, function(i) inst(sprintf("C_sing_S1_%d", i), "C", "sing", 97000 + i, make("S1", i))),
                lapply(1:10, function(i) inst(sprintf("C_sing_S01_%d", i), "C", "sing", 98000 + i, make("S01", i))))
  Dg <- I[I$family == "degenerate", ]
  S$C_nonsimple <- list(); for (k in seq_len(nrow(Dg))) { if (length(S$C_nonsimple) == 20) break
    x <- Dg[k, ]; pr <- marker_problem(v4(x, "n"), v4(x, "r"), v4(x, "plo"), v4(x, "phi"), x$LY, x$LA, x$pairs, x$e)
    if (is.null(pr) || k_vrep(enum_cpp_input(pr)$A)$status != "ok") next
    S$C_nonsimple[[length(S$C_nonsimple) + 1]] <- inst(paste0("C_nonsimple_", x$key), "C", "nonsimple", NA, pr, note = "also A_marker") }
  S$C_both <- lapply(1:10, function(i) inst(sprintf("C_both_%d", i), "C", "both", 68100 + i, simplex_both(68100 + i)))
  for (nm in names(S)) saveRDS(S[[nm]], file.path(INST_DIR, sprintf("set_%s.rds", nm)))
  man <- do.call(rbind, lapply(unlist(S, recursive = FALSE), function(o) data.frame(id = o$id, dataset = o$dataset, family = o$family,
    seed = o$seed, N = if (is.null(o$pc)) NA else o$pc$N, rows = if (is.null(o$pc)) NA else length(o$pc$h), hash = o$hash, note = o$note)))
  write.csv(man, file.path(INST_DIR, "manifest.csv"), row.names = FALSE)
  cat(sprintf("%d instances written; by set:\n", nrow(man)))
  print(table(paste(man$dataset, man$family)))
} else if (stage == "prepare") {
  fs <- list.files(INST_DIR, "^set_.*\\.rds$", full.names = TRUE)
  for (f in fs) {
    L <- readRDS(f)
    L <- parallel::mclapply(L, function(o) {
      if (is.null(o$pc)) { o$status <- "empty_at_construction"; return(o) }
      pr <- pr_from_char(o$pc)
      p <- scip_prep(pr, "both"); if (p$status != "ok") { o$status <- p$status; return(o) }   # experiments/scripts/tasks.R
      o$G1 <- p$tv$g1; o$G2 <- p$tv$g2; o$G3 <- p$tv$g3; o$G4 <- !(p$tv$n_one == p$npts || p$tv$n_zero == p$npts)
      o$status <- if (!(o$G1 && o$G2 && o$G3)) "conditions_fail" else if (!o$G4) "degenerate_only" else "ok"
      o$kappa <- p$kappa; o$nT <- p$nT; o$dimT <- p$dimT; o$T_hrep <- p$T_hrep; o$T_lo <- p$T_lo; o$T_hi <- p$T_hi
      o$X_lo <- p$X_lo; o$X_hi <- p$X_hi
      o }, mc.cores = cores, mc.preschedule = FALSE)
    saveRDS(L, f); cat(basename(f), ":", paste(names(table(vapply(L, function(o) o$status, ""))), table(vapply(L, function(o) o$status, "")), collapse = ", "), "\n")
  }
  L <- load_instances(); man <- read.csv(file.path(INST_DIR, "manifest.csv"), stringsAsFactors = FALSE)
  man$status <- vapply(man$id, function(i) L[[i]]$status, ""); man$kappa <- vapply(man$id, function(i) if (is.null(L[[i]]$kappa)) NA else L[[i]]$kappa, 0)
  man$nT <- vapply(man$id, function(i) if (is.null(L[[i]]$nT)) NA_real_ else as.double(L[[i]]$nT), 0)
  write.csv(man, file.path(INST_DIR, "manifest.csv"), row.names = FALSE)
} else if (stage == "json") {
  L <- load_instances(); L <- Filter(function(o) identical(o$status, "ok"), L)
  out_lo <- function(x) x - 2^-50 * pmax(1, abs(x)); out_hi <- function(x) x + 2^-50 * pmax(1, abs(x))   # outward rounding
  j17 <- function(v) paste0("[", paste(sprintf("%.17g", v), collapse = ","), "]")
  one <- function(id, Gd, h, s0, s1, d0, d1, lb, ub, kappa)
    sprintf('{"id":"%s","G":[%s],"h":%s,"s0":%s,"s1":%s,"d0":%s,"d1":%s,"lb":%s,"ub":%s,"kappa":%.17g}', id,
            paste(apply(Gd, 1, j17), collapse = ","), j17(h), j17(s0), j17(s1), j17(d0), j17(d1), j17(lb), j17(ub), kappa)
  jx <- vapply(L, function(o) { pc <- o$pc
    Gd <- do.call(cbind, lapply(pc$G, qnum)); one(o$id, Gd, qnum(pc$h), qnum(pc$s0), qnum(pc$s1), qnum(pc$d0), qnum(pc$d1), out_lo(qnum(o$X_lo)), out_hi(qnum(o$X_hi)), o$kappa) }, "")
  jt <- vapply(L, function(o) { R <- do.call(rbind, strsplit(o$T_hrep$rows, "|", fixed = TRUE))
    Gd <- -matrix(qnum(R[, 2:5]), ncol = 4); h <- qnum(R[, 1])
    if (any(o$T_hrep$eq)) { Gd <- rbind(Gd, -Gd[o$T_hrep$eq, , drop = FALSE]); h <- c(h, -h[o$T_hrep$eq]) }
    e <- function(k) { v <- numeric(5); v[k + 1] <- 1; v }
    one(o$id, Gd, h, e(1), e(2), e(3), e(4), out_lo(qnum(o$T_lo)), out_hi(qnum(o$T_hi)), o$kappa) }, "")
  writeLines(paste0('{"problems":[\n', paste(jx, collapse = ",\n"), "\n]}"), file.path(INST_DIR, "scip_X.json"))
  writeLines(paste0('{"problems":[\n', paste(jt, collapse = ",\n"), "\n]}"), file.path(INST_DIR, "scip_T.json"))
  cat(length(jx), "problems written to scip_X.json and scip_T.json\n")
}
