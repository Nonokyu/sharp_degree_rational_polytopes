# gen_bench.R -- benchmarks B1 (application-derived) and B2 (controlled geometry) of experiments/PROTOCOL.md.
# Deterministic: every instance is generated from its own seed, in exact rational arithmetic from integer counts.
# Every B1 instance stores its generating latent law, and the script checks exactly that this law satisfies every row
# of the instance and is regular (0 < m(U = 1) < 1); a failure stops the script (generator error, nothing is dropped).
#
# Usage (project root): Rscript experiments/scripts/gen_bench.R generate [final|pilot] | prepare [cores] | json
#   generate  writes $DPB_INST/set_B1.rds, set_B2.rds and manifest.csv (pilot: seeds + 50,000,000, 3 per condition)
#   prepare   per instance, exactly: (G1)-(G4), the input of SCIP-T (scip_prep: kappa from T(X), box of X, T(X) and its
#             H-representation and box) and of SCIP-X (scip_prep0: kappa0 without T(X), box of X)
#   json      writes scip_X.json (kappa0) and scip_T.json (kappa) for scip_task.py
Sys.setenv(DPB_INST = Sys.getenv("DPB_INST", "experiments/instances"))
source("experiments/scripts/common.R"); source("experiments/scripts/tasks.R")
a <- commandArgs(TRUE); stage <- if (length(a)) a[1] else "generate"
dir.create(INST_DIR, showWarnings = FALSE, recursive = TRUE)
TOT <- 10000L

# ---- helpers ------------------------------------------------------------------------------------------------------------
alloc <- function(total, p, lo = 1L) {           # integer counts >= lo summing to total, largest remainders
  k <- length(p); stopifnot(total >= k * lo); x <- (total - k * lo) * p / sum(p); b <- floor(x)
  r <- total - k * lo - sum(b); if (r > 0) b[order(x - b, decreasing = TRUE)[seq_len(r)]] <- b[order(x - b, decreasing = TRUE)[seq_len(r)]] + 1
  as.integer(b + lo)
}
fl <- function(x, g) floor(x / g + 1e-9) * g; cl <- function(x, g) ceiling(x / g - 1e-9) * g
qd <- function(x, g) { k <- round(x / g); as.bigq(as.bigz(k), as.bigz(round(1 / g))) }   # x on the grid g, exact
plackett <- function(s1, s2, psi) {             # P(W1 = 1, W2 = 1) with margins s1, s2 and odds ratio psi
  if (abs(psi - 1) < 1e-12) return(s1 * s2); b <- 1 + (psi - 1) * (s1 + s2)
  (b - sqrt(b^2 - 4 * psi * (psi - 1) * s1 * s2)) / (2 * (psi - 1))
}
latent_strata <- function(K) {                  # counts n_z and n_{z,U=1}; strata ordered (a, k), index (a - 1) K + k
  n <- alloc(TOT, rgamma(2 * K, 3), 20L); pi <- runif(2 * K, 0.15, 0.70)
  n1 <- pmin(pmax(as.integer(round(n * pi)), 4L), n - 4L); list(n = n, n1 = n1)
}
positivity_e <- function(n1, n0, K) {            # e = min(0.05, floor_0.01(t / 2)), t the smallest true P(A = a | U = u)
  arm1 <- c(rep(FALSE, K), rep(TRUE, K)); p11 <- sum(n1[arm1]) / sum(n1); p10 <- sum(n0[arm1]) / sum(n0)
  t <- min(p11, 1 - p11, p10, 1 - p10); e <- min(0.05, fl(t / 2, 0.01)); if (e <= 0) stop("positivity margin below 0.02"); e
}
check_truth <- function(pr, x) {                 # exact: G x <= h for every row, and the law is regular
  lhs <- Reduce(`+`, lapply(seq_along(pr$G), function(j) pr$G[[j]] * x[j])); viol <- lhs - pr$h
  if (any(viol > 0)) stop("generating law violates ", sum(viol > 0), " rows")
  s <- c(sum(pr$s0[-1] * x) + pr$s0[1], sum(pr$s1[-1] * x) + pr$s1[1])
  if (any(s <= 0) || any(s >= 1)) stop("generating law not regular")
  invisible(TRUE)
}

# ---- one-sided markers, K outcome levels (coordinates pi_z, N = 2K) -------------------------------------------------------
os_problem <- function(nz, r, plo, phi, LY, LA, e, K) {   # all exact; nz stratum probabilities
  N <- 2L * K; z0 <- as.bigq(rep(0, N)); ix <- function(aa, kk) (aa - 1L) * K + kk
  rows <- list(); rhs <- list(); add <- function(g, b) { rows[[length(rows) + 1]] <<- g; rhs[[length(rhs) + 1]] <<- b }
  for (i in seq_len(N)) { g <- z0; g[i] <- as.bigq(-1); add(g, -plo[i]); g <- z0; g[i] <- as.bigq(1); add(g, phi[i]) }
  ratio <- function(i, j, L) { g <- z0; g[j] <- r[i]; g[i] <- g[i] - L * r[j]; add(g, as.bigq(0)) }   # sigma_i / sigma_j <= L
  for (aa in 1:2) for (kk in seq_len(K - 1)) { ratio(ix(aa, kk), ix(aa, kk + 1), LY); ratio(ix(aa, kk + 1), ix(aa, kk), LY) }
  for (kk in seq_len(K)) { ratio(ix(1, kk), ix(2, kk), LA); ratio(ix(2, kk), ix(1, kk), LA) }
  arm1 <- z0; arm1[ix(2, seq_len(K))] <- as.bigq(1); p1 <- sum(nz * arm1); p0 <- 1 - p1
  add(e * nz - arm1 * nz, as.bigq(0)); add(arm1 * nz - (1 - e) * nz, as.bigq(0))                 # u = 1
  add(arm1 * nz - e * nz, p1 - e); add((1 - e) * nz - arm1 * nz, (1 - e) - p1)                   # u = 0
  yq <- as.bigq(0:(K - 1), K - 1)
  fn <- function(aa) { pa <- if (aa == 2L) p1 else p0; s <- z0; yu <- z0; mu <- as.bigq(0)
    for (kk in seq_len(K)) { i <- ix(aa, kk); s[i] <- nz[i] / pa; yu[i] <- yq[kk] * nz[i] / pa; mu <- mu + yq[kk] * nz[i] / pa }
    list(s = c(as.bigq(0), s), D = c(as.bigq(0), yu - mu * s)) }
  f0 <- fn(1L); f1 <- fn(2L)
  list(G = lapply(seq_len(N), function(jj) do.call(c, lapply(rows, function(g) g[jj]))), h = do.call(c, rhs), s0 = f0$s, s1 = f1$s,
       d0 = p1 * f0$D, d1 = p0 * f1$D, N = N)
}
gen_os_bench <- function(K, seed) {
  set.seed(seed); L <- latent_strata(K); n <- L$n; n1 <- L$n1; S <- 2L * K
  sg1 <- runif(S, 0.30, 0.80); sg2 <- runif(S, 0.30, 0.80); psi <- exp(runif(S, 0, log(6)))
  cnt <- t(vapply(seq_len(S), function(z) { p11 <- plackett(sg1[z], sg2[z], psi[z])
    pr <- c(p11, sg1[z] - p11, sg2[z] - p11, 1 - sg1[z] - sg2[z] + p11)     # cells 11, 10, 01, 00
    alloc(n1[z], pmax(pr, 0), 1L) }, integer(4)))
  colnames(cnt) <- c("c11", "c10", "c01", "c00")
  nq <- as.bigq(n, TOT); q <- function(col) as.bigq(cnt[, col], n)
  r <- 1 - (as.bigq(n - n1, n) + q("c00"))                   # 1 - q_00(z), q_00 includes U = 0
  cz <- q("c10") * q("c01") / q("c11")
  OR <- cnt[, "c11"] * cnt[, "c00"] / (cnt[, "c10"] * cnt[, "c01"])
  Glo <- fl(min(OR) / 2, 0.1); Ghi <- cl(2 * max(OR), 0.1)
  plo <- r + qd(Glo, 0.1) * cz; phi <- r + qd(Ghi, 0.1) * cz; phi[phi > 1] <- as.bigq(1)
  sig <- (n1 - cnt[, "c00"]) / n1                            # true detection probability P(W != 00 | U = 1, z)
  ix <- function(aa, kk) (aa - 1L) * K + kk
  ry <- unlist(lapply(1:2, function(aa) lapply(seq_len(K - 1), function(kk) { u <- sig[ix(aa, kk)] / sig[ix(aa, kk + 1)]; max(u, 1 / u) })))
  ra <- vapply(seq_len(K), function(kk) { u <- sig[ix(1, kk)] / sig[ix(2, kk)]; max(u, 1 / u) }, 0)
  LY <- max(1, cl(1.25 * max(ry), 0.05)); LA <- max(1, cl(1.25 * max(ra), 0.05))
  e <- positivity_e(n1, n - n1, K)
  pr <- os_problem(nq, r, plo, phi, qd(LY, 0.05), qd(LA, 0.05), qd(e, 0.01), K)
  check_truth(pr, as.bigq(n1, n))
  list(pr = pr, gen = list(model = "OS", K = K, n = n, n1 = n1, cells = cnt, G_lo = Glo, G_hi = Ghi, LY = LY, LA = LA, e = e))
}

# ---- false-positive marker, K outcome levels (N = 4K; fp_problem of R/enum_models.R) -----------------------------------
gen_fp_bench <- function(K, seed) {
  set.seed(seed); L <- latent_strata(K); n <- L$n; n1 <- L$n1; n0 <- n - n1; S <- 2L * K
  al <- runif(S, 0.65, 0.90); be <- runif(S, 0.85, 0.97)
  c11 <- pmin(pmax(as.integer(round(n1 * al)), 1L), n1 - 1L); c00 <- pmin(pmax(as.integer(round(n0 * be)), 1L), n0 - 1L)
  w1 <- c11 + (n0 - c00); w0 <- (n1 - c11) + c00                # observed counts of W = 1 and W = 0 per stratum
  ta <- c11 / n1; tb <- c00 / n0
  alo <- fl(min(ta) - 0.05, 0.01); ahi <- min(1, cl(max(ta) + 0.05, 0.01))
  blo <- fl(min(tb) - 0.03, 0.01); bhi <- min(1, cl(max(tb) + 0.03, 0.01))
  e <- positivity_e(n1, n0, K)
  # fp_problem: P[a, k, w], strata index (a - 1) K + k here; as.vector(P) position a + 2 (k - 1) + 2K (w - 1)
  P <- array("", c(2, K, 2)); X <- as.bigq(rep(0, 4 * K))
  for (aa in 1:2) for (kk in seq_len(K)) { z <- (aa - 1L) * K + kk
    P[aa, kk, 1] <- sprintf("%d/%d", w0[z], TOT); P[aa, kk, 2] <- sprintf("%d/%d", w1[z], TOT)
    X[aa + 2L * (kk - 1L)] <- as.bigq(n1[z] - c11[z], TOT); X[aa + 2L * (kk - 1L) + 2L * K] <- as.bigq(c11[z], TOT) }
  f2 <- function(x) sprintf("%.2f", x)
  pr <- fp_problem(P, sprintf("%d/%d", 0:(K - 1), K - 1), f2(alo), f2(ahi), f2(blo), f2(bhi), f2(e))
  check_truth(pr, X)
  list(pr = pr, gen = list(model = "FP", K = K, n = n, n1 = n1, c11 = c11, c00 = c00, alo = alo, ahi = ahi, blo = blo, bhi = bhi, e = e))
}

# ---- B2 (as experiments/scripts/generate_instances.R, dataset B) ---------------------------------------------------------
sphere_points <- function(n, seed) {
  set.seed(seed); keys <- character(0)
  while (length(keys) < n) {
    u <- as.bigq(sample(-30:30, 3, replace = TRUE), 10); nn <- sum(u^2)
    p <- c(2 * u, nn - 1) / (nn + 1)
    t <- c(as.bigq(1, 2) + as.bigq(3, 10) * p[1], as.bigq(1, 2) + as.bigq(3, 10) * p[2], as.bigq(1, 20) * p[3], as.bigq(1, 20) * p[4])
    k <- paste(as.character(t), collapse = "|"); if (!(k %in% keys)) keys <- c(keys, k)
  }
  keys
}
unimodular <- function(N, seed) {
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
b_problem <- function(keys, N, seed) {
  enum_cpp_load(); H <- k_hrep(k_from_points(keys)); if (any(H$eq)) stop("P is not full-dimensional")
  R <- do.call(rbind, strsplit(H$rows, "|", fixed = TRUE)); b <- Qn(R[, 1]); A <- lapply(2:5, function(j) Qn(R[, j]))
  U <- unimodular(N, seed); W <- U$W; zr <- N - 4
  Gcol <- lapply(seq_len(N), function(j) {
    cP <- -(A[[1]] * W[1, j] + A[[2]] * W[2, j] + A[[3]] * W[3, j] + A[[4]] * W[4, j])
    cZ <- if (zr > 0) as.bigq(c(-W[4 + seq_len(zr), j], W[4 + seq_len(zr), j])) else as.bigq(numeric(0))
    c(cP, cZ) })
  h <- c(b, as.bigq(rep(0, zr)), as.bigq(rep(1, zr))); fun <- function(k) as.bigq(c(0, W[k, ]))
  list(G = Gcol, h = h, s0 = fun(1), s1 = fun(2), d0 = fun(3), d1 = fun(4), N = as.integer(N))
}

inst <- function(id, bench, family, seed, pr, gen = NULL, cond = "") {
  pc <- pr_char(pr); list(id = id, dataset = if (bench == "B2") "B" else "A", bench = bench, family = family, cond = cond, seed = seed, pc = pc, gen = gen, hash = pr_hash(pc))
}

if (stage == "generate") {
  mode <- if (length(a) >= 2) a[2] else "final"; off <- if (mode == "pilot") 50000000L else 0L; nrep <- if (mode == "pilot") 3L else 20L
  nP <- if (mode == "pilot") 2L else 10L
  B1 <- list()
  for (K in 2:5) for (i in seq_len(nrep)) { sd <- 20261500L + 1000L * K + i + off; g <- gen_os_bench(K, sd)
    B1[[length(B1) + 1]] <- inst(sprintf("B1_OS%d_%02d", K, i), "B1", sprintf("OS%d", K), sd, g$pr, g$gen, sprintf("OS%d", K)) }
  for (K in 2:3) for (i in seq_len(nrep)) { sd <- 20261600L + 1000L * K + i + off; g <- gen_fp_bench(K, sd)
    B1[[length(B1) + 1]] <- inst(sprintf("B1_FP%d_%02d", K, i), "B1", sprintf("FP%d", K), sd, g$pr, g$gen, sprintf("FP%d", K)) }
  B2 <- list(); kp <- list()
  P <- function(k, nT) { key <- paste(k, nT); if (is.null(kp[[key]])) kp[[key]] <<- sphere_points(nT, 20261700L + 1000L * k + nT + off); kp[[key]] }
  for (k in seq_len(nP)) for (N in c(4L, 8L, 16L, 32L)) {
    sd <- 20261800L + 1000L * k + 10L * 32L + N + off
    B2[[length(B2) + 1]] <- inst(sprintf("B2_nT32_P%02d_N%d", k, N), "B2", "B2", sd, b_problem(P(k, 32L), N, sd), cond = if (N == 8L) "B2a+B2b" else "B2a") }
  for (nT in c(16L, 64L, 128L, 256L)) for (k in seq_len(nP)) {
    sd <- 20261800L + 1000L * k + 10L * nT + 8L + off
    B2[[length(B2) + 1]] <- inst(sprintf("B2_nT%d_P%02d_N8", nT, k), "B2", "B2", sd, b_problem(P(k, nT), 8L, sd), cond = "B2b") }
  saveRDS(B1, file.path(INST_DIR, "set_B1.rds")); saveRDS(B2, file.path(INST_DIR, "set_B2.rds"))
  man <- do.call(rbind, lapply(c(B1, B2), function(o) data.frame(id = o$id, bench = o$bench, family = o$family, cond = o$cond, seed = o$seed,
    N = o$pc$N, rows = length(o$pc$h), hash = o$hash)))
  write.csv(man, file.path(INST_DIR, "manifest.csv"), row.names = FALSE)
  cat(sprintf("%s: %d instances written to %s\n", mode, nrow(man), INST_DIR)); print(table(man$family, man$N))
} else if (stage == "prepare") {
  cores <- if (length(a) >= 2) as.integer(a[2]) else 4L
  for (f in c("set_B1.rds", "set_B2.rds")) {
    L <- readRDS(file.path(INST_DIR, f))
    L <- parallel::mclapply(L, function(o) {
      pr <- pr_from_char(o$pc); p <- scip_prep(pr, "both"); if (p$status != "ok") { o$status <- p$status; return(o) }
      o$G1 <- p$tv$g1; o$G2 <- p$tv$g2; o$G3 <- p$tv$g3; o$G4 <- !(p$tv$n_one == p$npts || p$tv$n_zero == p$npts)
      o$status <- if (!(o$G1 && o$G2 && o$G3)) "conditions_fail" else if (!o$G4) "degenerate_only" else "ok"
      o$kappa <- p$kappa; o$nT <- p$nT; o$dimT <- p$dimT; o$T_hrep <- p$T_hrep; o$T_lo <- p$T_lo; o$T_hi <- p$T_hi
      o$X_lo <- p$X_lo; o$X_hi <- p$X_hi
      p0 <- scip_prep0(pr, o$dataset)
      if (!identical(as.character(p0$X_lo), as.character(p$X_lo)) || !identical(as.character(p0$X_hi), as.character(p$X_hi))) stop("box mismatch ", o$id)
      o$kappa0 <- p0$kappa0; o$kappa0_rule <- p0$rule
      if (o$kappa0 < o$kappa) stop("kappa0 < kappa for ", o$id)
      o }, mc.cores = cores, mc.preschedule = FALSE)
    bad <- vapply(L, function(o) !is.list(o), TRUE); if (any(bad)) stop("prepare failed: ", paste(L[bad], collapse = "; "))
    saveRDS(L, file.path(INST_DIR, f))
  }
  L <- load_instances(); man <- read.csv(file.path(INST_DIR, "manifest.csv"), stringsAsFactors = FALSE)
  for (v in c("status", "kappa", "kappa0", "kappa0_rule", "nT", "dimT")) man[[v]] <- vapply(man$id, function(i) as.character(L[[i]][[v]] %||% NA), "")
  write.csv(man, file.path(INST_DIR, "manifest.csv"), row.names = FALSE)
  print(table(man$family, man$status)); if (any(man$status != "ok")) stop("instances not ok: generator error, see manifest")
} else if (stage == "json") {
  L <- load_instances()
  out_lo <- function(x) x - 2^-50 * pmax(1, abs(x)); out_hi <- function(x) x + 2^-50 * pmax(1, abs(x))
  j17 <- function(v) paste0("[", paste(sprintf("%.17g", v), collapse = ","), "]")
  one <- function(id, Gd, h, s0, s1, d0, d1, lb, ub, kappa)
    sprintf('{"id":"%s","G":[%s],"h":%s,"s0":%s,"s1":%s,"d0":%s,"d1":%s,"lb":%s,"ub":%s,"kappa":%.17g}', id,
            paste(apply(Gd, 1, j17), collapse = ","), j17(h), j17(s0), j17(s1), j17(d0), j17(d1), j17(lb), j17(ub), kappa)
  jx <- vapply(L, function(o) { pc <- o$pc; Gd <- do.call(cbind, lapply(pc$G, qnum))
    one(o$id, Gd, qnum(pc$h), qnum(pc$s0), qnum(pc$s1), qnum(pc$d0), qnum(pc$d1), out_lo(qnum(o$X_lo)), out_hi(qnum(o$X_hi)), o$kappa0) }, "")
  jt <- vapply(L, function(o) { R <- do.call(rbind, strsplit(o$T_hrep$rows, "|", fixed = TRUE))
    Gd <- -matrix(qnum(R[, 2:5]), ncol = 4); h <- qnum(R[, 1])
    if (any(o$T_hrep$eq)) { Gd <- rbind(Gd, -Gd[o$T_hrep$eq, , drop = FALSE]); h <- c(h, -h[o$T_hrep$eq]) }
    e <- function(k) { v <- numeric(5); v[k + 1] <- 1; v }
    one(o$id, Gd, h, e(1), e(2), e(3), e(4), out_lo(qnum(o$T_lo)), out_hi(qnum(o$T_hi)), o$kappa) }, "")
  writeLines(paste0('{"problems":[\n', paste(jx, collapse = ",\n"), "\n]}"), file.path(INST_DIR, "scip_X.json"))
  writeLines(paste0('{"problems":[\n', paste(jt, collapse = ",\n"), "\n]}"), file.path(INST_DIR, "scip_T.json"))
  cat(length(jx), "problems written to scip_X.json (kappa0) and scip_T.json (kappa)\n")
}
