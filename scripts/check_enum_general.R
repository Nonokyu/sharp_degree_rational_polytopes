# check_enum_general.R
# Checks and experiments for the general-dimension enumeration R/enum_general.R (Sections 5.3-5.4 and
# Appendix C of the paper). Exact vertex and face enumeration; floating-point candidates.
#
# Stages (Rscript scripts/check_enum_general.R <stage> [args]):
#   small [n]     cross-checks in dimensions 2 to 6:
#                 (a) families A, C, D of scripts/check_general_theorem.R (generators and row-subset enumeration are
#                     read from that file) and a rational version of its family B: the two enumerations must agree;
#                 (b) the 276 frozen marker-model instances: agreement with the certified end points
#                     (results/benchmark/exq_L.csv);
#                 (c) the two instances of Corollary 1(b), (c).
#                 In (a) and (b) both routes ("faces" and "projection") are run.
#   fp [n] [n3]   the model with false positives (Section 4.2): n instances per family with a binary outcome
#                 (N = 8, 36 rows) and n3 instances with a three-level outcome (N = 12, 52 rows); both routes, a
#                 multistart local search, and export of the problems for SCIP (results/enum_general_fp.json).
#   fp_eval       merges the SCIP output (results/enum_general_fp_scip.csv) and prints the comparison.
#   scale [n]     sizes and times against N and the number of rows: one-sided marker model with K = 2, ..., 5 outcome
#                 levels (N = 2K, 10K rows) and the model with false positives (N = 4K), run sequentially on one core.
# Families of the model with false positives (seed 90000 + id; three-digit observed probabilities):
#   tight      sensitivity and specificity intervals of half-width 0.10 and 0.05 around the truth, e = 0.05;
#   pos        as tight, e = 0.30 (the positivity rows cut the polytope);
#   spec       specificity in [0.5, 1], e = 0.20 (the law U == 0 can belong to X: singular vertex S = (0, 0));
#   both       sensitivity in [0.1, 1] and specificity in [0.5, 1], e = 0.20 (both singular vertices can occur).
source("R/probabilities.R"); source("R/exact_q.R"); source("R/polytope.R"); source("R/enum_general.R"); source("R/enum_models.R")
a <- commandArgs(TRUE); stage <- if (length(a)) a[1] else "small"
argn <- function(k, default) if (length(a) >= k) as.integer(a[k]) else default

gen_fp <- function(id, K = 2, fam = "tight") {
  set.seed(90000 + id)
  nz <- prop.table(rgamma(2 * K, 3)); piz <- runif(2 * K, 0.15, 0.6); al <- runif(2 * K, 0.65, 0.9); be <- runif(2 * K, 0.85, 0.97)
  p1 <- nz * (piz * al + (1 - piz) * (1 - be)); P <- array(c(nz - p1, p1), c(2, K, 2))
  k <- pmax(1L, as.integer(round(1000 * as.vector(P)))); j <- which.max(k); k[j] <- k[j] + 1000L - sum(k)
  g <- list(P = array(sprintf("%d/1000", k), c(2, K, 2)), yv = sprintf("%d/%d", 0:(K - 1), K - 1),
            alo = sprintf("%.2f", min(al) - 0.10), ahi = sprintf("%.2f", min(1, max(al) + 0.10)),
            blo = sprintf("%.2f", min(be) - 0.05), bhi = sprintf("%.2f", min(1, max(be) + 0.05)), e = "0.05")
  if (fam == "pos") g$e <- "0.30"
  if (fam == "spec") { g$e <- "0.20"; g$blo <- "0.50"; g$bhi <- "1" }
  if (fam == "both") { g$e <- "0.20"; g$alo <- "0.10"; g$ahi <- "1"; g$blo <- "0.50"; g$bhi <- "1" }
  g
}
# one-sided marker model with K outcome levels (coordinates pi_{a,k}; N = 2K): box [r, hi], ratio rows of type
# Lambda_Y between neighbouring levels and Lambda_A between arms (both directions), e-positivity
gen_os <- function(id, K, with_one = FALSE) {
  set.seed(95000 + 100 * K + id); N <- 2L * K
  k <- pmax(1L, as.integer(round(1000 * prop.table(rgamma(N, 3))))); j <- which.max(k); k[j] <- k[j] + 1000L - sum(k)
  n <- as.bigq(k, 1000); r <- Qn(sprintf("%.2f", runif(N, 0.05, 0.5))); hi <- Qn(sprintf("%.2f", pmin(1, as.double(r) + runif(N, 0.2, 0.6))))
  if (with_one) hi <- as.bigq(rep(1, N))                              # the vertex pi == 1 (U == 1) may then belong to X
  LY <- Qn("2"); LA <- Qn("1.5"); e <- Qn("0.05"); z0 <- as.bigq(rep(0, N)); ix <- function(a, kk) (a - 1L) * K + kk
  rows <- list(); rhs <- list(); add <- function(g, b) { rows[[length(rows) + 1]] <<- g; rhs[[length(rhs) + 1]] <<- b }
  for (i in seq_len(N)) { g <- z0; g[i] <- as.bigq(-1); add(g, -r[i]); g <- z0; g[i] <- as.bigq(1); add(g, hi[i]) }
  ratio <- function(i, j, L) { g <- z0; g[j] <- r[i]; g[i] <- g[i] - L * r[j]; add(g, as.bigq(0)) }   # r_i pi_j <= L r_j pi_i
  for (aa in 1:2) for (kk in seq_len(K - 1)) { ratio(ix(aa, kk), ix(aa, kk + 1), LY); ratio(ix(aa, kk + 1), ix(aa, kk), LY) }
  for (kk in seq_len(K)) { ratio(ix(1, kk), ix(2, kk), LA); ratio(ix(2, kk), ix(1, kk), LA) }
  arm1 <- z0; arm1[ix(2, seq_len(K))] <- as.bigq(1); p1 <- sum(n * arm1); p0 <- 1 - p1
  add(e * n - arm1 * n, as.bigq(0)); add(arm1 * n - (1 - e) * n, as.bigq(0))
  add(arm1 * n - e * n, p1 - e); add((1 - e) * n - arm1 * n, (1 - e) - p1)
  yq <- as.bigq(0:(K - 1), K - 1)
  fn <- function(aa) { pa <- if (aa == 2L) p1 else p0; s <- z0; yu <- z0; mu <- as.bigq(0)
    for (kk in seq_len(K)) { i <- ix(aa, kk); s[i] <- n[i] / pa; yu[i] <- yq[kk] * n[i] / pa; mu <- mu + yq[kk] * n[i] / pa }
    list(s = c(as.bigq(0), s), D = c(as.bigq(0), yu - mu * s)) }
  f0 <- fn(1L); f1 <- fn(2L)
  list(G = lapply(seq_len(N), function(jj) do.call(c, lapply(rows, function(g) g[jj]))), h = do.call(c, rhs), s0 = f0$s, s1 = f1$s,
       d0 = p1 * f0$D, d1 = p0 * f1$D, N = N)
}
# multistart local search over convex combinations of vertices; f depends on x only through T(x), and T is affine,
# so a combination of vertices is evaluated through the T-values of the vertices. Each start optimises the weights
# of a random subset of at most 40 vertices (weights theta^2 / sum theta^2).
local_search <- function(Td, sing, sense, nstart = 8, nsamp = 4000, nsub = 40) {
  sg <- if (sense == "max") 1 else -1; nv <- nrow(Td)
  fT <- function(t) { if (min(t[1], t[2], 1 - t[1], 1 - t[2]) < 1e-12) 0 else (t[1] - t[2]) * (t[4] / (t[2] * (1 - t[2])) + t[3] / (t[1] * (1 - t[1]))) }
  I <- matrix(sample.int(nv, 3 * nsamp, replace = TRUE), nsamp); W <- matrix(rgamma(3 * nsamp, 0.5), nsamp); W <- W / rowSums(W)
  vals <- vapply(seq_len(nsamp), function(k) sg * fT(colSums(W[k, ] * Td[I[k, ], , drop = FALSE])), 0)
  best <- max(vals)
  for (k in order(vals, decreasing = TRUE)[seq_len(nstart)]) {
    sub <- unique(c(I[k, ], sample.int(nv, min(nv, nsub)))); Ts <- Td[sub, , drop = FALSE]
    th0 <- rep(1e-2, length(sub)); th0[match(I[k, ], sub)] <- sqrt(W[k, ]) + 1e-2
    o <- try(optim(th0, function(th) { p <- th^2; -sg * fT(colSums(p / sum(p) * Ts)) }, method = "BFGS", control = list(maxit = 500, reltol = 1e-14)), silent = TRUE)
    if (!inherits(o, "try-error")) best <- max(best, -o$value)
  }
  sg * best
}
num <- function(v) as.double(Qn(v))
js <- function(v) paste0("[", paste(sprintf("%.17g", v), collapse = ","), "]")
box_of <- function(pr) {                                            # variable bounds from the single-entry rows of G
  Gd <- qcols_double(qcols(pr$G)); hd <- num(pr$h); N <- ncol(Gd); lb <- rep(-Inf, N); ub <- rep(Inf, N)
  for (i in which(rowSums(Gd != 0) == 1)) { j <- which(Gd[i, ] != 0); if (Gd[i, j] > 0) ub[j] <- min(ub[j], hd[i] / Gd[i, j]) else lb[j] <- max(lb[j], hd[i] / Gd[i, j]) }
  list(G = Gd, h = hd, lb = lb, ub = ub)
}
json_problem <- function(id, pr, kappa) { b <- box_of(pr); stopifnot(all(is.finite(c(b$lb, b$ub))))
  sprintf('{"id":"%s","G":[%s],"h":%s,"s0":%s,"s1":%s,"d0":%s,"d1":%s,"lb":%s,"ub":%s,"kappa":%.17g}', id,
          paste(apply(b$G, 1, js), collapse = ","), js(b$h), js(num(pr$s0)), js(num(pr$s1)), js(num(pr$d0)), js(num(pr$d1)), js(b$lb), js(b$ub), kappa) }
run_both <- function(id, fam, pr, search = TRUE) {
  A <- tryCatch(gen_bounds(pr, "faces"), error = function(err) list(status = paste("error:", conditionMessage(err))))
  if (A$status != "ok") return(data.frame(id = id, family = fam, N = pr$N, rows = length(pr$h), status = A$status))
  B <- gen_bounds(pr, "projection")
  vr_T <- NULL
  out <- data.frame(id = id, family = fam, N = pr$N, rows = length(pr$h), status = "ok", lower = A$lower, upper = A$upper,
    lower_type = A$lower_type, upper_type = A$upper_type, sing_one = A$has_singular[["one"]], sing_zero = A$has_singular[["zero"]],
    vertices = A$sizes[["vertices"]], edges = A$sizes[["edges"]], faces2 = A$sizes[["faces2"]], dim = A$sizes[["dim"]],
    faces_S = A$counts[["faces_S_injective"]], faces_phi0 = A$counts[["faces_phi_zero"]], faces_L0 = A$counts[["faces_L_zero"]], cand = A$counts[["candidates"]],
    secs_vertices = A$secs[["vertices"]], secs_faces = A$secs[["faces"]], secs_cand = A$secs[["candidates"]], secs_total = A$secs[["total"]],
    p_lower = B$lower, p_upper = B$upper, p_vertices = B$sizes[["vertices"]], p_edges = B$sizes[["edges"]], p_faces2 = B$sizes[["faces2"]], p_dim = B$sizes[["dim"]],
    p_facets = B$sizes[["rows"]], p_images = B$sizes[["distinct_images"]], p_cand = B$counts[["candidates"]],
    p_secs_hull = B$secs[["faces"]], p_secs_cand = B$secs[["candidates"]], p_secs_total = B$secs[["total"]])
  if (search) {
    N <- pr$N; af <- function(cf) { cf <- num(cf); cf[1] + as.vector(A$Vd %*% cf[-1]) }
    Td <- cbind(af(pr$s0), af(pr$s1), af(pr$d0), af(pr$d1)); sing <- (Td[, 1] == 1 & Td[, 2] == 1) | (Td[, 1] == 0 & Td[, 2] == 0)
    set.seed(1); out$search_max <- local_search(Td, sing, "max"); out$search_min <- local_search(Td, sing, "min")
  }
  out
}

if (stage == "small") {
  n <- argn(2, 40L)
  src <- readLines("scripts/check_general_theorem.R"); i0 <- grep("^## ---- polynomials", src); i1 <- grep("^## ---- run ----", src) - 1
  TOL <- 1e-9; ref <- new.env(); assign("TOL", TOL, ref); eval(parse(text = src[i0:i1]), envir = ref)
  set.seed(20261213); res <- list()
  one <- function(fam, id, pr) {
    prn <- pr                                                         # numeric copy for the reference enumeration
    if (is.list(pr$G)) { b <- box_of(pr); prn <- list(G = b$G, h = b$h, s0 = num(pr$s0), s1 = num(pr$s1), d0 = num(pr$d0), d1 = num(pr$d1)) }
    en <- ref$enumerate(prn); if (is.null(en$V) || nrow(en$V) < 2) return(NULL)
    vals <- vapply(en$cand, `[[`, 0, "val"); sd <- apply(en$V, 1, function(x) ref$aff(prn$s0, x) - ref$aff(prn$s1, x))
    if (min(sd) <= 0 && max(sd) >= 0) vals <- c(vals, 0)
    pr$N <- ncol(prn$G); A <- gen_bounds(pr, "faces"); B <- gen_bounds(pr, "projection")
    data.frame(family = fam, id = id, N = pr$N, rows = nrow(prn$G), v_ref = nrow(en$V), v_new = A$sizes[["vertices"]], edges = A$sizes[["edges"]], faces2 = A$sizes[["faces2"]],
               d_max = A$upper - max(vals), d_min = A$lower - min(vals), p_d_max = B$upper - A$upper, p_d_min = B$lower - A$lower,
               upper_type = A$upper_type, lower_type = A$lower_type, p_vertices = B$sizes[["vertices"]], secs = A$secs[["total"]], p_secs = B$secs[["total"]])
  }
  for (i in seq_len(n)) res[[length(res) + 1]] <- one("A", i, ref$gen_A())
  # family B: one-sided marker model with a three-level outcome (N = 6). The generator of the reference script uses
  # doubles, for which the degenerate vertex pi == 1 is feasible only up to rounding; here the data are rational.
  for (i in seq_len(n %/% 2)) res[[length(res) + 1]] <- one("B", i, gen_os(i, 3, with_one = i %% 2 == 0))
  for (i in seq_len(n)) res[[length(res) + 1]] <- one("C", i, ref$gen_A(N = 2 + i %% 2, ncut = 3))
  for (i in seq_len(n)) res[[length(res) + 1]] <- one("D", i, ref$gen_D())
  R <- do.call(rbind, res); write.csv(R, "results/enum_general_small.csv", row.names = FALSE)
  cat("(a) against the row-subset enumeration of scripts/check_general_theorem.R\n")
  for (f in unique(R$family)) { x <- R[R$family == f, ]
    cat(sprintf("  %s: %d instances, N %s; same number of vertices %d; max |diff| of the extreme values %.1e; projection route against faces route %.1e; face optima %d\n",
        f, nrow(x), paste(range(x$N), collapse = "-"), sum(x$v_ref == x$v_new), max(abs(c(x$d_max, x$d_min))), max(abs(c(x$p_d_max, x$p_d_min))),
        sum(x$upper_type == "face") + sum(x$lower_type == "face"))) }
  cat("(b) marker model, 276 frozen instances, against the certified end points\n")
  I <- read.csv("results/benchmark/instances.csv", stringsAsFactors = FALSE); E <- read.csv("results/benchmark/exq_L.csv")
  v4 <- function(x, p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
  rb <- do.call(rbind, parallel::mclapply(seq_len(nrow(I)), function(k) { x <- I[k, ]
    pr <- marker_problem(v4(x, "n"), v4(x, "r"), v4(x, "plo"), v4(x, "phi"), x$LY, x$LA, x$pairs, x$e)
    if (is.null(pr)) return(data.frame(key = x$key, status = "empty", lower = NA, upper = NA, p_lower = NA, p_upper = NA, secs = NA, p_secs = NA, vertices = NA))
    A <- gen_bounds(pr, "faces"); if (A$status != "ok") return(data.frame(key = x$key, status = A$status, lower = NA, upper = NA, p_lower = NA, p_upper = NA, secs = NA, p_secs = NA, vertices = NA))
    B <- gen_bounds(pr, "projection"); rd <- as.double(pr$rd)
    data.frame(key = x$key, status = "ok", lower = A$lower + rd, upper = A$upper + rd, p_lower = B$lower + rd, p_upper = B$upper + rd, secs = A$secs[["total"]], p_secs = B$secs[["total"]], vertices = A$sizes[["vertices"]])
  }, mc.cores = 6))
  M <- merge(rb, E[, c("key", "status", "lower", "upper", "secs")], by = "key", suffixes = c("", "_exq")); ok <- M$status_exq == "ok"
  write.csv(M, "results/enum_general_marker.csv", row.names = FALSE)
  cat(sprintf("  status agrees %d of %d; nonempty %d; max |general - certified| %.1e; max |projection - faces| %.1e; time median %.3f s (certified code %.1f s)\n",
      sum(M$status == M$status_exq), nrow(M), sum(ok), max(abs(c(M$lower - M$lower_exq, M$upper - M$upper_exq)[rep(ok, 2)])),
      max(abs(c(M$p_lower - M$lower, M$p_upper - M$upper)[rep(ok, 2)])), median(M$secs[ok]), median(M$secs_exq[ok])))
  cat("(c) instances of Corollary 1\n")
  pe <- list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c("1/2", "-2/5"), s1 = c("4/5", "-1/2"), d0 = c(1, 0), d1 = c(1, 0), N = 1L)
  pf <- list(G = rbind(c("1", "-5/4"), c("-1", "2"), c("-1", "1/2"), c("1", "-4/5")), h = c("-1/4", "1", "0", "0"), s0 = c(0, 1, 0), s1 = c(0, 0, 1),
             d1 = c(-4, 3, 3), d0 = c(3, -4, -1), N = 2L)
  xe <- gen_bounds(pe, "faces"); xf <- gen_bounds(pf, "faces")
  cat(sprintf("  (b) maximum %.9f at type %s (expected -2.197302101, edge); (c) maximum %.12f at type %s (expected 0.173956649555, face)\n", xe$upper, xe$upper_type, xf$upper, xf$upper_type))
  cat(sprintf("R %s, gmp %s\n", R.version.string, packageVersion("gmp")))
} else if (stage == "fp") {
  n <- argn(2, 25L); n3 <- argn(3, 4L)
  tasks <- c(lapply(c("tight", "pos", "spec", "both"), function(f) lapply(seq_len(n), function(i) list(id = i, K = 2, fam = f))),
             list(lapply(seq_len(n3), function(i) list(id = i, K = 3, fam = "tight")), lapply(seq_len(n3), function(i) list(id = i, K = 3, fam = "both"))))
  tasks <- do.call(c, tasks)
  out <- parallel::mclapply(tasks, function(tk) { g <- gen_fp(tk$id, tk$K, tk$fam); pr <- fp_problem(g$P, g$yv, g$alo, g$ahi, g$blo, g$bhi, g$e)
    key <- sprintf("fp%d_%s_%d", tk$K, tk$fam, tk$id)
    list(row = run_both(key, paste0(tk$fam, tk$K), pr), json = json_problem(key, pr, 1)) }, mc.cores = 5, mc.preschedule = FALSE)
  R <- do.call(plyr_rbind <- function(...) { L <- list(...); nm <- unique(unlist(lapply(L, names))); do.call(rbind, lapply(L, function(d) { d[setdiff(nm, names(d))] <- NA; d[nm] })) }, lapply(out, `[[`, "row"))
  write.csv(R, "results/enum_general_fp.csv", row.names = FALSE)
  writeLines(paste0('{"problems":[\n', paste(vapply(out[R$status == "ok"], `[[`, "", "json"), collapse = ",\n"), "\n]}"), "results/enum_general_fp.json")
  ok <- R[R$status == "ok", ]; cat(sprintf("model with false positives: %d instances, ok %d; other: %s\n", nrow(R), nrow(ok), paste(unique(R$status[R$status != "ok"]), collapse = "; ")))
  for (f in unique(ok$family)) { x <- ok[ok$family == f, ]
    cat(sprintf("  %s (N %d, rows %d): n %d | X: vertices %s, edges %s, 2-faces %s | T(X): vertices %s, edges %s, 2-faces %s | max |projection - faces| %.1e | search excess max %.1e min %.1e, shortfall up to %.1e | time faces route median %.1f s, projection route %.1f s (vertex enumeration %.1f s in both) | singular (1,1) %d, (0,0) %d | optimum types %s\n",
        f, x$N[1], x$rows[1], nrow(x), paste(range(x$vertices), collapse = "-"), paste(range(x$edges), collapse = "-"), paste(range(x$faces2), collapse = "-"),
        paste(range(x$p_vertices), collapse = "-"), paste(range(x$p_edges), collapse = "-"), paste(range(x$p_faces2), collapse = "-"),
        max(abs(c(x$p_lower - x$lower, x$p_upper - x$upper))), max(x$search_max - x$upper), max(x$lower - x$search_min), max(c(x$upper - x$search_max, x$search_min - x$lower)),
        median(x$secs_total), median(x$p_secs_total), median(x$secs_vertices), sum(x$sing_one), sum(x$sing_zero),
        paste(names(table(c(x$lower_type, x$upper_type))), table(c(x$lower_type, x$upper_type)), collapse = " "))) }
  cat(sprintf("R %s, gmp %s\n", R.version.string, packageVersion("gmp")))
} else if (stage == "fp_eval") {
  R <- read.csv("results/enum_general_fp.csv"); S <- read.csv("results/enum_general_fp_scip.csv"); M <- merge(R[R$status == "ok", ], S, by = "id")
  cat(sprintf("instances with SCIP output: %d of %d\n", nrow(M), sum(R$status == "ok"))); print(table(M$family, paste(M$lower_status, M$upper_status)))
  M$dl <- M$lower_primal - M$lower; M$du <- M$upper_primal - M$upper
  for (f in unique(M$family)) { x <- M[M$family == f, ]; op <- x$lower_status == "optimal" & x$upper_status == "optimal"
    cat(sprintf("  %s: n %d, both ends optimal %d | |SCIP primal - enumeration|: max %.2e, median %.2e | SCIP inside the enumerated interval by at most %.2e | dual bound outside by at most %.2e | SCIP time median %.2f s, max %.1f s\n",
        f, nrow(x), sum(op), max(abs(c(x$dl, x$du))), median(abs(c(x$dl, x$du))), max(0, x$dl, -x$du), max(x$lower - x$lower_dual, x$upper_dual - x$upper),
        median(x$lower_secs + x$upper_secs), max(x$lower_secs + x$upper_secs))) }
} else if (stage == "scale") {
  n <- argn(2, 5L); res <- list()
  # K = 5 in the one-sided model has 10^4 vertices and more, near the limit of the dense implementation: two
  # instances. Three-level outcome with false positives (N = 12): two instances of each of the families tight and
  # both (the faces route takes up to 45 minutes per instance).
  cfg <- rbind(data.frame(model = "os", K = 2:5, fam = "", n = c(n, n, n, min(n, 2L))),
               data.frame(model = "fp", K = c(2L, 3L, 3L), fam = c("both", "tight", "both"), n = c(n, min(n, 2L), min(n, 2L))))
  for (r in seq_len(nrow(cfg))) for (i in seq_len(cfg$n[r])) {
    pr <- if (cfg$model[r] == "os") gen_os(i, cfg$K[r]) else { g <- gen_fp(i, cfg$K[r], cfg$fam[r]); fp_problem(g$P, g$yv, g$alo, g$ahi, g$blo, g$bhi, g$e) }
    lab <- paste0(cfg$model[r], cfg$K[r], if (nzchar(cfg$fam[r])) paste0("_", cfg$fam[r]) else "")
    x <- run_both(sprintf("%s_%d", lab, i), lab, pr, search = FALSE)
    res[[length(res) + 1]] <- x
    cat(sprintf("%s id %d: %s\n", lab, i, if (x$status == "ok") sprintf("v %d e %d f %d | faces route %.1f s | projection route %.1f s", x$vertices, x$edges, x$faces2, x$secs_total, x$p_secs_total) else x$status))
  }
  nm <- unique(unlist(lapply(res, names))); R <- do.call(rbind, lapply(res, function(d) { d[setdiff(nm, names(d))] <- NA; d[nm] }))
  write.csv(R, "results/enum_general_scale.csv", row.names = FALSE); ok <- R[R$status == "ok", ]
  md <- function(v) sprintf("%.0f", median(v)); ms <- function(v) sprintf("%.2f", median(v))
  cat("family        N rows  n | X: vertices edges 2-faces candidates | T(X): vertices edges 2-faces facets | seconds: vertices, faces of X, candidates, total (faces route) | hull and faces of T(X), total (projection route) | medians\n")
  for (f in unique(ok$family)) { x <- ok[ok$family == f, ]
    cat(sprintf("%-10s %2d %3d %2d | %s %s %s %s | %s %s %s %s | %s %s %s %s | %s %s\n", f, x$N[1], x$rows[1], nrow(x), md(x$vertices), md(x$edges), md(x$faces2), md(x$cand),
        md(x$p_vertices), md(x$p_edges), md(x$p_faces2), md(x$p_facets), ms(x$secs_vertices), ms(x$secs_faces), ms(x$secs_cand), ms(x$secs_total), ms(x$p_secs_hull), ms(x$p_secs_total))) }
  cat(sprintf("max |projection - faces| over all instances: %.1e\n", max(abs(c(ok$p_lower - ok$lower, ok$p_upper - ok$upper)))))
  if (any(R$status != "ok")) print(table(R$family, R$status))
  cat(sprintf("R %s, gmp %s; sequential, one core\n", R.version.string, packageVersion("gmp")))
} else stop("unknown stage")
