# check_certified_T.R
# Checks of the direct projection (k_project in cpp/enum_kernels.cpp) and of the certified implementation for general
# polytopes (R/exact_T.R), and comparison of SCIP with the certified end points.
#
# Stages (Rscript scripts/check_certified_T.R <stage> [cores]):
#   project [cores]   on the 389 instances of the timing comparison and the 140 instances of the families A-D: T(X)
#                     computed by linear programs (route "direct") against T(X) computed as the hull of the images of
#                     the vertices of X (route "projection"): exact vertices, facets (as vertex sets), edges and
#                     two-dimensional faces must coincide, and so must the extreme values.
#   certify [cores]   certified enclosures (exact_T) on the same instances and on the instances of Corollary 1(b), (c);
#                     against the floating-point values of the compiled enumeration and, for the 270 marker-model
#                     instances, against the certified enclosures of R/exact_q.R (an implementation in other
#                     coordinates, on the polytope F): the two enclosures must intersect. Output
#                     results/certified_T.csv (enclosures as exact rationals).
#   lex [cores]       the lexicographic variant of the direct projection (k_project(lex = TRUE)) on the same 531
#                     instances: T(X) identical to the hull of the vertex images; every point returned is a vertex of
#                     T(X); facet queries = (n_T - r - 1) point queries + n_F verifying queries (Proposition 3); number
#                     of LPs within the bound of Proposition 3; LPs and times of both variants (results/project_lex.csv).
#   hrep              writes results/enum_cpp_bench_T.json: the 389 timing instances with X replaced by T(X) in its
#                     exact H-representation (k_hrep), for scripts/scip_general.py.
#   scip              SCIP (default tolerances, with --diag 1) against the certified enclosures:
#                     reads results/enum_cpp_bench_scip_diag.csv, written by
#                     python -I scripts/scip_general.py results/enum_cpp_bench.json results/enum_cpp_bench_scip_diag.csv --maxtime 300 --diag 1
#   bits              time of the certified implementation for widths 2^-p, p = 20, 40, 64, 128, 256 (one process;
#                     results/certified_bits.csv)
#   desc              the exact description of the attaining candidates for the instances of Corollary 1(b), (c)
#   scip_summary      SCIP on X and on T(X), default and tightened tolerances, by group of Table 3: times, status,
#                     values against the certified enclosures (results/scip_summary.csv)
#   scip_cmp <file>   a SCIP output file (on X or on T(X), default or tightened tolerances) against the certified
#                     enclosures, and its times against SCIP on X with default tolerances (results/enum_cpp_bench_scip.csv)
src <- readLines("scripts/check_enum_cpp.R"); cut <- grep('^if \\(stage == "verify"\\)', src)[1]
a0 <- commandArgs(TRUE); eval(parse(text = src[seq_len(cut - 1)])); a <- a0
stage <- if (length(a)) a[1] else "project"; cores <- if (length(a) >= 2) as.integer(a[2]) else 6L
source("R/exact_T.R")

families_AD <- function() {                       # the 140 instances of stage verify (a) of scripts/check_enum_cpp.R
  srg <- readLines("scripts/check_general_theorem.R"); i0 <- grep("^## ---- polynomials", srg); i1 <- grep("^## ---- run ----", srg) - 1
  ref <- new.env(); assign("TOL", 1e-9, ref); eval(parse(text = srg[i0:i1]), envir = ref)
  set.seed(20261213); n <- 40L; P <- list()
  for (i in seq_len(n)) P[[length(P) + 1]] <- list(id = sprintf("A_%d", i), set = "A", pr = ref$gen_A())
  for (i in seq_len(n %/% 2)) P[[length(P) + 1]] <- list(id = sprintf("B_%d", i), set = "B", pr = gen_os(i, 3, with_one = i %% 2 == 0))
  for (i in seq_len(n)) P[[length(P) + 1]] <- list(id = sprintf("C_%d", i), set = "C", pr = ref$gen_A(N = 2 + i %% 2, ncut = 3))
  for (i in seq_len(n)) P[[length(P) + 1]] <- list(id = sprintf("D_%d", i), set = "D", pr = ref$gen_D())
  P
}
corollary_examples <- function() list(
  list(id = "cor1b", set = "cor1", pr = list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c("1/2", "-2/5"), s1 = c("4/5", "-1/2"), d0 = c(1, 0), d1 = c(1, 0), N = 1L)),
  list(id = "cor1c", set = "cor1", pr = list(G = rbind(c("1", "-5/4"), c("-1", "2"), c("-1", "1/2"), c("1", "-4/5")), h = c("-1/4", "1", "0", "0"),
                                             s0 = c(0, 1, 0), s1 = c(0, 0, 1), d1 = c(-4, 3, 3), d0 = c(3, -4, -1), N = 2L)))

hull_keys <- function(g) {                         # exact description of T(X) from a result of gen_bounds_cpp
  k <- k_tpoints(g$ptr); if (!is.null(g$hull)) k <- if (g$route == "direct") k[g$hull$vert] else NULL
  k
}
compare_projection <- function(o) {
  p <- gen_bounds_cpp(o$pr, "projection", check = TRUE); d <- gen_bounds_cpp(o$pr, "direct", check = TRUE)
  if (p$status != d$status) return(data.frame(id = o$id, set = o$set, ok = FALSE, what = "status", dval = NA))
  if (p$status != "ok") return(data.frame(id = o$id, set = o$set, ok = TRUE, what = p$status, dval = 0))
  inpF <- enum_cpp_input(o$pr)$F
  tvX <- k_tvalues(p$ptr, inpF)                                    # fills the T-values of the vertices of X
  kp <- k_tpoints(p$ptr)[p$hull$vert]; kd <- k_tpoints(d$ptr)[d$hull$vert]
  fac <- function(inc, keys) if (ncol(inc)) sort(apply(inc, 2, function(col) paste(sort(keys[col]), collapse = ";"))) else character(0)
  ek <- function(E, k) if (nrow(E)) sort(apply(E, 1, function(e) paste(sort(k[e]), collapse = ";"))) else character(0)
  fk <- function(Fl, k) sort(vapply(Fl, function(f) paste(sort(k[f]), collapse = ";"), ""))
  ok <- c(dim = p$hull$dim == d$hull$dim, vertices = setequal(kp, kd) && length(kp) == length(kd),
          facets = identical(fac(p$hull$inc, kp), fac(d$hull$inc, kd)), edges = identical(ek(p$fg$edges, kp), ek(d$fg$edges, kd)),
          faces = identical(fk(p$fg$faces, kp), fk(d$fg$faces, kd)))
  data.frame(id = o$id, set = o$set, ok = all(ok), what = if (all(ok)) "" else paste(names(ok)[!ok], collapse = ","),
             dval = max(abs(c(p$lower - d$lower, p$upper - d$upper))), V_T = length(kd), lps = d$projection$lps, rounds = d$projection$rounds,
             npts = d$projection$npts)
}
qs <- function(x) as.character(x)

if (stage == "project") {
  L <- c(all_instances(), families_AD(), corollary_examples())
  R <- do.call(rbind, parallel::mclapply(L, compare_projection, mc.cores = cores, mc.preschedule = FALSE))
  for (s in unique(R$set)) { x <- R[R$set == s, ]
    cat(sprintf("%-7s %3d instances: T(X) identical (dimension, vertices, facets, edges, two-faces) in %d; max |direct - projection| of the extreme values %.1e; LPs median %s [max %s]; rounds max %s\n",
                s, nrow(x), sum(x$ok), max(x$dval), if ("lps" %in% names(x)) median(x$lps, na.rm = TRUE) else NA, if ("lps" %in% names(x)) max(x$lps, na.rm = TRUE) else NA,
                if ("rounds" %in% names(x)) max(x$rounds, na.rm = TRUE) else NA)) }
  bad <- R[!R$ok, ]; if (nrow(bad)) print(bad)
  cat(if (all(R$ok) && max(R$dval) <= 1e-12) "ALL CHECKS PASSED\n" else "SOME CHECK FAILED\n")
  cat(sprintf("%s, gmp %s, Rcpp %s, cddlib 0.94n (GMP rationals)\n", R.version.string, packageVersion("gmp"), packageVersion("Rcpp")))
} else if (stage == "lex") {
  L <- c(all_instances(), families_AD(), corollary_examples())
  one <- function(o) {
    p <- gen_bounds_cpp(o$pr, "projection"); if (p$status != "ok") return(data.frame(id = o$id, set = o$set, ok = TRUE, what = p$status))
    inp <- enum_cpp_input(o$pr)
    t0 <- proc.time()[["elapsed"]]; a <- k_project(inp$A, inp$F); t1 <- proc.time()[["elapsed"]]
    b <- k_project(inp$A, inp$F, lex = TRUE); t2 <- proc.time()[["elapsed"]]
    k_tcheck(b$ptr); hb <- k_hull(b$ptr); tvX <- k_tvalues(p$ptr, inp$F)
    kp <- sort(k_tpoints(p$ptr)[p$hull$vert]); kb <- sort(k_tpoints(b$ptr)[hb$vert]); allb <- sort(k_tpoints(b$ptr))
    r <- b$dim; nT <- length(kb); nF <- hb$nfacets
    ph1 <- 1 + (1 + 4) + sum(2 * (4 - 0:r)) + 4 * r
    data.frame(id = o$id, set = o$set, dim = r, nT = nT, nF = nF,
               same = identical(kp, kb), all_vertices = identical(allb, kb),
               q_point = b$q_point, q_verify = b$q_verify, q_skipped = b$q_skipped,
               q_ok = b$q_point == nT - r - 1 && b$q_verify == nF,
               lps_lex = b$lps, lps_phase1 = b$lps_phase1, lps_bound = ph1 + nF + (r + 1) * (nT - r - 1),
               lps_ok = b$lps_phase1 <= ph1 && b$lps <= ph1 + nF + (r + 1) * (nT - r - 1),
               lps_plain = a$lps, rounds_lex = b$rounds, rounds_plain = a$rounds, secs_plain = t1 - t0, secs_lex = t2 - t1,
               ok = TRUE, what = "")
  }
  R <- do.call(rbind, parallel::mclapply(L, one, mc.cores = cores, mc.preschedule = FALSE))
  R$ok <- with(R, ifelse(is.na(same), TRUE, same & all_vertices & q_ok & lps_ok))
  write.csv(R, "results/project_lex.csv", row.names = FALSE)
  for (s in unique(R$set)) { x <- R[R$set == s & !is.na(R$same), ]
    cat(sprintf("%-7s %3d: identical T(X) %d, only vertices %d, queries = (n_T-r-1) + n_F in %d, LPs within bound %d; n_T max %d, n_F max %d; LPs lex median %s [max %s], plain median %s [max %s]; time lex/plain median %.2f\n",
                s, nrow(x), sum(x$same), sum(x$all_vertices), sum(x$q_ok), sum(x$lps_ok), max(x$nT), max(x$nF),
                median(x$lps_lex), max(x$lps_lex), median(x$lps_plain), max(x$lps_plain), median(x$secs_lex / pmax(x$secs_plain, 1e-4)))) }
  bad <- R[!R$ok, ]; if (nrow(bad)) print(bad)
  cat(if (all(R$ok)) "ALL CHECKS PASSED\n" else "SOME CHECK FAILED\n")
} else if (stage == "hrep") {
  L <- all_instances()
  num <- function(z) { z <- as.character(z); vapply(strsplit(z, "/"), function(u) if (length(u) == 2) as.numeric(u[1]) / as.numeric(u[2]) else as.numeric(u), 0) }
  js <- character(0); info <- list()
  for (o in L) {
    inp <- enum_cpp_input(o$pr); pj <- k_project(inp$A, inp$F, lex = TRUE); if (pj$status != "ok") next
    k_tcheck(pj$ptr); H <- k_hrep(pj$ptr)
    rows <- do.call(rbind, strsplit(H$rows, "|", fixed = TRUE))          # b + a . t >= 0, i.e. -a . t <= b
    G <- -matrix(num(rows[, 2:5]), ncol = 4); h <- num(rows[, 1])
    if (any(H$eq)) { G <- rbind(G, -G[H$eq, , drop = FALSE]); h <- c(h, -h[H$eq]) }
    P <- do.call(rbind, lapply(strsplit(k_tpoints(pj$ptr), "|", fixed = TRUE), num))
    lb <- apply(P, 2, min); ub <- apply(P, 2, max)
    B <- rbind(diag(4), -diag(4)); G <- rbind(G, B); h <- c(h, ub, -lb)          # bounds (valid, redundant)
    cf <- function(k) { v <- numeric(5); v[k + 1] <- 1; v }
    pb <- list(id = o$id, G = lapply(seq_len(nrow(G)), function(i) G[i, ]), h = h, s0 = cf(1), s1 = cf(2), d0 = cf(3), d1 = cf(4),
               lb = lb, ub = ub, kappa = 1)
    j17 <- function(v) paste0("[", paste(sprintf("%.17g", v), collapse = ","), "]")
    js <- c(js, sprintf('{"id":"%s","G":[%s],"h":%s,"s0":%s,"s1":%s,"d0":%s,"d1":%s,"lb":%s,"ub":%s,"kappa":1}', pb$id,
                        paste(vapply(pb$G, j17, ""), collapse = ","), j17(pb$h), j17(pb$s0), j17(pb$s1), j17(pb$d0), j17(pb$d1), j17(pb$lb), j17(pb$ub))); info[[length(info) + 1]] <- data.frame(id = o$id, nT = pj$npts, rows = nrow(G))
  }
  writeLines(paste0('{"problems":[\n', paste(js, collapse = ",\n"), "\n]}"), "results/enum_cpp_bench_T.json")
  I <- do.call(rbind, info); cat(sprintf("%d problems written to results/enum_cpp_bench_T.json; rows median %d, max %d\n", nrow(I), median(I$rows), max(I$rows)))
} else if (stage == "certify") {
  L <- c(all_instances(), families_AD(), corollary_examples())
  I <- read.csv("results/benchmark/instances.csv", stringsAsFactors = FALSE); v4 <- function(x, p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
  one <- function(o) {
    cb <- tryCatch(certified_bounds(o$pr), error = function(e) list(status = paste("error:", conditionMessage(e))))
    if (cb$status != "ok") return(data.frame(id = o$id, set = o$set, status = cb$status))
    fl <- gen_bounds_cpp(o$pr, "direct")
    row <- data.frame(id = o$id, set = o$set, status = "ok", lower_lo = qs(cb$lower_enclosure[1]), lower_hi = qs(cb$lower_enclosure[2]),
                      upper_lo = qs(cb$upper_enclosure[1]), upper_hi = qs(cb$upper_enclosure[2]), lower = cb$lower, upper = cb$upper,
                      width = max(cb$lower_width, cb$upper_width), lower_type = paste(cb$lower_type, collapse = "/"), upper_type = paste(cb$upper_type, collapse = "/"),
                      d_float = max(abs(c(cb$lower - fl$lower, cb$upper - fl$upper))), V_T = cb$sizes[["vertices"]], faces2 = cb$sizes[["faces2"]],
                      faces_S = cb$counts[["faces_S_injective"]], faces_L0 = cb$counts[["faces_L_zero"]], cand = cb$counts[["candidates"]],
                      secs_projection = cb$secs[["projection"]], secs_candidates = cb$secs[["candidates"]], secs = cb$secs[["total"]], exq = NA)
    if (o$set == "marker") {                                       # certified enclosures of R/exact_q.R on F
      x <- I[I$key == sub("^marker_", "", o$id), ]
      ex <- exact_bounds(v4(x, "n"), v4(x, "r"), v4(x, "plo"), v4(x, "phi"), x$LY, x$LA, x$pairs, x$e)
      rd <- o$pr$rd; if (is.null(rd)) rd <- ex$rd
      rdq <- Qn(rd)
      lo_ok <- ex$lower_enclosure[1] - rdq <= cb$lower_enclosure[2] && cb$lower_enclosure[1] <= ex$lower_enclosure[2] - rdq
      up_ok <- ex$upper_enclosure[1] - rdq <= cb$upper_enclosure[2] && cb$upper_enclosure[1] <= ex$upper_enclosure[2] - rdq
      row$exq <- isTRUE(lo_ok) && isTRUE(up_ok)
    }
    row
  }
  R <- do.call(rbind, lapply(parallel::mclapply(L, one, mc.cores = cores, mc.preschedule = FALSE), function(r) { for (nm in setdiff(c("lower_lo", "lower_hi", "upper_lo", "upper_hi", "lower", "upper", "width", "lower_type", "upper_type", "d_float", "V_T", "faces2", "faces_S", "faces_L0", "cand", "secs_projection", "secs_candidates", "secs", "exq"), names(r))) r[[nm]] <- NA; r }))
  write.csv(R, "results/certified_T.csv", row.names = FALSE)
  for (s in unique(R$set)) { x <- R[R$set == s, ]; ok <- x$status == "ok"
    cat(sprintf("%-7s %3d instances (%s): max width %.1e; max |certified - floating| %.1e; enclosures intersect those of exact_q in %s; types %s; time median %.2f s [max %.1f], of which projection median %.3f s\n",
                s, nrow(x), paste(names(table(x$status)), table(x$status), collapse = ", "), max(x$width[ok]), max(x$d_float[ok]),
                if (all(is.na(x$exq))) "n/a" else sprintf("%d of %d", sum(x$exq, na.rm = TRUE), sum(!is.na(x$exq))),
                paste(names(table(c(x$lower_type[ok], x$upper_type[ok]))), table(c(x$lower_type[ok], x$upper_type[ok])), collapse = ", "),
                median(x$secs[ok]), max(x$secs[ok]), median(x$secs_projection[ok]))) }
  ok <- R$status == "ok"
  good <- all(ok) && max(R$d_float[ok]) <= 1e-12 && all(R$exq[!is.na(R$exq)])
  cr <- R[R$set == "cor1", ]; cat(sprintf("Corollary 1(b): max %.12f (%s); 1(c): max %.12f (%s)\n", cr$upper[1], cr$upper_type[1], cr$upper[2], cr$upper_type[2]))
  cat(if (good) "ALL CHECKS PASSED\n" else "SOME CHECK FAILED\n")
  cat(sprintf("%s, gmp %s, Rcpp %s, cddlib 0.94n (GMP rationals)\n", R.version.string, packageVersion("gmp"), packageVersion("Rcpp")))
} else if (stage == "scip") {
  C <- read.csv("results/certified_T.csv", stringsAsFactors = FALSE); S <- read.csv("results/enum_cpp_bench_scip_diag.csv", stringsAsFactors = FALSE)
  M <- merge(C[C$status == "ok", ], S, by = "id")
  q <- function(v) do.call(c, lapply(v, q_parse))
  out <- list()
  for (e in c("lower", "upper")) {
    lo <- q(M[[paste0(e, "_lo")]]); hi <- q(M[[paste0(e, "_hi")]]); sg <- if (e == "upper") 1 else -1
    pv <- M[[paste0(e, "_primal")]]; fx <- M[[paste0(e, "_fx")]]; vi <- M[[paste0(e, "_viol")]]
    # outward excess of a double value v beyond the certified end point (positive: outside the exact interval)
    excess <- function(v) vapply(seq_along(v), function(k) { if (is.na(v[k])) return(NA_real_); x <- q_parse(sprintf("%.17g", v[k]))
      as.double(if (sg > 0) x - hi[k] else lo[k] - x) }, 0)
    ex_p <- excess(pv); ex_f <- excess(fx)
    out[[e]] <- data.frame(id = M$id, set = M$set, end = e, status = M[[paste0(e, "_status")]], excess_primal = ex_p, excess_fx = ex_f, aux = sg * (pv - fx), viol = vi)
  }
  D <- do.call(rbind, out); write.csv(D, "results/scip_vs_certified.csv", row.names = FALSE)
  cat(sprintf("%d end points of %d instances; SCIP status: %s\n", nrow(D), nrow(M), paste(names(table(D$status)), table(D$status), collapse = ", ")))
  for (s in unique(D$set)) { x <- D[D$set == s, ]
    cat(sprintf("%-7s %3d end points | primal value beyond the certified end point: %d, by [%.1e, %.1e]; inside: %d | f(x) at SCIP's point beyond: %d, by up to %.1e | max row violation at SCIP's point [%.1e, %.1e] | |primal - f(x)| max %.1e\n",
                s, nrow(x), sum(x$excess_primal > 0, na.rm = TRUE), min(x$excess_primal, na.rm = TRUE), max(x$excess_primal, na.rm = TRUE), sum(x$excess_primal < 0, na.rm = TRUE),
                sum(x$excess_fx > 0, na.rm = TRUE), max(x$excess_fx, na.rm = TRUE), min(x$viol, na.rm = TRUE), max(x$viol, na.rm = TRUE), max(abs(x$aux), na.rm = TRUE))) }
  # f(x) is evaluated exactly at the double point x and then rounded; excesses below 1e-12 are taken as rounding
  b <- D[!is.na(D$excess_fx) & D$excess_fx > 1e-12, ]
  cat(sprintf("end points at which f(x) at SCIP's point lies beyond the certified end point by more than 1e-12: %d (by up to %.1e); with a positive row violation (x not in X): %d, violations in [%.1e, %.1e]\n",
              nrow(b), max(b$excess_fx), sum(b$viol > 0), min(b$viol), max(b$viol)))
  sh <- pmax(0, D$excess_fx) / D$excess_primal
  cat(sprintf("share of the outward excess carried by f(x), over all end points: median %.2g, 90%% quantile %.2g; the rest is the error of the auxiliary variables, primal - f(x), up to %.1e\n",
              median(sh), quantile(sh, 0.9), max(abs(D$aux))))
  cat(sprintf("largest row violation at SCIP's points %.1e (end points with violation > 1e-9: %d)\n", max(D$viol), sum(D$viol > 1e-9)))
} else if (stage == "bits") {
  # time of the certified implementation against the requested width 2^-p of the enclosures, p in {20, 40, 64, 128,
  # 256}, on the 389 instances of Table 3, one process, instances and precisions in sequence. Checks: every enclosure
  # has width <= 2^-p, and the enclosures of one end point intersect across p (they enclose the same number).
  L <- all_instances(); P <- c(20, 40, 64, 128, 256); out <- list(); bad <- 0L
  for (o in L) { enc <- list()
    for (p in P) { cb <- certified_bounds(o$pr, bits = p)
      w <- max(cb$lower_width, cb$upper_width); if (w > as.bigq(1, as.bigz(2)^p)) bad <- bad + 1L
      enc[[as.character(p)]] <- list(lo = cb$lower_enclosure, up = cb$upper_enclosure)
      out[[length(out) + 1]] <- data.frame(id = o$id, set = o$set, bits = p, secs_projection = cb$secs[["projection"]],
                                           secs_candidates = cb$secs[["candidates"]], secs = cb$secs[["total"]], width = as.double(w),
                                           lower_type = paste(cb$lower_type, collapse = "/"), upper_type = paste(cb$upper_type, collapse = "/")) }
    lo_l <- max(do.call(c, lapply(enc, function(e) e$lo[1]))); lo_h <- min(do.call(c, lapply(enc, function(e) e$lo[2])))
    up_l <- max(do.call(c, lapply(enc, function(e) e$up[1]))); up_h <- min(do.call(c, lapply(enc, function(e) e$up[2])))
    if (lo_l > lo_h || up_l > up_h) bad <- bad + 1L }
  D <- do.call(rbind, out); write.csv(D, "results/certified_bits.csv", row.names = FALSE)
  grp <- ifelse(D$set == "os", sub("_.*", "", D$id), D$set)
  for (g in c("marker", "os4", "os6", "os8", "os10", "fp8", "fp12")) { x <- D[grp == g, ]
    cat(sprintf("%-6s %3d | median time (s) by p = %s: %s | candidates: %s\n", g, length(unique(x$id)), paste(P, collapse = "/"),
                paste(sprintf("%.3g", tapply(x$secs, x$bits, median)), collapse = " "), paste(sprintf("%.3g", tapply(x$secs_candidates, x$bits, median)), collapse = " "))) }
  r <- tapply(D$secs, list(D$id, D$bits), sum); cat(sprintf("ratio of times p = 256 / p = 20: median %.2f, range [%.2f, %.2f]; p = 128 / p = 64: median %.2f\n",
    median(r[, "256"] / r[, "20"]), min(r[, "256"] / r[, "20"]), max(r[, "256"] / r[, "20"]), median(r[, "128"] / r[, "64"])))
  cat(if (bad == 0L) "ALL CHECKS PASSED\n" else sprintf("%d CHECKS FAILED\n", bad))
} else if (stage == "desc") {
  # the exact description returned for the candidates that attain the end points (Corollary 1(b), (c))
  for (o in corollary_examples()) { cb <- certified_bounds(o$pr)
    cat(sprintf("%s\n  upper: [%s, %s] (%s)\n    %s\n  lower: [%.12f] (%s)\n    %s\n", o$id, format(as.double(cb$upper_enclosure[1]), digits = 13),
                format(as.double(cb$upper_enclosure[2]), digits = 13), paste(cb$upper_type, collapse = "/"), paste(cb$upper_desc, collapse = " | "),
                as.double(cb$lower), paste(cb$lower_type, collapse = "/"), paste(cb$lower_desc, collapse = " | "))) }
} else if (stage == "scip_cmp") {
  # a0[2]: a SCIP output file of scripts/scip_general.py (on X or on T(X), any tolerance); compared with the certified
  # enclosures (values) and with results/enum_cpp_bench_scip.csv (SCIP on X, default tolerances; times)
  f <- a0[2]; C <- read.csv("results/certified_T.csv", stringsAsFactors = FALSE); S <- read.csv(f, stringsAsFactors = FALSE)
  B <- read.csv("results/enum_cpp_bench_scip.csv", stringsAsFactors = FALSE); B$base <- B$lower_wall + B$upper_wall
  M <- merge(merge(C[C$status == "ok", c("id", "set", "lower_lo", "lower_hi", "upper_lo", "upper_hi")], S, by = "id"), B[, c("id", "base")], by = "id")
  M$secs <- M$lower_wall + M$upper_wall
  ex <- list()
  for (e in c("lower", "upper")) { sg <- if (e == "upper") 1 else -1; v <- M[[paste0(e, "_primal")]]; d <- M[[paste0(e, "_dual")]]
    st <- M[[paste0(e, "_status")]]; v <- ifelse(st == "optimal", v, d)       # dual bound where the run stopped early
    ex[[e]] <- vapply(seq_along(v), function(k) { if (is.na(v[k])) return(NA_real_); x <- q_parse(sprintf("%.17g", v[k]))
      as.double(if (sg > 0) x - q_parse(M$upper_hi[k]) else q_parse(M$lower_lo[k]) - x) }, 0) }
  E <- c(ex$lower, ex$upper); st <- c(M$lower_status, M$upper_status); set <- rep(M$set, 2)
  cat(sprintf("%s: %d instances, %d end points; status: %s\n", f, nrow(M), length(E), paste(names(table(st)), table(st), collapse = ", ")))
  for (s in c(unique(M$set), "all")) { k <- if (s == "all") rep(TRUE, length(E)) else set == s; m <- if (s == "all") rep(TRUE, nrow(M)) else M$set == s
    cat(sprintf("%-7s %3d | outside %d by [%.1e, %.1e]; inside %d by up to %.1e; NA %d | time median %.3g s (SCIP on X, default: %.3g s); ratio median %.2f, range [%.2f, %.2f]\n",
                s, sum(m), sum(E[k] > 0, na.rm = TRUE), min(E[k][E[k] > 0], na.rm = TRUE), max(E[k], na.rm = TRUE), sum(E[k] <= 0, na.rm = TRUE),
                if (any(E[k] <= 0, na.rm = TRUE)) -min(E[k], na.rm = TRUE) else 0, sum(is.na(E[k])),
                median(M$secs[m]), median(M$base[m]), median(M$secs[m] / M$base[m]), min(M$secs[m] / M$base[m]), max(M$secs[m] / M$base[m]))) }
} else if (stage == "scip_summary") {
  # SCIP on X and on T(X), default and tightened (1e-9) tolerances, against the certified enclosures; one row per
  # configuration and group of Table 3. Time: both end points, per instance (median over the instances); a run that
  # stopped (time limit or error) counts with its time. Values: optimal runs only; outward excess beyond the certified
  # end point (positive: outside the exact interval).
  C <- read.csv("results/certified_T.csv", stringsAsFactors = FALSE); C <- C[C$status == "ok", c("id", "set", "lower_lo", "upper_hi")]
  grp <- function(id, set) ifelse(set == "marker", "marker", ifelse(set == "os", sub("_.*", "", id), set))
  cfg <- c(X_default = "results/enum_cpp_bench_scip.csv", T_default = "results/enum_cpp_bench_T_scip.csv",
           X_tight = "results/enum_cpp_bench_scip_tight_rep2.csv", T_tight = "results/enum_cpp_bench_T_scip_tight.csv")
  out <- list()
  for (cn in names(cfg)) { S <- read.csv(cfg[[cn]], stringsAsFactors = FALSE); M <- merge(C, S, by = "id"); stopifnot(nrow(M) == 389)
    M$secs <- M$lower_wall + M$upper_wall
    ex <- function(e) { sg <- if (e == "upper") 1 else -1; v <- M[[paste0(e, "_primal")]]; ok <- M[[paste0(e, "_status")]] == "optimal"
      vapply(seq_len(nrow(M)), function(k) { if (!ok[k]) return(NA_real_); x <- q_parse(sprintf("%.17g", v[k]))
        as.double(if (sg > 0) x - q_parse(M$upper_hi[k]) else q_parse(M$lower_lo[k]) - x) }, 0) }
    M$ex_l <- ex("lower"); M$ex_u <- ex("upper"); M$g <- grp(M$id, M$set)
    for (g in c("marker", "os4", "os6", "os8", "os10", "fp8", "fp12", "all")) { x <- if (g == "all") M else M[M$g == g, ]
      E <- c(x$ex_l, x$ex_u); st <- c(x$lower_status, x$upper_status)
      out[[length(out) + 1]] <- data.frame(config = cn, group = g, inst = nrow(x), time_median = median(x$secs), time_max = max(x$secs),
        timelimit = sum(st == "timelimit"), error = sum(grepl("^error", st)), optimal = sum(st == "optimal"),
        outside = sum(E > 0, na.rm = TRUE), inside = sum(E <= 0, na.rm = TRUE), max_out = max(c(0, E), na.rm = TRUE),
        max_in = max(c(0, -E), na.rm = TRUE), nodes_median = median(x$lower_nodes + x$upper_nodes)) } }
  D <- do.call(rbind, out); write.csv(D, "results/scip_summary.csv", row.names = FALSE)
  for (i in seq_len(nrow(D))) with(D[i, ], cat(sprintf("%-9s %-6s %3d | time median %8.3g max %7.1f | optimal %3d, time limit %2d, error %2d | outside %3d (max %.1e), inside %2d (max %.1e) | nodes median %.0f\n",
    config, group, inst, time_median, time_max, optimal, timelimit, error, outside, max_out, inside, max_in, nodes_median)))
} else stop("unknown stage")
