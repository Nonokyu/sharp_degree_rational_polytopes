# check_enum_cpp.R
# Verification and timing of the compiled enumeration R/enum_general_cpp.R + cpp/enum_kernels.cpp against the
# R reference R/enum_general.R, and export of the problems for SCIP.
#
# Stages (Rscript scripts/check_enum_cpp.R <stage> [args]):
#   verify [cores]  (a) 140 instances of the families A, B, C, D of scripts/check_enum_general.R (stage small);
#                   (b) the 276 frozen marker-model instances, also against the certified end points;
#                   (c) the instances of Corollary 1(b), (c);
#                   (d) the 100 instances of the model with false positives with N = 8.
#                   In (a)-(d) the exact objects are compared one by one with the R reference: vertices (exact
#                   coordinates), vertex-by-row incidence, dimension, edges, two-dimensional faces (as cycles), the
#                   T-values, the singular vertices, and, for the projection route, the vertices, the facets (as sets
#                   of vertices), the edges and the two-dimensional faces of T(X). The extreme values of both routes
#                   are compared with those of the R reference.
#                   (e) the instances with N = 12 and the 26 instances of the scale study: sizes and extreme values
#                   against the stored results of the R reference (results/enum_general_fp.csv,
#                   results/enum_general_scale.csv), which took up to 31 minutes per instance.
#                   Face tracing is run with check = TRUE throughout (comparison with the scan over all vertices).
#   export          writes results/enum_cpp_bench.json for scripts/scip_general.py: the 270 nonempty marker-model
#                   instances (N = 4), the 102 nonempty instances of the model with false positives (N = 8, 12), and
#                   the 17 instances of the one-sided model of the scale study (N = 4, 6, 8, 10); kappa = 1 (outcomes
#                   in [0, 1]).
#   bench [reps]    times of the compiled enumeration on the same 389 instances, sequentially on one core: the
#                   three routes (faces of X; faces of T(X) from the vertices of X; faces of T(X) from linear programs
#                   over X, "direct"), each run reps times (default 3) if the first run takes less than 2 s; the
#                   median is reported. In addition, one run of the certified implementation (R/exact_T.R) per
#                   instance (column c_secs). Conversion of the input to character rationals is not timed (neither is the
#                   construction of the SCIP model). Output results/enum_cpp_bench.csv.
#   bench_eval      merges results/enum_cpp_bench.csv with the SCIP output results/enum_cpp_bench_scip.csv and with
#                   the times of the R reference, and prints the comparison.
src <- readLines("scripts/check_enum_general.R"); cut <- grep('^if \\(stage == "small"\\)', src)[1]
a0 <- commandArgs(TRUE); a <- character(0); eval(parse(text = src[seq_len(cut - 1)]))      # sources, generators, json helpers
a <- a0; stage <- if (length(a)) a[1] else "verify"; argn <- function(k, default) if (length(a) >= k) as.integer(a[k]) else default
source("R/enum_general_cpp.R"); enum_cpp_load(); source("R/exact_T.R")

# ---- comparison of the exact objects -------------------------------------------------------------------------------
canon_cycle <- function(v) { k <- which.min(v); n <- length(v); v <- v[c(k:n, seq_len(k - 1))]; if (n > 2 && v[n] < v[2]) v <- c(v[1], rev(v[-1])); paste(v, collapse = ",") }
set_eq <- function(x, y) length(x) == length(y) && !anyDuplicated(x) && !anyDuplicated(y) && setequal(x, y)
# returns a named logical vector of checks and the two results
compare_one <- function(pr) {
  inp <- enum_cpp_input(pr); ck <- c()
  vr <- poly_vrep(pr$G, pr$h); vc <- k_vrep(inp$A); ck["status"] <- vr$status == vc$status
  if (vr$status != "ok" || vc$status != "ok") return(list(ck = ck, status = vr$status))
  keyR <- do.call(paste, c(lapply(vr$V, as.character), sep = "|")); keyC <- k_vertex_keys(vc$ptr)
  ck["vertices"] <- set_eq(keyR, keyC); if (!ck[["vertices"]]) return(list(ck = ck, status = "ok"))
  pm <- match(keyR, keyC)                                                 # R index -> C++ index
  ck["incidence"] <- identical(unname(vr$inc), unname(vc$inc[pm, , drop = FALSE]))
  nv <- length(keyR); N <- length(vr$V)
  aff_q <- function(cf) { cf <- Qn(cf); v <- rep(cf[1], nv); for (k in seq_len(N)) if (cf[k + 1] != 0) v <- v + cf[k + 1] * vr$V[[k]]; v }
  TV <- list(aff_q(pr$s0), aff_q(pr$s1), aff_q(pr$d0), aff_q(pr$d1)); s0 <- TV[[1]]; s1 <- TV[[2]]
  one <- as.logical(s0 == 1 & s1 == 1); zero <- as.logical(s0 == 0 & s1 == 0); singR <- ifelse(one, 1L, ifelse(zero, -1L, 0L))
  TdR <- qcols_double(c(TV, list(1 - s0, 1 - s1, s0 - s1))); tc <- k_tvalues(vc$ptr, inp$F)
  ck["sing"] <- identical(singR, tc$sing[pm]); TdC <- tc$Td[pm, , drop = FALSE]
  ck["tvalues"] <- all(abs(TdR - TdC) <= 4 * .Machine$double.eps * abs(TdR))      # two conversions of the same rational
  if (all(one) || all(zero)) { g <- gen_bounds_cpp(pr, "faces"); ck["degenerate"] <- g$status == "degenerate_only"; return(list(ck = ck, status = "degenerate_only")) }
  dR <- poly_dim(vr); ck["dim"] <- dR == k_dim(vc$ptr, vc$inc)
  fR <- face_graph(vr$inc, dR); fC <- k_face_graph(vc$inc, dR, TRUE); ck["trace"] <- fC$check_bad == 0
  eR <- if (nrow(fR$edges)) apply(matrix(pm[fR$edges], ncol = 2), 1, function(e) paste(sort(e), collapse = ",")) else character(0)
  eC <- if (nrow(fC$edges)) apply(fC$edges, 1, function(e) paste(sort(e), collapse = ",")) else character(0)
  ck["edges"] <- set_eq(eR, eC)
  ck["faces"] <- set_eq(vapply(fR$faces, function(f) canon_cycle(pm[f]), ""), vapply(fC$faces, canon_cycle, ""))
  # T(X): compared through the exact T-values of the vertices (a point of T(X) can be the image of several vertices)
  tkey <- do.call(paste, c(lapply(TV, as.character), sep = "|")); tkeyC <- character(nv); tkeyC[pm] <- tkey
  hR <- poly_hrep_hull(TV); hC <- k_hull(vc$ptr); hD <- k_hull(vc$ptr, 0L)
  ck["hull_dim"] <- hR$dim == hC$dim && hR$dim == hD$dim; ck["hull_vertices"] <- set_eq(tkey[hR$vert], tkeyC[hC$vert]) && set_eq(tkey[hR$vert], tkeyC[hD$vert])
  facets <- function(inc, keys) if (ncol(inc)) sort(apply(inc, 2, function(col) paste(sort(keys[col]), collapse = ";"))) else character(0)
  ck["hull_facets"] <- identical(facets(hR$inc, tkey[hR$vert]), facets(hC$inc, tkeyC[hC$vert])) && identical(facets(hR$inc, tkey[hR$vert]), facets(hD$inc, tkeyC[hD$vert]))
  gR <- face_graph(hR$inc, hR$dim); gC <- k_face_graph(hC$inc, hC$dim, TRUE); kR <- tkey[hR$vert]; kC <- tkeyC[hC$vert]; ck["hull_trace"] <- gC$check_bad == 0
  ek <- function(E, k) if (nrow(E)) apply(E, 1, function(e) paste(sort(k[e]), collapse = ";")) else character(0)
  ck["hull_edges"] <- set_eq(ek(gR$edges, kR), ek(gC$edges, kC))
  fk <- function(Fl, k) vapply(Fl, function(f) paste(sort(k[f]), collapse = ";"), "")
  ck["hull_faces"] <- set_eq(fk(gR$faces, kR), fk(gC$faces, kC))
  out <- list(ck = ck, status = "ok")
  for (rt in c("faces", "projection")) { x <- gen_bounds(pr, rt); y <- gen_bounds_cpp(pr, rt, check = TRUE)
    sc <- max(1, abs(x$lower), abs(x$upper)); out[[rt]] <- c(dl = (y$lower - x$lower) / sc, du = (y$upper - x$upper) / sc, lower = y$lower, upper = y$upper,
      type = as.numeric(x$lower_type == y$lower_type) + as.numeric(x$upper_type == y$upper_type), cand_R = x$counts[["candidates"]], cand_C = y$counts[["candidates"]]) }
  out
}
report <- function(tag, L) {
  ok <- Filter(function(o) o$status == "ok", L); cks <- do.call(rbind, lapply(ok, function(o) o$ck)); st <- table(vapply(L, `[[`, "", "status"))
  d <- unlist(lapply(ok, function(o) c(o$faces[c("dl", "du")], o$projection[c("dl", "du")])))
  ty <- sum(vapply(ok, function(o) o$faces[["type"]] + o$projection[["type"]], 0))
  agree_status <- all(vapply(L, function(o) isTRUE(o$ck[["status"]]) && (o$status != "degenerate_only" || isTRUE(o$ck[["degenerate"]])), TRUE))
  cat(sprintf("%s: %d instances (%s); status agrees: %s; exact objects identical in %d of %d (failed checks: %s); max |C++ - R| of the extreme values, relative to max(1, |value|): %.1e; type of the optimum agrees at %d of %d end points\n",
      tag, length(L), paste(names(st), st, collapse = ", "), agree_status, sum(rowSums(!cks) == 0), nrow(cks),
      if (all(cks)) "none" else paste(colnames(cks)[colSums(!cks) > 0], collapse = ", "), max(abs(d)), ty, 4 * length(ok)))
  invisible(all(cks) && agree_status && max(abs(d)) <= 1e-12)
}
all_instances <- function() {                                           # the 389 nonempty instances of the timing comparison
  I <- read.csv("results/benchmark/instances.csv", stringsAsFactors = FALSE); v4 <- function(x, p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
  L <- list()
  for (k in seq_len(nrow(I))) { x <- I[k, ]; pr <- marker_problem(v4(x, "n"), v4(x, "r"), v4(x, "plo"), v4(x, "phi"), x$LY, x$LA, x$pairs, x$e)
    if (!is.null(pr)) L[[length(L) + 1]] <- list(id = paste0("marker_", x$key), set = "marker", pr = pr) }
  for (f in c("tight", "pos", "spec", "both")) for (i in 1:25) { g <- gen_fp(i, 2, f); L[[length(L) + 1]] <- list(id = sprintf("fp2_%s_%d", f, i), set = "fp8", pr = fp_problem(g$P, g$yv, g$alo, g$ahi, g$blo, g$bhi, g$e)) }
  for (f in c("tight", "both")) for (i in 1:4) { g <- gen_fp(i, 3, f); L[[length(L) + 1]] <- list(id = sprintf("fp3_%s_%d", f, i), set = "fp12", pr = fp_problem(g$P, g$yv, g$alo, g$ahi, g$blo, g$bhi, g$e)) }
  for (K in 2:5) for (i in seq_len(if (K == 5) 2 else 5)) L[[length(L) + 1]] <- list(id = sprintf("os%d_%d", K, i), set = paste0("os", 2 * K), pr = gen_os(i, K))
  Filter(function(o) k_vrep(enum_cpp_input(o$pr)$A)$status == "ok", L)       # the empty polytopes are left out
}

if (stage == "verify") {
  cores <- argn(2, 6L); good <- TRUE
  srg <- readLines("scripts/check_general_theorem.R"); i0 <- grep("^## ---- polynomials", srg); i1 <- grep("^## ---- run ----", srg) - 1
  TOL <- 1e-9; ref <- new.env(); assign("TOL", TOL, ref); eval(parse(text = srg[i0:i1]), envir = ref)
  set.seed(20261213); n <- 40L; P <- list()                           # the instances of stage small, in the same order
  for (i in seq_len(n)) P[[length(P) + 1]] <- ref$gen_A()
  for (i in seq_len(n %/% 2)) P[[length(P) + 1]] <- gen_os(i, 3, with_one = i %% 2 == 0)
  for (i in seq_len(n)) P[[length(P) + 1]] <- ref$gen_A(N = 2 + i %% 2, ncut = 3)
  for (i in seq_len(n)) P[[length(P) + 1]] <- ref$gen_D()
  good <- report("(a) families A, B, C, D", parallel::mclapply(P, compare_one, mc.cores = cores)) && good
  I <- read.csv("results/benchmark/instances.csv", stringsAsFactors = FALSE); E <- read.csv("results/benchmark/exq_L.csv"); v4 <- function(x, p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
  Lm <- parallel::mclapply(seq_len(nrow(I)), function(k) { x <- I[k, ]; pr <- marker_problem(v4(x, "n"), v4(x, "r"), v4(x, "plo"), v4(x, "phi"), x$LY, x$LA, x$pairs, x$e)
    if (is.null(pr)) return(list(status = "empty_rows", key = x$key)); o <- compare_one(pr); o$key <- x$key; o$rd <- as.double(pr$rd); o }, mc.cores = cores)
  Lm2 <- Filter(function(o) o$status != "empty_rows", Lm); good <- report("(b) marker model", Lm2) && good
  dc <- unlist(lapply(Filter(function(o) o$status == "ok", Lm2), function(o) { e <- E[E$key == o$key, ]; c(o$faces[["lower"]] + o$rd - e$lower, o$faces[["upper"]] + o$rd - e$upper, o$projection[["lower"]] + o$rd - e$lower, o$projection[["upper"]] + o$rd - e$upper) }))
  cat(sprintf("    against the certified end points: max |C++ - certified| %.1e over %d comparisons\n", max(abs(dc)), length(dc))); good <- good && max(abs(dc)) <= 1e-12
  pe <- list(G = rbind("1", "-1"), h = c("1", "0"), s0 = c("1/2", "-2/5"), s1 = c("4/5", "-1/2"), d0 = c(1, 0), d1 = c(1, 0), N = 1L)
  pf <- list(G = rbind(c("1", "-5/4"), c("-1", "2"), c("-1", "1/2"), c("1", "-4/5")), h = c("-1/4", "1", "0", "0"), s0 = c(0, 1, 0), s1 = c(0, 0, 1), d1 = c(-4, 3, 3), d0 = c(3, -4, -1), N = 2L)
  good <- report("(c) Corollary 1(b), (c)", list(compare_one(pe), compare_one(pf))) && good
  xe <- gen_bounds_cpp(pe, "faces"); xf <- gen_bounds_cpp(pf, "projection")
  cat(sprintf("    (b) maximum %.9f at type %s (expected -2.197302101, edge); (c) maximum %.12f at type %s (expected 0.173956649555, face)\n", xe$upper, xe$upper_type, xf$upper, xf$upper_type))
  tk <- do.call(c, lapply(c("tight", "pos", "spec", "both"), function(f) lapply(1:25, function(i) list(f, i))))
  good <- report("(d) false positives, N = 8", parallel::mclapply(tk, function(t) { g <- gen_fp(t[[2]], 2, t[[1]]); compare_one(fp_problem(g$P, g$yv, g$alo, g$ahi, g$blo, g$bhi, g$e)) }, mc.cores = cores, mc.preschedule = FALSE)) && good
  Fp <- read.csv("results/enum_general_fp.csv"); Sc <- read.csv("results/enum_general_scale.csv"); Fp <- Fp[Fp$N == 12, ]
  big <- c(lapply(seq_len(nrow(Fp)), function(k) { p <- strsplit(Fp$id[k], "_")[[1]]; list(row = Fp[k, ], K = 3L, fam = p[2], i = as.integer(p[3]), model = "fp") }),
           lapply(seq_len(nrow(Sc)), function(k) { p <- strsplit(Sc$id[k], "_")[[1]]; if (grepl("^os", p[1])) list(row = Sc[k, ], K = as.integer(sub("os", "", p[1])), i = as.integer(p[2]), model = "os")
             else list(row = Sc[k, ], K = as.integer(sub("fp", "", p[1])), fam = p[2], i = as.integer(p[3]), model = "fp") }))
  Rb <- do.call(rbind, parallel::mclapply(big, function(b) { pr <- if (b$model == "os") gen_os(b$i, b$K) else { g <- gen_fp(b$i, b$K, b$fam); fp_problem(g$P, g$yv, g$alo, g$ahi, g$blo, g$bhi, g$e) }
    r <- b$row; x <- gen_bounds_cpp(pr, "faces", check = TRUE); y <- gen_bounds_cpp(pr, "projection", check = TRUE)
    data.frame(id = r$id, sizes = all(c(x$sizes[c("vertices", "edges", "faces2", "dim")], y$sizes[c("vertices", "edges", "faces2", "dim", "rows")]) ==
                                      c(r$vertices, r$edges, r$faces2, r$dim, r$p_vertices, r$p_edges, r$p_faces2, r$p_dim, r$p_facets)),
               d = max(abs(c(x$lower - r$lower, x$upper - r$upper, y$lower - r$p_lower, y$upper - r$p_upper))), types = sum(c(x$lower_type, x$upper_type) == c(r$lower_type, r$upper_type))) }, mc.cores = min(cores, 4L), mc.preschedule = FALSE))
  cat(sprintf("(e) N = 12 and scale study, against the stored results of the R reference: %d instances; all sizes (X: vertices, edges, two-faces, dimension; T(X): the same and facets) equal in %d; max |C++ - R| of the extreme values %.1e; type of the optimum agrees at %d of %d end points\n",
      nrow(Rb), sum(Rb$sizes), max(Rb$d), sum(Rb$types), 2 * nrow(Rb))); good <- good && all(Rb$sizes) && max(Rb$d) <= 1e-12
  cat(if (good) "ALL CHECKS PASSED\n" else "SOME CHECK FAILED\n")
  cat(sprintf("%s, gmp %s, Rcpp %s, cddlib 0.94n (GMP rationals)\n", R.version.string, packageVersion("gmp"), packageVersion("Rcpp")))
} else if (stage == "export") {
  L <- all_instances()
  writeLines(paste0('{"problems":[\n', paste(vapply(L, function(o) json_problem(o$id, o$pr, 1), ""), collapse = ",\n"), "\n]}"), "results/enum_cpp_bench.json")
  cat(sprintf("%d problems written to results/enum_cpp_bench.json: %s\n", length(L), paste(names(table(vapply(L, `[[`, "", "set"))), table(vapply(L, `[[`, "", "set")), collapse = ", ")))
} else if (stage == "bench") {
  reps <- argn(2, 3L); L <- all_instances(); res <- vector("list", length(L))
  for (k in seq_along(L)) { o <- L[[k]]; row <- data.frame(id = o$id, set = o$set, N = o$pr$N, rows = length(o$pr$h))
    for (rt in c("faces", "projection", "direct")) {
      x <- gen_bounds_cpp(o$pr, rt); S <- rbind(x$secs)
      if (x$secs[["total"]] < 2 && reps > 1) for (j in 2:reps) S <- rbind(S, gen_bounds_cpp(o$pr, rt)$secs)
      md <- apply(S, 2, median); p <- c(faces = "", projection = "p_", direct = "d_")[[rt]]
      row[[paste0(p, "lower")]] <- x$lower; row[[paste0(p, "upper")]] <- x$upper; row[[paste0(p, "lower_type")]] <- x$lower_type; row[[paste0(p, "upper_type")]] <- x$upper_type
      for (nm in c("vertices", "edges", "faces2")) row[[paste0(p, nm)]] <- x$sizes[[nm]]
      row[[paste0(p, "cand")]] <- x$counts[["candidates"]]; row[[paste0(p, "polys")]] <- x$counts[["polynomials_solved"]]
      for (nm in names(md)) row[[paste0(p, "secs_", nm)]] <- md[[nm]]
      row[[paste0(p, "reps")]] <- nrow(S)
      if (rt == "faces") row$dd_rays <- x$work[["dd_rays_X"]]
      else if (rt == "projection") { row$hull_sign_evals <- x$work[["hull_sign_evaluations"]]; row$hull_peak <- x$work[["hull_peak_rays"]]; row$p_facets <- x$sizes[["rows"]] }
      else { row$d_lps <- x$projection$lps; row$d_rounds <- x$projection$rounds; row$d_npts <- x$projection$npts; row$d_facets <- x$sizes[["rows"]] }
    }
    cb <- certified_bounds(o$pr); row$c_secs <- cb$secs[["total"]]; row$c_secs_projection <- cb$secs[["projection"]]
    row$c_lower_lo <- as.character(cb$lower_enclosure[1]); row$c_lower_hi <- as.character(cb$lower_enclosure[2])
    row$c_upper_lo <- as.character(cb$upper_enclosure[1]); row$c_upper_hi <- as.character(cb$upper_enclosure[2])
    row$c_lower <- cb$lower; row$c_upper <- cb$upper
    res[[k]] <- row; if (k %% 50 == 0 || row$secs_total > 1) cat(sprintf("%s: faces route %.3f s, projection route %.3f s, direct route %.3f s, certified %.2f s\n", o$id, row$secs_total, row$p_secs_total, row$d_secs_total, row$c_secs))
  }
  R <- do.call(rbind, res); write.csv(R, "results/enum_cpp_bench.csv", row.names = FALSE)
  for (s in unique(R$set)) { x <- R[R$set == s, ]
    cat(sprintf("%-7s n %3d | vertices %s | faces route: median %.4f s, max %.3f s | projection route: median %.4f s, max %.3f s | direct route: median %.4f s, max %.3f s | certified: median %.3f s, max %.2f s | max |other route - faces| %.1e\n", s, nrow(x),
        paste(range(x$vertices), collapse = "-"), median(x$secs_total), max(x$secs_total), median(x$p_secs_total), max(x$p_secs_total), median(x$d_secs_total), max(x$d_secs_total),
        median(x$c_secs), max(x$c_secs), max(abs(c(x$p_lower - x$lower, x$p_upper - x$upper, x$d_lower - x$lower, x$d_upper - x$upper, x$c_lower - x$lower, x$c_upper - x$upper))))) }
  cat(sprintf("%s, gmp %s, Rcpp %s, cddlib 0.94n; sequential, one core\n", R.version.string, packageVersion("gmp"), packageVersion("Rcpp")))
} else if (stage == "bench_eval") {
  R <- read.csv("results/enum_cpp_bench.csv"); S <- read.csv("results/enum_cpp_bench_scip.csv"); M <- merge(R, S, by = "id")
  M$scip <- M$lower_wall + M$upper_wall; M$scip_solving <- M$lower_solving + M$upper_solving; M$best2 <- pmin(M$secs_total, M$p_secs_total); M$best <- M$d_secs_total
  M$nodes <- M$lower_nodes + M$upper_nodes; M$lpiter <- M$lower_lpiter + M$upper_lpiter
  M$dl <- M$lower_primal - M$lower; M$du <- M$upper_primal - M$upper
  cat(sprintf("instances %d; SCIP optimal at both end points in %d\n", nrow(M), sum(M$lower_status == "optimal" & M$upper_status == "optimal")))
  cat("set     n   | enumeration (compiled), seconds: faces route median [min, max]; projection route median [min, max]; direct route median [min, max] | SCIP both end points, seconds: median [min, max] | ratio faster of the first two routes / SCIP: median [min, max]; SCIP faster in | ratio direct route / SCIP: median [min, max]; SCIP faster in | direct route: share of the projection, median; LPs median [max] | certified: median [max] | SCIP nodes median [max]; LP iterations median [max] | SCIP outside the enumerated interval by [min, max]\n")
  f3 <- function(v) sprintf("%.3g [%.3g, %.3g]", median(v), min(v), max(v))
  for (s in unique(M$set)) { x <- M[M$set == s, ]; out <- c(x$lower - x$lower_primal, x$upper_primal - x$upper)
    cat(sprintf("%-7s %3d | %s; %s; %s | %s | %s; %d of %d | %s; %d of %d | %.2f; %.0f [%.0f] | %.3g [%.3g] | %.0f [%.0f]; %.0f [%.0f] | [%.1e, %.1e]\n", s, nrow(x), f3(x$secs_total), f3(x$p_secs_total), f3(x$d_secs_total), f3(x$scip),
        f3(x$best2 / x$scip), sum(x$scip < x$best2), nrow(x), f3(x$best / x$scip), sum(x$scip < x$best), nrow(x), median(x$d_secs_vertices / x$d_secs_total), median(x$d_lps), max(x$d_lps),
        median(x$c_secs), max(x$c_secs), median(x$nodes), max(x$nodes), median(x$lpiter), max(x$lpiter), min(out), max(out))) }
  write.csv(M[, c("id", "set", "N", "rows", "vertices", "edges", "faces2", "cand", "polys", "p_vertices", "p_cand", "secs_vertices", "secs_faces", "secs_candidates", "secs_total",
                  "p_secs_faces", "p_secs_candidates", "p_secs_total", "d_vertices", "d_faces2", "d_secs_vertices", "d_secs_faces", "d_secs_candidates", "d_secs_total", "d_lps", "d_rounds", "c_secs", "c_secs_projection", "scip", "scip_solving", "nodes", "lpiter", "lower_status", "upper_status", "dl", "du")], "results/enum_cpp_bench_merged.csv", row.names = FALSE)
} else stop("unknown stage")
