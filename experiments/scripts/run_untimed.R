# run_untimed.R -- untimed computations of the formal experiments, in parallel (mclapply), resumable.
# Usage: Rscript experiments/scripts/run_untimed.R <job> [cores]
#   e1     E1 on dataset C (and on the instances of A that carry the parameters of the marker model):
#          (a) T(X) by linear programs vs. by the vertices of X: identical vertex sets (exact); (b) CERT on both, the
#          enclosures intersect; (c) ENUM-X, ENUM-V, ENUM-LP, ENUM-LEX against the enclosures; (d) ENUM-X with
#          threshold decisions instead of exact ones (the earlier floating-point implementation); (e) known values
#          (Theorem 2(b), (c), formerly Corollary 1, the degenerate example of Appendix C); (f) a multistart local search never above the
#          maximum enclosure nor below the minimum one; (g) for marker instances, the marker-specific exact
#          implementation (R/exact_q.R).
#   e1A    (g) only, on the 270 + 300 marker instances of A (two independent exact implementations)
#   ablT   E2 on T(X), all nonempty instances
#   ablX   E2 on X (supplement), instances whose X has at most 1e5 edges
#   projcmp  E3: T(X) by linear programs without and with lexicographic tie-breaking, compared exactly (A and B)
# Output: experiments/results/raw/<job>.rds (list by id; existing entries are kept).
source("experiments/scripts/common.R"); source("experiments/scripts/tasks.R"); enum_cpp_load()
a <- commandArgs(TRUE); job <- a[1]; cores <- if (length(a) >= 2) as.integer(a[2]) else 4L
dir.create(file.path(RES_DIR, "raw"), showWarnings = FALSE, recursive = TRUE)
outf <- file.path(RES_DIR, "raw", paste0(job, ".rds")); prev <- if (file.exists(outf)) readRDS(outf) else list()
L <- Filter(function(o) identical(o$status, "ok"), load_instances())
I <- read.csv("results/benchmark/instances.csv", stringsAsFactors = FALSE)
src_gen <- readLines("experiments/scripts/generate_instances.R"); i0 <- grep("^gen_wide <- function", src_gen); i1 <- grep("^# ---- dataset B", src_gen) - 1
eval(parse(text = src_gen[i0:i1]))
marker_args <- function(o) {                           # parameters of the marker model, if the instance is one
  if (o$family %in% c("wide", "multi")) { id <- as.integer(sub(".*_", "", o$id)); g <- gen_wide(id); return(g) }
  key <- sub("^(A_marker_|C_nonsimple_)", "", o$id)
  if (o$family %in% c("marker", "nonsimple") && key %in% I$key) { x <- I[I$key == key, ]; v4 <- function(p) setNames(as.numeric(x[paste0(p, "_", Z_LABELS)]), Z_LABELS)
    return(list(n = v4("n"), r = v4("r"), plo = v4("plo"), phi = v4("phi"), LY = x$LY, LA = x$LA, pairs = x$pairs, e = x$e)) }
  NULL
}
inside <- function(v, lo, hi, tol = 0) v >= as.double(Qn(lo)) - tol && v <= as.double(Qn(hi)) + tol
qmeet <- function(a1, b1, a2, b2) max(Qn(a1), Qn(a2)) <= min(Qn(b1), Qn(b2))
exq_check <- function(o, ce) {
  g <- marker_args(o); if (is.null(g)) return(NULL)
  t0 <- proc.time()[["elapsed"]]; x <- exact_bounds(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e)
  if (x$status != "ok") return(list(status = x$status))
  mp <- marker_problem(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e); rd <- Qn(mp$rd)
  # the marker generators work in double precision; on x86_64 (extended-precision sums) they can produce a rational
  # problem that differs from the reference instance in the last bits. The comparison is valid only if identical.
  same <- identical(pr_hash(pr_char(mp)), o$hash)
  list(status = if (same) "ok" else "platform_mismatch", same_instance = same, secs = proc.time()[["elapsed"]] - t0,
       lower_meet = qmeet(x$lower_enclosure[1] - rd, x$lower_enclosure[2] - rd, ce$lower_lo, ce$lower_hi),
       upper_meet = qmeet(x$upper_enclosure[1] - rd, x$upper_enclosure[2] - rd, ce$upper_lo, ce$upper_hi),
       lower_meet_raw = qmeet(x$lower_enclosure[1], x$lower_enclosure[2], ce$lower_lo, ce$lower_hi),
       upper_meet_raw = qmeet(x$upper_enclosure[1], x$upper_enclosure[2], ce$upper_lo, ce$upper_hi))
}
e1_one <- function(o) {
  pr <- pr_from_char(o$pc); inp <- enum_cpp_input(pr); out <- list(id = o$id, family = o$family)
  ce <- run_method_once(o, "CERT"); out$cert <- ce[c("lower_lo", "lower_hi", "upper_lo", "upper_hi", "lower_type", "upper_type", "faces_L0", "faces_phi0", "n_candidates")]
  # (a) T(X) both ways
  pj <- k_project(inp$A, inp$F); k_tcheck(pj$ptr); hP <- k_hull(pj$ptr); keyP <- sort(k_tpoints(pj$ptr)[hP$vert])
  vr <- k_vrep(inp$A); k_tvalues(vr$ptr, inp$F); hV <- k_hull(vr$ptr); keyV <- sort(unique(k_tpoints(vr$ptr)[hV$vert]))
  out$projection_identical <- identical(keyP, keyV)
  # (b) CERT on the hull from the vertices of X
  fgV <- k_face_graph(hV$inc, hV$dim, TRUE); exV <- exact_bounds_T(k_tpoints(vr$ptr)[hV$vert], fgV$edges, fgV$faces)
  out$cert_routes_meet <- qmeet(exV$lower_enclosure[1], exV$lower_enclosure[2], ce$lower_lo, ce$lower_hi) &&
                          qmeet(exV$upper_enclosure[1], exV$upper_enclosure[2], ce$upper_lo, ce$upper_hi)
  # (c) floating-point methods against the enclosures (absolute differences, 0 if inside)
  dist <- function(v, lo, hi) max(0, as.double(Qn(lo)) - v, v - as.double(Qn(hi)))
  for (m in names(ENUM_ROUTE)) { r <- run_method_once(o, m)
    out[[paste0("diff_", m)]] <- max(dist(r$lower, ce$lower_lo, ce$lower_hi), dist(r$upper, ce$upper_lo, ce$upper_hi)) }
  # (d) threshold decisions (earlier implementation)
  g0 <- gen_bounds_cpp(pr, "faces", exact_flags = FALSE); g1 <- gen_bounds_cpp(pr, "faces", exact_flags = TRUE)
  out$diff_threshold <- max(dist(g0$lower, ce$lower_lo, ce$lower_hi), dist(g0$upper, ce$upper_lo, ce$upper_hi))
  ck <- c("faces_S_injective", "faces_phi_zero", "faces_L_zero", "faces_fit_failed", "faces_flat_double", "edges_used")   # all face decisions
  out$decisions_differ <- sum(g0$counts[ck] != g1$counts[ck]); out$counts_threshold <- g0$counts[ck]; out$counts_exact <- g1$counts[ck]
  # (e) known values
  if (!is.null(o$known)) {
    k <- o$known
    if (!is.null(k$lower)) out$known_lower_inside <- Qn(ce$lower_lo) <= Qn(k$lower) && Qn(k$lower) <= Qn(ce$lower_hi)
    if (!is.null(k$upper)) out$known_upper_inside <- Qn(ce$upper_lo) <= Qn(k$upper) && Qn(k$upper) <= Qn(ce$upper_hi)
    if (!is.null(k$upper_approx)) out$known_upper_err <- abs(as.double(Qn(ce$upper_lo)) - k$upper_approx)
    if (!is.null(k$upper_type)) out$known_upper_type <- ce$upper_type == k$upper_type
  }
  # (f) multistart local search over convex combinations of the vertices of X
  af <- function(cf) { cf <- as.double(Qn(cf)); cf[1] + as.vector(g1$Vd %*% cf[-1]) }
  Td <- cbind(af(pr$s0), af(pr$s1), af(pr$d0), af(pr$d1)); sing <- (Td[, 1] == 1 & Td[, 2] == 1) | (Td[, 1] == 0 & Td[, 2] == 0)
  set.seed(1); smax <- local_search(Td, sing, "max"); smin <- local_search(Td, sing, "min")
  out$search_excess <- max(smax - as.double(Qn(ce$upper_hi)), as.double(Qn(ce$lower_lo)) - smin)
  out$search_gap <- max(as.double(Qn(ce$upper_lo)) - smax, smin - as.double(Qn(ce$lower_hi)))
  # (g) marker-specific exact implementation
  out$exq <- exq_check(o, ce)
  out
}
run_job <- function(ids, fun) {
  ids <- setdiff(ids, names(prev)); cat(job, ":", length(ids), "to run,", length(prev), "kept\n")
  chunks <- split(ids, ceiling(seq_along(ids) / max(1, 4 * cores)))
  for (ch in chunks) {
    R <- parallel::mclapply(ch, function(id) tryCatch(fun(L[[id]]), error = function(e) list(status = paste("error:", conditionMessage(e)))),
                            mc.cores = cores, mc.preschedule = FALSE)
    names(R) <- ch; prev[ch] <<- R; saveRDS(prev, outf); cat(format(Sys.time()), length(prev), "done\n")
  }
}
ids <- names(L)
if (job == "e1") run_job(ids[vapply(L, function(o) o$dataset == "C", TRUE)], e1_one)
if (job == "e1A") run_job(ids[vapply(L, function(o) o$family %in% c("marker", "wide"), TRUE)], function(o) {
  ce <- run_method_once(o, "CERT"); c(list(id = o$id), exq_check(o, ce)) })
if (job == "ablT") run_job(ids, ablation_T)
if (job == "projcmp") run_job(ids[vapply(L, function(o) o$dataset %in% c("A", "B"), TRUE)], function(o) {   # E3: the two projections, exactly
  inp <- enum_cpp_input(pr_from_char(o$pc)); r <- list()
  for (lx in c(FALSE, TRUE)) { pj <- k_project(inp$A, inp$F, lex = lx); k_tcheck(pj$ptr); hh <- k_hull(pj$ptr)
    r[[as.character(lx)]] <- list(keys = sort(k_tpoints(pj$ptr)[hh$vert]), npts = pj$npts, lps = pj$lps, rounds = pj$rounds, nF = hh$nfacets, dim = hh$dim) }
  list(id = o$id, identical = identical(r[["FALSE"]]$keys, r[["TRUE"]]$keys), nT = length(r[["TRUE"]]$keys), dim = r[["TRUE"]]$dim, nF = r[["TRUE"]]$nF,
       npts_lp = r[["FALSE"]]$npts, npts_lex = r[["TRUE"]]$npts, lps_lp = r[["FALSE"]]$lps, lps_lex = r[["TRUE"]]$lps,
       rounds_lp = r[["FALSE"]]$rounds, rounds_lex = r[["TRUE"]]$rounds) })
if (job == "ablX") run_job(ids[vapply(L, function(o) !(o$family == "B1" && o$pc$N >= 16), TRUE)], function(o) ablation_X(o, max_edges = 1e5))
