# check_rational_branch.R
# Marker-model instances whose optimum is a two-face candidate
# with E(t) != 0, i.e. the rational branch eta = -phi_0 D/(t E) of R/exact_q.R (type "face_stationary").
# In the earlier comparisons every two-face optimum had E(t) = D(t) = 0 (type "face_stationary_sqrt").
#
# Family RB (all inputs are decimals with three digits, so the exact code sees small rationals):
#   n: Dirichlet-type weights rounded to 1/1000 (largest cell adjusted so that the sum is 1); r_z in [0.02, 0.60];
#   plo = r; phi_z = min(1, r_z + U(0.1, 0.9)); Lambda_A in {1.05, 1.2, 1.5} on same-y pairs; Lambda_Y = Inf;
#   e in {0.001, 0.01, 0.05, 0.1}. Seed 70000 + id.
# Stages:
#   screen N   floating-point enum_bounds (R/exact.R, independent of L: it uses the degree-ten polynomial) on ids
#              1..N; writes results/rational_branch_screen.csv. A "hit" has an end point of type face_stationary.
#   exact      on the hits: exact_bounds (current) and the earlier version R/reference/exact_q_deg10.R;
#              writes results/rational_branch_exact.csv and the SCIP tasks results/rational_branch_tasks.csv, and
#              results/rational_branch_faces.csv (exact face data for scripts/check_rational_branch_degree.py).
#   eval       merges the SCIP output results/rational_branch_scip.csv (scripts/proj_scip.py) and prints the summary.
# Usage: Rscript scripts/check_rational_branch.R screen 12000
#        Rscript scripts/check_rational_branch.R exact
#        python -I scripts/proj_scip.py results/rational_branch_tasks.csv results/rational_branch_scip.csv --maxtime 60
#        Rscript scripts/check_rational_branch.R eval
REF <- "R/reference/exact_q_deg10.R"   # the earlier version of R/exact_q.R
source("R/probabilities.R"); source("R/bounds.R"); source("R/ond.R"); source("R/solver.R"); source("R/exact.R"); source("R/exact_q.R")
a <- commandArgs(TRUE); stage <- a[1]
d3 <- function(x) sprintf("%.3f", x)
gen <- function(id) {
  set.seed(70000 + id)
  w <- prop.table(rgamma(4, runif(1, 0.7, 4))); k <- pmax(1L, as.integer(round(1000 * w))); j <- which.max(k); k[j] <- k[j] + 1000L - sum(k)
  r <- round(runif(4, 0.02, 0.6), 3); phi <- round(pmin(1, r + runif(4, 0.1, 0.9)), 3)
  list(id = id, n = setNames(d3(k / 1000), Z_LABELS), r = setNames(d3(r), Z_LABELS), phi = setNames(d3(phi), Z_LABELS),
       LA = sample(c("1.05", "1.2", "1.5"), 1), e = sample(c("0.001", "0.01", "0.05", "0.1"), 1))
}
num <- function(x) setNames(as.numeric(x), names(x))
if (stage == "screen") {
  N <- as.integer(a[2])
  run <- function(id) { g <- gen(id)
    x <- tryCatch(enum_bounds(num(g$n), num(g$r), num(g$r), num(g$phi), Inf, as.numeric(g$LA), "same_y", as.numeric(g$e), nt = 0),
                  error = function(err) list(status = paste("error:", conditionMessage(err))))
    ok <- x$status == "ok"
    data.frame(id = id, status = x$status, d_lower = if (ok) x$lower else NA, d_upper = if (ok) x$upper else NA,
               d_lower_type = if (ok) x$lower_type else NA, d_upper_type = if (ok) x$upper_type else NA) }
  res <- do.call(rbind, parallel::mclapply(seq_len(N), run, mc.cores = 6))
  write.csv(res, "results/rational_branch_screen.csv", row.names = FALSE)
  cat(sprintf("screen: %d instances; status: %s\n", N, paste(names(table(res$status)), table(res$status), collapse = ", ")))
  cat("types of the end points (floating point):\n"); print(table(c(res$d_lower_type, res$d_upper_type)))
  cat(sprintf("hits (an end point inside a two-face): %d\n", sum(res$d_lower_type == "face_stationary" | res$d_upper_type == "face_stationary", na.rm = TRUE)))
} else if (stage == "exact") {
  S <- read.csv("results/rational_branch_screen.csv")
  H <- S[which(S$d_lower_type == "face_stationary" | S$d_upper_type == "face_stationary"), ]
  old <- new.env(); sys.source("R/probabilities.R", envir = old)
  eval(parse(file = REF), envir = old)
  meet <- function(u, v) max(u[1], v[1]) <= min(u[2], v[2]); ty <- function(x) paste(sort(x), collapse = "+")
  qs <- function(v) paste(as.character(v), collapse = " ")
  run <- function(k) { g <- gen(H$id[k]); t0 <- Sys.time()
    x <- exact_bounds(g$n, g$r, g$r, g$phi, Inf, g$LA, "same_y", g$e); secs <- as.numeric(Sys.time() - t0, units = "secs")
    y <- old$exact_bounds(g$n, g$r, g$r, g$phi, Inf, g$LA, "same_y", g$e)
    # exact data of the faces that carry a rational-branch optimum, for the independent degree computation
    cs <- qconstraints(Qn(g$n), g$r, g$r, g$phi, Inf, g$LA, "same_y", g$e); ap <- qparts(Qn(g$n)); faces <- NULL
    for (end in c("lower", "upper")) if (identical(x[[paste0(end, "_type")]], "face_stationary")) for (dsc in x[[paste0(end, "_desc")]]) {
      nm <- regmatches(dsc, regexec("rows \\(([^,]+), ([^)]+)\\)", dsc))[[1]]; i <- match(nm[2], cs$names); j <- match(nm[3], cs$names)
      enc <- x[[paste0(end, "_enclosure")]]
      faces <- rbind(faces, data.frame(id = g$id, end = end, row_i = nm[2], row_j = nm[3], g_i = qs(cs$rows[[i]]), b_i = qs(cs$b[i]),
        g_j = qs(cs$rows[[j]]), b_j = qs(cs$b[j]), S0 = qs(ap$S0), S1 = qs(ap$S1), C1 = qs(ap$C1), C0 = qs(ap$C0), rd = qs(ap$rd),
        value_lo = qs(enc[1]), value_hi = qs(enc[2])))
    }
    list(row = data.frame(id = g$id, lower = x$lower, upper = x$upper, lower_type = ty(x$lower_type), upper_type = ty(x$upper_type),
      lower_attained = x$lower_attained, upper_attained = x$upper_attained, width = max(x$lower_width, x$upper_width),
      old_lower_type = ty(y$lower_type), old_upper_type = ty(y$upper_type),
      lower_meet = meet(x$lower_enclosure, y$lower_enclosure), upper_meet = meet(x$upper_enclosure, y$upper_enclosure),
      flags_equal = x$lower_attained == y$lower_attained && x$upper_attained == y$upper_attained,
      d_lower = H$d_lower[k], d_upper = H$d_upper[k], cand = x$counts[["candidates"]], cand_old = y$counts[["candidates"]],
      deg5 = x$deg_L[["deg5"]], deg6 = x$deg_L[["deg6"]], secs = round(secs, 2)), faces = faces,
      task = { n <- num(g$n); r <- num(g$r); p <- c(rbind(n * (1 - r), n * r)); cn <- as.vector(t(outer(Z_LABELS, 0:1, paste0)))
        data.frame(task = paste0("RB_", g$id), LY = Inf, LA = as.numeric(g$LA), pairs = "same_y", e = as.numeric(g$e),
                   setNames(as.list(p), paste0("l_", cn)), setNames(as.list(p), paste0("h_", cn)),
                   setNames(as.list(r), paste0("plo_", Z_LABELS)), setNames(as.list(num(g$phi)), paste0("phi_", Z_LABELS)), check.names = FALSE) })
  }
  out <- parallel::mclapply(seq_len(nrow(H)), run, mc.cores = 6, mc.preschedule = FALSE)
  bad <- vapply(out, function(o) inherits(o, "try-error") || is.null(o$row), TRUE); if (any(bad)) { print(out[bad]); stop("exact stage failed") }
  R <- do.call(rbind, lapply(out, `[[`, "row")); write.csv(R, "results/rational_branch_exact.csv", row.names = FALSE)
  write.csv(do.call(rbind, lapply(out, `[[`, "task")), "results/rational_branch_tasks.csv", row.names = FALSE)
  write.csv(do.call(rbind, lapply(out, `[[`, "faces")), "results/rational_branch_faces.csv", row.names = FALSE)
  rb <- R$lower_type == "face_stationary" | R$upper_type == "face_stationary"; sq <- grepl("face_stationary_sqrt", paste(R$lower_type, R$upper_type))
  cat(sprintf("exact: %d hits; optimum at a rational-branch face candidate in %d instances (%d end points); at a square-root face candidate in %d\n",
              nrow(R), sum(rb), sum(R$lower_type == "face_stationary") + sum(R$upper_type == "face_stationary"), sum(sq)))
  cat(sprintf("old (%s) against new: enclosures intersect %d + %d of %d; flags equal %d; types equal %d; candidate counts equal %d\n", REF,
              sum(R$lower_meet), sum(R$upper_meet), nrow(R), sum(R$flags_equal), sum(R$lower_type == R$old_lower_type & R$upper_type == R$old_upper_type), sum(R$cand == R$cand_old)))
  cat(sprintf("max |exact - enum_bounds| = %.2e; max width %.1e; time median %.1f s, max %.1f s\n",
              max(abs(c(R$lower - R$d_lower, R$upper - R$d_upper))), max(R$width), median(R$secs), max(R$secs)))
  cat(sprintf("R %s, gmp %s\n", R.version.string, packageVersion("gmp")))
} else if (stage == "eval") {
  R <- read.csv("results/rational_branch_exact.csv"); O <- read.csv("results/rational_branch_scip.csv"); O$id <- as.integer(sub("RB_", "", O$task))
  M <- merge(R, O, by = "id"); cat(sprintf("instances with SCIP output: %d of %d\n", nrow(M), nrow(R)))
  cat("SCIP status (lower, upper):\n"); print(table(M$lower_status, M$upper_status))
  M$dl <- M$lower_primal - M$lower; M$du <- M$upper_primal - M$upper
  rep1 <- function(sel, lab) { if (!any(sel)) return(invisible()); d <- c(M$dl[sel & M$lower_type == "face_stationary"], M$du[sel & M$upper_type == "face_stationary"])
    cat(sprintf("%s: %d rational-branch end points; SCIP primal - exact: max |.| %.2e, median |.| %.2e; SCIP inside the exact interval by at most %.2e\n",
                lab, length(d), max(abs(d)), median(abs(d)),
                max(0, M$dl[sel & M$lower_type == "face_stationary"], -M$du[sel & M$upper_type == "face_stationary"]))) }
  opt <- M$lower_status == "optimal" & M$upper_status == "optimal"
  rep1(rep(TRUE, nrow(M)), "all"); rep1(opt, "both ends optimal")
  cat(sprintf("all end points of the hits: max |SCIP primal - exact| = %.2e\n", max(abs(c(M$dl, M$du)))))
  # how far is the second-best candidate class? gap between the rational-branch optimum and the dual bound
  cat(sprintf("SCIP dual bound outside the exact end point by at most %.2e (lower), %.2e (upper)\n", max(M$lower - M$lower_dual), max(M$upper_dual - M$upper)))
} else stop("unknown stage")
