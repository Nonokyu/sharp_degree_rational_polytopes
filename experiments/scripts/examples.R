# examples.R -- application examples of experiments/PROTOCOL.md (RQ1). Selected, not sampled; every property is verified
# exactly on the input written here (short decimals).
#   EX1  one-sided markers, binary outcome (N = 4); instance 57 of the exploratory study (scripts/check_rational_branch.R,
#        tests/test_exact_q.R): lower endpoint at a stationary point of the branch E(t) != 0 in the relative interior
#        of a two-dimensional face (A1, A2)
#   EX2  one-sided markers, instance 467 of the same study: upper endpoint of the same kind (A1, A2)
#   EX3  false-positive marker, binary outcome (N = 8); gen_fp(7, 2, "tight") of scripts/check_enum_general.R (A3, A4)
#   EX4  one-sided markers, binary outcome; the instance of tests/test_exact_q.R with pi_11 = 1: upper endpoint equal to
#        the crude risk difference and not attained (A5)
#   EX5  one-sided markers, binary outcome; wide instance 5286 of the earlier study with inputs rounded to short decimals
#        (experiments/scripts/examples_round.R): a large loss (A1), square-root branch
# For each example and endpoint: CERT enclosure and type; certified loss Delta on T(X) (ablation_T) and on X
# (ablation_X); for the marker model also the marker-specific exact implementation (R/exact_q.R, attainment decided by
# exact signs); dimensions; for the optimal candidate on a two-dimensional face, the polynomial R(z) whose roots
# include the optimal value (resultant; tasks.R cand_value_poly), written for experiments/scripts/examples_degree.py.
# Output: experiments/results/examples/examples.rds and examples_poly.json.
source("experiments/scripts/common.R"); source("experiments/scripts/tasks.R"); enum_cpp_load()
dir.create("experiments/results/examples", showWarnings = FALSE, recursive = TRUE)
s4 <- function(x) setNames(x, Z_LABELS)
mk_os <- function(n, r, plo, phi, LY, LA, e) list(model = "OS", args = list(n = s4(n), r = s4(r), plo = s4(plo), phi = s4(phi), LY = LY, LA = LA, pairs = "same_y", e = e),
  pr = marker_problem(s4(n), s4(r), s4(plo), s4(phi), LY, LA, "same_y", e))
EX <- list(
  EX1 = mk_os(c("0.270", "0.310", "0.288", "0.132"), c("0.585", "0.501", "0.253", "0.068"), c("0.585", "0.501", "0.253", "0.068"),
              c("0.999", "1.000", "0.872", "0.465"), Inf, "1.5", "0.05"),
  EX2 = mk_os(c("0.403", "0.435", "0.065", "0.097"), c("0.494", "0.025", "0.040", "0.022"), c("0.494", "0.025", "0.040", "0.022"),
              c("1.000", "0.901", "0.677", "0.872"), Inf, "1.5", "0.001"),
  EX3 = local({ g <- gen_fp(7, 2, "tight"); list(model = "FP", args = g, pr = fp_problem(g$P, g$yv, g$alo, g$ahi, g$blo, g$bhi, g$e)) }),
  EX4 = mk_os(c("3/10", "2/10", "2/10", "3/10"), c("1/10", "2/10", "3/20", "3/10"), c("1/10", "2/10", "3/20", "1"), rep("1", 4), 2, "3/2", "1/20"),
  EX5 = mk_os(c("0.326", "0.244", "0.141", "0.289"), c("0.280", "0.155", "0.109", "0.106"), c("0.280", "0.155", "0.109", "0.106"),
              c("0.98", "0.995", "0.95", "0.97"), Inf, Inf, "0.01"))

one <- function(nm) { x <- EX[[nm]]; pr <- x$pr; o <- list(id = nm, pc = pr_char(pr)); inp <- enum_cpp_input(pr)
  vr <- k_vrep(inp$A); dX <- k_dim(vr$ptr, vr$inc)
  ce <- certified_bounds(pr, keep_cand = TRUE)
  res <- list(id = nm, model = x$model, args = x$args, N = pr$N, rows = length(pr$h), dim_X = dX, n_vertices_X = vr$nv,
              dim_T = ce$sizes[["dim"]], n_vertices_T = ce$sizes[["vertices"]], n_edges_T = ce$sizes[["edges"]], n_faces2_T = ce$sizes[["faces2"]],
              rd = as.character(Qn(pr$rd)),
              lower = as.character(ce$lower_enclosure), upper = as.character(ce$upper_enclosure), lower_type = ce$lower_type, upper_type = ce$upper_type,
              lower_desc = ce$lower_desc, upper_desc = ce$upper_desc, deg_L = ce$deg_L)
  res$ablT <- ablation_T(o); res$ablX <- ablation_X(o, max_edges = 1e6)
  if (x$model == "OS") { a <- x$args; q <- exact_bounds(a$n, a$r, a$plo, a$phi, a$LY, a$LA, a$pairs, a$e)
    res$exq <- list(lower = as.character(q$lower_enclosure - Qn(pr$rd)), upper = as.character(q$upper_enclosure - Qn(pr$rd)), lower_type = q$lower_type, upper_type = q$upper_type,
                    lower_attained = q$lower_attained, upper_attained = q$upper_attained, one_in_F = q$one_in_F) }
  # polynomials of the face candidates that can be optimal: the best face candidate at each end
  ty <- vapply(ce$cand, `[[`, "", "type"); face <- which(ty %in% c("face_stationary", "face_stationary_sqrt"))
  res$poly <- list()
  for (end in c("lower", "upper")) { sg <- if (end == "upper") 1 else -1; E <- if (end == "upper") ce$upper_enclosure else ce$lower_enclosure
    for (k in face) { I <- ce$cand[[k]]$enc(256); if (max(I[1], E[1]) <= min(I[2], E[2])) {
      P <- cand_value_poly(ce$cand[[k]])
      res$poly[[end]] <- list(type = ty[k], desc = ce$cand[[k]]$desc, enc = as.character(I),
        coef = if (is.null(P)) NULL else if (!is.null(P$rat)) as.character(P$rat) else as.character(P$poly)) } } }
  res }
R <- lapply(names(EX), one); names(R) <- names(EX)
saveRDS(R, "experiments/results/examples/examples.rds")
jsonlite::write_json(lapply(R, function(r) r$poly), "experiments/results/examples/examples_poly.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
for (r in R) {
  cat(sprintf("\n== %s (%s): N = %d, rows %d, dim X %d (%d vertices), dim T %d (%d vertices, %d edges, %d two-faces); RD %s\n", r$id, r$model, r$N, r$rows,
              r$dim_X, r$n_vertices_X, r$dim_T, r$n_vertices_T, r$n_edges_T, r$n_faces2_T, format(as.double(Qn(r$rd)), digits = 6)))
  for (end in c("lower", "upper")) { a <- r$ablT[[if (end == "upper") "max" else "min"]]; b <- r$ablX[[if (end == "upper") "max" else "min"]]
    cat(sprintf("  %s: fbar in [%.12g, %.12g] (%s); Delta_T %s [%s, %s]; Delta_X %s [%s, %s]%s\n", end, as.double(Qn(r[[end]][1])), as.double(Qn(r[[end]][2])),
                paste(r[[paste0(end, "_type")]], collapse = "+"), a$verdict, format(a$d_lo_num %||% 0, digits = 3), format(a$d_hi_num %||% 0, digits = 3),
                b$verdict %||% r$ablX$status, format(b$d_lo_num %||% 0, digits = 3), format(b$d_hi_num %||% 0, digits = 3),
                if (!is.null(r$exq)) sprintf("; exact_q %s, attained %s", r$exq[[paste0(end, "_type")]], r$exq[[paste0(end, "_attained")]]) else "")) }
  cat("  deg L on the faces:", paste(names(r$deg_L), r$deg_L, collapse = " "), "\n")
}
