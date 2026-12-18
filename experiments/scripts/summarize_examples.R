# summarize_examples.R -- Table 1 (application examples EX1-EX5) from experiments/results/examples/{examples.rds,
# examples_degree.json}. Nothing is typed by hand. Writes experiments/tables/table_examples.csv and table_examples_rows.tex.
# Usage (project root): Rscript experiments/scripts/summarize_examples.R
suppressMessages(library(gmp)); suppressMessages(library(jsonlite))
TAB <- "experiments/tables"; dir.create(TAB, showWarnings = FALSE)
X <- readRDS("experiments/results/examples/examples.rds"); DG <- fromJSON("experiments/results/examples/examples_degree.json", simplifyVector = FALSE)
qd <- function(z) as.double(as.bigq(z))
sci <- function(v) { if (!is.finite(v)) return("--"); if (v == 0) return("0"); e <- floor(log10(abs(v))); m <- round(v / 10^e, 1)
  if (abs(m) >= 10) { m <- m / 10; e <- e + 1 }; sprintf("$%.1f\\times10^{%d}$", m, e) }
rows <- do.call(rbind, lapply(X, function(x) do.call(rbind, lapply(c("lower", "upper"), function(s) {
  ab <- function(a) { z <- a[[if (s == "upper") "max" else "min"]]; if (is.null(z$d_lo_num)) 0 else z$d_lo_num }
  ty <- x$exq[[paste0(s, "_type")]] %||% x[[paste0(s, "_type")]]; ty <- paste(ty, collapse = "+")
  att <- x$exq[[paste0(s, "_attained")]]; if (identical(att, FALSE)) ty <- "closure_RD"
  dg <- DG[[paste0(x$id, ":", s)]]$degree; deg <- if (ty == "vertex") 1L else if (is.null(dg)) NA_integer_ else as.integer(dg)
  v <- x[[s]]; stopifnot(v[1] == v[2] || qd(v[2]) - qd(v[1]) < 1e-12)
  data.frame(id = x$id, model = x$model, N = x$N, rows = x$rows, nX = x$n_vertices_X, nT = x$n_vertices_T, eT = x$n_edges_T, fT = x$n_faces2_T,
             rd = qd(x$rd), end = s, value = qd(v[1]), type = ty, attained = !identical(att, FALSE),
             dT = ab(x$ablT), dX = ab(x$ablX), degree = deg) }))))
`%||%` <- function(a, b) if (is.null(a)) b else a
write.csv(rows, file.path(TAB, "table_examples.csv"), row.names = FALSE)
print(rows, digits = 4, row.names = FALSE)
# Table 1: face of T(X) containing an attaining point in its relative interior (the branch D = E = 0 is stated in the
# text); losses in the order of Lemma S3, Delta^X <= Delta^T(X). Sizes go to Table S (Appendix C.1).
lab <- c(vertex = "vertex", edge_stationary = "edge", face_stationary = "two-face", face_stationary_sqrt = "two-face",
         "vertex+t_equals_1" = "not attained", closure_RD = "not attained")
mlab <- c(OS = "OS", FP = "FP")
tex <- vapply(seq_len(nrow(rows)), function(i) with(rows[i, ], {
  head <- if (end == "lower") id else ""
  paste0(paste(head, if (end == "lower") "lower" else "upper", sprintf("$%.4f$", rd + value), lab[[type]], sci(dX), sci(dT),
               sep = " & "), " \\\\") }), "")   # degree kept in table_examples.csv, not in Table 1
writeLines(tex, file.path(TAB, "table_examples_rows.tex"))
sz <- unique(rows[, c("id", "model", "N", "rows", "nX", "nT")])
writeLines(vapply(seq_len(nrow(sz)), function(i) with(sz[i, ], sprintf("%s & %s & %d & %d & %d & %d \\\\", id, mlab[[model]], N, rows, nX, nT)), ""),
           file.path(TAB, "tabS_examples_sizes_rows.tex"))
if (dir.exists("manuscript/tables")) file.copy(file.path(TAB, "tabS_examples_sizes_rows.tex"), "manuscript/tables/tabS_examples_sizes_rows.tex", overwrite = TRUE)
if (dir.exists("manuscript/tables")) file.copy(file.path(TAB, "table_examples_rows.tex"), "manuscript/tables/table_examples_rows.tex", overwrite = TRUE)
# Appendix C.1: exact input data
fmt <- function(v) paste(v, collapse = ", ")
# the lower bounds on pi_z equal r_z except pi_11 = 1 in EX4 (stated in the text of Appendix C.1, column omitted)
for (x in X) if (x$model == "OS") { lo <- x$args$plo; r <- x$args$r
  stopifnot(if (x$id == "EX4") all(lo[1:3] == r[1:3]) && lo[[4]] == "1" else all(lo == r)) }
inp <- vapply(X, function(x) { a <- x$args
  if (x$model == "OS") sprintf("%s & $(%s)$ & $(%s)$ & $(%s)$ & %s & %s & %s & $%.4f$ \\\\", x$id, fmt(a$n), fmt(a$r), fmt(a$phi),
    if (is.infinite(as.numeric(a$LY))) "$\\infty$" else a$LY, if (is.infinite(suppressWarnings(as.numeric(a$LA)))) "$\\infty$" else a$LA, a$e, qd(x$rd)) else "" }, "")
writeLines(inp[nzchar(inp)], file.path(TAB, "tabS_examples_os_rows.tex"))
if (dir.exists("manuscript/tables")) file.copy(file.path(TAB, "tabS_examples_os_rows.tex"), "manuscript/tables/tabS_examples_os_rows.tex", overwrite = TRUE)
