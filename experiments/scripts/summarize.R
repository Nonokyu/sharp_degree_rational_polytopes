# summarize.R -- tables, figures and quoted numbers of the experiments (experiments/PROTOCOL.md) from the raw results. Nothing is typed
# by hand. Reads $TIMED_RESULTS/c*/out.jsonl (default experiments/results/timed, the run reported in the article, PROTOCOL_TIMED_RUN.md)
# (rounds 1-5: timings and default tolerances; round 6: accuracy runs with tightened tolerances, times not used), experiments/results/cert_ref/*.jsonl (untimed CERT references, if any), experiments/results/examples/*, and
# experiments/results/validation/validation_summary.csv. Writes experiments/tables/* and experiments/figures/*.
# Usage (project root): Rscript experiments/scripts/summarize.R
Sys.setenv(DPB_INST = Sys.getenv("DPB_INST", "experiments/instances"))
source("experiments/scripts/common.R")
`%||%` <- function(a, b) if (is.null(a)) b else a
TAB <- "experiments/tables"; FIG <- "experiments/figures"; dir.create(TAB, showWarnings = FALSE); dir.create(FIG, showWarnings = FALSE)
out <- file(file.path(TAB, "summary.txt"), "w"); say <- function(...) { cat(..., "\n", sep = ""); cat(..., "\n", sep = "", file = out) }
LIM <- 360; SLIM <- 180
TIMED <- Sys.getenv("TIMED_RESULTS", "experiments/results/timed")      # raw results of the timed run
man <- read.csv(file.path(INST_DIR, "manifest.csv"), stringsAsFactors = FALSE); rownames(man) <- man$id
man$nT <- as.integer(man$nT)
cond <- function(id) { x <- man[id, ]; if (x$bench == "B1") x$family else sprintf("N%d_nT%d", x$N, x$nT) }
man$cond <- vapply(man$id, cond, "")
CONDS <- c("OS2", "OS3", "OS4", "OS5", "FP2", "FP3", "N4_nT32", "N8_nT32", "N16_nT32", "N32_nT32", "N8_nT16", "N8_nT64", "N8_nT128", "N8_nT256")
clab <- c(OS2 = "B1 & OS2", OS3 = "B1 & OS3", OS4 = "B1 & OS4", OS5 = "B1 & OS5", FP2 = "B1 & FP2", FP3 = "B1 & FP3", N4_nT32 = "B2a &",
          N8_nT32 = "B2a, B2b &", N16_nT32 = "B2a &", N32_nT32 = "B2a &", N8_nT16 = "B2b &", N8_nT64 = "B2b &", N8_nT128 = "B2b &", N8_nT256 = "B2b &")
g1 <- function(r, f) { v <- r[[f]]; if (is.null(v) || length(v) != 1) NA else v }
sg2 <- function(x) vapply(x, function(v) if (!is.finite(v)) "--" else if (v < 0.001) "$<$0.001" else sub("\\.$", "", formatC(signif(v, 2), digits = 2, format = "fg", flag = "#")), "")
tex_sci <- function(x) vapply(x, function(v) { if (!is.finite(v)) return("--"); if (v == 0) return("0"); e <- floor(log10(abs(v))); m <- round(v / 10^e, 1)
  if (abs(m) >= 10) { m <- m / 10; e <- e + 1 }; sprintf("$%.1f\\times10^{%d}$", m, e) }, "")
q3 <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return(c(NA, NA, NA)); c(median(x), quantile(x, .25, names = FALSE), quantile(x, .75, names = FALSE)) }

# ---- raw results ----------------------------------------------------------------------------------------------------------
TB <- lapply(unlist(lapply(Sys.glob(file.path(TIMED, "c*/out.jsonl")), readLines)), jsonlite::fromJSON)
say("raw results: ", length(TB), " lines from ", length(Sys.glob(file.path(TIMED, "c*/out.jsonl"))), " cores")
TB <- Filter(function(r) !is.null(r$round), TB)
R <- data.frame(id = vapply(TB, g1, "", "id"), method = vapply(TB, g1, "", "method"), round = vapply(TB, function(r) as.integer(g1(r, "round")), 0L),
                status = vapply(TB, function(r) as.character(g1(r, "status")), ""), t = vapply(TB, function(r) as.numeric(g1(r, "total_median")), 0),
                tol = vapply(TB, function(r) as.character(g1(r, "tol")), ""), stringsAsFactors = FALSE)
R$scip_end <- vapply(TB, function(r) if (is.list(r$lower)) paste(r$lower$status, r$upper$status) else NA_character_, "")
R$scip_lim <- vapply(TB, function(r) is.list(r$lower) && any(c(r$lower$status, r$upper$status) == "timelimit"), TRUE)
R$scip_err <- vapply(TB, function(r) is.list(r$lower) && !all(c(r$lower$status, r$upper$status) %in% c("optimal", "timelimit")), TRUE)
R$cond <- man[R$id, "cond"]
say("status by round: "); say(paste(capture.output(print(table(R$status, R$round))), collapse = "\n"))
pre <- R[grepl("^PRE-", R$method), ]
say("PRE tasks reproducing the stored SCIP input exactly: ", sum(vapply(TB[grepl("^PRE-", R$method)], function(r) isTRUE(r$matches_instance), TRUE)), " of ", nrow(pre))

# ---- timings (rounds 1-5) -------------------------------------------------------------------------------------------------
T5 <- R[R$round <= 5, ]
T5$over <- T5$status %in% c("timeout", "skipped_r1_limit") | T5$scip_lim | (T5$status == "ok" & is.finite(T5$t) & T5$t > LIM)
T5$fail <- !T5$over & (T5$status != "ok" | T5$scip_err)
for (m in c("X", "T")) { sc <- T5[T5$method == paste0("SCIP-", m), ]; pp <- T5[T5$method == paste0("PRE-", m), c("id", "round", "t", "over", "fail")]
  k <- merge(sc, pp, by = c("id", "round"), suffixes = c("", ".pre")); k$t <- k$t + k$t.pre
  k$over <- k$over | k$over.pre | (is.finite(k$t) & k$t > LIM); k$fail <- !k$over & (k$fail | k$fail.pre)
  k$method <- paste0("SCIP-", m, "+PRE"); T5 <- rbind(T5, k[, names(T5)]) }
T5$tc <- ifelse(T5$over, LIM, T5$t); T5$tc[T5$fail] <- NA
D <- do.call(rbind, lapply(split(T5, list(T5$id, T5$method), drop = TRUE), function(d) data.frame(id = d$id[1], method = d$method[1], cond = d$cond[1],
      rounds = nrow(d), over_rounds = sum(d$over), fail = any(d$fail), t = median(d$tc, na.rm = TRUE),
      spread = if (sum(!d$over & !d$fail) >= 2) diff(quantile(d$tc[!d$over & !d$fail], c(.25, .75), names = FALSE)) / median(d$tc[!d$over & !d$fail]) else NA)))
D$status <- ifelse(D$fail, "error", ifelse(D$t >= LIM, "limit", "ok"))
say("instance-method pairs: ", nrow(D), "; ", paste(names(table(D$status)), table(D$status), collapse = ", "))
say("relative spread over rounds (IQR / median), finished pairs: median ", sprintf("%.3f", median(D$spread, na.rm = TRUE)), ", 90% quantile ",
    sprintf("%.3f", quantile(D$spread, .9, na.rm = TRUE)))
R1 <- Filter(function(r) identical(as.integer(r$round), 1L), TB)
r1v <- function(m, f) { L <- Filter(function(r) identical(r$method, m) && identical(r$status, "ok"), R1)
  setNames(vapply(L, function(r) as.numeric(g1(r, f)), 0), vapply(L, `[[`, "", "id")) }
cell <- function(d) { if (!nrow(d)) return("--"); x <- q3(d$t); k <- sum(d$status == "limit"); e <- sum(d$status == "error")
  s <- sg2(x[1]); if (k > 0 || e > 0) s <- paste0(s, " (", k, if (e > 0) paste0(", ", e, " err") else "", ")"); s }
cell_iqr <- function(d) { if (!nrow(d)) return("--"); x <- q3(d$t); k <- sum(d$status == "limit"); e <- sum(d$status == "error")
  s <- sprintf("%s [%s, %s]", sg2(x[1]), sg2(x[2]), sg2(x[3])); if (k > 0 || e > 0) s <- paste0(s, " (", k, if (e > 0) paste0(", ", e, " err") else "", ")"); s }
rng <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return("--"); f <- function(v) { k <- round(log2(v)); if (v >= 1e5 && v == 2^k) sprintf("$2^{%d}$", k) else format(v, big.mark = ",", scientific = FALSE) }   # 2^k only for exact powers of two
  if (min(x) == max(x)) f(min(x)) else paste0(f(min(x)), "--", f(max(x))) }
nX <- r1v("ENUM-X", "n_vertices"); eX <- r1v("ENUM-X", "n_edges"); fX <- r1v("ENUM-X", "n_faces2")
nTv <- r1v("ENUM-LP", "n_vertices"); eT <- r1v("ENUM-LP", "n_edges"); fT <- r1v("ENUM-LP", "n_faces2"); dT <- r1v("ENUM-LP", "dim")
lpsLP <- r1v("ENUM-LP", "lps"); lpsLX <- r1v("ENUM-LEX", "lps"); nF <- r1v("ENUM-LEX", "n_rows_or_facets"); dLX <- r1v("ENUM-LEX", "dim"); nTLX <- r1v("ENUM-LEX", "n_vertices")
ids_of <- function(c) man$id[man$cond == c]
nXof <- function(ids) { v <- nX[intersect(ids, names(nX))]; b2 <- ids[man[ids, "bench"] == "B2"]; c(v, setNames(man[b2, "nT"] * 2^(man[b2, "N"] - 4), b2))[ids] }
# Table 2 (main, B1) and Table S4 (supplement, B2): sizes and end-to-end median times (limits in parentheses)
ms_main <- c("ENUM-X", "ENUM-LP", "CERT", "SCIP-X+PRE", "SCIP-T+PRE")
bench_of <- function(c) man[ids_of(c)[1], "bench"]
rows2 <- vapply(CONDS[vapply(CONDS, bench_of, "") == "B1"], function(c) { ids <- ids_of(c); x <- man[ids[1], ]
  paste(c(c, x$N, rng(nXof(ids)), rng(man[ids, "nT"]), vapply(ms_main, function(m) cell(D[D$cond == c & D$method == m, ]), "")), collapse = " & ") }, "")
writeLines(paste0(rows2, " \\\\"), file.path(TAB, "table_times_rows.tex"))
rowsB2 <- vapply(CONDS[vapply(CONDS, bench_of, "") == "B2"], function(c) { ids <- ids_of(c); x <- man[ids[1], ]
  paste(c(x$N, x$nT, rng(nXof(ids)), vapply(ms_main, function(m) cell(D[D$cond == c & D$method == m, ]), "")), collapse = " & ") }, "")
writeLines(paste0(rowsB2, " \\\\"), file.path(TAB, "tabS_times_B2_rows.tex"))
# all methods and conditions: median, quartiles, limits and errors (repository record; not a table of the article)
ms_all <- c("ENUM-X", "ENUM-LP", "ENUM-LEX", "CERT", "PRE-X", "SCIP-X", "SCIP-X+PRE", "PRE-T", "SCIP-T", "SCIP-T+PRE")
TQ <- do.call(rbind, lapply(CONDS, function(c) do.call(rbind, lapply(ms_all, function(m) { d <- D[D$cond == c & D$method == m, ]
  if (!nrow(d)) return(data.frame(cond = c, method = m, instances = 0, median = NA, q1 = NA, q3 = NA, limit = NA, error = NA))
  x <- q3(d$t); data.frame(cond = c, method = m, instances = nrow(d), median = x[1], q1 = x[2], q3 = x[3], limit = sum(d$status == "limit"), error = sum(d$status == "error")) }))))
write.csv(TQ, file.path(TAB, "times_by_condition.csv"), row.names = FALSE)
# sizes and linear programs (round 1)
bound <- function(r, nf, nt) { cr <- 6 + sum(2 * (4 - 0:r)) + 4 * r; cr + nf + (r + 1) * (nt - r - 1) }
lpb <- vapply(names(lpsLX), function(id) lpsLX[[id]] / bound(dLX[[id]], nF[[id]], nTLX[[id]]), 0)
Sz <- do.call(rbind, lapply(CONDS, function(c) { ids <- ids_of(c); data.frame(cond = c, inst = length(ids), N = man[ids[1], "N"], rows = rng(man[ids, "rows"]),
  nX = rng(nXof(ids)), eX = rng(eX[intersect(ids, names(eX))]), fX = rng(fX[intersect(ids, names(fX))]), nT = rng(man[ids, "nT"]),
  eT = rng(eT[intersect(ids, names(eT))]), fT = rng(fT[intersect(ids, names(fT))]), lps = rng(lpsLP[intersect(ids, names(lpsLP))]),
  lex = rng(lpsLX[intersect(ids, names(lpsLX))]), lex_over_bound = if (any(ids %in% names(lpb))) max(lpb[intersect(ids, names(lpb))]) else NA) }))
write.csv(Sz, file.path(TAB, "sizes.csv"), row.names = FALSE); say("sizes:"); say(paste(capture.output(print(Sz, row.names = FALSE)), collapse = "\n"))
say("ENUM-LEX: linear programs / bound of Proposition S1: max ", sprintf("%.3f", max(lpb)), " over ", length(lpb), " instances (", sum(lpb <= 1), " within the bound)")
# projection share, paired ratios
tp <- r1v("ENUM-LP", "t_vertices_or_projection"); tt <- r1v("ENUM-LP", "total")
W <- reshape(D[, c("id", "method", "t", "status")], idvar = "id", timevar = "method", direction = "wide")
# ratios within blocks: R_ir = T_A / T_B in the same block (instance i, round r; SCIP end to end = PRE + SCIP of that
# block), R_i = median over the rounds, reported per condition as the median over the instances. An instance with a
# time over the limit in any of its rounds gives only a bound and is left out of the median (NA); blkr_c keeps it, with
# times over the limit counted as 360 s, to decide which method was faster.
blk <- function(a, b, censored = FALSE) { A <- T5[T5$method == a & !T5$fail, c("id", "round", "tc", "over")]; B <- T5[T5$method == b & !T5$fail, c("id", "round", "tc", "over")]
  k <- merge(A, B, by = c("id", "round")); if (!nrow(k)) return(setNames(rep(NA_real_, nrow(W)), W$id))
  k$r <- k$tc.x / k$tc.y; k$cens <- k$over.x | k$over.y
  v <- vapply(split(k, k$id), function(d) if (!censored && any(d$cens)) NA_real_ else median(d$r), 0); v[W$id] }
rat <- function(a, b) blk(a, b)
W$cond <- man[W$id, "cond"]; W$X_LP <- rat("ENUM-X", "ENUM-LP"); W$LEX_LP <- rat("ENUM-LEX", "ENUM-LP"); W$CERT_LP <- rat("CERT", "ENUM-LP")
W$SX_LP <- rat("SCIP-X+PRE", "ENUM-LP"); W$SX_LPc <- blk("SCIP-X+PRE", "ENUM-LP", censored = TRUE); W$ST_LP <- rat("SCIP-T+PRE", "ENUM-LP"); W$share <- (tp / tt)[W$id]
Rt <- do.call(rbind, lapply(CONDS, function(c) { w <- W[W$cond == c, ]; f <- function(x) if (all(is.na(x))) NA else median(x, na.rm = TRUE)
  data.frame(cond = c, X_over_LP = f(w$X_LP), LEX_over_LP = f(w$LEX_LP), CERT_over_LP = f(w$CERT_LP), SCIPX_over_LP = f(w$SX_LP), SCIPT_over_LP = f(w$ST_LP),
             LP_faster_than_SCIPX = sum(W$SX_LPc[W$cond == c] > 1, na.rm = TRUE), proj_share = f(w$share)) }))
write.csv(Rt, file.path(TAB, "ratios.csv"), row.names = FALSE); say("median paired ratios (instances with both finished) and projection share of ENUM-LP:")
say(paste(capture.output(print(Rt, digits = 3, row.names = FALSE)), collapse = "\n"))
# Fig. 1: B2a against N, B2b against n_T (per-instance medians over rounds; limits drawn at 360 s)
FM <- c("ENUM-X", "ENUM-LP", "CERT", "SCIP-X+PRE", "SCIP-T+PRE"); flab <- c("ENUM-X", "ENUM-LP", "CERT", "SCIP-X", "SCIP-T")
cols <- c("#2a6fbb", "#d1495b", "#333333", "#4f9d69", "#e59f3e"); pchs <- c(1, 2, 4, 0, 5); fill <- c(16, 17, 8, 15, 18); names(cols) <- names(pchs) <- names(fill) <- FM
fig <- function(file) {
  pdf(file, width = 7.2, height = 3.2); par(mfrow = c(1, 2), mar = c(4, 4, 1.5, 0.5), mgp = c(2.4, 0.7, 0), cex = 0.85)
  for (pn in 1:2) { cs <- if (pn == 1) c("N4_nT32", "N8_nT32", "N16_nT32", "N32_nT32") else c("N8_nT16", "N8_nT32", "N8_nT64", "N8_nT128", "N8_nT256")
    xv <- function(c) if (pn == 1) man[ids_of(c)[1], "N"] else man[ids_of(c)[1], "nT"]
    d <- D[D$cond %in% cs & D$method %in% FM, ]; d$x <- vapply(d$cond, xv, 0)
    plot(NA, xlim = range(d$x) * c(0.85, 1.18), ylim = c(min(d$t, na.rm = TRUE) * 0.7, LIM * 1.4), log = "xy", xaxt = "n", yaxt = "n",
         xlab = if (pn == 1) expression("dimension " * italic(N) * " (" * italic(n[T]) * " = 32)") else expression("vertices " * italic(n[T]) * " of " * italic(T(X)) * " (" * italic(N) * " = 8)"),
         ylab = "time per instance (s)", main = if (pn == 1) "(a) B2a" else "(b) B2b", font.main = 1, cex.main = 0.95)
    axis(1, at = sort(unique(d$x))); yt <- 10^(-3:3); axis(2, at = yt, labels = format(yt, scientific = FALSE, drop0trailing = TRUE), las = 1); abline(h = LIM, lty = 3, col = "grey50")
    for (k in seq_along(FM)) { m <- FM[k]; dd <- d[d$method == m, ]; if (!nrow(dd)) next; off <- 1.06^(k - 3)
      ov <- dd$t >= LIM; points(dd$x[!ov] * off, dd$t[!ov], pch = pchs[m], col = cols[m], cex = 0.6)
      if (any(ov)) points(dd$x[ov] * off, rep(LIM, sum(ov)), pch = fill[m], col = cols[m], cex = 0.75)   # over the limit, drawn at 360 s
      md <- tapply(dd$t, dd$x, median); lines(as.numeric(names(md)) * off, md, col = cols[m], lwd = 1.3) }
    text(max(d$x) * 1.18, LIM, "limit", pos = 1, cex = 0.7, col = "grey40", offset = 0.3)
    if (pn == 1) { legend("topleft", inset = c(0, 0.09), flab, col = cols, pch = pchs, lwd = 1.3, cex = 0.75, bty = "n")
      text(22.6, 90, "ENUM-X not run\nfor N = 16, 32", cex = 0.7, col = cols[["ENUM-X"]]) }
    ov <- d[d$method == "ENUM-X" & d$t >= LIM, ]   # filled marks: runs over the limit, labelled where they occur
    if (nrow(ov)) text(max(ov$x) * 1.06^(-2), LIM, "over the limit", pos = 3, offset = 0.35, cex = 0.7, col = cols[["ENUM-X"]]) }
  dev.off() }
fig(file.path(FIG, "fig_time_B2.pdf"))

# ---- accuracy -------------------------------------------------------------------------------------------------------------
enc <- list()
for (r in Filter(function(r) identical(r$method, "CERT") && identical(r$status, "ok"), TB)) if (is.null(enc[[r$id]])) enc[[r$id]] <- r[c("lower_lo", "lower_hi", "upper_lo", "upper_hi")]
for (f in Sys.glob("experiments/results/cert_ref/*.jsonl")) for (l in readLines(f)) { r <- jsonlite::fromJSON(l); if (identical(r$status, "ok") && is.null(enc[[r$id]])) enc[[r$id]] <- r[c("lower_lo", "lower_hi", "upper_lo", "upper_hi")] }
say("certified references: ", length(enc), " of ", nrow(man), " instances")
scip_rows <- function(RS, tag) do.call(rbind, lapply(RS, function(r) { if (!is.list(r$lower)) return(NULL); e <- enc[[r$id]]
  do.call(rbind, lapply(c("lower", "upper"), function(s) { x <- r[[s]]
    base <- data.frame(id = r$id, method = r$method, tol = tag, end = s, status = x$status, ref = !is.null(e), e_lo = NA, e_hi = NA, f_disc = NA, x_viol = NA)
    if (is.null(x$primal) || is.null(e)) return(base)
    lo <- as.double(Qn(e[[paste0(s, "_lo")]])); hi <- as.double(Qn(e[[paste0(s, "_hi")]]))
    eo <- if (s == "upper") c(x$primal - hi, x$primal - lo) else c(lo - x$primal, hi - x$primal)
    base$e_lo <- eo[1]; base$e_hi <- eo[2]; base$f_disc <- if (is.null(x$fx)) NA else x$primal - x$fx; base$x_viol <- x$viol %||% NA; base })) }))
SC <- Filter(function(r) grepl("^SCIP", r$method %||% "") && (identical(as.integer(r$round), 1L) || identical(as.integer(r$round), 6L)), TB)
S4 <- rbind(scip_rows(Filter(function(r) r$round == 1, SC), "default"), scip_rows(Filter(function(r) r$round == 6, SC), "tight"))
S4$opt <- S4$status == "optimal"; S4$cond <- man[S4$id, "cond"]
E <- do.call(rbind, lapply(split(S4, list(S4$method, S4$tol), drop = TRUE), function(d) { o <- d[d$opt & d$ref, ]
  data.frame(method = d$method[1], tol = d$tol[1], endpoints = nrow(d), optimal = sum(d$opt), limit = sum(d$status == "timelimit"),
             error = sum(!(d$status %in% c("optimal", "timelimit"))), no_ref = sum(d$opt & !d$ref),
             outside = sum(o$e_lo > 0), inside = sum(o$e_hi < 0), undecided = sum(!(o$e_lo > 0 | o$e_hi < 0)),
             med_abs = median(abs((o$e_lo + o$e_hi) / 2)), max_out = max(c(0, o$e_lo[o$e_lo > 0])), max_in = max(c(0, -o$e_hi[o$e_hi < 0]))) }))
write.csv(E, file.path(TAB, "accuracy.csv"), row.names = FALSE); write.csv(S4, file.path(TAB, "accuracy_endpoints.csv"), row.names = FALSE)
say("SCIP against the certified enclosures:"); say(paste(capture.output(print(E, digits = 3, row.names = FALSE)), collapse = "\n"))
tl <- function(t) if (t == "default") "Default" else "Tight"   # defined in Section 6.1
ord <- order(E$tol, -xtfrm(E$method))
writeLines(vapply(ord, function(i) with(E[i, ], paste0(paste(c(method, tl(tol), optimal, outside, tex_sci(med_abs), tex_sci(max_out), tex_sci(max_in)), collapse = " & "), " \\\\")), ""),
           file.path(TAB, "table_acc_rows.tex"))
o <- S4[S4$opt & S4$ref & is.finite(S4$f_disc), ]; sg <- ifelse(o$end == "upper", 1, -1)
o$form <- sg * o$f_disc; o$reev_lo <- o$e_lo - o$form; o$reev_hi <- o$e_hi - o$form
Dc <- do.call(rbind, lapply(split(o, list(o$method, o$tol), drop = TRUE), function(d) data.frame(method = d$method[1], tol = d$tol[1], endpoints = nrow(d),
      reev_inside = sum(d$reev_hi < 0), reev_out_1e12 = sum(d$reev_lo > 1e-12), med_reev = median(abs((d$reev_lo + d$reev_hi) / 2)), max_reev_out = max(c(0, d$reev_lo[d$reev_lo > 0])),
      med_form = median(abs(d$form)), max_form = max(abs(d$form)), max_viol = max(d$x_viol, na.rm = TRUE), viol_when_out = sum(d$reev_lo > 1e-12 & d$x_viol > 0, na.rm = TRUE))))
write.csv(Dc, file.path(TAB, "accuracy_decomposition.csv"), row.names = FALSE)
say("decomposition (form = reported - f(xhat), reev = f(xhat) - exact, oriented outward):"); say(paste(capture.output(print(Dc, digits = 3, row.names = FALSE)), collapse = "\n"))
od <- order(Dc$tol, -xtfrm(Dc$method))
writeLines(vapply(od, function(i) with(Dc[i, ], paste0(paste(c(method, tl(tol), reev_inside, tex_sci(med_reev), tex_sci(max_reev_out), tex_sci(med_form), tex_sci(max_form)), collapse = " & "), " \\\\")), ""),
           file.path(TAB, "tabS_accuracy_rows.tex"))
By <- do.call(rbind, lapply(split(S4[S4$opt & S4$ref, ], list(S4$method[S4$opt & S4$ref], S4$tol[S4$opt & S4$ref], S4$cond[S4$opt & S4$ref]), drop = TRUE), function(d)
  data.frame(method = d$method[1], tol = d$tol[1], cond = d$cond[1], endpoints = nrow(d), outside = sum(d$e_lo > 0), max_out = max(c(0, d$e_lo[d$e_lo > 0])))))
write.csv(By, file.path(TAB, "accuracy_by_condition.csv"), row.names = FALSE)
# floating-point enumerations against the enclosures (round 1)
fe <- do.call(rbind, lapply(Filter(function(r) grepl("^ENUM", r$method %||% "") && identical(r$status, "ok") && !is.null(enc[[r$id]]), R1), function(r) { e <- enc[[r$id]]
  lo <- function(s) as.double(Qn(e[[paste0(s, "_lo")]])); hi <- function(s) as.double(Qn(e[[paste0(s, "_hi")]]))
  data.frame(id = r$id, method = r$method, err = max(0, r$upper - hi("upper"), lo("upper") - r$upper, lo("lower") - r$lower, r$lower - hi("lower"))) }))
say("floating-point enumerations, round 1: largest distance to the enclosures ", paste(tapply(fe$err, fe$method, function(x) sprintf("%.2g", max(x))), names(tapply(fe$err, fe$method, max)), collapse = "; "),
    " (", nrow(fe), " results)")
close(out)
# copies for the manuscript (manuscript/tables, manuscript/figures)
if (dir.exists("manuscript/tables")) for (f in c("table_times_rows.tex", "table_acc_rows.tex", "tabS_times_B2_rows.tex", "tabS_accuracy_rows.tex"))
  file.copy(file.path(TAB, f), file.path("manuscript/tables", f), overwrite = TRUE)
if (dir.exists("manuscript/figures")) file.copy(file.path(FIG, "fig_time_B2.pdf"), "manuscript/figures/fig_time_B2.pdf", overwrite = TRUE)
