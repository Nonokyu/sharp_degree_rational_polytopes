# numbers.R -- the numbers of the experiments quoted in the text of the manuscript and the supplement that are not in a table,
# computed from the raw results ($TIMED_RESULTS, default experiments/results/timed: c*/{out.jsonl,windows.jsonl,control.log}) and the instance
# manifest. Writes experiments/tables/numbers.txt. Usage (project root): Rscript experiments/scripts/numbers.R
suppressMessages(library(jsonlite))
out <- file("experiments/tables/numbers.txt", "w"); say <- function(...) { cat(..., "\n", sep = ""); cat(..., "\n", sep = "", file = out) }
f3 <- function(x) formatC(signif(x, 3), digits = 3, format = "fg", flag = "#")
man <- read.csv("experiments/instances/manifest.csv", stringsAsFactors = FALSE); rownames(man) <- man$id
man$cnd <- ifelse(man$bench == "B1", man$family, sprintf("N%d_nT%s", man$N, man$nT))
TIMED <- Sys.getenv("TIMED_RESULTS", "experiments/results/timed")
TB <- lapply(unlist(lapply(Sys.glob(file.path(TIMED, "c*/out.jsonl")), readLines)), fromJSON)
g <- function(r, f) { v <- r[[f]]; if (is.null(v) || length(v) != 1) NA else v }
R <- data.frame(id = vapply(TB, g, "", "id"), method = vapply(TB, g, "", "method"), round = vapply(TB, function(r) as.integer(g(r, "round")), 0L),
                status = vapply(TB, function(r) as.character(g(r, "status")), ""), t = vapply(TB, function(r) as.numeric(g(r, "total_median")), 0),
                reps = vapply(TB, function(r) as.numeric(g(r, "reps")), 0), core = vapply(TB, function(r) as.numeric(g(r, "core")), 0),
                ratio = vapply(TB, function(r) as.numeric(g(r, "sentinel_ratio")), 0), ended = vapply(TB, function(r) as.character(g(r, "ended")), ""),
                stringsAsFactors = FALSE)
R$cnd <- man[R$id, "cnd"]

say("== tasks")
say("results ", nrow(R), "; status ", paste(names(table(R$status)), table(R$status), collapse = ", "))
say("timeouts: ", paste(unique(paste(R$method, R$cnd, "round", R$round)[R$status == "timeout"]), collapse = "; "))
say("tasks repeated three times (first run < 1 s): ", sum(R$reps == 3, na.rm = TRUE), " of ", sum(!is.na(R$reps)))
ok <- R[R$status == "ok" & R$round <= 5 & is.finite(R$t), ]
sp <- do.call(rbind, lapply(split(ok, list(ok$id, ok$method), drop = TRUE), function(d) if (nrow(d) >= 2)
  data.frame(m = median(d$t), s = diff(quantile(d$t, c(.25, .75), names = FALSE)) / median(d$t)) else NULL))
sp <- sp[sp$m >= 0.1, ]
say("spread over rounds, instance-method pairs with median >= 0.1 s: ", nrow(sp), " pairs; IQR/median median ", f3(median(sp$s)), ", 90% quantile ", f3(quantile(sp$s, .9)))

say("== shared server (control logs, windows)")
W <- do.call(rbind, lapply(Sys.glob(file.path(TIMED, "c*/windows.jsonl")), function(f) { L <- lapply(readLines(f), fromJSON)
  L <- Filter(function(x) !is.null(x$event), L)
  data.frame(core = basename(dirname(f)), event = vapply(L, `[[`, "", "event"), ratio = vapply(L, function(x) if (is.null(x$ratio)) NA else as.numeric(x$ratio), 0),
             time = vapply(L, function(x) as.numeric(x$time), 0)) }))
CL <- unlist(lapply(Sys.glob(file.path(TIMED, "c*/control.log")), readLines))
say("log lines: windows opened ", length(grep("window [0-9]+ opened", CL)), "; rejected by sentinel ", length(grep("rejected by sentinel", CL)),
    " (of which sentinel interrupted, None: ", length(grep("rejected by sentinel None", CL)), "); sentinel drift requeues ", length(grep("sentinel drift", CL)),
    "; closing sentinel failed ", length(grep("closing sentinel failed", CL)), "; blocks discarded for interference ", length(grep("block discarded", CL)),
    "; worker start-up failures ", length(grep("worker start failed", CL)))
say("blocks requeued after a failed sentinel: ", sum(as.integer(sub(".*requeue ([0-9]+) blocks.*", "\\1", grep("requeue [0-9]+ blocks", CL, value = TRUE)))))
say("sentinel ratios of the saved results: ", f3(min(R$ratio, na.rm = TRUE)), " to ", f3(max(R$ratio, na.rm = TRUE)))
reg <- rep("PROTOCOL_TIMED_RUN baselines, two-sided 10 %", nrow(R))  # first run (experiments/results/timed): -
say("results by baseline regime: ", paste(names(table(reg)), table(reg), sep = " ", collapse = "; "))
say("results on a core other than the original: ", local({ own <- unlist(lapply(Sys.glob("experiments/config/tasks_c*.jsonl"), function(f) { k <- sub(".*_c([0-9]+)\\.jsonl", "\\1", f)
  L <- lapply(readLines(f), fromJSON); setNames(rep(k, length(L)), vapply(L, `[[`, "", "task_id")) }))
  tid <- vapply(TB, g, "", "task_id"); sum(!is.na(R$core) & as.character(R$core) != own[tid]) }))
say("first and last result: ", min(R$ended, na.rm = TRUE), " / ", max(R$ended, na.rm = TRUE))

say("== projection: ENUM-LEX against ENUM-LP (round 1)")
r1 <- function(m, f) { L <- Filter(function(r) identical(r$method, m) && identical(as.integer(r$round), 1L) && identical(r$status, "ok"), TB)
  setNames(vapply(L, function(r) as.numeric(g(r, f)), 0), vapply(L, `[[`, "", "id")) }
lpLP <- r1("ENUM-LP", "lps"); lpLX <- r1("ENUM-LEX", "lps"); tpLP <- r1("ENUM-LP", "t_vertices_or_projection"); tpLX <- r1("ENUM-LEX", "t_vertices_or_projection")
ppLP <- r1("ENUM-LP", "projection_points"); ppLX <- r1("ENUM-LEX", "projection_points"); nvLP <- r1("ENUM-LP", "n_vertices"); nvLX <- r1("ENUM-LEX", "n_vertices")
ids <- intersect(names(lpLP), names(lpLX))
say("instances ", length(ids), "; points found that are not vertices of T(X): ENUM-LP in ", sum(ppLP[ids] > nvLP[ids]), ", ENUM-LEX in ", sum(ppLX[ids] > nvLX[ids]),
    "; same vertex count in ", sum(nvLP[ids] == nvLX[ids]))
cm <- man[ids, "cnd"]
q <- tapply(lpLX[ids] / lpLP[ids], cm, median); say("median ratio of linear programs LEX/LP by condition: ", paste(names(q), f3(q), collapse = ", "))
q <- tapply(tpLX[ids] / tpLP[ids], cm, median); say("median ratio of projection times LEX/LP by condition (round 1): ", paste(names(q), f3(q), collapse = ", "))

say("== SCIP")
k0 <- r1("PRE-X", "kappa0"); k1 <- r1("PRE-T", "kappa"); ii <- intersect(names(k0), names(k1))
say("kappa0 / kappa: B1 ", f3(min(k0[ii][man[ii, "bench"] == "B1"] / k1[ii][man[ii, "bench"] == "B1"])), "-", f3(max(k0[ii][man[ii, "bench"] == "B1"] / k1[ii][man[ii, "bench"] == "B1"])),
    "; B2 ", f3(min(k0[ii][man[ii, "bench"] == "B2"] / k1[ii][man[ii, "bench"] == "B2"])), "-", f3(max(k0[ii][man[ii, "bench"] == "B2"] / k1[ii][man[ii, "bench"] == "B2"])))
st <- do.call(rbind, lapply(Filter(function(r) grepl("^SCIP", r$method) && is.list(r$lower), TB), function(r)
  data.frame(method = r$method, round = r$round, end = c("lower", "upper"), status = c(r$lower$status, r$upper$status), cnd = man[r$id, "cnd"], id = r$id)))
say("SCIP endpoint status by round: "); say(paste(capture.output(print(table(paste(st$method, ifelse(st$round == 6, "tight", "default")), st$status))), collapse = "\n"))
say("tight time limits by condition: "); say(paste(capture.output(print(table(st$cnd[st$round == 6 & st$status == "timelimit"], st$method[st$round == 6 & st$status == "timelimit"]))), collapse = "\n"))
say("tight non-optimal non-limit: ", paste(unique(paste(st$method, st$id, st$end, st$status)[st$round == 6 & !(st$status %in% c("optimal", "timelimit"))]), collapse = "; "))
say("default rounds 1-5: endpoints at the limit ", sum(st$round <= 5 & st$status == "timelimit"), "; other non-optimal ", sum(st$round <= 5 & !(st$status %in% c("optimal", "timelimit"))))

say("== accuracy by condition (default, largest outward error)")
A <- read.csv("experiments/tables/accuracy_endpoints.csv", stringsAsFactors = FALSE); A$cnd <- man[A$id, "cnd"]
for (m in c("SCIP-X", "SCIP-T")) for (tl in c("default", "tight")) { a <- A[A$method == m & A$tol == tl & A$status == "optimal" & A$ref, ]
  q <- tapply(a$e_lo, a$cnd, max); say(m, " ", tl, ": max outward by condition: ", paste(names(q), f3(q), collapse = ", ")) }
a <- A[A$tol == "default" & A$status == "optimal", ]; say("default: largest outward error outside OS2: ", f3(max(a$e_lo[a$cnd != "OS2"])), "; in OS2: ", f3(max(a$e_lo[a$cnd == "OS2"])))

say("== end to end against ENUM-LP (median times over rounds, per instance)")
E2 <- read.csv("experiments/tables/ratios.csv", stringsAsFactors = FALSE); say(paste(capture.output(print(E2, digits = 3, row.names = FALSE)), collapse = "\n"))
close(out)
