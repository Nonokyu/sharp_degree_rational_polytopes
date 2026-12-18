# common.R -- shared loader for the formal experiments. Run every script from the project root.
# Loads the exact and compiled enumeration (R/enum_general_cpp.R, cpp/enum_kernels.cpp), the certified implementation
# (R/exact_T.R), and the generators of the earlier studies (gen_fp, gen_os, marker_problem), which are read from
# scripts/check_enum_cpp.R and scripts/check_enum_general.R rather than copied.
suppressMessages(library(gmp)); suppressMessages(library(jsonlite))
local({
  src <- readLines("scripts/check_enum_cpp.R"); cut <- grep('^if \\(stage == "verify"\\)', src)[1]
  a0 <- character(0)
  eval(parse(text = src[seq_len(cut - 1)]), envir = globalenv())
})
EXP <- "experiments"
INST_DIR <- Sys.getenv("DPB_INST", file.path(EXP, "instances"))
RES_DIR <- Sys.getenv("DPB_RES", file.path(EXP, "results"))

# exact rational -> string; vectors of bigq -> character
qchr <- function(x) as.character(x)
# the problem in the format of R/enum_general.R as plain character data (portable, hashable)
pr_char <- function(pr) list(G = if (is.matrix(pr$G)) lapply(seq_len(ncol(pr$G)), function(j) qchr(Qn(pr$G[, j]))) else lapply(pr$G, function(g) qchr(Qn(g))), h = qchr(Qn(pr$h)), s0 = qchr(Qn(pr$s0)), s1 = qchr(Qn(pr$s1)),
                             d0 = qchr(Qn(pr$d0)), d1 = qchr(Qn(pr$d1)), N = as.integer(pr$N))
pr_from_char <- function(pc) list(G = lapply(pc$G, Qn), h = Qn(pc$h), s0 = Qn(pc$s0), s1 = Qn(pc$s1), d0 = Qn(pc$d0), d1 = Qn(pc$d1),
                                  N = as.integer(pc$N))
pr_hash <- function(pc) { f <- tempfile(); on.exit(unlink(f)); writeLines(c(unlist(pc$G), pc$h, pc$s0, pc$s1, pc$d0, pc$d1, pc$N), f)
  unname(tools::md5sum(f)) }
num1 <- function(z) { z <- as.character(z); vapply(strsplit(z, "/"), function(u) if (length(u) == 2) as.numeric(u[1]) / as.numeric(u[2]) else as.numeric(u), 0) }
qnum <- function(z) as.double(Qn(z))      # correctly rounded conversion of exact rationals

load_instances <- function(sets = NULL) {
  fs <- list.files(INST_DIR, "^set_.*\\.rds$", full.names = TRUE)
  if (!is.null(sets)) fs <- fs[sub("^set_(.*)\\.rds$", "\\1", basename(fs)) %in% sets]
  L <- unlist(lapply(fs, readRDS), recursive = FALSE); names(L) <- vapply(L, `[[`, "", "id"); L
}
