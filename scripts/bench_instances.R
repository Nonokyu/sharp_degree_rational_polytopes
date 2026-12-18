# bench_instances.R
# Freezes the benchmark instance set BEFORE any timed run.
# Families: default (ids 1..100, generator of scripts/check_exact_q.R), wide (5001..5050), degenerate (first 40
# compared instances of results/check_degenerate.csv), example2 (36 rows), scale (Lambda_A = Lambda_Y in
# {1.1, 1.5, 2, 4, Inf}, 10 each, seeds 9000 + id). Also draws the long-run subset (seed 20261209).
# Writes results/benchmark/instances.csv (doubles at 17 significant digits) and results/benchmark/long_subset.csv.
# Run: Rscript scripts/bench_instances.R
source("R/probabilities.R")
fmt <- function(x) trimws(formatC(x, digits = 17, format = "g"))
row <- function(fam, id, g) { for (v in c("n", "r", "plo", "phi")) g[[v]] <- setNames(unname(g[[v]]), Z_LABELS)   # pmin(1, x) drops names
  data.frame(key = paste0(fam, "_", id), family = fam, id = id,
  n_00 = fmt(g$n[["00"]]), n_01 = fmt(g$n[["01"]]), n_10 = fmt(g$n[["10"]]), n_11 = fmt(g$n[["11"]]),
  r_00 = fmt(g$r[["00"]]), r_01 = fmt(g$r[["01"]]), r_10 = fmt(g$r[["10"]]), r_11 = fmt(g$r[["11"]]),
  plo_00 = fmt(g$plo[["00"]]), plo_01 = fmt(g$plo[["01"]]), plo_10 = fmt(g$plo[["10"]]), plo_11 = fmt(g$plo[["11"]]),
  phi_00 = fmt(g$phi[["00"]]), phi_01 = fmt(g$phi[["01"]]), phi_10 = fmt(g$phi[["10"]]), phi_11 = fmt(g$phi[["11"]]),
  LY = fmt(g$LY), LA = fmt(g$LA), pairs = g$pairs, e = fmt(g$e)) }
## default and wide: generator of scripts/check_exact_q.R (extracted, not copied)
src <- readLines("scripts/check_exact_q.R"); i0 <- grep("^gen <- function", src); i1 <- grep("^if \\(family == \"degenerate\"\\)", src) - 1
out <- list()
family <- "default"; eval(parse(text = src[i0:i1])); for (id in 1:100) out[[length(out) + 1]] <- row("default", id, gen(id))
family <- "wide"; eval(parse(text = src[i0:i1])); for (id in 5001:5050) out[[length(out) + 1]] <- row("wide", id, gen(id))
## degenerate: generator of scripts/check_degenerate.R
src <- readLines("scripts/check_degenerate.R"); j0 <- grep("^fams <- ", src); j1 <- grep("^run <- function", src) - 1
eval(parse(text = src[j0:j1]))
ref <- read.csv("results/check_degenerate.csv"); ids <- head(ref$id[!is.na(ref$sound)], 40)
for (id in ids) out[[length(out) + 1]] <- row("degenerate", id, gen(id))
## example2
cert <- read.csv("results/certified_example2.csv"); inp <- read.csv("results/example2_inputs.csv")
for (k in seq_len(nrow(cert))) {
  c0 <- cert[k, ]; bx <- inp[inp$G_hi == c0$G_hi, ]; bx <- bx[match(c(0, 1, 10, 11), bx$z), ]
  g <- list(n = setNames(bx$n, Z_LABELS), r = setNames(bx$r, Z_LABELS), plo = setNames(bx$plo, Z_LABELS),
            phi = setNames(bx$phi, Z_LABELS), LY = c0$LY, LA = c0$LA, pairs = c0$pairs, e = 0.05)
  out[[length(out) + 1]] <- row("example2", k, g)
}
## scale: tightness of the Lambda cuts
Ls <- c(1.1, 1.5, 2, 4, Inf)
for (id in 1:50) {
  set.seed(9000 + id)
  n <- setNames(prop.table(rgamma(4, runif(1, 0.7, 4))), Z_LABELS); r <- setNames(runif(4, 0.05, 0.6), Z_LABELS)
  L <- Ls[(id - 1) %/% 10 + 1]
  g <- list(n = n, r = r, plo = r, phi = setNames(rep(1, 4), Z_LABELS), LY = L, LA = L, pairs = "same_y", e = 0.05)
  out[[length(out) + 1]] <- row("scale", id, g)
}
I <- do.call(rbind, out)
dir.create("results/benchmark", showWarnings = FALSE, recursive = TRUE)
write.csv(I, "results/benchmark/instances.csv", row.names = FALSE, quote = FALSE)
set.seed(20261209); long <- data.frame(key = sort(sample(I$key, 10)))
write.csv(long, "results/benchmark/long_subset.csv", row.names = FALSE, quote = FALSE)
cat(sprintf("instances: %d (%s)\nlong-run subset: %s\n", nrow(I), paste(names(table(I$family)), table(I$family), collapse = ", "),
            paste(long$key, collapse = ", ")))
