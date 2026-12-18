# check_singular_faces.R
# Polytopes in which the singular set has positive dimension (Appendix C.7 of the Supplementary Material). Both implementations for general polytopes (R reference and
# compiled version), both routes, against a multistart local search over convex combinations of vertices.
#   family S1: X = [0,1]^3 cut by two random rows that involve x3 and keep x1 = x2 in {0, 1}, 0 <= x3 <= 1/2; s0 = 1/10 + 9/20 (x1 + x2),
#              s1 = 1/5 + 2/5 (x1 + x2); Sigma_1 = X cap {x1 = x2 = 1} is a segment, Sigma_0 is empty;
#              d_a = alpha_a (1 - x1) + beta_a (1 - x2).
#   family S01: same cube and cuts; s0 = (x1 + x2)/2, s1 = (1/2 + e) x1 + (1/2 - e) x2; Sigma_0 = {x1 = x2 = 0} and
#              Sigma_1 = {x1 = x2 = 1} are segments; d_a = c_a (x1 - x2).
# Usage: Rscript scripts/check_singular_faces.R [n]   (output: results/singular_faces.csv)
src <- readLines("scripts/check_enum_general.R"); cut <- grep('^if \\(stage == "small"\\)', src)[1]
a <- character(0); eval(parse(text = src[seq_len(cut - 1)]))          # sources, local_search
source("R/enum_general_cpp.R"); enum_cpp_load()
n <- if (length(commandArgs(TRUE))) as.integer(commandArgs(TRUE)[1]) else 50L
rq <- function(lo, hi) sprintf("%d/100", sample(lo:hi, 1))
make <- function(fam, id) {
  set.seed(97000 + 1000 * (fam == "S01") + id)
  G <- rbind(diag(3), -diag(3)); h <- c("1", "1", "1", "0", "0", "0")
  # two cuts that involve x3 and keep the segments {x1 = x2 = 0} and {x1 = x2 = 1} for x3 in [0, 1/2]
  keep <- rbind(c(0, 0, 0), c(0, 0, 1/2), c(1, 1, 0), c(1, 1, 1/2))
  for (k in 1:2) { g <- c(sample(-3:3, 2, replace = TRUE), sample(c(-2, -1, 1, 2), 1))
    hk <- max(sum(pmax(g, 0)) * 4 - sample(1:3, 1), ceiling(4 * max(keep %*% g))); G <- rbind(G, g); h <- c(h, sprintf("%d/4", hk)) }
  if (fam == "S1") {
    al <- c(rq(-90, 90), rq(-90, 90)); be <- c(rq(-90, 90), rq(-90, 90))
    pr <- list(G = G, h = h, s0 = c("1/10", "9/20", "9/20", "0"), s1 = c("1/5", "2/5", "2/5", "0"),
               d0 = Qn(c(0, 0, 0, 0)) + 0, d1 = 0)
    lin <- function(a, b) c(Qn(a) + Qn(b), -Qn(a), -Qn(b), Qn("0"))
    pr$d0 <- lin(al[1], be[1]); pr$d1 <- lin(al[2], be[2])
  } else {
    e <- rq(5, 40); cc <- c(rq(-90, 90), rq(-90, 90))
    pr <- list(G = G, h = h, s0 = c("0", "1/2", "1/2", "0"), s1 = c(Qn("0"), Qn("1/2") + Qn(e), Qn("1/2") - Qn(e), Qn("0")),
               d0 = c(Qn("0"), Qn(cc[1]), -Qn(cc[1]), Qn("0")), d1 = c(Qn("0"), Qn(cc[2]), -Qn(cc[2]), Qn("0")))
  }
  pr$N <- 3L; pr
}
res <- list()
for (fam in c("S1", "S01")) for (id in seq_len(n)) {
  pr <- make(fam, id)
  A <- tryCatch(gen_bounds(pr, "faces"), error = function(err) list(status = paste("error:", conditionMessage(err))))
  if (A$status != "ok") { res[[length(res) + 1]] <- data.frame(family = fam, id = id, status = A$status); next }
  B <- gen_bounds(pr, "projection"); C <- gen_bounds_cpp(pr, "faces"); D <- gen_bounds_cpp(pr, "projection")
  vr <- poly_vrep(pr$G, pr$h); V <- vr$Vd; af <- function(cf) { cf <- as.double(Qn(cf)); cf[1] + as.vector(V %*% cf[-1]) }
  Td <- cbind(af(pr$s0), af(pr$s1), af(pr$d0), af(pr$d1))
  # singular vertices from the exact values (the double values of s can differ from 0 or 1 by rounding)
  aq <- function(cf) { cf <- Qn(cf); v <- rep(cf[1], nrow(V)); for (k in 1:3) v <- v + cf[k + 1] * vr$V[[k]]; v }
  e0 <- aq(pr$s0); e1 <- aq(pr$s1); one <- as.logical(e0 == 1 & e1 == 1); zero <- as.logical(e0 == 0 & e1 == 0); sing <- one | zero
  Td[one, 1:2] <- 1; Td[zero, 1:2] <- 0
  sdim <- function(w) { if (sum(w) <= 1) return(sum(w) - 1L); qr(sweep(V[w, , drop = FALSE], 2, V[which(w)[1], ]))$rank }
  set.seed(id); smax <- local_search(Td, sing, "max"); smin <- local_search(Td, sing, "min")
  vals <- c(A$lower, A$upper, B$lower, B$upper, C$lower, C$upper, D$lower, D$upper)
  res[[length(res) + 1]] <- data.frame(family = fam, id = id, status = "ok", vertices = nrow(V),
    dim_sigma1 = sdim(one), dim_sigma0 = sdim(zero),
    lower = A$lower, upper = A$upper, max_impl_diff = max(abs(vals[c(1, 3, 5, 7)] - A$lower), abs(vals[c(2, 4, 6, 8)] - A$upper)),
    search_excess = max(smax - A$upper, A$lower - smin), search_short = max(A$upper - smax, smin - A$lower),
    lower_type = A$lower_type, upper_type = A$upper_type)
}
nm <- unique(unlist(lapply(res, names))); R <- do.call(rbind, lapply(res, function(d) { d[setdiff(nm, names(d))] <- NA; d[nm] }))
write.csv(R, "results/singular_faces.csv", row.names = FALSE)
for (f in unique(R$family)) { x <- R[R$family == f & R$status == "ok", ]
  cat(sprintf("%s: %d instances (%d ok); singular faces of dimension (Sigma_1, Sigma_0): %s | max difference between the four implementations/routes %.1e | search above the enumeration by at most %.1e; short by more than 1e-6 in %d | optimum types: %s\n",
      f, sum(R$family == f), nrow(x), paste(names(table(paste(x$dim_sigma1, x$dim_sigma0))), table(paste(x$dim_sigma1, x$dim_sigma0)), collapse = " "),
      max(x$max_impl_diff), max(x$search_excess), sum(x$search_short > 1e-6), paste(names(table(c(x$lower_type, x$upper_type))), table(c(x$lower_type, x$upper_type)), collapse = " "))) }
if (any(R$status != "ok")) print(table(R$family, R$status))
