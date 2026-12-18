# examples_round.R -- selection of a large-loss example from the earlier wide family (experiments/PROTOCOL.md, application
# examples): for the wide instances with the largest certified losses, the inputs are rounded to short decimals
# (n to 3 decimals with the sum kept at 1, r to 3 decimals, 1 - phi to one significant digit; e unchanged) and the loss
# is certified again on the rounded input. Prints the results; the chosen input is written into examples.R by hand.
source("experiments/scripts/common.R"); source("experiments/scripts/tasks.R"); enum_cpp_load()
src <- readLines("experiments/scripts/generate_instances.R"); i0 <- grep("^gen_wide <- function", src); i1 <- grep("^# ---- dataset B", src) - 1
eval(parse(text = src[i0:i1]))
r3 <- function(x) sprintf("%.3f", x)
n3 <- function(n) { k <- round(1000 * n); k[which.max(k)] <- k[which.max(k)] + 1000 - sum(k); sprintf("%.3f", k / 1000) }
p1 <- function(phi) { u <- 1 - phi; sprintf("%.*f", pmax(1, -floor(log10(u))), 1 - signif(u, 1)) }
for (id in c(5119, 5142, 5041, 5001, 5248, 5195, 5213, 5286, 5035, 5020)) { g <- gen_wide(id)
  a <- list(n = n3(g$n), r = r3(g$r), phi = p1(g$phi), e = as.character(g$e))
  pr <- marker_problem(setNames(a$n, Z_LABELS), setNames(a$r, Z_LABELS), setNames(a$r, Z_LABELS), setNames(a$phi, Z_LABELS), Inf, Inf, "same_y", a$e)
  if (is.null(pr)) { cat(id, "empty\n"); next }
  o <- list(id = id, pc = pr_char(pr)); ab <- ablation_T(o)
  cat(sprintf("%d n=%s r=%s phi=%s e=%s | max %s %.3g (%s) | min %s %.3g (%s)\n", id, paste(a$n, collapse = ","), paste(a$r, collapse = ","), paste(a$phi, collapse = ","), a$e,
      ab$max$verdict, ab$max$d_lo_num %||% 0, ab$upper_type, ab$min$verdict, ab$min$d_lo_num %||% 0, ab$lower_type))
}
