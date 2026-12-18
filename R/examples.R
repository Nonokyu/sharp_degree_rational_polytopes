# examples.R
# Population-level synthetic examples shared by scripts and tests (no sampling).
# Example 2 was found by a seeded random search (seed 2027) and rounded.

# TP2 pattern law among U = 1: p(j,k) ∝ a_j b_k exp(g j k), g >= 0 (linear-by-linear => TP2)
tp2_table <- function(a, b, g) {
  p <- outer(a, b) * exp(g * outer(0:(length(a) - 1), 0:(length(b) - 1)))
  p / sum(p)
}

# Exact population law with binary U, OND sensitivity (pattern law depends on a only).
# pA_U = c(P(A=1|U=0), P(A=1|U=1)); pY[a+1, u+1] = P(Y=1 | A=a, U=u); pat[[a+1]] = U=1 pattern table.
# Returns n, r, hlo (lowest-level TP2 bound; stops if T-obs fails), tabs, true ATE, true pi.
make_population <- function(pU, pA_U, pY, pat) {
  n <- setNames(numeric(4), Z_LABELS); r <- hlo <- n; tabs <- list()
  m <- array(0, c(2, 2, 2))
  for (u in 0:1) for (a in 0:1) for (y in 0:1) {
    pu <- if (u == 1) pU else 1 - pU
    pa <- if (a == 1) pA_U[u + 1] else 1 - pA_U[u + 1]
    py <- if (y == 1) pY[a + 1, u + 1] else 1 - pY[a + 1, u + 1]
    m[a + 1, y + 1, u + 1] <- pu * pa * py
  }
  for (i in 1:4) {
    a <- Z_A[i]; y <- Z_Y[i]
    nz <- sum(m[a + 1, y + 1, ]); n[i] <- nz
    piz <- m[a + 1, y + 1, 2] / nz
    q <- piz * pat[[a + 1]]
    q[1, 1] <- q[1, 1] + (1 - piz)
    r[i] <- 1 - q[1, 1]
    tp <- tp2_stratum(q)
    if (tp$status != "ok") stop("TP2 rejected by observed cells in stratum ", Z_LABELS[i])
    hlo[i] <- tp$hlo
    tabs[[Z_LABELS[i]]] <- q
  }
  list(n = n, r = r, hlo = hlo, true_ate = gformula_ayu(m)$ate,
       true_pi = setNames(m[, , 2][cbind(Z_A + 1, Z_Y + 1)] / n, Z_LABELS), tabs = tabs)
}

example2_population <- function() {
  pat0b <- tp2_table(c(2.02, 0.70, 0.56), c(1, 0.57, 1.04), 0.20)
  pat1b <- tp2_table(c(3.45, 0.99, 1.07), c(1, 0.93, 0.35), 0.34)
  make_population(pU = 0.21, pA_U = c(0.27, 0.76),
                  pY = matrix(c(0.37, 0.07, 0.46, 0.26), 2, 2), pat = list(pat0b, pat1b))
}
