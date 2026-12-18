# probabilities.R
# Probability-table utilities for the minimal binary model M0/M1.
#
# Conventions:
#   observed array  P(A, Y, W1, W2): dim c(2,2,2,2), index 1 = value 0, 2 = value 1
#   latent array    P(A, Y, U, W1, W2): dim c(2,2,2,2,2)
#   z = (a, y) labelled "00","01","10","11" (first digit = A, second = Y)
#   h[z] = P(U = 1, W1 = 0, W2 = 0 | Z = z)  (conditional on Z, as in the plan)
#   pi[z] = P(U = 1 | Z = z)
# No pseudocounts, no clipping: infeasible inputs raise errors or return a status.

Z_LABELS <- c("00", "01", "10", "11")
Z_A <- c(0L, 0L, 1L, 1L)
Z_Y <- c(0L, 1L, 0L, 1L)

obs_dimnames <- function() {
  list(A = c("0", "1"), Y = c("0", "1"), W1 = c("0", "1"), W2 = c("0", "1"))
}

latent_dimnames <- function() {
  list(A = c("0", "1"), Y = c("0", "1"), U = c("0", "1"),
       W1 = c("0", "1"), W2 = c("0", "1"))
}

validate_prob_array <- function(x, n_dim, tol = 1e-12) {
  if (!is.array(x) || length(dim(x)) != n_dim || any(dim(x) != 2L)) {
    stop("expected a 2^", n_dim, " array")
  }
  if (any(!is.finite(x))) stop("non-finite probability")
  if (any(x < -tol)) stop("negative probability: ", min(x))
  if (abs(sum(x) - 1) > tol) stop("probabilities do not sum to 1: ", sum(x))
  invisible(TRUE)
}

# Marginalise U out of a latent table.
latent_to_observed <- function(latent, tol = 1e-12) {
  validate_prob_array(latent, 5L, tol)
  obs <- apply(latent, c(1, 2, 4, 5), sum)
  dimnames(obs) <- obs_dimnames()
  obs
}

# Check the one-sided measurement assumption M0 on a latent table:
# P(W1 = 1 or W2 = 1, U = 0) = 0 exactly (structural zeros).
satisfies_m0 <- function(latent, tol = 0) {
  u0 <- latent[, , 1, , , drop = FALSE]
  pos <- sum(u0) - sum(latent[, , 1, 1, 1])
  pos <= tol
}

# Summaries of an observed table: p_z and q_jk(z) (conditional pattern probs).
obs_summary <- function(obs, tol = 1e-12) {
  validate_prob_array(obs, 4L, tol)
  p <- q00 <- q01 <- q10 <- q11 <- numeric(4)
  for (i in 1:4) {
    a <- Z_A[i] + 1L; y <- Z_Y[i] + 1L
    cell <- obs[a, y, , ]
    p[i] <- sum(cell)
    if (p[i] > 0) {
      q00[i] <- cell[1, 1] / p[i]; q01[i] <- cell[1, 2] / p[i]
      q10[i] <- cell[2, 1] / p[i]; q11[i] <- cell[2, 2] / p[i]
    } else {
      q00[i] <- q01[i] <- q10[i] <- q11[i] <- NA_real_
    }
  }
  names(p) <- names(q00) <- names(q01) <- names(q10) <- names(q11) <- Z_LABELS
  r <- q01 + q10 + q11
  list(p = p, q00 = q00, q01 = q01, q10 = q10, q11 = q11, r = r)
}

# Complete the latent table from an observed table and a vector h (conditional
# masses P(U=1, W=00 | z)). Errors if h is outside [0, q00(z)].
complete_latent <- function(obs, h, tol = 1e-12) {
  s <- obs_summary(obs, tol)
  if (length(h) != 4L) stop("h must have length 4 (z = 00,01,10,11)")
  latent <- array(0, dim = rep(2L, 5L), dimnames = latent_dimnames())
  for (i in 1:4) {
    a <- Z_A[i] + 1L; y <- Z_Y[i] + 1L
    if (s$p[i] == 0) {
      if (!is.na(h[i]) && h[i] != 0) stop("h must be 0/NA in empty stratum ", Z_LABELS[i])
      next
    }
    if (h[i] < -tol || h[i] > s$q00[i] + tol) {
      stop("h[", Z_LABELS[i], "] = ", h[i], " outside [0, q00] = [0, ", s$q00[i], "]")
    }
    latent[a, y, 2, , ] <- obs[a, y, , ]           # U = 1 gets every positive pattern
    latent[a, y, 2, 1, 1] <- h[i] * s$p[i]         # plus h of the all-negative pattern
    latent[a, y, 1, 1, 1] <- obs[a, y, 1, 1] - h[i] * s$p[i]
  }
  latent
}

# Latent (A, Y, U) masses m[a, y, u] from a latent table.
ayu_masses <- function(latent) {
  m <- apply(latent, c(1, 2, 3), sum)
  dimnames(m) <- list(A = c("0", "1"), Y = c("0", "1"), U = c("0", "1"))
  m
}

# Arm-level summaries from n_z = P(A = a, Y = y) (named by Z_LABELS).
arm_summary <- function(n) {
  n0 <- n[["00"]] + n[["01"]]
  n1 <- n[["10"]] + n[["11"]]
  eps0 <- if (n0 > 0) n[["01"]] / n0 else NA_real_
  eps1 <- if (n1 > 0) n[["11"]] / n1 else NA_real_
  list(n0 = n0, n1 = n1, eps0 = eps0, eps1 = eps1, rd = eps1 - eps0)
}
