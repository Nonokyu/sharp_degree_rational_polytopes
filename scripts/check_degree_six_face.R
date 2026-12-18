# check_degree_six_face.R
# Floating-point companion of scripts/check_degree_six_face.py: the instance with a degree-six optimum at a
# candidate of type (iii), passed through the general enumeration prototype of scripts/check_general_theorem.R
# (its functions are read from that file; nothing else of it is run) and through its multistart local search.
#   X = {5/4 (1 - s1) <= 1 - s0 <= 2 (1 - s1), s1/2 <= s0 <= 4/5 s1},  d_1 = 3 s0 + 3 s1 - 4,  d_0 = 3 - 4 s0 - s1.
# Expected: maximum 0.173956649555 at a "face" candidate; minimum at a vertex.
# Run from the project root: Rscript scripts/check_degree_six_face.R
src <- readLines("scripts/check_general_theorem.R")
i0 <- grep("^## ---- polynomials", src); i1 <- grep("^gen_A <- function", src) - 1
TOL <- 1e-9; eval(parse(text = src[i0:i1]))
# rows G x <= h in x = (s0, s1):  1 - s0 >= 5/4 (1 - s1);  1 - s0 <= 2 (1 - s1);  s0 >= s1/2;  s0 <= 4/5 s1
G <- rbind(c(1, -5 / 4), c(-1, 2), c(-1, 1 / 2), c(1, -4 / 5)); h <- c(-1 / 4, 1, 0, 0)
pr <- list(G = G, h = h, s0 = c(0, 1, 0), s1 = c(0, 0, 1), d1 = c(-4, 3, 3), d0 = c(3, -4, -1))
en <- enumerate(pr); C <- data.frame(type = vapply(en$cand, `[[`, "", "type"), val = vapply(en$cand, `[[`, 0, "val"))
cat("vertices:\n"); print(en$V, digits = 6)
print(table(C$type))
iu <- which.max(C$val); il <- which.min(C$val)
cat(sprintf("enumeration: max %.12f (%s),  min %.12f (%s)\n", C$val[iu], C$type[iu], C$val[il], C$type[il]))
set.seed(1); smax <- search(pr, en$V, "max"); smin <- search(pr, en$V, "min")
cat(sprintf("multistart search: max %.12f,  min %.12f\n", smax, smin))
M <- 0.173956649555
ok <- abs(C$val[iu] - M) < 1e-10 && C$type[iu] == "face" && smax <= C$val[iu] + 1e-9 && abs(smax - M) < 1e-7 && smin >= C$val[il] - 1e-9
noface <- max(C$val[C$type != "face"])
cat(sprintf("largest candidate that is not of type (iii): %.12f (below the maximum by %.3e)\n", noface, C$val[iu] - noface))
cat(if (ok && noface < M - 1e-3) "ALL CHECKS PASSED\n" else "SOME CHECK FAILED\n"); quit(status = if (ok && noface < M - 1e-3) 0 else 1)
