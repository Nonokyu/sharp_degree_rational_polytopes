# validation.R -- validation suite of experiments/PROTOCOL.md (items V1-V20). Untimed, run on arm64 (macOS).
# Instances: the 133 instances of dataset C of experiments/scripts/generate_instances.R (experiments/instances/validation/set_C_*.rds, unchanged; regression) and
# new cases for branches that C does not cover (defined below, exact rationals):
#   V_const     d_0 = d_1 = 0 on a polygon: f == 0, N_e == 0 on every edge (V3)
#   V_diag      marker model whose upper endpoint is the crude risk difference, attained on the diagonal s_0 = s_1 (V5)
#   V_lowdim    a polytope in R^3 with x_3 = x_1 (dimension 2): affine hull handling (V15)
#   V_open      marker model with pi_11 = 1 whose upper endpoint is not attained (application example EX4) (V17)
#   V_empty     contradictory rows: X empty (V18)
#   V_g1fail    s_0 ranges over [0, 3/2]: (G1) fails (V19)
#   V_cz        common zero (proof of Theorem 1): on the square faces x_3 = const, d_1 = (-1 - s_0)/20 and
#               d_0 = (-1 - s_0 + 2 s_1)/20 give phi_1(t) = (t - 2)/20 and phi_0(t) = -(t - 2)/20, which vanish together
#               at t = 2 inside the range of t, without vanishing identically (V6)
#   V_g2fail    s_0 = (5/3)(x_1 - 1/5) reaches 0 while s_1 > 0: (G2) fails, (G1) and (G3) hold (V19)
#   V_g3fail    x_2 <= x_1 <= 1/2, s_0 = (5/3)(x_1 - 1/5), s_1 = (5/6)(x_1 + x_2) - 1/3: s_a = 0 only at S = (0, 0), so
#               (G1), (G2) hold, but d_0 = 1/20 does not vanish there: (G3) fails (V19)
#   V_g4fail    s_0 = s_1 = 0 on X, d = 0: X lies in Sigma_0, (G4) fails (V19)
# Checks per instance (e1_one of experiments/scripts/run_untimed.R): (a) T(X) by linear
# programs and as the hull of the images of the vertices of X, identical vertex sets; (b) CERT on both, enclosures
# meet; (c) ENUM-X, ENUM-LP, ENUM-LEX against the enclosures; (d) threshold decisions; (e) known values; (f) a
# multistart local search; (g) for marker-model instances the marker-specific exact implementation (R/exact_q.R).
# Plus the branch counts of CERT (faces with S not injective, with phi_a == 0, with L == 0; edges with N_e == 0;
# candidate types) and, for V_empty and V_g1fail-V_g4fail, the status of every method; for V_cz, f on the line t = 2
# (s_0 = 2 s_1 - 1), which by the normal form is constant, chi(2)/2 = 1/10 (exact).
# Output: experiments/results/validation/validation.rds, validation_summary.csv.
source("experiments/scripts/common.R"); source("experiments/scripts/tasks.R"); enum_cpp_load()
cores <- if (length(commandArgs(TRUE))) as.integer(commandArgs(TRUE)[1]) else 8L
src <- readLines("experiments/scripts/run_untimed.R"); i0 <- grep("^I <- read.csv", src); i1 <- grep("^run_job <- function", src) - 1
eval(parse(text = src[i0:i1]))                                           # marker_args, exq_check, e1_one (and helpers)
dir.create("experiments/results/validation", showWarnings = FALSE, recursive = TRUE)
s4 <- function(x) setNames(x, Z_LABELS)
box3 <- function(extra_G = NULL, extra_h = NULL) {      # [1/5, 4/5]^3 as rows G x <= h (columns), plus extra rows
  rows <- list(); h <- list()
  for (j in 1:3) { g <- rep(0, 3); g[j] <- 1; rows[[length(rows) + 1]] <- g; h[[length(h) + 1]] <- "4/5"; g[j] <- -1; rows[[length(rows) + 1]] <- g; h[[length(h) + 1]] <- "-1/5" }
  if (!is.null(extra_G)) for (k in seq_along(extra_G)) { rows[[length(rows) + 1]] <- extra_G[[k]]; h[[length(h) + 1]] <- extra_h[k] }
  list(G = lapply(1:3, function(j) Qn(vapply(rows, `[`, 0, j))), h = Qn(unlist(h)), N = 3L)
}
fun <- function(...) Qn(c(...))
new_cases <- list(
  V_const = c(box3(), list(s0 = fun(0, 1, 0, 0), s1 = fun(0, 0, 1, 0), d0 = fun(0, 0, 0, 0), d1 = fun(0, 0, 0, 0))),
  V_lowdim = c(box3(list(c(1, 0, -1), c(-1, 0, 1)), c("0", "0")),
               list(s0 = fun(0, 1, 0, 0), s1 = fun(0, 0, 1, 0), d0 = fun("-1/50", "1/10", 0, "-1/20"), d1 = fun("1/40", 0, "-1/20", "1/25"))),
  V_empty = c(box3(list(c(1, 0, 0), c(-1, 0, 0)), c("3/10", "-1/2")),
              list(s0 = fun(0, 1, 0, 0), s1 = fun(0, 0, 1, 0), d0 = fun(0, 0, 0, "1/20"), d1 = fun(0, 0, "1/20", 0))),
  V_g1fail = c(box3(), list(s0 = fun("-1/4", "5/2", 0, 0), s1 = fun(0, 0, 1, 0), d0 = fun(0, 0, 0, "1/20"), d1 = fun(0, 0, "1/20", 0))),
  V_cz = c(box3(), list(s0 = fun(0, 1, 0, 0), s1 = fun(0, 0, 1, 0), d0 = fun("-1/20", "-1/20", "1/10", 0), d1 = fun("-1/20", "-1/20", 0, 0))),
  V_g2fail = c(box3(), list(s0 = fun("-1/3", "5/3", 0, 0), s1 = fun(0, 0, 1, 0), d0 = fun(0, 0, 0, 0), d1 = fun(0, 0, 0, "1/20"))),
  V_g3fail = c(box3(list(c(1, 0, 0), c(-1, 1, 0)), c("1/2", "0")),
               list(s0 = fun("-1/3", "5/3", 0, 0), s1 = fun("-1/3", "5/6", "5/6", 0), d0 = fun("1/20", 0, 0, 0), d1 = fun(0, 0, 0, 0))),
  V_g4fail = c(box3(), list(s0 = fun(0, 0, 0, 0), s1 = fun(0, 0, 0, 0), d0 = fun(0, 0, 0, 0), d1 = fun(0, 0, 0, 0))),
  V_diag = marker_problem(s4(c("3/10", "2/10", "2/10", "3/10")), s4(c("1/10", "2/10", "3/20", "3/10")), s4(c("1/10", "2/10", "3/20", "3/10")), s4(rep("1", 4)), 2, "3/2", "same_y", "1/20"),
  V_open = marker_problem(s4(c("3/10", "2/10", "2/10", "3/10")), s4(c("1/10", "2/10", "3/20", "3/10")), s4(c("1/10", "2/10", "3/20", "1")), s4(rep("1", 4)), 2, "3/2", "same_y", "1/20"))
marker_new <- list(V_diag = list(n = s4(c("3/10", "2/10", "2/10", "3/10")), r = s4(c("1/10", "2/10", "3/20", "3/10")), plo = s4(c("1/10", "2/10", "3/20", "3/10")), phi = s4(rep("1", 4)), LY = 2, LA = "3/2", pairs = "same_y", e = "1/20"),
                   V_open = list(n = s4(c("3/10", "2/10", "2/10", "3/10")), r = s4(c("1/10", "2/10", "3/20", "3/10")), plo = s4(c("1/10", "2/10", "3/20", "1")), phi = s4(rep("1", 4)), LY = 2, LA = "3/2", pairs = "same_y", e = "1/20"))
Cold <- Filter(function(o) identical(o$status, "ok"), (function() { Sys.setenv(DPB_INST = "experiments/instances/validation"); INST_DIR <<- "experiments/instances/validation"
  load_instances(c("C_cor", "C_Lzero", "C_phizero", "C_near", "C_multi", "C_sing", "C_nonsimple", "C_both")) })())
Lnew <- lapply(names(new_cases), function(nm) list(id = nm, dataset = "V", family = nm, pc = pr_char(new_cases[[nm]]), status = "ok"))
names(Lnew) <- names(new_cases)
counts_of <- function(o) { ce <- certified_bounds(pr_from_char(o$pc), keep_cand = TRUE); ty <- vapply(ce$cand, `[[`, "", "type")
  c(as.list(ce$counts), list(edges_Ne_zero = ce$counts[["edges"]] - ce$counts[["edge_polynomials"]], n_sqrt = sum(ty == "face_stationary_sqrt"),
    n_face = sum(ty == "face_stationary"), n_edge = sum(ty == "edge_stationary"), t1 = any(ty == "t_equals_1"), dim_T = ce$sizes[["dim"]],
    lower_type = paste(ce$lower_type, collapse = "+"), upper_type = paste(ce$upper_type, collapse = "+"),
    lower = as.character(ce$lower_enclosure), upper = as.character(ce$upper_enclosure))) }
status_all <- function(o) { pr <- pr_from_char(o$pc)
  st <- function(expr) tryCatch({ r <- expr; if (is.list(r) && !is.null(r$status)) r$status else "returned" }, error = function(e) paste("error:", conditionMessage(e)))
  list(id = o$id, CERT = st(certified_bounds(pr)), `ENUM-X` = st(gen_bounds_cpp(pr, "faces")), `ENUM-LP` = st(gen_bounds_cpp(pr, "direct")),
       `ENUM-LEX` = st(gen_bounds_cpp(pr, "direct", lex = TRUE)), `PRE-X` = st(scip_prep0(pr, "B")), `PRE-T` = st(scip_prep(pr, "T"))) }
run1 <- function(o) tryCatch({
  if (o$id %in% c("V_empty", "V_g1fail", "V_g2fail", "V_g3fail", "V_g4fail")) return(list(id = o$id, statuses = status_all(o)))
  r <- e1_one(o); r$counts <- counts_of(o)
  if (o$id == "V_cz") { s1 <- c(0.65, 0.7, 0.75); s0 <- 2 * s1 - 1; d1 <- (-1 - s0) / 20; d0 <- (-1 - s0 + 2 * s1) / 20
    fv <- (s0 - s1) * (d1 / (s1 * (1 - s1)) + d0 / (s0 * (1 - s0))); r$cz_line <- fv; r$cz_dev <- max(abs(fv - 1/10)) }
  if (o$id %in% names(marker_new)) { g <- marker_new[[o$id]]
    q <- exact_bounds(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e); rd <- Qn(marker_problem(g$n, g$r, g$plo, g$phi, g$LY, g$LA, g$pairs, g$e)$rd)
    r$exq <- list(status = q$status, lower_type = q$lower_type, upper_type = q$upper_type, lower_attained = q$lower_attained, upper_attained = q$upper_attained,
                  upper_meet = qmeet(q$upper_enclosure[1] - rd, q$upper_enclosure[2] - rd, r$cert$upper_lo, r$cert$upper_hi),
                  lower_meet = qmeet(q$lower_enclosure[1] - rd, q$lower_enclosure[2] - rd, r$cert$lower_lo, r$cert$lower_hi)) }
  r }, error = function(e) list(id = o$id, status = paste("error:", conditionMessage(e))))
ALL <- c(Cold, Lnew)
R <- parallel::mclapply(ALL, run1, mc.cores = cores, mc.preschedule = FALSE); names(R) <- names(ALL)
saveRDS(R, "experiments/results/validation/validation.rds")
g <- function(r, k) { v <- r[[k]]; if (is.null(v)) NA else v }
S <- do.call(rbind, lapply(R, function(r) { cn <- r$counts %||% list()
  data.frame(id = r$id, family = g(r, "family") %||% r$id, error = g(r, "status"),
    proj_identical = g(r, "projection_identical"), routes_meet = g(r, "cert_routes_meet"),
    diff_ENUM_X = g(r, "diff_ENUM-X"), diff_ENUM_LP = g(r, "diff_ENUM-LP"), diff_ENUM_LEX = g(r, "diff_ENUM-LEX"), diff_threshold = g(r, "diff_threshold"),
    known_lower = g(r, "known_lower_inside"), known_upper = g(r, "known_upper_inside"), known_upper_err = g(r, "known_upper_err"), known_type = g(r, "known_upper_type"),
    search_excess = g(r, "search_excess"),
    exq_meet = if (is.list(r$exq) && !is.null(r$exq$upper_meet)) isTRUE(r$exq$upper_meet && r$exq$lower_meet) else NA,
    exq_upper_attained = if (is.list(r$exq) && !is.null(r$exq$upper_attained)) r$exq$upper_attained else NA,
    exq_upper_type = if (is.list(r$exq) && !is.null(r$exq$upper_type)) paste(r$exq$upper_type, collapse = "+") else NA,
    dim_T = cn$dim_T %||% NA, faces_S_not_inj = cn$faces_S_not_injective %||% NA, faces_phi0 = cn$faces_phi_zero %||% NA, faces_L0 = cn$faces_L_zero %||% NA,
    edges_Ne0 = cn$edges_Ne_zero %||% NA, n_sqrt = cn$n_sqrt %||% NA, n_face = cn$n_face %||% NA, t1 = cn$t1 %||% NA,
    lower_type = cn$lower_type %||% NA, upper_type = cn$upper_type %||% NA,
    statuses = if (!is.null(r$statuses)) paste(names(r$statuses)[-1], unlist(r$statuses[-1]), sep = ": ", collapse = "; ") else NA) }))
write.csv(S, "experiments/results/validation/validation_summary.csv", row.names = FALSE)
cat(nrow(S), "instances\n"); print(S[S$family %in% names(new_cases) | !is.na(S$error), ], row.names = FALSE)
