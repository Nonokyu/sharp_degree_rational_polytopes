# enum_general_cpp.R
# Compiled version of gen_bounds (R/enum_general.R), for timing. Same problem format, same output fields.
# The exact part uses cddlib (double description method, GMP rationals) for the vertices of X and for the convex
# hull in R^4 (route "direct": T(X) by exact linear programs over X, k_project); edges, two-dimensional faces and candidates are computed by cpp/enum_kernels.cpp.
# R/enum_general.R remains the reference: scripts/check_enum_cpp.R compares the two instance by instance.
# Requires R/exact_q.R and R/polytope.R (for Qn and qcols), Rcpp, a C++17 compiler, GMP and cddlib.
#
# Paths of the libraries: environment variables ENUM_GMP_PREFIX and ENUM_CDD_PREFIX, default the Homebrew prefixes.

enum_cpp_load <- function(rebuild = FALSE, verbose = FALSE) {
  if (!rebuild && exists("k_candidates", mode = "function")) return(invisible(TRUE))
  gmpp <- Sys.getenv("ENUM_GMP_PREFIX", "/opt/homebrew"); cddp <- Sys.getenv("ENUM_CDD_PREFIX", "/opt/homebrew/opt/cddlib")
  old <- Sys.getenv(c("PKG_CPPFLAGS", "PKG_LIBS"), unset = NA)
  Sys.setenv(PKG_CPPFLAGS = sprintf("-I%s/include -I%s/include", gmpp, cddp),
             PKG_LIBS = sprintf("-L%s/lib -lcddgmp -L%s/lib -lgmpxx -lgmp $(LAPACK_LIBS) $(BLAS_LIBS)", cddp, gmpp))
  on.exit(for (k in names(old)) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, as.list(old[k])))
  dir.create("cpp/build", showWarnings = FALSE, recursive = TRUE)
  Rcpp::sourceCpp("cpp/enum_kernels.cpp", cacheDir = "cpp/build", rebuild = rebuild, verbose = verbose, env = globalenv())
  invisible(TRUE)
}

# the rows (h, -G) and the functionals as character matrices of exact rationals
enum_cpp_input <- function(pr) {
  Gc <- qcols(pr$G); hq <- Qn(pr$h); N <- length(Gc)
  for (nm in c("s0", "s1", "d0", "d1")) if (length(pr[[nm]]) != N + 1L) stop("functional ", nm, " must have length N + 1 = ", N + 1L)
  if (length(hq) != length(Gc[[1]])) stop("h must have one entry per row of G")
  A <- cbind(as.character(hq), do.call(cbind, lapply(Gc, function(col) as.character(-col))))
  Fm <- do.call(rbind, lapply(list(pr$s0, pr$s1, pr$d0, pr$d1), function(cf) as.character(Qn(cf))))
  list(A = A, F = Fm)
}

gen_bounds_cpp <- function(pr, route = c("faces", "projection", "direct"), check = FALSE, hull_method = 1L, lex = FALSE, exact_flags = TRUE) {
  # exact_flags: the decisions whether N_e, phi_1, phi_0 or L vanish identically and whether S is injective on a
  # two-dimensional face are taken in exact rational arithmetic (k_exact_flags) instead of by relative thresholds.
  route <- match.arg(route); enum_cpp_load()
  inp <- enum_cpp_input(pr)                                  # conversion of the input is not timed
  t0 <- proc.time()[["elapsed"]]
  if (route == "direct") {
    # T(X) by linear programs over X (k_project), without the vertices of X
    pj <- k_project(inp$A, inp$F, lex = lex); t1 <- proc.time()[["elapsed"]]
    if (pj$status != "ok") return(list(status = pj$status))
    tv <- k_tcheck(pj$ptr); nv <- pj$npts; vr <- NULL
  } else {
    vr <- k_vrep(inp$A); t1 <- proc.time()[["elapsed"]]
    if (vr$status != "ok") return(list(status = vr$status))
    tv <- k_tvalues(vr$ptr, inp$F); nv <- vr$nv
  }
  if (!all(is.finite(tv$Td))) stop("a value of s_a or d_a at a vertex is outside the range of double precision")
  if (!tv$g1) stop("(G1) fails at a vertex")
  if (!tv$g2) stop("(G2) fails at a vertex")
  if (!tv$g3) stop("(G3) fails at a singular vertex")
  if (tv$n_one == nv || tv$n_zero == nv) return(list(status = "degenerate_only"))
  if (route == "faces") {
    dimX <- k_dim(vr$ptr, vr$inc); fg <- k_face_graph(vr$inc, dimX, check); t2 <- proc.time()[["elapsed"]]
    t2b <- proc.time()[["elapsed"]]; fl <- if (exact_flags) k_exact_flags(vr$ptr, seq_len(nv), fg$edges, fg$faces) else NULL; t2c <- proc.time()[["elapsed"]]
    cd <- k_candidates(tv$Td, tv$sing, fg$edges, fg$faces, fl$edge_nonzero, fl$face_code, fl$face_coef)
    sizes <- c(vertices = nv, edges = nrow(fg$edges), faces2 = length(fg$faces), dim = dimX, rows = nrow(inp$A), N = ncol(inp$A) - 1L)
  } else {
    ptr <- if (route == "direct") pj$ptr else vr$ptr
    hh <- k_hull(ptr, hull_method); fg <- k_face_graph(hh$inc, hh$dim, check); t2 <- proc.time()[["elapsed"]]
    t2b <- proc.time()[["elapsed"]]; fl <- if (exact_flags) k_exact_flags(ptr, hh$vert, fg$edges, fg$faces) else NULL; t2c <- proc.time()[["elapsed"]]
    cd <- k_candidates(tv$Td[hh$vert, , drop = FALSE], tv$sing[hh$vert], fg$edges, fg$faces, fl$edge_nonzero, fl$face_code, fl$face_coef)
    sizes <- c(vertices = length(hh$vert), edges = nrow(fg$edges), faces2 = length(fg$faces), dim = hh$dim, rows = hh$nfacets, N = ncol(inp$A) - 1L,
               vertices_X = if (route == "direct") NA_real_ else nv, distinct_images = hh$npts)
  }
  if (check && fg$check_bad > 0) stop("face tracing and face scan disagree on ", fg$check_bad, " faces")
  t3 <- proc.time()[["elapsed"]]
  types <- c("vertex", "edge", "face", "diagonal"); iu <- which.max(cd$value); il <- which.min(cd$value)
  list(status = "ok", route = route, lower = cd$value[il], upper = cd$value[iu], lower_type = types[cd$type[il]], upper_type = types[cd$type[iu]],
       sizes = sizes, counts = c(cd$counts, candidates = length(cd$value)), deg_L = cd$deg_L,
       has_singular = c(one = tv$n_one > 0, zero = tv$n_zero > 0),
       secs = c(vertices = t1 - t0, faces = t2 - t1, candidates = t3 - t2, flags = t2c - t2b, total = t3 - t0),
       cand = data.frame(type = types[cd$type], value = cd$value), Vd = if (is.null(vr)) NULL else vr$Vd,
       ptr = if (is.null(vr)) pj$ptr else vr$ptr, inc = if (is.null(vr)) NULL else vr$inc, fg = fg,
       hull = if (route != "faces") hh else NULL, projection = if (route == "direct") pj[setdiff(names(pj), "ptr")] else NULL,
       work = c(dd_rays_X = if (is.null(vr)) NA_real_ else vr$total_rays,
                hull_sign_evaluations = if (route != "faces") hh$sign_evals else NA_real_,
                hull_peak_rays = if (route != "faces") hh$peak else NA_real_, polynomials_solved = cd$counts[["polynomials_solved"]],
                lps = if (route == "direct") pj$lps else NA_real_))
}
