# polytope.R
# Exact vertex and face enumeration for compact polytopes in any dimension, in base R with gmp.
# Used by R/enum_general.R for the candidates of the finite algebraic characterization (Theorem 1 of the paper).
# Requires R/exact_q.R (Qn, qrank, qinv) to be sourced first.
#
# Contents
#   dd_cone(A)           double description method (Motzkin et al. 1953; Fukuda and Prodon 1996) for a pointed cone
#                        {y : A y >= 0} with integer A: extreme rays as primitive integer vectors (gmp::bigz) and
#                        the exact ray-by-row incidence. Adjacency of rays is decided by the combinatorial test
#                        (two rays are adjacent iff no third ray is incident to all rows incident to both), so no
#                        tolerance and no rank computation enters.
#   poly_vrep(G, h)      vertices of {x : G x <= h} (rational data; assumed bounded) and the vertex-by-row incidence.
#   poly_hrep_hull(V)    facets of the convex hull of rational points (via dd_cone on the dual cone), its vertices
#                        and the vertex-by-facet incidence; the points may span a proper affine subspace.
#   face_graph(Inc, ...) edges and two-dimensional faces from an exact vertex-by-facet incidence: two vertices are
#                        adjacent iff exactly two vertices are incident to all their common rows; a face spanned by
#                        a vertex and two of its neighbours is two-dimensional iff its graph is a cycle.
# Arithmetic is exact throughout (integers and rationals of arbitrary size). The implementation is dense: memory
# and time grow with (number of rays)^2, and it is meant for polytopes with up to a few thousand vertices.

suppressMessages(library(gmp))

# ---- small exact helpers ------------------------------------------------------------------------------------
# rational matrix as a list of bigq columns
qcols <- function(M) {
  if (is.list(M)) return(M)
  if (is.bigq(M)) { nr <- nrow(M); nc <- length(M) / nr; M <- qv(M); return(lapply(seq_len(nc), function(j) M[(j - 1) * nr + seq_len(nr)])) }
  M <- as.matrix(M); lapply(seq_len(ncol(M)), function(j) Qn(M[, j]))
}
qcols_double <- function(C) matrix(unlist(lapply(C, as.double)), ncol = length(C))
zgcd_cols <- function(C) { g <- abs(C[[1]]); for (k in seq_along(C)[-1]) g <- gcd.bigz(g, abs(C[[k]])); g }
# rows of a rational matrix (list of bigq columns) scaled to primitive integer rows (positive scaling)
int_rows <- function(C) {
  den <- denominator(C[[1]]); for (k in seq_along(C)[-1]) den <- lcm.bigz(den, denominator(C[[k]]))
  Z <- lapply(C, function(col) numerator(col * as.bigq(den)))
  g <- zgcd_cols(Z); g[g == 0] <- as.bigz(1)
  lapply(Z, function(col) col %/% g)
}
row_of <- function(C, i) do.call(c, lapply(C, function(col) col[i]))
# indices of a maximal set of linearly independent rows (greedy, exact), at most `want`
indep_rows <- function(C, want = length(C)) {
  m <- length(C[[1]]); d <- length(C); basis <- list(); piv <- integer(0); keep <- integer(0)
  for (i in seq_len(m)) {
    v <- as.bigq(row_of(C, i))
    for (b in seq_along(basis)) if (v[piv[b]] != 0) v <- v - v[piv[b]] * basis[[b]]
    nz <- which(as.logical(v != 0)); if (!length(nz)) next
    basis[[length(basis) + 1]] <- v / v[nz[1]]; piv <- c(piv, nz[1]); keep <- c(keep, i)
    if (length(keep) == want) break
  }
  keep
}

# ---- double description ---------------------------------------------------------------------------------------
# Adjacent pairs (p, n): Ip, In logical incidence of the positive and negative rays, Iall of all current rays,
# over the rows processed so far; d = dimension of the cone.
dd_adjacent <- function(Ip, In, Iall, d, chunk_cells = 2e7) {
  if (!nrow(Ip) || !nrow(In)) return(matrix(integer(0), 0, 2))
  CC <- (Ip + 0) %*% t(In + 0)
  cand <- which(CC >= d - 2, arr.ind = TRUE); if (!nrow(cand)) return(matrix(integer(0), 0, 2))
  An <- Iall + 0; ok <- logical(nrow(cand)); step <- max(1L, as.integer(chunk_cells %/% nrow(Iall)))
  for (s in seq(1L, nrow(cand), by = step)) {
    idx <- s:min(nrow(cand), s + step - 1L)
    Com <- Ip[cand[idx, 1], , drop = FALSE] & In[cand[idx, 2], , drop = FALSE]
    size <- rowSums(Com)
    M <- An %*% t(Com + 0)                                  # rays x candidates: number of common rows each ray is on
    ok[idx] <- colSums(M == rep(size, each = nrow(An))) == 2L
  }
  cand[ok, , drop = FALSE]
}
# A: list of d bigz columns (m rows). Returns list(rays = list of d bigz columns, inc = logical nrays x m).
dd_cone <- function(A, verbose = FALSE, max_rays = 60000L) {
  d <- length(A); m <- length(A[[1]])
  B <- indep_rows(A, d); if (length(B) < d) stop("dd_cone: the cone is not pointed (rows of rank ", length(B), " < ", d, ")")
  MB <- matrix.bigq(do.call(c, lapply(B, function(i) as.bigq(row_of(A, i)))), nrow = d, byrow = TRUE)
  Bi <- qinv(MB)                                            # column j: A_B r_j = e_j
  R <- int_rows(lapply(seq_len(d), function(k) qv(Bi[k, ])))  # rays as rows: column k holds coordinate k of every ray
  Inc <- !diag(d); proc <- B
  rest <- setdiff(seq_len(m), B); peak <- d
  for (i in rest) {
    v <- R[[1]] * A[[1]][i]; for (k in seq_len(d)[-1]) v <- v + R[[k]] * A[[k]][i]
    sg <- as.integer(sign(v)); P <- which(sg > 0L); Z <- which(sg == 0L); Nn <- which(sg < 0L)
    if (!length(Nn)) { Inc <- cbind(Inc, sg == 0L); proc <- c(proc, i); next }
    pr <- dd_adjacent(Inc[P, , drop = FALSE], Inc[Nn, , drop = FALSE], Inc, d)
    keep <- c(P, Z)
    if (nrow(pr)) {
      ip <- P[pr[, 1]]; inn <- Nn[pr[, 2]]; vp <- v[ip]; vn <- v[inn]
      New <- lapply(seq_len(d), function(k) vp * R[[k]][inn] - vn * R[[k]][ip])
      g <- zgcd_cols(New); New <- lapply(New, function(col) col %/% g)
      NewInc <- Inc[ip, , drop = FALSE] & Inc[inn, , drop = FALSE]
      R <- lapply(seq_len(d), function(k) c(R[[k]][keep], New[[k]]))
      Inc <- cbind(rbind(Inc[keep, , drop = FALSE], NewInc), c(rep(FALSE, length(P)), rep(TRUE, length(Z) + nrow(pr))))
    } else {
      R <- lapply(R, function(col) col[keep]); Inc <- cbind(Inc[keep, , drop = FALSE], c(rep(FALSE, length(P)), rep(TRUE, length(Z))))
    }
    proc <- c(proc, i); peak <- max(peak, nrow(Inc))
    if (verbose) cat(sprintf("  row %d: +%d 0:%d -%d -> %d rays\n", i, length(P), length(Z), length(Nn), nrow(Inc)))
    if (nrow(Inc) > max_rays) stop("dd_cone: more than max_rays = ", max_rays, " intermediate rays")
    if (!nrow(Inc)) break
  }
  if (length(proc) < m) {                                    # the cone became {0}
    return(list(rays = lapply(seq_len(d), function(k) as.bigz(integer(0))), inc = matrix(FALSE, 0, m), peak = peak))
  }
  inc <- matrix(FALSE, nrow(Inc), m); inc[, proc] <- Inc
  list(rays = R, inc = inc, peak = peak)
}

# ---- H-representation -> vertices -------------------------------------------------------------------------------
# {x in R^N : G x <= h}. G: m x N numeric / character matrix or list of N bigq columns; h: length m.
# Returns status ("ok", "empty", "unbounded"), V (list of N bigq columns), Vd (double matrix), inc (nv x m).
poly_vrep <- function(G, h, verbose = FALSE) {
  Gc <- qcols(G); hq <- Qn(h); N <- length(Gc); m <- length(hq)
  # homogenised cone in y = (x0, x): h x0 - G x >= 0 for every row, and x0 >= 0
  C <- c(list(c(hq, as.bigq(1))), lapply(Gc, function(col) c(-col, as.bigq(0))))
  dd <- dd_cone(int_rows(C), verbose = verbose)
  x0 <- dd$rays[[1]]
  if (!length(x0) || all(x0 == 0)) return(list(status = "empty", peak = dd$peak))
  if (any(x0 == 0)) return(list(status = "unbounded", peak = dd$peak))
  V <- lapply(seq_len(N), function(k) as.bigq(dd$rays[[k + 1]], x0))
  list(status = "ok", V = V, Vd = qcols_double(V), inc = dd$inc[, seq_len(m), drop = FALSE], peak = dd$peak, G = Gc, h = hq)
}

# ---- convex hull of rational points -------------------------------------------------------------------------------
# P: list of k bigq columns (n points). Duplicated points are merged. If the points span an affine subspace of
# dimension r < k, r coordinates on which the coordinate projection is injective on that subspace are used.
# Returns: dim; coords (indices of the coordinates used); pts (indices, into the input, of the distinct points);
# vert (indices, into the input, of the vertices of the hull); inc (vertices x facets); nfacets.
poly_hrep_hull <- function(P, verbose = FALSE) {
  k <- length(P); n <- length(P[[1]])
  key <- do.call(paste, c(lapply(P, as.character), sep = "|")); first <- which(!duplicated(key))
  Pd <- lapply(P, function(col) col[first]); nd <- length(first)
  if (nd == 1) return(list(dim = 0L, coords = integer(0), pts = first, vert = first, inc = matrix(TRUE, 1, 0), nfacets = 0L))
  # affine dimension and a set of coordinates of full rank: column rank of the centred matrix
  Cen <- lapply(Pd, function(col) col[-1] - col[1])
  Tr <- lapply(seq_len(nd - 1), function(i) row_of(Cen, i))    # rows = centred points
  cols <- indep_rows(lapply(seq_len(nd - 1), function(i) Tr[[i]]), k)    # treat coordinates as "rows"
  r <- length(cols)
  Y <- c(list(as.bigq(rep(1, nd))), Pd[cols])                 # rows (1, v_i): dual cone {a : a0 + a.v_i >= 0}
  dd <- dd_cone(int_rows(Y), verbose = verbose)
  IncPF <- t(dd$inc)                                         # points x facets
  size <- rowSums(IncPF); CC <- (IncPF + 0) %*% t(IncPF + 0); diag(CC) <- -1
  isv <- size > 0 & rowSums(CC == size) == 0                 # facet set not contained in that of another point
  list(dim = r, coords = cols, pts = first, vert = first[isv], inc = IncPF[isv, , drop = FALSE], nfacets = ncol(IncPF), peak = dd$peak)
}

# ---- edges and two-dimensional faces from an incidence matrix ---------------------------------------------------
# Inc: nv x m logical (vertex on row). dim: dimension of the polytope. Rows that contain every vertex are allowed.
# Returns adj (nv x nv logical), edges (two-column matrix), faces (list of vertex index vectors in cyclic order).
face_graph <- function(Inc, dim, chunk_cells = 2e7) {
  nv <- nrow(Inc); neq <- sum(colSums(Inc) == nv); An <- Inc + 0
  adj <- matrix(FALSE, nv, nv); faces <- list()
  if (nv >= 2 && dim >= 1) {
    CC <- An %*% t(An); CC[lower.tri(CC, diag = TRUE)] <- -1
    cand <- which(CC >= neq + dim - 1, arr.ind = TRUE)
    if (nrow(cand)) {
      ok <- logical(nrow(cand)); step <- max(1L, as.integer(chunk_cells %/% nv))
      for (s in seq(1L, nrow(cand), by = step)) {
        idx <- s:min(nrow(cand), s + step - 1L)
        Com <- Inc[cand[idx, 1], , drop = FALSE] & Inc[cand[idx, 2], , drop = FALSE]
        ok[idx] <- colSums(An %*% t(Com + 0) == rep(rowSums(Com), each = nv)) == 2L
      }
      e <- cand[ok, , drop = FALSE]; adj[e] <- TRUE; adj[e[, 2:1, drop = FALSE]] <- TRUE
    }
  }
  edges <- which(adj & upper.tri(adj), arr.ind = TRUE); dimnames(edges) <- NULL
  if (dim >= 2 && nv >= 3) {
    # triples (u; v < w neighbours of u): the smallest face containing them
    nb <- lapply(seq_len(nv), function(u) which(adj[u, ]))
    tri <- do.call(rbind, lapply(seq_len(nv), function(u) { x <- nb[[u]]; if (length(x) < 2) return(NULL); cb <- combn(x, 2); cbind(u, cb[1, ], cb[2, ]) }))
    seen <- new.env(hash = TRUE)
    if (!is.null(tri)) {
      step <- max(1L, as.integer(chunk_cells %/% nv))
      for (s in seq(1L, nrow(tri), by = step)) {
        idx <- s:min(nrow(tri), s + step - 1L)
        Com <- Inc[tri[idx, 1], , drop = FALSE] & Inc[tri[idx, 2], , drop = FALSE] & Inc[tri[idx, 3], , drop = FALSE]
        good <- rowSums(Com) >= neq + dim - 2; if (!any(good)) next
        Com <- Com[good, , drop = FALSE]
        Mem <- An %*% t(Com + 0) == rep(rowSums(Com), each = nv)          # vertices x triples: membership in the face
        for (j in seq_len(ncol(Mem))) {
          Fv <- which(Mem[, j]); ky <- paste(Fv, collapse = ","); if (!is.null(seen[[ky]])) next
          seen[[ky]] <- TRUE
          sub <- adj[Fv, Fv, drop = FALSE]
          if (length(Fv) >= 3 && all(rowSums(sub) == 2L)) {              # the graph of the face is a cycle: a polygon
            ord <- 1L; prev <- 0L; cur <- 1L
            repeat { nx <- which(sub[cur, ]); nx <- nx[nx != prev][1]; if (nx == 1L) break; ord <- c(ord, nx); prev <- cur; cur <- nx }
            if (length(ord) == length(Fv)) faces[[length(faces) + 1]] <- Fv[ord]
          }
        }
      }
    }
  }
  list(adj = adj, edges = edges, faces = faces, neq = neq)
}
# dimension of {G x <= h} from its incidence: N - rank of the rows that contain every vertex
poly_dim <- function(vr) {
  N <- length(vr$V); eq <- which(colSums(vr$inc) == nrow(vr$inc)); if (!length(eq)) return(N)
  N - qrank(lapply(eq, function(i) row_of(vr$G, i)))
}
