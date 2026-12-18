// enum_kernels.cpp
// Compiled kernels for the enumeration of R/enum_general.R. Loaded from R/enum_general_cpp.R through
// Rcpp::sourceCpp. The R implementation (R/polytope.R, R/enum_general.R) is the reference: these kernels compute
// the same objects and are compared with it instance by instance (scripts/check_enum_cpp.R).
//
// Row orders of cddlib (argument horder): 0 MaxIndex, 1 MinIndex, 2 MinCutoff, 3 MaxCutoff, 4 MixCutoff, 5 LexMin (the
// library's default), 6 LexMax, 7 RandomRow.
//   k_vrep        vertices of {x : G x <= h} and the vertex-by-row incidence, by cddlib (Fukuda) in exact rational
//                 arithmetic (GMP). The double description method is the library's, not ours.
//   k_tvalues     exact values of (s0, s1, d0, d1) at the vertices, the conditions (G1)-(G3), the singular
//                 vertices, and the seven quantities of R/enum_general.R converted to double precision.
//   k_dim         dimension of the polytope: N minus the exact rank of the rows that contain every vertex.
//   k_hull        the polytope T(X) in R^4: exact convex hull of the distinct images of the vertices, its vertices
//                 and the vertex-by-facet incidence. method = 1 (default): our double description on the dual
//                 cone (dd_cone_int below, a port of dd_cone of R/polytope.R); method = 0: cddlib. cddlib evaluates
//                 every new ray on all input rows, which is expensive when most input points are interior.
//   k_face_graph  edges and two-dimensional faces from an incidence matrix, with bit sets.
//   k_candidates  the candidate routine of R/enum_general.R (gen_candidates) in double precision.
//   k_project     the points of T(X) needed for its hull, by exact linear programs over X (convex hull method),
//                 without the vertices of X; k_tcheck and k_tpoints read the points it returns. With lex = TRUE
//                 ties are broken lexicographically, so that every point added is a vertex of T(X), and facets cut
//                 by a point found in the same round are not queried (bound on the number of queries, Proposition 3).
//   k_hrep        exact H-representation of T(X) (cddlib), for the formulation given to SCIP over T(X).
//
// Exact and floating parts are separated as in the R code: everything up to and including the face graph is
// exact; the candidates are f evaluated at vertices or at convex combinations of vertices, and polynomials only
// decide where f is evaluated.
//
// Differences from the R reference, none of which changes what is computed:
//   * two-dimensional faces: the smallest face that contains a vertex u and two of its neighbours v, w is traced
//     along the edges instead of being collected by a scan over all vertices. The vertices of X on the rows common
//     to u, v, w are the vertices of a face F of X, and the graph of F, which is the subgraph induced on them, is
//     connected. If u and every vertex reached from it has exactly two neighbours in F, the vertices reached form a
//     connected component, hence all of F, and F is a polygon; otherwise F is not a polygon. Each polygon is
//     reported once, from its vertex of smallest index. With check = true the scan over all vertices is done as
//     well and the two are compared.
//   * roots of polynomials: eigenvalues of the companion matrices of the polynomial and of its reversal (LAPACK
//     dgeev) instead of R's polyroot; the reversal recovers roots that are tiny relative to the others, which the
//     adversarial check found to be lost otherwise (an end of an edge with s_a below about 1e-24);
//   * the affine fit of d_0, d_1 on S(face): the columns of the centred design are orthogonal to the constant, so
//     the fit is solved as a two-column least-squares problem by a QR factorization with column pivoting.
//
// [[Rcpp::plugins(cpp17)]]
#define USE_FC_LEN_T
#define GMPRATIONAL
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif
#include <gmpxx.h>
#include <cddlib/setoper.h>
#include <cddlib/cdd.h>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_set>

using namespace Rcpp;

// ------------------------------------------------------------------------------------------------- exact data
struct PolyData {
  int N = 0, m = 0, nv = 0;
  std::vector<mpq_class> A;    // m x (N + 1), row-major: h_i - G_i x >= 0 stored as (h_i, -G_i)
  std::vector<mpq_class> V;    // nv x N
  std::vector<mpq_class> TV;   // nv x 4 (s0, s1, d0, d1), filled by k_tvalues
};

static void cdd_init() { static bool done = false; if (!done) { dd_set_global_constants(); done = true; } }

static mpq_class q_from(const std::string& s) {
  mpq_class q(s); if (q.get_den() == 0) Rcpp::stop("zero denominator in the rational '%s'", s);
  q.canonicalize(); return q;
}

// rank of a rational matrix given by rows (each of length nc); destroys its argument
static int q_rank(std::vector<std::vector<mpq_class>>& R, int nc) {
  int rank = 0, nr = (int)R.size();
  for (int c = 0; c < nc && rank < nr; ++c) {
    int p = -1; for (int i = rank; i < nr; ++i) if (R[i][c] != 0) { p = i; break; }
    if (p < 0) continue;
    std::swap(R[rank], R[p]);
    for (int i = rank + 1; i < nr; ++i) if (R[i][c] != 0) {
      mpq_class f = R[i][c] / R[rank][c];
      for (int k = c; k < nc; ++k) R[i][k] -= f * R[rank][k];
    }
    ++rank;
  }
  return rank;
}

// [[Rcpp::export]]
List k_vrep(CharacterMatrix A, int horder = 5) {
  cdd_init();
  if (horder < 0 || horder > 7) stop("k_vrep: horder must be between 0 and 7");
  int m = A.nrow(), d = A.ncol(), N = d - 1;
  XPtr<PolyData> P(new PolyData, true); P->N = N; P->m = m; P->A.resize((size_t)m * d);
  dd_MatrixPtr M = dd_CreateMatrix(m, d);
  for (int i = 0; i < m; ++i) for (int j = 0; j < d; ++j) {
    P->A[(size_t)i * d + j] = q_from(as<std::string>(A(i, j)));
    mpq_set(M->matrix[i][j], P->A[(size_t)i * d + j].get_mpq_t());
  }
  M->representation = dd_Inequality; M->numbtype = dd_Rational;
  dd_ErrorType err = dd_NoError; dd_PolyhedraPtr poly = dd_DDMatrix2Poly2(M, (dd_RowOrderType)horder, &err);
  if (err != dd_NoError) { dd_FreeMatrix(M); return List::create(_["status"] = "cdd_error", _["code"] = (int)err); }
  dd_MatrixPtr G = dd_CopyGenerators(poly);
  int n = (int)G->rowsize; std::string status = "ok";
  if (n == 0) status = "empty";
  else {
    if (set_card(G->linset) > 0) status = "unbounded";
    for (int i = 0; i < n && status == "ok"; ++i) if (mpq_sgn(G->matrix[i][0]) == 0) status = "unbounded";
  }
  if (status != "ok") { dd_FreeMatrix(G); dd_FreePolyhedra(poly); dd_FreeMatrix(M); return List::create(_["status"] = status); }
  double total_rays = poly->child ? (double)poly->child->TotalRayCount : NA_REAL;   // rays generated by the library
  dd_SetFamilyPtr I = dd_CopyIncidence(poly);
  if ((int)I->famsize != n) { dd_FreeSetFamily(I); dd_FreeMatrix(G); dd_FreePolyhedra(poly); dd_FreeMatrix(M); stop("k_vrep: incidence and generators differ in size"); }
  P->nv = n; P->V.resize((size_t)n * N);
  LogicalMatrix inc(n, m); NumericMatrix Vd(n, N);
  for (int i = 0; i < n; ++i) {
    mpq_class x0(G->matrix[i][0]);
    for (int j = 0; j < N; ++j) { mpq_class v(G->matrix[i][j + 1]); v /= x0; P->V[(size_t)i * N + j] = v; Vd(i, j) = v.get_d(); }
    for (int r = 0; r < m; ++r) inc(i, r) = set_member(r + 1, I->set[i]) ? TRUE : FALSE;
  }
  dd_FreeSetFamily(I); dd_FreeMatrix(G); dd_FreePolyhedra(poly); dd_FreeMatrix(M);
  return List::create(_["status"] = "ok", _["ptr"] = P, _["nv"] = n, _["inc"] = inc, _["Vd"] = Vd, _["total_rays"] = total_rays);
}

// exact coordinates of the vertices as strings, one per vertex ("x1|x2|..."), for comparison with the R reference
// [[Rcpp::export]]
CharacterVector k_vertex_keys(SEXP ptr) {
  XPtr<PolyData> P(ptr); CharacterVector out(P->nv);
  for (int i = 0; i < P->nv; ++i) {
    std::string s; for (int j = 0; j < P->N; ++j) { if (j) s += "|"; s += P->V[(size_t)i * P->N + j].get_str(); }
    out[i] = s;
  }
  return out;
}

// [[Rcpp::export]]
List k_tvalues(SEXP ptr, CharacterMatrix F) {
  XPtr<PolyData> P(ptr); int N = P->N, nv = P->nv;
  if (F.nrow() != 4 || F.ncol() != N + 1) stop("k_tvalues: F must be 4 x (N + 1)");
  std::vector<mpq_class> c((size_t)4 * (N + 1));
  for (int a = 0; a < 4; ++a) for (int j = 0; j <= N; ++j) c[(size_t)a * (N + 1) + j] = q_from(as<std::string>(F(a, j)));
  P->TV.assign((size_t)nv * 4, mpq_class(0));
  NumericMatrix Td(nv, 7); IntegerVector sing(nv);
  bool g1 = true, g2 = true, g3 = true; int n_one = 0, n_zero = 0;
  const mpq_class one(1);
  for (int i = 0; i < nv; ++i) {
    for (int a = 0; a < 4; ++a) {
      mpq_class v = c[(size_t)a * (N + 1)];
      for (int j = 0; j < N; ++j) { const mpq_class& cf = c[(size_t)a * (N + 1) + j + 1]; if (cf != 0) v += cf * P->V[(size_t)i * N + j]; }
      P->TV[(size_t)i * 4 + a] = v;
    }
    const mpq_class &s0 = P->TV[(size_t)i * 4], &s1 = P->TV[(size_t)i * 4 + 1], &d0 = P->TV[(size_t)i * 4 + 2], &d1 = P->TV[(size_t)i * 4 + 3];
    if (s0 < 0 || s0 > 1 || s1 < 0 || s1 > 1) g1 = false;
    bool is_one = (s0 == 1 && s1 == 1), is_zero = (s0 == 0 && s1 == 0);
    if ((s0 == 0 || s0 == 1 || s1 == 0 || s1 == 1) && !(is_one || is_zero)) g2 = false;
    if ((is_one || is_zero) && (d0 != 0 || d1 != 0)) g3 = false;
    sing[i] = is_one ? 1 : (is_zero ? -1 : 0); n_one += is_one; n_zero += is_zero;
    mpq_class x0 = one - s0, x1 = one - s1, ds = s0 - s1;
    Td(i, 0) = s0.get_d(); Td(i, 1) = s1.get_d(); Td(i, 2) = d0.get_d(); Td(i, 3) = d1.get_d();
    Td(i, 4) = x0.get_d(); Td(i, 5) = x1.get_d(); Td(i, 6) = ds.get_d();
  }
  return List::create(_["Td"] = Td, _["sing"] = sing, _["g1"] = g1, _["g2"] = g2, _["g3"] = g3, _["n_one"] = n_one, _["n_zero"] = n_zero);
}

// [[Rcpp::export]]
int k_dim(SEXP ptr, LogicalMatrix inc) {
  XPtr<PolyData> P(ptr); int N = P->N, m = P->m, nv = P->nv, d = N + 1;
  std::vector<std::vector<mpq_class>> R;
  for (int r = 0; r < m; ++r) {
    bool all = true; for (int i = 0; i < nv && all; ++i) if (!inc(i, r)) all = false;
    if (!all) continue;
    std::vector<mpq_class> row(N); for (int j = 0; j < N; ++j) row[j] = P->A[(size_t)r * d + j + 1];
    R.push_back(row);
  }
  if (R.empty()) return N;
  return N - q_rank(R, N);
}

// ------------------------------------------------------------------------------------------------- bit sets
struct BitInc {
  int n = 0, m = 0, W = 0; std::vector<uint64_t> b;
  BitInc(const LogicalMatrix& Inc) : n(Inc.nrow()), m(Inc.ncol()) {
    W = std::max(1, (m + 63) / 64); b.assign((size_t)n * W, 0);
    for (int j = 0; j < m; ++j) for (int i = 0; i < n; ++i) if (Inc(i, j)) b[(size_t)i * W + (j >> 6)] |= (uint64_t)1 << (j & 63);
  }
  const uint64_t* row(int i) const { return &b[(size_t)i * W]; }
};
static inline int pc(const uint64_t* a, int W) { int s = 0; for (int k = 0; k < W; ++k) s += __builtin_popcountll(a[k]); return s; }
static inline bool contains(const uint64_t* big, const uint64_t* sub, int W) { for (int k = 0; k < W; ++k) if ((big[k] & sub[k]) != sub[k]) return false; return true; }

// Inc: nv x m logical (vertex on row); dim: dimension of the polytope. Returns edges (two columns, u < v, 1-based),
// faces (list of vertex cycles, 1-based, starting at the smallest index and going to its smaller neighbour), neq.
// [[Rcpp::export]]
List k_face_graph(LogicalMatrix Inc, int dim, bool check = false) {
  BitInc B(Inc); int nv = B.n, W = B.W;
  std::vector<uint64_t> all(W, ~(uint64_t)0);
  if (B.m < 64 * W) { for (int k = 0; k < W; ++k) all[k] = 0; for (int j = 0; j < B.m; ++j) all[j >> 6] |= (uint64_t)1 << (j & 63); }
  for (int i = 0; i < nv; ++i) for (int k = 0; k < W; ++k) all[k] &= B.row(i)[k];
  int neq = nv ? pc(all.data(), W) : 0;
  std::vector<std::vector<int>> nb(nv); std::vector<int> eu, ev;
  std::vector<uint64_t> com(W);
  // vertices on each row: a third vertex on all common rows of u and v is sought among the vertices of the common
  // row that has the fewest vertices (if u and v have no common row, every other vertex qualifies)
  std::vector<std::vector<int>> onrow(B.m);
  for (int i = 0; i < nv; ++i) for (int j = 0; j < B.m; ++j) if ((B.row(i)[j >> 6] >> (j & 63)) & 1) onrow[j].push_back(i);
  if (nv >= 2 && dim >= 1) {
    int thr = neq + dim - 1;
    for (int u = 0; u < nv; ++u) {
      const uint64_t* bu = B.row(u);
      for (int v = u + 1; v < nv; ++v) {
        const uint64_t* bv = B.row(v); int s = 0;
        for (int k = 0; k < W; ++k) { com[k] = bu[k] & bv[k]; s += __builtin_popcountll(com[k]); }
        if (s < thr) continue;
        bool third = false;
        if (s == 0) third = nv > 2;
        else {
          int best = -1; size_t bs = 0;
          for (int k = 0; k < W; ++k) { uint64_t x = com[k]; while (x) { int j = (k << 6) + __builtin_ctzll(x); x &= x - 1; if (best < 0 || onrow[j].size() < bs) { best = j; bs = onrow[j].size(); } } }
          for (int w : onrow[best]) if (w != u && w != v && contains(B.row(w), com.data(), W)) { third = true; break; }
        }
        if (!third) { eu.push_back(u); ev.push_back(v); nb[u].push_back(v); nb[v].push_back(u); }
      }
    }
  }
  for (auto& x : nb) std::sort(x.begin(), x.end());
  IntegerMatrix edges((int)eu.size(), 2);
  for (size_t k = 0; k < eu.size(); ++k) { edges((int)k, 0) = eu[k] + 1; edges((int)k, 1) = ev[k] + 1; }
  List faces; std::vector<IntegerVector> fl; long n_check_bad = 0;
  if (dim >= 2 && nv >= 3) {
    int thr = neq + dim - 2; std::vector<int> cyc;
    for (int u = 0; u < nv; ++u) {
      const std::vector<int>& x = nb[u]; const uint64_t* bu = B.row(u);
      for (size_t a = 0; a < x.size(); ++a) {
        int v = x[a]; if (v < u) continue;                       // u must be the smallest vertex of the polygon
        const uint64_t* bv = B.row(v);
        for (size_t c = a + 1; c < x.size(); ++c) {
          int w = x[c]; const uint64_t* bw = B.row(w); int s = 0;
          for (int k = 0; k < W; ++k) { com[k] = bu[k] & bv[k] & bw[k]; s += __builtin_popcountll(com[k]); }
          if (s < thr) continue;
          // neighbours of u in the face: exactly v and w
          int cnt = 0; for (int y : x) if (contains(B.row(y), com.data(), W)) ++cnt;
          if (cnt != 2) continue;
          cyc.clear(); cyc.push_back(u); cyc.push_back(v);
          int prev = u, cur = v; bool ok = true;
          while (ok) {
            int c2 = 0, nxt = -1;
            for (int y : nb[cur]) if (contains(B.row(y), com.data(), W)) { ++c2; if (y != prev) nxt = y; }
            if (c2 != 2 || nxt < 0) { ok = false; break; }
            if (nxt == u) break;
            if (nxt < u || (int)cyc.size() > nv) { ok = false; break; }
            cyc.push_back(nxt); prev = cur; cur = nxt;
          }
          if (!ok || cur != w || cyc.size() < 3) continue;
          if (check) {                                           // the scan of the R reference
            long members = 0; for (int y = 0; y < nv; ++y) if (contains(B.row(y), com.data(), W)) ++members;
            if (members != (long)cyc.size()) { ++n_check_bad; continue; }
          }
          IntegerVector f((int)cyc.size()); for (size_t k = 0; k < cyc.size(); ++k) f[(int)k] = cyc[k] + 1;
          fl.push_back(f);
        }
      }
    }
  }
  List out(fl.size()); for (size_t k = 0; k < fl.size(); ++k) out[(int)k] = fl[k];
  return List::create(_["edges"] = edges, _["faces"] = out, _["neq"] = neq, _["check_bad"] = (double)n_check_bad);
}

// ------------------------------------------------------------------------------------------------- double description
// Port of dd_cone (R/polytope.R) to integers (GMP mpz) and bit sets: extreme rays of the pointed cone
// {y : a_i . y >= 0, i = 1, ..., m}, the rows a_i being inserted in the order `order`. Adjacency by the
// combinatorial test over the rows inserted so far. A row on which every current ray is strictly positive never
// becomes incident to a ray (later rays are positive combinations of current ones), so no incidence column is
// kept for it; this makes the insertion of a point in the interior of the current hull cost one pass of sign
// evaluations. Used for the convex hull in R^4, where almost all rows are of this kind.
struct DDOut {
  int d = 0; long peak = 0; bool pointed = true;
  std::vector<std::vector<mpz_class>> rays;      // each of length d, primitive
  std::vector<std::vector<uint64_t>> inc;        // per ray, over the stored columns
  std::vector<int> colrow;                       // original row of each stored column
  long sign_evals = 0, pairs_tested = 0;
};
static void make_primitive(std::vector<mpz_class>& r) {
  mpz_class g = 0; for (auto& x : r) { mpz_class a = abs(x); mpz_gcd(g.get_mpz_t(), g.get_mpz_t(), a.get_mpz_t()); }
  if (g > 1) for (auto& x : r) mpz_divexact(x.get_mpz_t(), x.get_mpz_t(), g.get_mpz_t());
}
static void dd_cone_int(const std::vector<mpz_class>& A, int m, int d, const std::vector<int>& order, DDOut& out) {
  out.d = d;
  // initial basis: the first d independent rows in the given order
  std::vector<std::vector<mpq_class>> basis; std::vector<int> piv, B; std::vector<char> inB(m, 0);
  for (int idx = 0; idx < m && (int)B.size() < d; ++idx) {
    int i = order[idx]; std::vector<mpq_class> v(d); for (int j = 0; j < d; ++j) v[j] = A[(size_t)i * d + j];
    for (size_t b = 0; b < basis.size(); ++b) if (v[piv[b]] != 0) { mpq_class f = v[piv[b]]; for (int j = 0; j < d; ++j) v[j] -= f * basis[b][j]; }
    int nz = -1; for (int j = 0; j < d; ++j) if (v[j] != 0) { nz = j; break; }
    if (nz < 0) continue;
    mpq_class f = v[nz]; for (int j = 0; j < d; ++j) v[j] /= f;
    basis.push_back(v); piv.push_back(nz); B.push_back(i); inB[i] = 1;
  }
  if ((int)B.size() < d) { out.pointed = false; return; }
  // rays r_j with A_B r_j = e_j: columns of the inverse of A_B (Gauss-Jordan, exact)
  std::vector<std::vector<mpq_class>> Mx(d, std::vector<mpq_class>(2 * d));
  for (int i = 0; i < d; ++i) { for (int j = 0; j < d; ++j) Mx[i][j] = A[(size_t)B[i] * d + j]; Mx[i][d + i] = 1; }
  for (int c = 0; c < d; ++c) {
    int p = -1; for (int i = c; i < d; ++i) if (Mx[i][c] != 0) { p = i; break; }
    if (p < 0) { out.pointed = false; return; }
    std::swap(Mx[c], Mx[p]); mpq_class f = Mx[c][c]; for (int k = 0; k < 2 * d; ++k) Mx[c][k] /= f;
    for (int i = 0; i < d; ++i) if (i != c && Mx[i][c] != 0) { mpq_class g = Mx[i][c]; for (int k = 0; k < 2 * d; ++k) Mx[i][k] -= g * Mx[c][k]; }
  }
  int Wmax = std::max(1, (m + 63) / 64);
  std::vector<std::vector<mpz_class>>& R = out.rays; std::vector<std::vector<uint64_t>>& I = out.inc;
  R.assign(d, std::vector<mpz_class>(d)); I.assign(d, std::vector<uint64_t>(Wmax, 0));
  for (int j = 0; j < d; ++j) {
    mpz_class den = 1; for (int k = 0; k < d; ++k) mpz_lcm(den.get_mpz_t(), den.get_mpz_t(), Mx[k][d + j].get_den_mpz_t());
    for (int k = 0; k < d; ++k) { mpq_class t = Mx[k][d + j] * den; R[j][k] = t.get_num(); }
    make_primitive(R[j]);
    for (int c = 0; c < d; ++c) if (c != j) I[j][c >> 6] |= (uint64_t)1 << (c & 63);
  }
  out.colrow = B; out.peak = d;
  std::vector<mpz_class> v; std::vector<int> sg, Pi, Ni, Zi; std::vector<uint64_t> com(Wmax); mpz_class t;
  for (int idx = 0; idx < m; ++idx) {
    int i = order[idx]; if (inB[i]) continue;
    int nr = (int)R.size(); if (nr == 0) break;
    v.resize(nr); sg.resize(nr); Pi.clear(); Ni.clear(); Zi.clear();
    const mpz_class* a = &A[(size_t)i * d];
    for (int k = 0; k < nr; ++k) {
      v[k] = 0; for (int j = 0; j < d; ++j) { t = R[k][j] * a[j]; v[k] += t; }
      sg[k] = sgn(v[k]); (sg[k] > 0 ? Pi : (sg[k] < 0 ? Ni : Zi)).push_back(k);
    }
    out.sign_evals += nr;
    if (Ni.empty() && Zi.empty()) continue;                    // strictly inside: no column
    int col = (int)out.colrow.size(), W = (col + 64) / 64;     // words in use including the new column
    uint64_t bit = (uint64_t)1 << (col & 63); int wq = col >> 6;
    if (Ni.empty()) { for (int k : Zi) I[k][wq] |= bit; out.colrow.push_back(i); continue; }
    int Wold = std::max(1, (col + 63) / 64);                   // words that hold the columns stored so far
    std::vector<std::vector<mpz_class>> NR; std::vector<std::vector<uint64_t>> NI;
    for (int p : Pi) for (int n : Ni) {
      int s = 0; for (int w = 0; w < Wold; ++w) { com[w] = I[p][w] & I[n][w]; s += __builtin_popcountll(com[w]); }
      if (s < d - 2) continue;
      ++out.pairs_tested;
      bool third = false;
      for (int k = 0; k < nr && !third; ++k) if (k != p && k != n) {
        bool c = true; for (int w = 0; w < Wold; ++w) if ((I[k][w] & com[w]) != com[w]) { c = false; break; }
        if (c) third = true;
      }
      if (third) continue;
      std::vector<mpz_class> r(d); for (int j = 0; j < d; ++j) { r[j] = v[p] * R[n][j]; t = v[n] * R[p][j]; r[j] -= t; }
      make_primitive(r);
      std::vector<uint64_t> ib(Wmax, 0); for (int w = 0; w < Wold; ++w) ib[w] = com[w]; ib[wq] |= bit;
      NR.push_back(std::move(r)); NI.push_back(std::move(ib));
    }
    std::vector<std::vector<mpz_class>> R2; std::vector<std::vector<uint64_t>> I2; R2.reserve(Pi.size() + Zi.size() + NR.size()); I2.reserve(R2.capacity());
    for (int k = 0; k < nr; ++k) if (sg[k] >= 0) { if (sg[k] == 0) I[k][wq] |= bit; R2.push_back(std::move(R[k])); I2.push_back(std::move(I[k])); }
    for (size_t k = 0; k < NR.size(); ++k) { R2.push_back(std::move(NR[k])); I2.push_back(std::move(NI[k])); }
    R.swap(R2); I.swap(I2); out.colrow.push_back(i); (void)W;
    out.peak = std::max(out.peak, (long)R.size());
  }
}

// ------------------------------------------------------------------------------------------------- hull in R^4
// [[Rcpp::export]]
List k_hull(SEXP ptr, int method = 1, int horder = 5) {
  cdd_init();
  if (horder < 0 || horder > 7) stop("k_hull: horder must be between 0 and 7");
  XPtr<PolyData> P(ptr); int nv = P->nv; const int K = 4;
  if ((int)P->TV.size() != nv * K) stop("k_hull: call k_tvalues first");
  auto tv = [&](int i, int k) -> const mpq_class& { return P->TV[(size_t)i * K + k]; };
  // distinct points; the representative of a point is its first occurrence
  std::vector<int> ord(nv); for (int i = 0; i < nv; ++i) ord[i] = i;
  auto less = [&](int a, int b) { for (int k = 0; k < K; ++k) { int c = cmp(tv(a, k), tv(b, k)); if (c) return c < 0; } return a < b; };
  auto same = [&](int a, int b) { for (int k = 0; k < K; ++k) if (tv(a, k) != tv(b, k)) return false; return true; };
  std::sort(ord.begin(), ord.end(), less);
  std::vector<int> first; for (int i = 0; i < nv; ++i) if (i == 0 || !same(ord[i - 1], ord[i])) first.push_back(ord[i]);
  std::sort(first.begin(), first.end()); int nd = (int)first.size();
  if (nd == 1) return List::create(_["dim"] = 0, _["vert"] = IntegerVector::create(first[0] + 1), _["inc"] = LogicalMatrix(1, 0), _["nfacets"] = 0, _["npts"] = 1, _["peak"] = 0.0, _["sign_evals"] = 0.0);
  // coordinates of full rank on the affine span: greedy choice of independent coordinate rows of the centred points
  std::vector<int> cols; std::vector<std::vector<mpq_class>> basis; std::vector<int> piv;
  for (int k = 0; k < K; ++k) {
    std::vector<mpq_class> v(nd - 1); for (int i = 1; i < nd; ++i) v[i - 1] = tv(first[i], k) - tv(first[0], k);
    for (size_t b = 0; b < basis.size(); ++b) if (v[piv[b]] != 0) { mpq_class f = v[piv[b]]; for (int i = 0; i < nd - 1; ++i) v[i] -= f * basis[b][i]; }
    int nz = -1; for (int i = 0; i < nd - 1; ++i) if (v[i] != 0) { nz = i; break; }
    if (nz < 0) continue;
    mpq_class f = v[nz]; for (int i = 0; i < nd - 1; ++i) v[i] /= f;
    basis.push_back(v); piv.push_back(nz); cols.push_back(k);
  }
  int r = (int)cols.size();
  int nf = 0, W = 1; std::vector<uint64_t> bits; std::vector<int> size(nd, 0); long peak = 0, sign_evals = 0;
  if (method == 1) {
    // own double description on the dual cone {a : a_0 + a . p_i >= 0}; rows scaled to primitive integers.
    // Insertion order (it affects the time only): the extreme points of each coordinate first, then by decreasing
    // distance from the centroid, measured in double precision in units of the coordinate ranges.
    int d = r + 1; std::vector<mpz_class> Ai((size_t)nd * d);
    for (int i = 0; i < nd; ++i) {
      mpz_class den = 1; for (int j = 0; j < r; ++j) mpz_lcm(den.get_mpz_t(), den.get_mpz_t(), tv(first[i], cols[j]).get_den_mpz_t());
      std::vector<mpz_class> row(d); row[0] = den; for (int j = 0; j < r; ++j) { mpq_class t = tv(first[i], cols[j]) * den; row[j + 1] = t.get_num(); }
      make_primitive(row); for (int j = 0; j < d; ++j) Ai[(size_t)i * d + j] = row[j];
    }
    std::vector<double> X((size_t)nd * r), lo(r, INFINITY), hi(r, -INFINITY), ce(r, 0.0); std::vector<int> amin(r, 0), amax(r, 0);
    for (int i = 0; i < nd; ++i) for (int j = 0; j < r; ++j) { double x = tv(first[i], cols[j]).get_d(); X[(size_t)i * r + j] = x; ce[j] += x / nd; if (x < lo[j]) { lo[j] = x; amin[j] = i; } if (x > hi[j]) { hi[j] = x; amax[j] = i; } }
    std::vector<double> score(nd, 0.0);
    for (int i = 0; i < nd; ++i) for (int j = 0; j < r; ++j) { double z = (X[(size_t)i * r + j] - ce[j]) / (hi[j] > lo[j] ? hi[j] - lo[j] : 1.0); score[i] += z * z; }
    std::vector<int> order; std::vector<char> used(nd, 0);
    for (int j = 0; j < r; ++j) for (int e : {amin[j], amax[j]}) if (!used[e]) { used[e] = 1; order.push_back(e); }
    std::vector<int> rest; for (int i = 0; i < nd; ++i) if (!used[i]) rest.push_back(i);
    std::stable_sort(rest.begin(), rest.end(), [&](int a, int b) { return score[a] > score[b]; });
    order.insert(order.end(), rest.begin(), rest.end());
    DDOut dd; dd_cone_int(Ai, nd, d, order, dd);
    if (!dd.pointed) stop("k_hull: the dual cone is not pointed");
    nf = (int)dd.rays.size(); W = std::max(1, (nf + 63) / 64); bits.assign((size_t)nd * W, 0); peak = dd.peak; sign_evals = dd.sign_evals;
    for (int f = 0; f < nf; ++f) for (size_t c = 0; c < dd.colrow.size(); ++c)
      if ((dd.inc[f][c >> 6] >> (c & 63)) & 1) { int i = dd.colrow[c]; bits[(size_t)i * W + (f >> 6)] |= (uint64_t)1 << (f & 63); ++size[i]; }
  } else {
  dd_MatrixPtr M = dd_CreateMatrix(nd, r + 1);
  for (int i = 0; i < nd; ++i) { mpq_set_si(M->matrix[i][0], 1, 1); for (int j = 0; j < r; ++j) mpq_set(M->matrix[i][j + 1], tv(first[i], cols[j]).get_mpq_t()); }
  M->representation = dd_Generator; M->numbtype = dd_Rational;
  dd_ErrorType err = dd_NoError; dd_PolyhedraPtr poly = dd_DDMatrix2Poly2(M, (dd_RowOrderType)horder, &err);
  if (err != dd_NoError) { dd_FreeMatrix(M); stop("k_hull: cddlib error %d", (int)err); }
  dd_MatrixPtr H = dd_CopyInequalities(poly); nf = (int)H->rowsize;
  if (set_card(H->linset) > 0) { dd_FreeMatrix(H); dd_FreePolyhedra(poly); dd_FreeMatrix(M); stop("k_hull: equations in a full-dimensional hull"); }
  // incidence points x facets, recomputed exactly from the facets (independent of the library's bookkeeping)
  W = std::max(1, (nf + 63) / 64); bits.assign((size_t)nd * W, 0);
  {
    mpq_class val, t;
    for (int f = 0; f < nf; ++f) for (int i = 0; i < nd; ++i) {
      val = mpq_class(H->matrix[f][0]);
      for (int j = 0; j < r; ++j) { t = mpq_class(H->matrix[f][j + 1]); t *= tv(first[i], cols[j]); val += t; }
      int sg = sgn(val);
      if (sg < 0) { dd_FreeMatrix(H); dd_FreePolyhedra(poly); dd_FreeMatrix(M); stop("k_hull: a point violates a facet"); }
      if (sg == 0) { bits[(size_t)i * W + (f >> 6)] |= (uint64_t)1 << (f & 63); ++size[i]; }
    }
  }
  dd_FreeMatrix(H); dd_FreePolyhedra(poly); dd_FreeMatrix(M);
  }
  // vertices: points whose facet set is not contained in that of another point (a vertex lies on at least r facets)
  std::vector<int> cand; for (int i = 0; i < nd; ++i) if (size[i] >= r) cand.push_back(i);
  std::vector<int> vert;
  for (int i : cand) {
    bool dominated = false;
    for (int j : cand) if (j != i && contains(&bits[(size_t)j * W], &bits[(size_t)i * W], W)) { dominated = true; break; }
    if (!dominated) vert.push_back(i);
  }
  LogicalMatrix inc((int)vert.size(), nf); IntegerVector vi((int)vert.size());
  for (size_t a = 0; a < vert.size(); ++a) {
    vi[(int)a] = first[vert[a]] + 1;
    for (int f = 0; f < nf; ++f) inc((int)a, f) = (bits[(size_t)vert[a] * W + (f >> 6)] >> (f & 63)) & 1 ? TRUE : FALSE;
  }
  return List::create(_["dim"] = r, _["vert"] = vi, _["inc"] = inc, _["nfacets"] = nf, _["npts"] = nd, _["peak"] = (double)peak, _["sign_evals"] = (double)sign_evals);
}

// ------------------------------------------------------------------------------------------------- polynomials
typedef std::vector<double> Pl;                       // coefficients in ascending order
static double pmaxabs(const Pl& p) { double m = 0; for (double x : p) { double a = std::fabs(x); if (a > m) m = a; } return m; }
static Pl p_trim(const Pl& p, double rel) {
  double mx = pmaxabs(p), th = rel * mx; int k = -1;
  for (int i = 0; i < (int)p.size(); ++i) if (std::fabs(p[i]) > th) k = i;
  if (k < 0) return Pl(1, 0.0);
  return Pl(p.begin(), p.begin() + k + 1);
}
static Pl p_scale(const Pl& p, double tau) { Pl r(p.size()); double f = 1; for (size_t i = 0; i < p.size(); ++i) { r[i] = p[i] * f; f *= tau; } return r; }
static Pl p_mul(const Pl& p, const Pl& q) { Pl r(p.size() + q.size() - 1, 0.0); for (size_t i = 0; i < p.size(); ++i) for (size_t j = 0; j < q.size(); ++j) r[i + j] += p[i] * q[j]; return r; }
static Pl p_add(const Pl& p, const Pl& q, double sq = 1.0) { size_t n = std::max(p.size(), q.size()); Pl r(n, 0.0); for (size_t i = 0; i < p.size(); ++i) r[i] = p[i]; for (size_t i = 0; i < q.size(); ++i) r[i] += sq * q[i]; return r; }
static Pl p_der(const Pl& p) { if (p.size() <= 1) return Pl(1, 0.0); Pl r(p.size() - 1); for (size_t i = 1; i < p.size(); ++i) r[i - 1] = p[i] * (double)i; return r; }
static inline double p_val(const Pl& p, double x) { double v = 0; for (int k = (int)p.size() - 1; k >= 0; --k) v = v * x + p[k]; return v; }
static Pl p_shiftx(const Pl& p) { Pl r(p.size() + 1); r[0] = 0; for (size_t i = 0; i < p.size(); ++i) r[i + 1] = p[i]; return r; }   // x p(x)

static long g_root_calls = 0;
// eigenvalues of the companion matrix of q (leading coefficient nonzero, degree n >= 2); false if not computed
static bool companion_eig(const Pl& q, std::vector<double>& wr, std::vector<double>& wi) {
  int n = (int)q.size() - 1; std::vector<double> A((size_t)n * n, 0.0), WK(8 * n); wr.assign(n, 0.0); wi.assign(n, 0.0);
  for (int i = 1; i < n; ++i) A[(size_t)(i - 1) * n + i] = 1.0;                      // subdiagonal (column-major)
  for (int i = 0; i < n; ++i) { double v = -q[i] / q[n]; if (!std::isfinite(v)) return false; A[(size_t)(n - 1) * n + i] = v; }   // last column
  int info = 0, lwork = 8 * n, one = 1; char no = 'N'; double dum[1];
  F77_CALL(dgeev)(&no, &no, &n, A.data(), &n, wr.data(), wi.data(), dum, &one, dum, &one, WK.data(), &lwork, &info FCONE FCONE);
  return info == 0;
}
// Real parts of the roots of q (leading coefficient nonzero, degree >= 1). The eigenvalues of the companion matrix
// are accurate relative to the largest root, so a root that is many orders of magnitude smaller than the others
// (a stationary point next to an end of an edge at which s_a is tiny) is lost. The polynomial is therefore also
// solved in the variable 1/x, in which such a root is the largest one, and the reciprocals are added.
static void companion_roots(const Pl& q, std::vector<double>& re) {
  int n = (int)q.size() - 1; if (n < 1) return;
  ++g_root_calls;
  if (n == 1) { re.push_back(-q[0] / q[1]); return; }
  std::vector<double> wr, wi;
  if (companion_eig(q, wr, wi)) for (int i = 0; i < n; ++i) re.push_back(wr[i]);
  int k0 = 0; while (k0 < n && q[k0] == 0) ++k0;                    // roots at zero are not candidates
  Pl r(q.rbegin(), q.rend() - k0);                                    // x^(n - k0) q(1/x) / x^(-k0): reversed coefficients
  int nr = (int)r.size() - 1;
  if (nr == 1) { double z = -r[0] / r[1]; if (z != 0 && std::isfinite(1.0 / z)) re.push_back(1.0 / z); }
  else if (nr >= 2 && companion_eig(r, wr, wi)) for (int i = 0; i < nr; ++i) {
    double m2 = wr[i] * wr[i] + wi[i] * wi[i]; if (m2 > 0 && std::isfinite(m2)) re.push_back(wr[i] / m2);   // Re(1 / z)
  }
}
// trial values from the roots of p (gp_real_roots of the R reference)
static void real_trials(const Pl& p, std::vector<double>& out) {
  Pl p0 = p_trim(p, 0.0); if (p0.size() <= 1) return;
  Pl dp = p_der(p0); Pl q2 = p_trim(p0, 1e-13);
  for (int variant = 0; variant < 2; ++variant) {
    if (variant == 1 && q2.size() == p0.size()) break;
    const Pl& q0 = variant == 0 ? p0 : q2; if (q0.size() <= 1) continue;
    double mx = pmaxabs(q0); Pl q(q0.size()); for (size_t i = 0; i < q0.size(); ++i) q[i] = q0[i] / mx;
    std::vector<double> re; companion_roots(q, re);
    for (double x0 : re) {
      if (!std::isfinite(x0)) continue;
      out.push_back(x0); double x = x0;
      for (int k = 0; k < 3; ++k) { double d = p_val(dp, x); if (std::isfinite(d) && d != 0) x = x - p_val(p0, x) / d; }
      if (std::isfinite(x)) out.push_back(x);
    }
  }
}

static inline double f7(const double* p) {
  double mn = std::min(std::min(p[0], p[1]), std::min(p[4], p[5]));
  if (!(mn > 0)) return std::numeric_limits<double>::quiet_NaN();
  return p[6] * (p[3] / (p[1] * p[5]) + p[2] / (p[0] * p[4]));
}

// trial parameters in (0, 1/2] for the parametrisation a + tau (b - a); false if N_e == 0
static bool edge_trials(const double* a, const double* b, int sing_a, double dm, std::vector<double>& r, int exact_nonzero = -1) {
  auto pl = [&](int k, double sc) { Pl p(2); p[0] = a[k] / sc; p[1] = (b[k] - a[k]) / sc; return p; };
  Pl s0 = pl(0, 1), s1 = pl(1, 1), d0 = pl(2, dm), d1 = pl(3, dm), x0 = pl(4, 1), x1 = pl(5, 1), ds = pl(6, 1);
  Pl s0x0 = p_mul(s0, x0), s1x1 = p_mul(s1, x1);
  Pl Num = p_mul(ds, p_add(p_mul(d1, s0x0), p_mul(d0, s1x1))), Den = p_mul(s0x0, s1x1);
  if (sing_a != 0) { Num.erase(Num.begin(), Num.begin() + 2); Den.erase(Den.begin(), Den.begin() + 2); }
  Pl Ne = p_add(p_mul(p_der(Num), Den), p_mul(Num, p_der(Den)), -1.0);
  if (exact_nonzero == 0) return false;
  if (exact_nonzero < 0 && pmaxabs(Ne) <= 1e-13 * pmaxabs(Num) * pmaxabs(Den)) return false;
  std::vector<double> t; real_trials(Ne, t); real_trials(p_der(Ne), t);
  for (double x : t) if (x > 0 && x <= 0.5 + 1e-9) r.push_back(x);
  return true;
}

// singular values of the upper triangular matrix [f g; 0 h] (LAPACK dlas2)
static void sv2x2(double f, double g, double h, double& ssmin, double& ssmax) {
  double fa = std::fabs(f), ga = std::fabs(g), ha = std::fabs(h), fhmn = std::min(fa, ha), fhmx = std::max(fa, ha);
  if (fhmn == 0) { ssmin = 0; if (fhmx == 0) ssmax = ga; else { double mx = std::max(fhmx, ga), mn = std::min(fhmx, ga); ssmax = mx * std::sqrt(1 + (mn / mx) * (mn / mx)); } return; }
  if (ga < fhmx) { double as = 1 + fhmn / fhmx, at = (fhmx - fhmn) / fhmx, au = (ga / fhmx) * (ga / fhmx); double c = 2 / (std::sqrt(as * as + au) + std::sqrt(at * at + au)); ssmin = fhmn * c; ssmax = fhmx / c; return; }
  double au = fhmx / ga;
  if (au == 0) { ssmin = (fhmn * fhmx) / ga; ssmax = ga; return; }
  double as = 1 + fhmn / fhmx, at = (fhmx - fhmn) / fhmx; double c = 1 / (std::sqrt(1 + (as * au) * (as * au)) + std::sqrt(1 + (at * au) * (at * au)));
  ssmin = (fhmn * c) * au; ssmin = ssmin + ssmin; ssmax = ga / (c + c);
}

// Tx: nv x 7 (s0, s1, d0, d1, 1 - s0, 1 - s1, s0 - s1); sing: 0, 1, -1; edges: two columns (1-based); faces: cycles.
// Returns the candidates in the order vertex, edge, face, diagonal (type codes 1 to 4), and counts.
// [[Rcpp::export]]
List k_candidates(NumericMatrix Tx, IntegerVector sing, IntegerMatrix edges, List faces,
                  Nullable<IntegerVector> edge_nonzero = R_NilValue, Nullable<IntegerVector> face_code = R_NilValue,
                  Nullable<NumericMatrix> face_coef = R_NilValue) {
  int nv = Tx.nrow(); g_root_calls = 0;
  bool exact = edge_nonzero.isNotNull() && face_code.isNotNull() && face_coef.isNotNull();
  IntegerVector enz = exact ? IntegerVector(edge_nonzero) : IntegerVector(0), fcd = exact ? IntegerVector(face_code) : IntegerVector(0);
  NumericMatrix fco = exact ? NumericMatrix(face_coef) : NumericMatrix(0, 6);
  if (exact && (enz.size() != edges.nrow() || fcd.size() != faces.size() || fco.nrow() != faces.size()))
    stop("k_candidates: exact flags of the wrong length");
  std::vector<double> T((size_t)nv * 7); for (int i = 0; i < nv; ++i) for (int k = 0; k < 7; ++k) T[(size_t)i * 7 + k] = Tx(i, k);
  auto row = [&](int i) { return &T[(size_t)i * 7]; };
  std::vector<double> val; std::vector<int> typ;
  auto add = [&](double v, int t) { if (std::isfinite(v)) { val.push_back(v); typ.push_back(t); } };
  for (int i = 0; i < nv; ++i) { const double* p = row(i); add(sing[i] == 0 ? p[6] * (p[3] / (p[1] * p[5]) + p[2] / (p[0] * p[4])) : 0.0, 1); }
  // (ii) edges
  long n_edge_used = 0; int ne = edges.nrow(); std::vector<double> ru, rv; double pt[7];
  for (int k = 0; k < ne; ++k) {
    int u = edges(k, 0) - 1, v = edges(k, 1) - 1;
    if (sing[u] != 0 && sing[v] != 0) continue;
    const double *a = row(u), *b = row(v);
    double dm = std::max(std::max(std::fabs(a[2]), std::fabs(a[3])), std::max(std::fabs(b[2]), std::fabs(b[3]))); if (dm == 0) continue;
    ru.clear(); rv.clear();
    int ex = exact ? enz[k] : -1; if (ex == 0) continue;
    bool ou = edge_trials(a, b, sing[u], dm, ru, ex), ov = edge_trials(b, a, sing[v], dm, rv, ex);
    if (!ou && !ov) continue;
    ++n_edge_used;
    if (ou) for (double r : ru) { for (int j = 0; j < 7; ++j) pt[j] = (1 - r) * a[j] + r * b[j]; add(f7(pt), 2); }
    if (ov) for (double r : rv) { for (int j = 0; j < 7; ++j) pt[j] = (1 - r) * b[j] + r * a[j]; add(f7(pt), 2); }
  }
  // (iii) two-dimensional faces on which S is injective
  long n_face_S = 0, n_phi0 = 0, n_L0 = 0, n_fit = 0, n_flat = 0; IntegerVector degL(7);
  int nfaces = faces.size(); std::vector<double> c1, c2, y0, y1, b1, b2, e1, e2, det, tc; std::vector<char> okT; std::vector<int> Fv;
  for (int fi = 0; fi < nfaces; ++fi) {
    IntegerVector F = faces[fi]; int nF = F.size(); if (nF < 3) continue;
    Fv.resize(nF); for (int i = 0; i < nF; ++i) Fv[i] = F[i] - 1;
    double cf[3][2]; Pl phi1, phi0, chi;
    if (exact) {
      // exact mode: every decision is taken from the exact face code, and the plane d_a = al + be s0 + ga s1 is
      // the exact one (k_exact_flags), rounded to double. No floating-point test can skip a face here.
      if (fcd[fi] == 1) continue;                                // S not injective on the affine hull
      ++n_face_S;
      if (fcd[fi] == 2) { ++n_phi0; continue; }
      if (fcd[fi] == 3) { ++n_L0; continue; }
      double sc = 0; for (int k = 0; k < 6; ++k) sc = std::max(sc, std::fabs(fco(fi, k)));
      if (!(sc > 0) || !std::isfinite(sc)) stop("k_candidates: exact plane coefficients of face %d are not usable", fi + 1);
      for (int a = 0; a < 2; ++a) for (int k = 0; k < 3; ++k) cf[k][a] = fco(fi, 3 * a + k) / sc;
    } else {
    double ctr0 = 0, ctr1 = 0; for (int i = 0; i < nF; ++i) { ctr0 += row(Fv[i])[0]; ctr1 += row(Fv[i])[1]; } ctr0 /= nF; ctr1 /= nF;
    c1.resize(nF); c2.resize(nF);
    for (int i = 0; i < nF; ++i) { c1[i] = row(Fv[i])[0] - ctr0; c2[i] = row(Fv[i])[1] - ctr1; }
    // QR with column pivoting of the centred S (two columns), by modified Gram-Schmidt with one reorthogonalisation
    double n1 = 0, n2 = 0; for (int i = 0; i < nF; ++i) { n1 += c1[i] * c1[i]; n2 += c2[i] * c2[i]; }
    bool swp = n2 > n1; std::vector<double> &qa = swp ? c2 : c1, &qb = swp ? c1 : c2;
    double r11 = std::sqrt(swp ? n2 : n1); if (r11 == 0) continue;
    for (int i = 0; i < nF; ++i) qa[i] /= r11;
    double r12 = 0; for (int i = 0; i < nF; ++i) r12 += qa[i] * qb[i];
    for (int i = 0; i < nF; ++i) qb[i] -= r12 * qa[i];
    double r12b = 0; for (int i = 0; i < nF; ++i) r12b += qa[i] * qb[i];
    for (int i = 0; i < nF; ++i) qb[i] -= r12b * qa[i];
    r12 += r12b;
    double r22 = 0; for (int i = 0; i < nF; ++i) r22 += qb[i] * qb[i]; r22 = std::sqrt(r22);
    double svmin, svmax; sv2x2(r11, r12, r22, svmin, svmax);
    if (svmax == 0 || svmin <= 1e-10 * svmax) continue;          // S(face) is a segment or a point
    ++n_face_S;
    double dm = 0; for (int i = 0; i < nF; ++i) { dm = std::max(dm, std::fabs(row(Fv[i])[2])); dm = std::max(dm, std::fabs(row(Fv[i])[3])); }
    if (dm == 0) { ++n_phi0; continue; }
    if (r22 == 0) { ++n_fit; continue; }
    for (int i = 0; i < nF; ++i) qb[i] /= r22;
    // d_a / dm = cf[0][a] + cf[1][a] s0 + cf[2][a] s1
    for (int a = 0; a < 2; ++a) {
      double mean = 0; for (int i = 0; i < nF; ++i) mean += row(Fv[i])[2 + a] / dm; mean /= nF;
      double z1 = 0, z2 = 0; for (int i = 0; i < nF; ++i) { double y = row(Fv[i])[2 + a] / dm - mean; z1 += qa[i] * y; z2 += qb[i] * y; }
      double bb = z2 / r22, ba = (z1 - r12 * bb) / r11;            // coefficients of the pivoted columns
      double beta0 = swp ? bb : ba, beta1 = swp ? ba : bb;         // of s0 and of s1
      cf[0][a] = mean - (beta0 * ctr0 + beta1 * ctr1); cf[1][a] = beta0; cf[2][a] = beta1;
    }
    double de0 = cf[0][0] + cf[1][0] + cf[2][0], t00 = -cf[1][0], t01 = -cf[2][0];
    double de1 = cf[0][1] + cf[1][1] + cf[2][1], t10 = -cf[1][1], t11 = -cf[2][1];
    phi1 = {de1 + t11, t10}; phi0 = {-t01, -(de0 + t00)}; chi = {de0 + t01, t00 - t11, -(de1 + t10)};
    double mc0 = std::max(std::fabs(cf[0][0]), std::max(std::fabs(cf[1][0]), std::fabs(cf[2][0])));
    double mc1 = std::max(std::fabs(cf[0][1]), std::max(std::fabs(cf[1][1]), std::fabs(cf[2][1])));
    if (pmaxabs(phi1) <= 1e-12 * mc1 || pmaxabs(phi0) <= 1e-12 * mc0) { ++n_phi0; continue; }
    }
    if (exact) {
      double de0 = cf[0][0] + cf[1][0] + cf[2][0], t00 = -cf[1][0], t01 = -cf[2][0];
      double de1 = cf[0][1] + cf[1][1] + cf[2][1], t10 = -cf[1][1], t11 = -cf[2][1];
      phi1 = {de1 + t11, t10}; phi0 = {-t01, -(de0 + t00)}; chi = {de0 + t01, t00 - t11, -(de1 + t10)};
    }
    double lo = INFINITY, hi = -INFINITY; bool any = false;
    for (int i = 0; i < nF; ++i) { double t = row(Fv[i])[4] / row(Fv[i])[5]; if (std::isfinite(t) && t > 0) { double l = std::log(t); lo = std::min(lo, l); hi = std::max(hi, l); any = true; } }
    double tau = any ? std::exp(0.5 * (lo + hi)) : 1.0;
    Pl p1 = p_scale(phi1, tau), p0 = p_scale(phi0, tau), ch = p_scale(chi, tau);
    Pl pp = p_mul(p1, p0), E = p_add(p_shiftx(p_der(pp)), pp, -1.0), D = p_add(p_shiftx(p_der(ch)), ch, -1.0);
    Pl tE2 = p_shiftx(p_mul(E, E)); for (double& x : tE2) x *= tau;
    Pl L = p_add(tE2, p_mul(pp, p_mul(D, D)), -1.0);
    if (!exact && pmaxabs(E) <= 1e-12 * pmaxabs(pp) && pmaxabs(D) <= 1e-12 * pmaxabs(ch)) { ++n_L0; continue; }
    int dg = (int)p_trim(L, 1e-11).size() - 1; degL[std::min(dg, 6)] += 1;
    tc.clear(); real_trials(L, tc); real_trials(p_der(L), tc); real_trials(D, tc); real_trials(E, tc);
    // fan triangulation of S(face) from its first vertex
    int nt = nF - 2; b1.resize(nt); b2.resize(nt); e1.resize(nt); e2.resize(nt); det.resize(nt); okT.resize(nt);
    double S10 = row(Fv[0])[0], S11 = row(Fv[0])[1], mdet = 0;
    for (int j = 0; j < nt; ++j) {
      b1[j] = row(Fv[j + 1])[0] - S10; b2[j] = row(Fv[j + 1])[1] - S11; e1[j] = row(Fv[j + 2])[0] - S10; e2[j] = row(Fv[j + 2])[1] - S11;
      det[j] = b1[j] * e2[j] - b2[j] * e1[j]; mdet = std::max(mdet, std::fabs(det[j]));
    }
    for (int j = 0; j < nt; ++j) okT[j] = std::fabs(det[j]) > 1e-13 * mdet;
    if (!(mdet > 0)) { ++n_flat; continue; }                    // S(face) degenerate in double: reported, not searched
    for (double tu : tc) {
      double tt = tau * tu; if (!std::isfinite(tt) || tt <= 0) continue;
      double at = p_val(phi1, tt), bt = p_val(phi0, tt), q = bt / (tt * at); if (!std::isfinite(q) || q <= 0) continue;
      double eta = std::sqrt(q), s1 = (tt - 1) / (tt - eta), s0 = eta * s1;
      if (!std::isfinite(s1) || !std::isfinite(s0) || !(std::min(std::min(s0, s1), std::min(1 - s0, 1 - s1)) > 0)) continue;
      double q1 = s0 - S10, q2 = s1 - S11, best = -INFINITY; int kb = -1; double wb[3] = {0, 0, 0};
      for (int j = 0; j < nt; ++j) {
        if (!okT[j]) continue;
        double w2 = (q1 * e2[j] - q2 * e1[j]) / det[j], w3 = (b1[j] * q2 - b2[j] * q1) / det[j], w1 = 1 - w2 - w3;
        double mn = std::min(w1, std::min(w2, w3));
        if (mn > best) { best = mn; kb = j; wb[0] = w1; wb[1] = w2; wb[2] = w3; }
      }
      if (kb < 0 || best < -1e-12) continue;                     // outside the polygon
      double sw = 0; for (int j = 0; j < 3; ++j) { wb[j] = std::max(wb[j], 0.0); sw += wb[j]; }
      const double *v1 = row(Fv[0]), *v2 = row(Fv[kb + 1]), *v3 = row(Fv[kb + 2]);
      for (int j = 0; j < 7; ++j) pt[j] = (wb[0] / sw) * v1[j] + (wb[1] / sw) * v2[j] + (wb[2] / sw) * v3[j];
      add(f7(pt), 3);
    }
  }
  // (iv) the diagonal
  double mn7 = INFINITY, mx7 = -INFINITY; for (int i = 0; i < nv; ++i) { mn7 = std::min(mn7, row(i)[6]); mx7 = std::max(mx7, row(i)[6]); }
  if (mn7 <= 0 && mx7 >= 0) add(0.0, 4);
  return List::create(_["value"] = wrap(val), _["type"] = wrap(typ),
    _["counts"] = NumericVector::create(_["edges_used"] = (double)n_edge_used, _["faces_S_injective"] = (double)n_face_S, _["faces_phi_zero"] = (double)n_phi0,
                                        _["faces_L_zero"] = (double)n_L0, _["faces_fit_failed"] = (double)n_fit, _["faces_flat_double"] = (double)n_flat, _["polynomials_solved"] = (double)g_root_calls),
    _["deg_L"] = degL);
}

// ------------------------------------------------------------------------------------------------- exact zero tests
// k_exact_flags: the four decisions of k_candidates that the floating-point version takes with relative
// thresholds, taken in exact rational arithmetic from the exact values (s0, s1, d0, d1) held by the pointer.
//   edge_nonzero[k] = 1 if N_e is not identically zero on edge k (0 also if both ends are singular);
//   face_code[f]    = 0 (candidates of type (iii) are sought), 1 (S not injective on the affine hull),
//                     2 (phi_1 or phi_0 identically zero), 3 (L identically zero).
// idx maps the rows of the candidate routine (1-based) to the points of the pointer (1-based).
typedef std::vector<mpq_class> Qp;
static Qp qp_mul(const Qp& p, const Qp& q) { Qp r(p.size() + q.size() - 1, mpq_class(0)); for (size_t i = 0; i < p.size(); ++i) for (size_t j = 0; j < q.size(); ++j) r[i + j] += p[i] * q[j]; return r; }
static Qp qp_add(const Qp& p, const Qp& q, int sg = 1) { size_t n = std::max(p.size(), q.size()); Qp r(n, mpq_class(0)); for (size_t i = 0; i < p.size(); ++i) r[i] = p[i]; for (size_t i = 0; i < q.size(); ++i) { if (sg > 0) r[i] += q[i]; else r[i] -= q[i]; } return r; }
static Qp qp_der(const Qp& p) { if (p.size() <= 1) return Qp(1, mpq_class(0)); Qp r(p.size() - 1); for (size_t i = 1; i < p.size(); ++i) r[i - 1] = p[i] * (long)i; return r; }
static Qp qp_shift(const Qp& p) { Qp r(p.size() + 1, mpq_class(0)); for (size_t i = 0; i < p.size(); ++i) r[i + 1] = p[i]; return r; }
static bool qp_zero(const Qp& p) { for (const auto& x : p) if (x != 0) return false; return true; }

// [[Rcpp::export]]
List k_exact_flags(SEXP ptr, IntegerVector idx, IntegerMatrix edges, List faces) {
  XPtr<PolyData> P(ptr); if ((int)P->TV.size() != P->nv * 4) stop("k_exact_flags: TV is not filled");
  auto tv = [&](int r, int a) -> const mpq_class& { return P->TV[(size_t)(idx[r] - 1) * 4 + a]; };
  const mpq_class one(1);
  int ne = edges.nrow(); IntegerVector enz(ne);
  for (int k = 0; k < ne; ++k) {
    int u = edges(k, 0) - 1, v = edges(k, 1) - 1;
    auto lin = [&](const mpq_class& x, const mpq_class& y) { return Qp{x, y - x}; };
    Qp s0 = lin(tv(u, 0), tv(v, 0)), s1 = lin(tv(u, 1), tv(v, 1)), d0 = lin(tv(u, 2), tv(v, 2)), d1 = lin(tv(u, 3), tv(v, 3));
    Qp x0 = qp_add(Qp{one}, s0, -1), x1 = qp_add(Qp{one}, s1, -1), ds = qp_add(s0, s1, -1);
    Qp s0x0 = qp_mul(s0, x0), s1x1 = qp_mul(s1, x1);
    Qp Num = qp_mul(ds, qp_add(qp_mul(d1, s0x0), qp_mul(d0, s1x1))), Den = qp_mul(s0x0, s1x1);
    if (qp_zero(Den)) { enz[k] = 0; continue; }
    enz[k] = qp_zero(qp_add(qp_mul(qp_der(Num), Den), qp_mul(Num, qp_der(Den)), -1)) ? 0 : 1;
  }
  int nf = faces.size(); IntegerVector code(nf); NumericMatrix coef(nf, 6); std::fill(coef.begin(), coef.end(), NA_REAL);
  for (int fi = 0; fi < nf; ++fi) {
    IntegerVector F = faces[fi]; int nF = F.size(); if (nF < 3) { code[fi] = 1; continue; }
    std::vector<int> Fv(nF); for (int i = 0; i < nF; ++i) Fv[i] = F[i] - 1;
    // three vertices with affinely independent images under S
    int i1 = -1, i2 = -1; mpq_class det;
    for (int i = 1; i < nF && i1 < 0; ++i) if (tv(Fv[i], 0) != tv(Fv[0], 0) || tv(Fv[i], 1) != tv(Fv[0], 1)) i1 = i;
    if (i1 >= 0) for (int i = 1; i < nF; ++i) {
      if (i == i1) continue;
      mpq_class dt = (tv(Fv[i1], 0) - tv(Fv[0], 0)) * (tv(Fv[i], 1) - tv(Fv[0], 1)) - (tv(Fv[i1], 1) - tv(Fv[0], 1)) * (tv(Fv[i], 0) - tv(Fv[0], 0));
      if (dt != 0) { i2 = i; det = dt; break; }
    }
    if (i2 < 0) { code[fi] = 1; continue; }
    // d_a = al + be s0 + ga s1 on the affine hull (Cramer with the three vertices)
    mpq_class e1s0 = tv(Fv[i1], 0) - tv(Fv[0], 0), e1s1 = tv(Fv[i1], 1) - tv(Fv[0], 1), e2s0 = tv(Fv[i2], 0) - tv(Fv[0], 0), e2s1 = tv(Fv[i2], 1) - tv(Fv[0], 1);
    mpq_class al[2], be[2], ga[2];
    for (int a = 0; a < 2; ++a) {
      mpq_class e1d = tv(Fv[i1], 2 + a) - tv(Fv[0], 2 + a), e2d = tv(Fv[i2], 2 + a) - tv(Fv[0], 2 + a);
      be[a] = (e1d * e2s1 - e1s1 * e2d) / det; ga[a] = (e1s0 * e2d - e1d * e2s0) / det;
      al[a] = tv(Fv[0], 2 + a) - be[a] * tv(Fv[0], 0) - ga[a] * tv(Fv[0], 1);
      coef(fi, 3 * a) = al[a].get_d(); coef(fi, 3 * a + 1) = be[a].get_d(); coef(fi, 3 * a + 2) = ga[a].get_d();
    }
    // as in R/exact_T.R: d_a = delta_a + theta_a0 (1 - s0) + theta_a1 (1 - s1)
    mpq_class al0 = al[0] + be[0] + ga[0], be0 = -be[0], ga0 = -ga[0], al1 = al[1] + be[1] + ga[1], be1 = -be[1], ga1 = -ga[1];
    Qp phi1 = {ga1 + al1, be1}, phi0 = {-ga0, -(be0 + al0)};
    Qp chi = qp_add(qp_mul(Qp{0, -1}, Qp{ga1, al1 + be1}), Qp{ga0 + al0, be0}, 1);
    if (qp_zero(phi1) || qp_zero(phi0)) { code[fi] = 2; continue; }
    Qp pp = qp_mul(phi1, phi0), tp = {0, 1};
    Qp E = qp_add(qp_mul(tp, qp_der(pp)), pp, -1), D = qp_add(qp_mul(tp, qp_der(chi)), chi, -1);
    // L = t E^2 - phi_1 phi_0 D^2 vanishes identically iff E and D do (Lemma 3, given phi_1 phi_0 != 0)
    code[fi] = (qp_zero(E) && qp_zero(D)) ? 3 : 0;
  }
  return List::create(_["edge_nonzero"] = enz, _["face_code"] = code, _["face_coef"] = coef);
}

// ------------------------------------------------------------------------------------------------- direct projection
// k_project: the points of T(X) needed for its convex hull, by linear programs over X, without the vertices of X.
// The convex hull method for polyhedral projection: alternate the convex hull of the points found so far with one
// linear program per unverified facet. A facet a . u <= b of the current hull (u: coordinates of R^4 that are
// injective on the affine hull of T(X)) is a facet of T(X) iff max_{x in X} a . u(T(x)) = b; otherwise the
// maximizer's image lies beyond it and is added. Verified facets remain facets of later hulls (their points stay and
// every later point satisfies them), so each is solved once. The affine hull of T(X) is found first: for every
// direction c orthogonal to the points found so far, c . T is constant on X iff its maximum and minimum over X agree.
// Linear programs: cddlib, dual simplex, exact rational arithmetic (GMP); a basic optimal solution is a vertex of X,
// so the points added are images of vertices of X and the method terminates. The hull is that of dd_cone_int above.
// Returns a pointer of the same type as k_vrep, with nv = number of distinct points and TV = their coordinates, to
// be passed to k_tcheck and k_hull, together with counts of the work.
static void lp_init(dd_MatrixPtr M, const std::vector<mpq_class>& A, int m, int d) {
  for (int i = 0; i < m; ++i) for (int j = 0; j < d; ++j) mpq_set(M->matrix[i][j], A[(size_t)i * d + j].get_mpq_t());
  M->representation = dd_Inequality; M->numbtype = dd_Rational;
}
// maximize c0 + c . x over X; returns the optimal value and a basic optimal solution
static void lp_max(dd_MatrixPtr M, const std::vector<mpq_class>& c, mpq_class& val, std::vector<mpq_class>& x, long& nlp) {
  int d = (int)M->colsize; M->objective = dd_LPmax;
  for (int j = 0; j < d; ++j) mpq_set(M->rowvec[j], c[j].get_mpq_t());
  dd_ErrorType err = dd_NoError; dd_LPPtr lp = dd_Matrix2LP(M, &err);
  if (err != dd_NoError || lp == NULL) stop("k_project: dd_Matrix2LP error %d", (int)err);
  dd_LPSolve(lp, dd_DualSimplex, &err);
  if (err != dd_NoError) { dd_FreeLPData(lp); stop("k_project: dd_LPSolve error %d", (int)err); }
  if (lp->LPS != dd_Optimal) { int s = (int)lp->LPS; dd_FreeLPData(lp); stop("k_project: LP status %d (X empty or unbounded?)", s); }
  val = mpq_class(lp->optvalue); x.resize(d - 1);
  for (int j = 1; j < d; ++j) x[j - 1] = mpq_class(lp->sol[j]);
  dd_FreeLPData(lp); ++nlp;
}
// lexicographic maximum over X: maximize objs[0], then objs[1] subject to objs[0] at its optimum, and so on (two
// inequality rows per fixed objective). If the later objectives determine a point of T(X) uniquely, the image of
// the returned solution is the unique lexicographic maximizer, hence a vertex of T(X). val0 is the first optimum.
// With first_done, val0 is the known optimum of objs[0] and the first LP is not solved again.
static void lp_lexmax(dd_MatrixPtr M, const std::vector<std::vector<mpq_class>>& objs, mpq_class& val0, std::vector<mpq_class>& x, long& nlp,
                      bool first_done = false) {
  int m = (int)M->rowsize, d = (int)M->colsize, k = (int)objs.size();
  if (!first_done) lp_max(M, objs[0], val0, x, nlp);
  if (k == 1) return;
  dd_MatrixPtr Mx = dd_CreateMatrix(m + 2 * (k - 1), d);
  for (int i = 0; i < m; ++i) for (int j = 0; j < d; ++j) mpq_set(Mx->matrix[i][j], M->matrix[i][j]);
  for (int i = m; i < m + 2 * (k - 1); ++i) for (int j = 0; j < d; ++j) mpq_set_si(Mx->matrix[i][j], 0, 1);
  Mx->representation = dd_Inequality; Mx->numbtype = dd_Rational;
  mpq_class v = val0, b, t;
  for (int s = 1; s < k; ++s) {
    const std::vector<mpq_class>& c = objs[s - 1]; int r = m + 2 * (s - 1);
    b = c[0] - v; mpq_set(Mx->matrix[r][0], b.get_mpq_t()); b = -b; mpq_set(Mx->matrix[r + 1][0], b.get_mpq_t());
    for (int j = 1; j < d; ++j) { mpq_set(Mx->matrix[r][j], c[j].get_mpq_t()); t = -c[j]; mpq_set(Mx->matrix[r + 1][j], t.get_mpq_t()); }
    lp_max(Mx, objs[s], v, x, nlp);
  }
  dd_FreeMatrix(Mx);
}

// k_lp_box: exact bounds min x_j and max x_j over X = {x : A (1, x) >= 0} by 2N linear programs (cddlib),
// the variable box of the formulation given to SCIP. X must be nonempty and bounded.
// [[Rcpp::export]]
List k_lp_box(CharacterMatrix A) {
  cdd_init();
  int m = A.nrow(), d = A.ncol(), N = d - 1;
  std::vector<mpq_class> Aq((size_t)m * d);
  for (int i = 0; i < m; ++i) for (int j = 0; j < d; ++j) Aq[(size_t)i * d + j] = q_from(as<std::string>(A(i, j)));
  dd_MatrixPtr M = dd_CreateMatrix(m, d); lp_init(M, Aq, m, d);
  CharacterVector lo(N), hi(N); long nlp = 0; std::vector<mpq_class> c(d), x; mpq_class v;
  for (int j = 0; j < N; ++j) {
    for (int k = 0; k < d; ++k) c[k] = 0;
    c[j + 1] = 1; lp_max(M, c, v, x, nlp); hi[j] = v.get_str();
    c[j + 1] = -1; lp_max(M, c, v, x, nlp); v = -v; lo[j] = v.get_str();
  }
  dd_FreeMatrix(M);
  return List::create(_["lo"] = lo, _["hi"] = hi);
}

// exact null space of the rows R (each of length 4): a basis of {c : R c = 0}
static std::vector<std::vector<mpq_class>> nullspace4(std::vector<std::vector<mpq_class>> R) {
  const int n = 4; std::vector<int> pivc; int r = 0;
  for (int c = 0; c < n && r < (int)R.size(); ++c) {
    int p = -1; for (int i = r; i < (int)R.size(); ++i) if (R[i][c] != 0) { p = i; break; }
    if (p < 0) continue;
    std::swap(R[r], R[p]); mpq_class f = R[r][c]; for (int k = 0; k < n; ++k) R[r][k] /= f;
    for (int i = 0; i < (int)R.size(); ++i) if (i != r && R[i][c] != 0) { mpq_class g = R[i][c]; for (int k = 0; k < n; ++k) R[i][k] -= g * R[r][k]; }
    pivc.push_back(c); ++r;
  }
  std::vector<std::vector<mpq_class>> out;
  for (int fcol = 0; fcol < n; ++fcol) {
    if (std::find(pivc.begin(), pivc.end(), fcol) != pivc.end()) continue;
    std::vector<mpq_class> v(n, mpq_class(0)); v[fcol] = 1;
    for (int i = 0; i < r; ++i) v[pivc[i]] = -R[i][fcol];
    out.push_back(v);
  }
  return out;
}

// [[Rcpp::export]]
List k_project(CharacterMatrix A, CharacterMatrix F, int max_rounds = 100000, bool lex = false) {
  cdd_init();
  int m = A.nrow(), d = A.ncol(), N = d - 1; const int K = 4;
  if (F.nrow() != K || F.ncol() != d) stop("k_project: F must be 4 x (N + 1)");
  XPtr<PolyData> P(new PolyData, true); P->N = 0; P->m = 0;
  std::vector<mpq_class> Aq((size_t)m * d), Fq((size_t)K * d);
  for (int i = 0; i < m; ++i) for (int j = 0; j < d; ++j) Aq[(size_t)i * d + j] = q_from(as<std::string>(A(i, j)));
  for (int a = 0; a < K; ++a) for (int j = 0; j < d; ++j) Fq[(size_t)a * d + j] = q_from(as<std::string>(F(a, j)));
  dd_MatrixPtr M = dd_CreateMatrix(m, d); lp_init(M, Aq, m, d);
  long nlp = 0, nhull = 0, nfacet_lp = 0, rounds = 0;
  // emptiness: one LP with the zero objective
  {
    M->objective = dd_LPmax; for (int j = 0; j < d; ++j) mpq_set_si(M->rowvec[j], 0, 1);
    dd_ErrorType err = dd_NoError; dd_LPPtr lp = dd_Matrix2LP(M, &err);
    if (err != dd_NoError || lp == NULL) { dd_FreeMatrix(M); stop("k_project: dd_Matrix2LP error %d", (int)err); }
    dd_LPSolve(lp, dd_DualSimplex, &err); ++nlp;
    bool empty = (err == dd_NoError && lp->LPS == dd_Inconsistent);
    bool ok = (err == dd_NoError && lp->LPS == dd_Optimal);
    dd_FreeLPData(lp);
    if (empty) { dd_FreeMatrix(M); return List::create(_["status"] = "empty", _["lps"] = (double)nlp); }
    if (!ok) { dd_FreeMatrix(M); stop("k_project: the feasibility LP failed"); }
  }
  // objective c0 + c . x of the linear functional w . T(x)
  auto objective = [&](const std::vector<mpq_class>& w, std::vector<mpq_class>& c) {
    c.assign(d, mpq_class(0));
    for (int a = 0; a < K; ++a) if (w[a] != 0) for (int j = 0; j < d; ++j) c[j] += w[a] * Fq[(size_t)a * d + j];
  };
  auto image = [&](const std::vector<mpq_class>& x) {
    std::vector<mpq_class> t(K);
    for (int a = 0; a < K; ++a) { mpq_class v = Fq[(size_t)a * d]; for (int j = 0; j < N; ++j) if (Fq[(size_t)a * d + j + 1] != 0) v += Fq[(size_t)a * d + j + 1] * x[j]; t[a] = v; }
    return t;
  };
  std::vector<std::vector<mpq_class>> pts; std::unordered_set<std::string> keys;
  auto key_of = [&](const std::vector<mpq_class>& t) { std::string s; for (int a = 0; a < K; ++a) { if (a) s += "|"; s += t[a].get_str(); } return s; };
  auto add_point = [&](const std::vector<mpq_class>& t) {
    if (!keys.insert(key_of(t)).second) return false;
    pts.push_back(t); return true;
  };
  std::vector<mpq_class> c, x, w(K); mpq_class val;
  // lex = true: every point added is the lexicographic maximizer of (objective, coordinates), a vertex of T(X); in
  // phase 1 all four coordinates break ties, in phase 2 the coordinates cols, which are injective on the affine hull.
  long q_point = 0, q_verify = 0, q_skipped = 0, lps_phase1 = 0;
  std::vector<int> tie_cols = {0, 1, 2, 3};
  auto argmax = [&](const std::vector<mpq_class>& c0, mpq_class& v, std::vector<mpq_class>& xs, bool first_done = false) {
    if (!lex) { if (!first_done) lp_max(M, c0, v, xs, nlp); return; }
    std::vector<std::vector<mpq_class>> objs = {c0}; std::vector<mpq_class> wk(K), ck;
    for (int k : tie_cols) { std::fill(wk.begin(), wk.end(), mpq_class(0)); wk[k] = 1; objective(wk, ck); objs.push_back(ck); }
    lp_lexmax(M, objs, v, xs, nlp, first_done);
  };
  // phase 1: affine hull
  { std::fill(w.begin(), w.end(), mpq_class(0)); w[0] = 1; objective(w, c); argmax(c, val, x); add_point(image(x)); }
  int n_eq = 0;
  for (;;) {
    std::vector<std::vector<mpq_class>> D;
    for (size_t i = 1; i < pts.size(); ++i) { std::vector<mpq_class> r(K); for (int a = 0; a < K; ++a) r[a] = pts[i][a] - pts[0][a]; D.push_back(r); }
    std::vector<std::vector<mpq_class>> NS = D.empty() ? nullspace4({}) : nullspace4(D);
    bool grew = false; n_eq = 0;
    for (auto& v : NS) {
      mpq_class at0 = 0; for (int a = 0; a < K; ++a) at0 += v[a] * pts[0][a];
      objective(v, c); lp_max(M, c, val, x, nlp);
      if (val > at0) { argmax(c, val, x, true); add_point(image(x)); grew = true; break; }
      for (int a = 0; a < K; ++a) w[a] = -v[a];
      objective(w, c); lp_max(M, c, val, x, nlp);
      if (-val < at0) { argmax(c, val, x, true); add_point(image(x)); grew = true; break; }
      ++n_eq;
    }
    if (!grew) break;
  }
  int dim = (int)pts.size() - 1; lps_phase1 = nlp;
  // coordinates injective on the affine hull
  std::vector<int> cols;
  {
    std::vector<std::vector<mpq_class>> basis; std::vector<int> piv;
    for (int k = 0; k < K && (int)cols.size() < dim; ++k) {
      std::vector<mpq_class> v(dim); for (int i = 1; i <= dim; ++i) v[i - 1] = pts[i][k] - pts[0][k];
      for (size_t b = 0; b < basis.size(); ++b) if (v[piv[b]] != 0) { mpq_class f = v[piv[b]]; for (int i = 0; i < dim; ++i) v[i] -= f * basis[b][i]; }
      int nz = -1; for (int i = 0; i < dim; ++i) if (v[i] != 0) { nz = i; break; }
      if (nz < 0) continue;
      mpq_class f = v[nz]; for (int i = 0; i < dim; ++i) v[i] /= f;
      basis.push_back(v); piv.push_back(nz); cols.push_back(k);
    }
    if ((int)cols.size() != dim) { dd_FreeMatrix(M); stop("k_project: internal error in the affine hull"); }
  }
  tie_cols = cols;
  // phase 2: convex hull method in the coordinates cols
  std::unordered_set<std::string> verified; long nfacets_final = 0;
  if (dim >= 1) {
    for (;;) {
      if (++rounds > max_rounds) { dd_FreeMatrix(M); stop("k_project: more than max_rounds rounds"); }
      int nd = (int)pts.size(), dc = dim + 1; std::vector<mpz_class> Ai((size_t)nd * dc);
      for (int i = 0; i < nd; ++i) {
        mpz_class den = 1; for (int j = 0; j < dim; ++j) mpz_lcm(den.get_mpz_t(), den.get_mpz_t(), pts[i][cols[j]].get_den_mpz_t());
        std::vector<mpz_class> row(dc); row[0] = den; for (int j = 0; j < dim; ++j) { mpq_class t = pts[i][cols[j]] * den; row[j + 1] = t.get_num(); }
        make_primitive(row); for (int j = 0; j < dc; ++j) Ai[(size_t)i * dc + j] = row[j];
      }
      std::vector<int> order(nd); for (int i = 0; i < nd; ++i) order[i] = i;
      DDOut dd; dd_cone_int(Ai, nd, dc, order, dd); ++nhull;
      if (!dd.pointed) { dd_FreeMatrix(M); stop("k_project: the points do not span the affine hull"); }
      std::vector<std::vector<mpq_class>> newpts; long nf = (long)dd.rays.size();
      for (auto& ray : dd.rays) {
        std::string k; for (int j = 0; j < dc; ++j) { if (j) k += ","; k += ray[j].get_str(); }
        if (verified.count(k)) continue;
        // lex: a facet violated by a point found in this round is no facet of the next hull; it is not queried
        if (lex) {
          bool cut = false;
          for (auto& t : newpts) { mpq_class s0 = mpq_class(ray[0]); for (int j = 0; j < dim; ++j) s0 += mpq_class(ray[j + 1]) * t[cols[j]]; if (s0 < 0) { cut = true; break; } }
          if (cut) { ++q_skipped; continue; }
        }
        // facet ray[0] + ray[1..] . u >= 0, i.e. maximize -ray[1..] . u and compare with ray[0]
        std::fill(w.begin(), w.end(), mpq_class(0)); for (int j = 0; j < dim; ++j) w[cols[j]] = mpq_class(-ray[j + 1]);
        objective(w, c); lp_max(M, c, val, x, nlp); ++nfacet_lp;
        if (val > mpq_class(ray[0])) { argmax(c, val, x, true); newpts.push_back(image(x)); ++q_point; }
        else { verified.insert(k); ++q_verify; }
      }
      bool grew = false; for (auto& t : newpts) if (add_point(t)) grew = true;
      if (!grew) { nfacets_final = nf; break; }
    }
  }
  dd_FreeMatrix(M);
  int nd = (int)pts.size(); P->nv = nd; P->TV.resize((size_t)nd * K);
  for (int i = 0; i < nd; ++i) for (int a = 0; a < K; ++a) P->TV[(size_t)i * K + a] = pts[i][a];
  return List::create(_["status"] = "ok", _["ptr"] = P, _["npts"] = nd, _["dim"] = dim, _["n_equations"] = n_eq,
                      _["nfacets"] = (double)nfacets_final, _["lps"] = (double)nlp, _["facet_lps"] = (double)nfacet_lp,
                      _["hulls"] = (double)nhull, _["rounds"] = (double)rounds, _["lex"] = lex, _["q_point"] = (double)q_point,
                      _["q_verify"] = (double)q_verify, _["q_skipped"] = (double)q_skipped, _["lps_phase1"] = (double)lps_phase1);
}

// k_hrep: exact H-representation of the convex hull of the points of a pointer (TV filled) in R^4, by cddlib:
// rows "b|a1|a2|a3|a4" meaning b + a . t >= 0, and a flag for the rows that are equations (the affine hull).
// k_from_points: a pointer whose points are given exact rationals "s0|s1|d0|d1", for k_hrep (instance generation)
// [[Rcpp::export]]
SEXP k_from_points(CharacterVector keys) {
  XPtr<PolyData> P(new PolyData, true); P->N = 0; P->m = 0; P->nv = keys.size(); P->TV.assign((size_t)P->nv * 4, mpq_class(0));
  for (int i = 0; i < P->nv; ++i) {
    std::string k = as<std::string>(keys[i]); size_t st = 0;
    for (int a = 0; a < 4; ++a) { size_t e = (a < 3) ? k.find('|', st) : std::string::npos; if (a < 3 && e == std::string::npos) stop("k_from_points: bad key");
      P->TV[(size_t)i * 4 + a] = q_from(k.substr(st, (a < 3 ? e : k.size()) - st)); st = e + 1; }
  }
  return P;
}

// [[Rcpp::export]]
List k_hrep(SEXP ptr) {
  cdd_init();
  XPtr<PolyData> P(ptr); int nv = P->nv; const int K = 4;
  if ((int)P->TV.size() != nv * K) stop("k_hrep: TV is not filled");
  dd_MatrixPtr M = dd_CreateMatrix(nv, K + 1);
  for (int i = 0; i < nv; ++i) { mpq_set_si(M->matrix[i][0], 1, 1); for (int a = 0; a < K; ++a) mpq_set(M->matrix[i][a + 1], P->TV[(size_t)i * K + a].get_mpq_t()); }
  M->representation = dd_Generator; M->numbtype = dd_Rational;
  dd_ErrorType err = dd_NoError; dd_PolyhedraPtr poly = dd_DDMatrix2Poly(M, &err);
  if (err != dd_NoError) { dd_FreeMatrix(M); stop("k_hrep: cddlib error %d", (int)err); }
  dd_MatrixPtr H = dd_CopyInequalities(poly); int nf = (int)H->rowsize;
  CharacterVector rows(nf); LogicalVector eq(nf);
  for (int f = 0; f < nf; ++f) {
    std::string s; for (int j = 0; j <= K; ++j) { if (j) s += "|"; s += mpq_class(H->matrix[f][j]).get_str(); }
    rows[f] = s; eq[f] = set_member(f + 1, H->linset) ? TRUE : FALSE;
  }
  dd_FreeMatrix(H); dd_FreePolyhedra(poly); dd_FreeMatrix(M);
  return List::create(_["rows"] = rows, _["eq"] = eq);
}

// k_tcheck: the output of k_tvalues for a pointer whose TV is already filled (k_project): values in double
// precision, singular points and the conditions (G1)-(G3) at the points of T(X) found, which include its vertices.
// [[Rcpp::export]]
List k_tcheck(SEXP ptr) {
  XPtr<PolyData> P(ptr); int nv = P->nv;
  if ((int)P->TV.size() != nv * 4) stop("k_tcheck: TV is not filled");
  NumericMatrix Td(nv, 7); IntegerVector sing(nv);
  bool g1 = true, g2 = true, g3 = true; int n_one = 0, n_zero = 0; const mpq_class one(1);
  for (int i = 0; i < nv; ++i) {
    const mpq_class &s0 = P->TV[(size_t)i * 4], &s1 = P->TV[(size_t)i * 4 + 1], &d0 = P->TV[(size_t)i * 4 + 2], &d1 = P->TV[(size_t)i * 4 + 3];
    if (s0 < 0 || s0 > 1 || s1 < 0 || s1 > 1) g1 = false;
    bool is_one = (s0 == 1 && s1 == 1), is_zero = (s0 == 0 && s1 == 0);
    if ((s0 == 0 || s0 == 1 || s1 == 0 || s1 == 1) && !(is_one || is_zero)) g2 = false;
    if ((is_one || is_zero) && (d0 != 0 || d1 != 0)) g3 = false;
    sing[i] = is_one ? 1 : (is_zero ? -1 : 0); n_one += is_one; n_zero += is_zero;
    mpq_class x0 = one - s0, x1 = one - s1, ds = s0 - s1;
    Td(i, 0) = s0.get_d(); Td(i, 1) = s1.get_d(); Td(i, 2) = d0.get_d(); Td(i, 3) = d1.get_d();
    Td(i, 4) = x0.get_d(); Td(i, 5) = x1.get_d(); Td(i, 6) = ds.get_d();
  }
  return List::create(_["Td"] = Td, _["sing"] = sing, _["g1"] = g1, _["g2"] = g2, _["g3"] = g3, _["n_one"] = n_one, _["n_zero"] = n_zero);
}

// exact coordinates (s0, s1, d0, d1) of the points of a pointer, as strings "s0|s1|d0|d1" (for the certified code)
// [[Rcpp::export]]
CharacterVector k_tpoints(SEXP ptr) {
  XPtr<PolyData> P(ptr); CharacterVector out(P->nv);
  if ((int)P->TV.size() != P->nv * 4) stop("k_tpoints: TV is not filled");
  for (int i = 0; i < P->nv; ++i) {
    std::string s; for (int a = 0; a < 4; ++a) { if (a) s += "|"; s += P->TV[(size_t)i * 4 + a].get_str(); }
    out[i] = s;
  }
  return out;
}
