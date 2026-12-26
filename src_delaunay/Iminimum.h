// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_DELAUNAY_IMINIMUM_H_
#define SRC_DELAUNAY_IMINIMUM_H_

// clang-format off
#include "LatticeDelaunay.h"
#include "Enumeration_k_space.h"
#include <algorithm>
#include <cstdlib>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_IMINIMUM
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_IMINIMUM
#endif

/*
  Computation of the i-minimum mu_i(L)^2 of a lattice L given by its
  Gram matrix: the supremum over the i-dimensional affine subspaces X
  of the squared distance d(X, L)^2. For a fixed rational direction
  V the supremum over the affine subspaces of direction V is the
  covering radius of the projection of L onto the orthogonal
  complement of V, and the supremum over all directions is attained
  by a rational direction.
  ---
  The value is obtained with a certificate by the procedure
  BOUND(L', i, T) which certifies mu(pi_{V^perp}(L'))^2 <= T for
  every rational direction V of dimension i of a section L', up to a
  finite list of explicitly returned exceptional sublattices L' cap V:
  * (base) if dim L' = i + 1 the projection along V is one
    dimensional of squared covolume det(L')/det(L' cap V), so the
    value is det(L')/(4 det(L' cap V)) exactly and the exceptions are
    the primitive rank i sublattices of determinant below
    det(L')/(4T).
  * (free directions) by the transference bound of Banaszczyk the
    directions not orthogonal to any primitive dual vector of norm
    below (dim L' - i)^2/(4T) are certified.
  * (trapped directions) the directions orthogonal to a subspace W
    spanned by short dual vectors satisfy the projection inequality
    mu(pi_{V^perp}(L'))^2 <= mu(pi_W(L'))^2 + mu(pi'(L' cap W^perp))^2
    where the label loss mu(pi_W(L'))^2 is computed exactly, so it
    suffices to run BOUND(L' cap W^perp, i, T - loss). A worklist of
    subspaces W is processed; when a sub-certification fails the
    failing constraint is joined to W and the enlarged subspace is
    put back on the worklist.
  The driver enumerates the orbits of the rank i sublattices of
  determinant at most M, sets R^2 to the maximum of the covering
  radii of the projections, runs BOUND(L, i, R^2) and disposes of
  the exceptions: an exceptional determinant at most M is covered by
  the enumeration, and an exception beyond M has its exact value
  computed directly; if a value exceeds R^2, R^2 is raised to it and
  BOUND is run again. If BOUND fails, then R^2 <= mu_{i+1}(L)^2, and
  R^2 is raised above mu_{i+1}(L)^2 through the recursive computation
  of mu_{i+1}(L). On success mu_i(L)^2 = R^2 with certificate.
  ---
  The exceptions are always finite in number, while a failure stands
  for infinitely many directions. In exact arithmetic BOUND(L, i, T)
  succeeds if and only if T > mu_{i+1}(L)^2: for every trap W,
  mu(pi_W(L))^2 <= mu_{i+1}(L)^2, and every direction V in W^perp
  has a value strictly above mu(pi_W(L))^2.
  ---
  Compared with the prototype implementation certify_mu1.py
  distributed with the paper, the label losses are computed exactly
  in every dimension (through the Delaunay tessellation of the label
  lattice) and the recursion is shared through the orbits of the
  sections under the automorphism group of the full lattice: every
  section met by the recursion is registered together with the
  automorphism mapping the orbit representative onto it, the subtree
  is computed once on the representative, and the result is
  transported everywhere else --- the failing constraints map
  through the automorphism, and the exceptional directions need no
  mapping since their disposal only uses their values and
  determinants in the full lattice, which are invariant. On the very
  symmetric lattices this shrinks the computation by orders of
  magnitude.
 */

// The Gram matrix of the projection of the lattice onto the orthogonal
// complement of the span of SubBasis. SubBasis must be saturated so that
// its completion to a basis of Z^n projects to a basis of the projected
// lattice.
template <typename T, typename Tint>
MyMatrix<T> GetProjectedGramMatrix(MyMatrix<T> const &GramMat,
                                   MyMatrix<Tint> const &SubBasis) {
  int n = GramMat.rows();
  MyMatrix<Tint> TheCompl = SubspaceCompletionInt(SubBasis, n);
  MyMatrix<T> TheCompl_T = UniversalMatrixConversion<T, Tint>(TheCompl);
  MyMatrix<T> TheProj = GetOrthogonalProjector(GramMat, SubBasis);
  // For a row vector x the projection onto span(SubBasis) is x P^T,
  // so the projection onto the orthogonal complement is x (I - P^T).
  MyMatrix<T> ProjCompl = TheCompl_T - TheCompl_T * TheProj.transpose();
  MyMatrix<T> RedGram = ProjCompl * GramMat * ProjCompl.transpose();
#ifdef SANITY_CHECK_IMINIMUM
  MyMatrix<T> SubBasis_T = UniversalMatrixConversion<T, Tint>(SubBasis);
  MyMatrix<T> eGram = SubBasis_T * GramMat * SubBasis_T.transpose();
  T det_prod = DeterminantMat(RedGram) * DeterminantMat(eGram);
  T det_gram = DeterminantMat(GramMat);
  if (det_prod != det_gram) {
    std::cerr << "GetProjectedGramMatrix: det(RedGram) * det(eGram) = "
              << det_prod << " but det(GramMat) = " << det_gram << "\n";
    throw TerminalException{1};
  }
#endif
  return RedGram;
}

// The exact squared covering radius of a two dimensional lattice:
// Gauss reduction of the Gram matrix to 0 <= 2b <= a <= c makes the
// fundamental triangle of squared sides (a, c, a + c - 2b) non
// obtuse, and the covering radius is its circumradius.
template <typename T, typename Tint>
T CoveringRadiusSquaredDim2(MyMatrix<T> const &G) {
  T a = G(0, 0);
  T b = G(0, 1);
  T c = G(1, 1);
  T two(2);
  while (true) {
    if (a > c) {
      std::swap(a, c);
    }
    Tint k = UniversalNearestScalarInteger<Tint, T>(b / a);
    T k_T = UniversalScalarConversion<T, Tint>(k);
    c = c - two * k_T * b + k_T * k_T * a;
    b = b - k_T * a;
    if (a <= c && two * T_abs(b) <= a) {
      break;
    }
  }
  b = T_abs(b);
  T third = a + c - two * b;
  T den = T(4) * (a * c - b * b);
  return a * c * third / den;
}

// The exact squared covering radius of a three dimensional lattice.
// Every three dimensional lattice is of Voronoi's first type: Selling
// reduction yields an obtuse superbase v_0, ..., v_3 (sum zero, all
// v_i . v_j <= 0 for i != j), obtained by the steps v_i -> -v_i,
// v_k -> v_k + v_i for the two indices k other than i, j whenever
// v_i . v_j > 0; each step decreases sum |v_k|^2 by 2 v_i . v_j, so
// the reduction terminates for rational Gram matrices. The Delaunay
// tessellation is then, up to translation, made of the six tetrahedra
// {0, v_a, v_a + v_b, v_a + v_b + v_c} for (a, b, c) a permutation of
// {1, 2, 3} (cells merge when some v_i . v_j = 0, but the merged
// tetrahedra share their circumsphere). The covering radius is the
// largest circumradius: for edge vectors w_1, w_2, w_3 from the vertex
// 0 with Gram matrix H and d = diag(H), it is d^T H^{-1} d / 4.
template <typename T> T CoveringRadiusSquaredDim3(MyMatrix<T> const &G) {
  // The Gram matrix of the superbase (e_1, e_2, e_3, -e_1-e_2-e_3).
  MyMatrix<T> Q(4, 4);
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      Q(i, j) = G(i, j);
    }
  }
  for (int i = 0; i < 3; i++) {
    T sum(0);
    for (int j = 0; j < 3; j++) {
      sum -= G(i, j);
    }
    Q(i, 3) = sum;
    Q(3, i) = sum;
  }
  T sum_all(0);
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      sum_all += G(i, j);
    }
  }
  Q(3, 3) = sum_all;
  // Selling reduction on the Gram matrix of the superbase.
  while (true) {
    int pos_i = -1, pos_j = -1;
    for (int i = 0; i < 4 && pos_i == -1; i++) {
      for (int j = 0; j < 4; j++) {
        if (i != j && Q(i, j) > 0) {
          pos_i = i;
          pos_j = j;
          break;
        }
      }
    }
    if (pos_i == -1) {
      break;
    }
    MyMatrix<T> M = IdentityMat<T>(4);
    M(pos_i, pos_i) = T(-1);
    for (int k = 0; k < 4; k++) {
      if (k != pos_i && k != pos_j) {
        M(k, pos_i) = T(1);
      }
    }
    Q = M * Q * M.transpose();
  }
  // The circumradii of the six tetrahedra; the vertices are the
  // partial sums v_a, v_a + v_b, v_a + v_b + v_c.
  std::vector<int> perm{0, 1, 2};
  T best(0);
  do {
    MyMatrix<T> A = ZeroMatrix<T>(3, 4);
    for (int r = 0; r < 3; r++) {
      for (int s = 0; s <= r; s++) {
        A(r, perm[s]) = T(1);
      }
    }
    MyMatrix<T> H = A * Q * A.transpose();
    MyVector<T> d(3);
    for (int k = 0; k < 3; k++) {
      d(k) = H(k, k);
    }
    MyVector<T> Hd = Inverse(H) * d;
    T R2 = d.dot(Hd) / T(4);
    if (R2 > best) {
      best = R2;
    }
  } while (std::next_permutation(perm.begin(), perm.end()));
  return best;
}

// The exact squared covering radius of a positive definite Gram
// matrix: closed forms in dimensions one (a quarter of the norm of the
// generator), two and three, the Delaunay tessellation beyond. Dimension
// zero gives 0.
template <typename T, typename Tint, typename Tgroup>
T CoveringRadiusSquaredLowDim(MyMatrix<T> const &G, std::ostream &os) {
  int k = G.rows();
  if (k == 0) {
    return T(0);
  }
  if (k == 1) {
    return G(0, 0) / T(4);
  }
  if (k == 2) {
    return CoveringRadiusSquaredDim2<T, Tint>(G);
  }
  if (k == 3) {
    T val = CoveringRadiusSquaredDim3<T>(G);
#ifdef SANITY_CHECK_IMINIMUM
    T val_del = ComputeCoveringRadiusSquared<T, Tint, Tgroup>(G, os);
    if (val != val_del) {
      std::cerr << "CoveringRadiusSquaredDim3: val=" << val
                << " but the Delaunay tessellation gives " << val_del << "\n";
      throw TerminalException{1};
    }
#endif
    return val;
  }
  return ComputeCoveringRadiusSquared<T, Tint, Tgroup>(G, os);
}

// An upper bound on the squared covering radius by the nearest plane
// argument of Babai: for any basis b_1, ..., b_k with Gram-Schmidt
// vectors b_j^*, every point is within (1/4) sum_j |b_j^*|^2 of the
// lattice. The basis is LLL reduced first, and |b_j^*|^2 is the ratio
// of consecutive leading principal minors.
template <typename T>
T CoveringRadiusSquaredBabai(MyMatrix<T> const &H) {
  int k = H.rows();
  T sum(0);
  T prev(1);
  for (int j = 1; j <= k; j++) {
    T d = DeterminantMat(MyMatrix<T>(H.topLeftCorner(j, j)));
    sum += d / prev;
    prev = d;
  }
  return sum / T(4);
}

// A sharper upper bound by the layer inequality: after LLL reduction
// the basis is split as b_1, ..., b_s and b_{s+1}, ..., b_k, and
//   mu(Lambda)^2 <= mu(<b_1, ..., b_s>)^2 + mu(pi(Lambda))^2
// with pi the projection orthogonally to b_1, ..., b_s, whose Gram
// matrix is the Schur complement. Pieces of rank at most 3 are
// evaluated exactly by the closed forms, larger ones by Babai. The
// minimum over the splits and the plain Babai bound is returned; in
// rank at most 3 the exact value is returned.
template <typename T, typename Tint, typename Tgroup>
T CoveringRadiusSquaredUpperBound(MyMatrix<T> const &G, std::ostream &os) {
  int k = G.rows();
  if (k <= 3) {
    return CoveringRadiusSquaredLowDim<T, Tint, Tgroup>(G, os);
  }
  LLLreduction<T, Tint> recLLL = LLLreducedBasis<T, Tint>(G, os);
  MyMatrix<T> const &H = recLLL.GramMatRed;
  auto piece = [&](MyMatrix<T> const &P) -> T {
    if (P.rows() <= 3) {
      return CoveringRadiusSquaredLowDim<T, Tint, Tgroup>(P, os);
    }
    return CoveringRadiusSquaredBabai(P);
  };
  T best = CoveringRadiusSquaredBabai(H);
  for (int s = 1; s < k; s++) {
    MyMatrix<T> H11 = H.topLeftCorner(s, s);
    MyMatrix<T> H12 = H.topRightCorner(s, k - s);
    MyMatrix<T> H22 = H.bottomRightCorner(k - s, k - s);
    MyMatrix<T> Schur = H22 - H12.transpose() * Inverse(H11) * H12;
    T val = piece(H11) + piece(Schur);
    if (val < best) {
      best = val;
    }
  }
  return best;
}

// The exact squared covering radius of the label lattice pi_W(L) for
// a subspace W spanned by dual vectors. The input is the Gram matrix
// of L* cap W, whose dual is the label lattice.
template <typename T, typename Tint, typename Tgroup>
T LabelLatticeCovSqr(MyMatrix<T> const &GramDualSection, std::ostream &os) {
  int k = GramDualSection.rows();
  if (k == 1) {
    return T(1) / (T(4) * GramDualSection(0, 0));
  }
  MyMatrix<T> LabelGram = Inverse(GramDualSection);
  return CoveringRadiusSquaredLowDim<T, Tint, Tgroup>(LabelGram, os);
}

// The saturated sublattice basis of the subspace spanned by the rows
// of Y (the rows may be dependent): the integral kernel of the
// integral kernel.
template <typename Tint>
MyMatrix<Tint> SaturationSpanOfRows(MyMatrix<Tint> const &Y) {
  MyMatrix<Tint> N = NullspaceIntTrMat(Y);
  if (N.rows() == 0) {
    return IdentityMat<Tint>(Y.cols());
  }
  return NullspaceIntTrMat(N);
}

// Scales a nonzero rational row to the primitive integral row with
// the same span.
template <typename T, typename Tint>
MyVector<Tint> PrimitiveIntegralRow(MyVector<T> const &v) {
  MyVector<T> vRed = RemoveFractionVector(v);
  return UniversalVectorConversion<Tint, T>(vRed);
}

// Rounds down the positive x to n_bits significant binary digits: the
// result is the largest k 2^e <= x with 2^{n_bits} <= k < 2^{n_bits+1},
// so it lies in [x (1 - 2^{-n_bits}), x] and is positive.
template <typename T, typename Tint>
T RoundDownSignificantBits(T const &x, int const &n_bits) {
  T p(1);
  while (p > x) {
    p /= T(2);
  }
  while (T(2) * p <= x) {
    p *= T(2);
  }
  // Now p = 2^e <= x < 2^{e+1}.
  T unit = p;
  for (int u = 0; u < n_bits; u++) {
    unit /= T(2);
  }
  Tint k = UniversalFloorScalarInteger<Tint, T>(x / unit);
  return UniversalScalarConversion<T, Tint>(k) * unit;
}

template <typename Tint> struct IminimumFailTuple {
  // The constraints in the dual coordinates of the section the
  // failure is reported from; an empty list means that every
  // direction of the section is uncertified.
  std::vector<MyVector<Tint>> constraints;
};

template <typename Tint> struct IminimumBoundResult {
  std::vector<IminimumFailTuple<Tint>> fails;
};

// The certification results are shared through the orbits of the
// sections under Aut(L). If sigma in Aut(L) maps the section S1 onto
// the section S2, it transports the whole certification statement of
// BOUND(S1, T) to BOUND(S2, T): the failing constraints map through
// sigma, and the exceptional directions need no mapping at all,
// since their disposal only uses their values and determinants in
// the full lattice, which are Aut(L)-invariant. A subtree is
// therefore computed once per orbit of sections and replayed, with
// the mapping, everywhere else.
//
// The orbits are never enumerated. A section is identified up to
// Aut(L) by a canonical form of its configuration, which also gives
// the transport matrix. On the representative, the traps are
// processed up to its stabilizer in Aut(L) and the failures expanded
// back to the full stabilizer orbits.
template <typename T, typename Tint, typename Tgroup> struct IminimumBound {
  MyMatrix<T> GramMat;
  int i;
  std::ostream &os;
  // The exceptions, as canonicalized sublattices of the full lattice.
  std::unordered_set<MyMatrix<Tint>> exceptions;
  // The orbit classes of the sections. Every section met by the
  // recursion is registered with its class index and the
  // automorphism mapping the class representative onto it; the
  // certification results are attached to the class, in the
  // coordinates of the representative.
  struct SectionEntry {
    T target;
    IminimumBoundResult<Tint> result;
    std::vector<MyMatrix<Tint>> excs;
  };
  struct SectionClass {
    MyMatrix<Tint> rep;
    // The canonical basis B of the configuration of the
    // representative, used to obtain the transport matrices.
    MyMatrix<T> Bcan;
    // The configuration of the representative and, once computed,
    // the stabilizer of the representative in Aut(L), acting on the
    // dual coordinates of the representative.
    SublatticeConfiguration<T, Tint> sc;
    bool has_stab = false;
    std::vector<MyMatrix<Tint>> l_dual_gen;
    std::vector<SectionEntry> entries;
  };
  std::vector<SectionClass> classes;
  // The sections already met, keyed by their canonical basis, with
  // their class and the automorphism sigma with rep sigma = S.
  std::unordered_map<MyMatrix<Tint>, std::pair<size_t, MyMatrix<Tint>>>
      map_section;
  // The classes keyed by the canonical form of the configuration.
  SublatticeStabEquiData<T, Tint> stab_data;
  std::unordered_map<MyMatrix<T>, size_t> map_canon;
  // Cache of the label losses in dimension at least 4, keyed by the
  // LLL reduced Gram matrix of the dual section: equal keys are
  // isometric label lattices, so the reuse is sound (unequal keys
  // may recompute, which is only a cost).
  std::unordered_map<MyMatrix<T>, T> map_loss;
  // Safety bound on the total number of traps processed.
  size_t n_trap = 0;
  // Number of sections closed by the successive minima bound.
  size_t n_early_success = 0;
  size_t max_trap;
  bool aborted = false;
  // Experimental: the relative threshold below which a sub target is
  // treated as a failure, read from IMIN_SMALL_RATIO (default 0).
  T small_ratio = get_small_ratio();
  static T get_small_ratio() {
    char const *env = std::getenv("IMIN_SMALL_RATIO");
    if (env == nullptr) {
      return T(0);
    }
    return ParseScalar<T>(std::string(env));
  }
#ifdef DEBUG_IMINIMUM
  size_t n_compute = 0;
  size_t n_replay = 0;
  size_t n_canon = 0;
  size_t n_stab = 0;
  size_t n_short_all = 0;
  size_t n_short_rep = 0;
  size_t n_fail_rep = 0;
  size_t n_fail_all = 0;
#endif
  IminimumBound(MyMatrix<T> const &_GramMat, int const &_i,
                size_t const &_max_trap, std::ostream &_os)
      : GramMat(_GramMat), i(_i), os(_os),
        stab_data(GetSublatticeStabEquiData<T, Tint>(_GramMat, _os)),
        max_trap(_max_trap) {}

  // The canonical form of the section S under Aut(L). The
  // configuration (the invariant family W of L, which spans L over Z,
  // followed by an invariant family of S, with two colors) is put in
  // canonical order; B is the first basis of Q^n in that order and
  // the key is the configuration in the coordinates of B, the colors
  // and the Gram matrix of B. Equal keys for S1 and S2 give the map
  // g = B1^{-1} B2, which maps the configuration of S1 row by row onto
  // the one of S2: it preserves the Gram matrix, maps W onto W and is
  // therefore in GL_n(Z), so it is in Aut(L), with S1 g = S2.
  // Conversely, Aut(L)-equivalent sections have equal keys.
  std::pair<MyMatrix<T>, MyMatrix<T>>
  canonical_key(SublatticeConfiguration<T, Tint> const &sc) {
    using Tidx = typename Tgroup::Telt::Tidx;
#ifdef DEBUG_IMINIMUM
    n_canon++;
    if (n_canon % 500 == 0) {
      os << "IMIN: n_canon=" << n_canon << " n_class=" << classes.size()
         << " |map_section|=" << map_section.size() << " n_trap=" << n_trap
         << " n_compute=" << n_compute << " |conf|=" << sc.conf.rows()
         << " short=" << n_short_rep << "/" << n_short_all
         << " fails=" << n_fail_rep << "->" << n_fail_all << "\n";
    }
#endif
    int n = GramMat.rows();
    MyMatrix<T> conf_T = UniversalMatrixConversion<T, Tint>(sc.conf);
    std::vector<Tidx> reord = Canonicalization_ListMat_Vdiag<T, T, Tidx>(
        conf_T, stab_data.ListMat, sc.Vdiag,
        THRESHOLD_USE_SUBSET_SCHEME_CANONIC, os);
    int n_row = conf_T.rows();
    MyMatrix<T> B(n, n);
    int rnk = 0;
    for (int u = 0; u < n_row && rnk < n; u++) {
      B.row(rnk) = conf_T.row(reord[u]);
      if (RankMat(MyMatrix<T>(B.topRows(rnk + 1))) == rnk + 1) {
        rnk++;
      }
    }
    MyMatrix<T> Binv = Inverse(B);
    MyMatrix<T> key(n_row + n, n + 1);
    for (int u = 0; u < n_row; u++) {
      MyVector<T> eV = GetMatrixRow(conf_T, reord[u]);
      MyVector<T> eC = Binv.transpose() * eV;
      for (int v = 0; v < n; v++) {
        key(u, v) = eC(v);
      }
      key(u, n) = sc.Vdiag[reord[u]];
    }
    MyMatrix<T> GB = B * GramMat * B.transpose();
    for (int u = 0; u < n; u++) {
      for (int v = 0; v < n; v++) {
        key(n_row + u, v) = GB(u, v);
      }
      key(n_row + u, n) = T(0);
    }
    return {std::move(key), std::move(B)};
  }

  // Returns the class of the section S (canonical basis) and registers
  // S in map_section: one canonical form per new section, no orbit
  // enumeration.
  size_t find_or_register_section(MyMatrix<Tint> const &S) {
    SublatticeConfiguration<T, Tint> sc =
        BuildSublatticeConfiguration<T, Tint>(stab_data, S, os);
    std::pair<MyMatrix<T>, MyMatrix<T>> pair = canonical_key(sc);
    auto iter = map_canon.find(pair.first);
    if (iter != map_canon.end()) {
      size_t i_class = iter->second;
      MyMatrix<T> sigma_T = Inverse(classes[i_class].Bcan) * pair.second;
      if (!IsIntegralMatrix(sigma_T)) {
        std::cerr << "find_or_register_section: non integral transport\n";
        throw TerminalException{1};
      }
      MyMatrix<Tint> sigma = UniversalMatrixConversion<Tint, T>(sigma_T);
#ifdef SANITY_CHECK_IMINIMUM
      if (sigma_T * GramMat * sigma_T.transpose() != GramMat ||
          CanonicalizeSublatticeBasis(
              MyMatrix<Tint>(classes[i_class].rep * sigma)) != S) {
        std::cerr << "find_or_register_section: wrong transport\n";
        throw TerminalException{1};
      }
#endif
      map_section[S] = {i_class, sigma};
      return i_class;
    }
    size_t i_class = classes.size();
    SectionClass cls;
    cls.rep = S;
    cls.Bcan = pair.second;
    cls.sc = std::move(sc);
    classes.push_back(std::move(cls));
    map_canon[pair.first] = i_class;
    map_section[S] = {i_class, IdentityMat<Tint>(GramMat.rows())};
    return i_class;
  }

  // The stabilizer of the representative of the class in Aut(L), as
  // matrices acting on the dual coordinates of the representative:
  // with S h = U_h S, the dual coordinates y map to U_h^{-1} y.
  std::vector<MyMatrix<Tint>> const &get_dual_stab(size_t i_class) {
    SectionClass &cls = classes[i_class];
    if (!cls.has_stab) {
#ifdef DEBUG_IMINIMUM
      n_stab++;
#endif
      std::vector<MyMatrix<Tint>> l_gen =
          SublatticeStabilizerGenerators<T, Tint, Tgroup>(stab_data, cls.sc,
                                                          os);
      MyMatrix<T> S_T = UniversalMatrixConversion<T, Tint>(cls.rep);
      MyMatrix<T> Proj = S_T.transpose() * Inverse(MyMatrix<T>(S_T * S_T.transpose()));
      for (auto &h : l_gen) {
        MyMatrix<T> h_T = UniversalMatrixConversion<T, Tint>(h);
        MyMatrix<T> U_T = S_T * h_T * Proj;
        MyMatrix<T> A_T = Inverse(U_T);
        if (!IsIntegralMatrix(A_T)) {
          std::cerr << "get_dual_stab: non integral stabilizer element\n";
          throw TerminalException{1};
        }
        MyMatrix<Tint> A = UniversalMatrixConversion<Tint, T>(A_T);
        if (!IsIdentity(A)) {
          cls.l_dual_gen.push_back(A);
        }
      }
      cls.has_stab = true;
    }
    return cls.l_dual_gen;
  }

  // Sign normalization: a vector and its opposite define the same
  // trap.
  static MyVector<Tint> sign_normalize(MyVector<Tint> const &y) {
    for (int u = 0; u < y.size(); u++) {
      if (y(u) != 0) {
        if (y(u) < 0) {
          return MyVector<Tint>(-y);
        }
        return y;
      }
    }
    return y;
  }

  // The orbit representatives, up to sign, of a finite invariant set
  // of dual vectors under the generators l_gen.
  std::vector<MyVector<Tint>>
  vector_orbit_reps(std::vector<MyVector<Tint>> const &l_y,
                    std::vector<MyMatrix<Tint>> const &l_gen) {
    if (l_gen.empty()) {
      return l_y;
    }
    std::unordered_set<MyVector<Tint>> done;
    std::vector<MyVector<Tint>> reps;
    for (auto &y0 : l_y) {
      MyVector<Tint> y0n = sign_normalize(y0);
      if (done.count(y0n) == 1) {
        continue;
      }
      reps.push_back(y0);
      done.insert(y0n);
      std::vector<MyVector<Tint>> l_active{y0n};
      while (!l_active.empty()) {
        MyVector<Tint> y = l_active.back();
        l_active.pop_back();
        for (auto &A : l_gen) {
          MyVector<Tint> z = sign_normalize(MyVector<Tint>(A * y));
          if (done.count(z) == 0) {
            done.insert(z);
            l_active.push_back(z);
          }
        }
      }
    }
    return reps;
  }

  // Expands failure tuples, computed for orbit representatives of the
  // traps, to their full orbits under l_gen. A tuple only matters
  // through the saturated span of its constraints.
  std::vector<IminimumFailTuple<Tint>>
  expand_fails(std::vector<IminimumFailTuple<Tint>> const &l_fail,
               std::vector<MyMatrix<Tint>> const &l_gen) {
    std::vector<IminimumFailTuple<Tint>> l_ret;
    std::unordered_set<MyMatrix<Tint>> done;
    auto get_key = [&](std::vector<MyVector<Tint>> const &tup)
        -> MyMatrix<Tint> {
      return CanonicalizeSublatticeBasis(
          SaturationSpanOfRows(MatrixFromVectorFamily(tup)));
    };
    for (auto &f0 : l_fail) {
      if (f0.constraints.empty()) {
        return {f0};
      }
    }
    for (auto &f0 : l_fail) {
      MyMatrix<Tint> key0 = get_key(f0.constraints);
      if (done.count(key0) == 1) {
        continue;
      }
      done.insert(key0);
      l_ret.push_back(f0);
      size_t pos = l_ret.size() - 1;
      while (pos < l_ret.size()) {
        std::vector<MyVector<Tint>> tup = l_ret[pos].constraints;
        pos++;
        for (auto &A : l_gen) {
          std::vector<MyVector<Tint>> tup_img;
          for (auto &y : tup) {
            tup_img.push_back(A * y);
          }
          MyMatrix<Tint> key = get_key(tup_img);
          if (done.count(key) == 0) {
            done.insert(key);
            l_ret.push_back({std::move(tup_img)});
          }
        }
      }
    }
    return l_ret;
  }

  // Transports a result from the coordinates of the representative
  // Srep to the coordinates of the section S = Srep sigma: with the
  // integral matrix U defined by Srep sigma = U S, a failing
  // constraint of dual coordinates y becomes y (U^{-1})^T.
  IminimumBoundResult<Tint> map_result(IminimumBoundResult<Tint> const &res,
                                       MyMatrix<Tint> const &Srep,
                                       MyMatrix<Tint> const &sigma,
                                       MyMatrix<Tint> const &S) {
    if (res.fails.empty()) {
      return res;
    }
    MyMatrix<T> Srep_T = UniversalMatrixConversion<T, Tint>(Srep);
    MyMatrix<T> sigma_T = UniversalMatrixConversion<T, Tint>(sigma);
    MyMatrix<T> S_T = UniversalMatrixConversion<T, Tint>(S);
    MyMatrix<T> U_T = Srep_T * sigma_T * S_T.transpose() *
                      Inverse(MyMatrix<T>(S_T * S_T.transpose()));
#ifdef SANITY_CHECK_IMINIMUM
    MyMatrix<Tint> U = UniversalMatrixConversion<Tint, T>(U_T);
    if (UniversalMatrixConversion<T, Tint>(U) != U_T ||
        MyMatrix<Tint>(U * S) != MyMatrix<Tint>(Srep * sigma)) {
      std::cerr << "map_result: the transport matrix is incorrect\n";
      throw TerminalException{1};
    }
#endif
    MyMatrix<T> V_T = Inverse(U_T).transpose();
    MyMatrix<Tint> Vmap = UniversalMatrixConversion<Tint, T>(V_T);
    MyMatrix<Tint> Vmap_tr = Vmap.transpose();
    IminimumBoundResult<Tint> res_map;
    for (auto &ftup : res.fails) {
      std::vector<MyVector<Tint>> con;
      for (auto &y : ftup.constraints) {
        MyVector<Tint> y2 = Vmap_tr * y;
        con.push_back(y2);
      }
      res_map.fails.push_back({std::move(con)});
    }
    return res_map;
  }

  // Certifies mu(pi_{V^perp})^2 <= target for the rational directions
  // V of dimension i of the section with basis rows S (a saturated
  // sublattice of the full lattice, in canonical form), up to the
  // exceptions collected in this->exceptions and the returned failure
  // tuples. The computation
  // happens on the representative of the orbit class of S and the
  // result is transported.
  IminimumBoundResult<Tint> bound_rec(MyMatrix<Tint> const &S,
                                      T const &target) {
    int r = S.rows();
    IminimumBoundResult<Tint> result;
    if (r <= i || aborted) {
      return result;
    }
    if (target <= 0) {
      result.fails.push_back(IminimumFailTuple<Tint>{});
      return result;
    }
    size_t i_class;
    auto iter = map_section.find(S);
    if (iter == map_section.end()) {
      i_class = find_or_register_section(S);
    } else {
      i_class = iter->second.first;
    }
    // The iterator can be invalidated by the registrations of the
    // recursion, so the mapping is copied out.
    MyMatrix<Tint> sigma = map_section.at(S).second;
    // A result for a smaller target is a stronger statement and can
    // be replayed conservatively; an entry with failures is only
    // replayed on the exact target, so that its failing constraints
    // do not spam the caller with unneeded joins.
    auto find_best = [&]() -> std::optional<size_t> {
      std::optional<size_t> best;
      std::vector<SectionEntry> const &entries = classes[i_class].entries;
      for (size_t i_ent = 0; i_ent < entries.size(); i_ent++) {
        SectionEntry const &cc = entries[i_ent];
        bool usable = cc.result.fails.empty() ? (cc.target <= target)
                                              : (cc.target == target);
        if (usable) {
          if (!best || cc.target > entries[*best].target) {
            best = i_ent;
          }
        }
      }
      return best;
    };
    std::optional<size_t> opt_best = find_best();
    size_t i_best;
    if (opt_best) {
      i_best = *opt_best;
#ifdef DEBUG_IMINIMUM
      n_replay += 1;
#endif
    } else {
      // The recursion registers new classes, which can reallocate the
      // vector, so the representative is copied out.
      MyMatrix<Tint> rep = classes[i_class].rep;
      SectionEntry eEnt = compute_entry(rep, target, i_class);
      if (aborted) {
        // A partial computation is not cached; the driver discards
        // the whole run anyway.
        return eEnt.result;
      }
      for (auto &eX : eEnt.excs) {
        exceptions.insert(eX);
      }
      eEnt.excs.clear();
      classes[i_class].entries.push_back(std::move(eEnt));
      i_best = classes[i_class].entries.size() - 1;
    }
    SectionEntry const &best = classes[i_class].entries[i_best];
    if (classes[i_class].rep == S) {
      return best.result;
    }
    return map_result(best.result, classes[i_class].rep, sigma, S);
  }

  // The actual computation of BOUND on the class representative S.
  //
  // The traps are only processed for orbit representatives under the
  // stabilizer H of S in Aut(L): the computation for h y is the image
  // under h of the computation for y. The failures are expanded back
  // to the full H-orbits before being returned, so the result is the
  // same statement as without the reduction. The exceptions are only
  // needed up to Aut(L).
  SectionEntry compute_entry(MyMatrix<Tint> const &S, T const &target,
                             size_t i_class) {
#ifdef DEBUG_IMINIMUM
    n_compute += 1;
#endif
    int r = S.rows();
    IminimumBoundResult<Tint> result;
    std::vector<MyMatrix<Tint>> local_excs;
    MyMatrix<T> S_T = UniversalMatrixConversion<T, Tint>(S);
    MyMatrix<T> G_S = S_T * GramMat * S_T.transpose();
    if (r == i + 1) {
      // Base case: the value along V is det(S)/(4 det(S cap V))
      // exactly, so the exceptions are the primitive rank i = r - 1
      // sublattices X of determinant strictly below det(S)/(4 target).
      // Such an X is S cap y^perp for a primitive dual vector y of S,
      // unique up to sign, with det(X) = det(S) |y|^2, so the
      // condition is |y|^2 < 1/(4 target): a single short vector
      // enumeration in the dual, instead of the set based enumeration
      // of the rank i sublattices, which is exponential in i.
      MyMatrix<T> G_S_inv = Inverse(G_S);
      T bound = T(1) / (T(4) * target);
      std::vector<MyVector<Tint>> l_y =
          computeLevel_GramMat<T, Tint>(G_S_inv, bound, os);
      std::unordered_set<MyMatrix<Tint>> set_X;
      std::vector<MyVector<Tint>> l_y_ok;
      for (auto &y : l_y) {
        if (!IsVectorPrimitive(y)) {
          continue;
        }
        MyVector<T> y_T = UniversalVectorConversion<T, Tint>(y);
        T norm = y_T.dot(G_S_inv * y_T);
        if (norm >= bound) {
          continue;
        }
        l_y_ok.push_back(y);
      }
      if (l_y_ok.size() > 2) {
        std::vector<MyMatrix<Tint>> l_gen = get_dual_stab(i_class);
        l_y_ok = vector_orbit_reps(l_y_ok, l_gen);
      }
      for (auto &y : l_y_ok) {
#ifdef SANITY_CHECK_IMINIMUM
        MyVector<T> y_T = UniversalVectorConversion<T, Tint>(y);
        T norm = y_T.dot(G_S_inv * y_T);
#endif
        MyMatrix<Tint> K = NullspaceIntTrMat(MatrixFromVector(y));
        MyMatrix<Tint> Xfull =
            CanonicalizeSublatticeBasis(MyMatrix<Tint>(K * S));
#ifdef SANITY_CHECK_IMINIMUM
        MyMatrix<T> K_T = UniversalMatrixConversion<T, Tint>(K);
        T det_X = DeterminantMat(MyMatrix<T>(K_T * G_S * K_T.transpose()));
        T det_pred = DeterminantMat(G_S) * norm;
        if (det_X != det_pred) {
          std::cerr << "compute_entry: det(X)=" << det_X
                    << " but det(S) |y|^2=" << det_pred << "\n";
          throw TerminalException{1};
        }
#endif
        if (set_X.count(Xfull) == 0) {
          set_X.insert(Xfull);
          local_excs.push_back(Xfull);
        }
      }
      return {target, std::move(result), std::move(local_excs)};
    }
    // Early success: projecting along V of dimension i kills at most
    // i of the first j + i successive minima, so
    // lambda_j(pi_{V^perp} S) <= lambda_{j+i}(S), and with
    // mu(Lambda)^2 <= (1/4) sum_j lambda_j(Lambda)^2 every direction
    // has mu_S(V)^2 <= (1/4) sum_{j > i} lambda_j(S)^2. The successive
    // minima are bounded above by the sorted norms of an LLL basis.
    {
      LLLreduction<T, Tint> recLLL = LLLreducedBasis<T, Tint>(G_S, os);
      std::vector<T> l_norm;
      for (int u = 0; u < r; u++) {
        l_norm.push_back(recLLL.GramMatRed(u, u));
      }
      std::sort(l_norm.begin(), l_norm.end());
      T sum(0);
      for (int u = i; u < r; u++) {
        sum += l_norm[u];
      }
      if (sum <= T(4) * target) {
        n_early_success += 1;
        return {target, std::move(result), std::move(local_excs)};
      }
    }
    int m = r - i;
    T s2 = T(m * m) / (T(4) * target);
    MyMatrix<T> G_S_inv = Inverse(G_S);
    std::vector<MyVector<Tint>> l_short =
        computeLevel_GramMat<T, Tint>(G_S_inv, s2, os);
    std::vector<MyVector<Tint>> l_short_ok;
    for (auto &y : l_short) {
      if (!IsVectorPrimitive(y)) {
        continue;
      }
      MyVector<T> y_T = UniversalVectorConversion<T, Tint>(y);
      T norm = y_T.dot(G_S_inv * y_T);
      if (norm < s2) {
        l_short_ok.push_back(y);
      }
    }
    // The classes vector can be reallocated by the recursion, so the
    // generators are copied.
    std::vector<MyMatrix<Tint>> l_gen;
    if (l_short_ok.size() > 2) {
      l_gen = get_dual_stab(i_class);
    }
    std::vector<MyVector<Tint>> l_short_rep =
        vector_orbit_reps(l_short_ok, l_gen);
#ifdef DEBUG_IMINIMUM
    n_short_all += l_short_ok.size();
    n_short_rep += l_short_rep.size();
#endif
    std::vector<std::vector<MyVector<Tint>>> work;
    for (auto &y : l_short_rep) {
      work.push_back({y});
    }
#ifdef DEBUG_IMINIMUM
    os << "IMINIMUM: compute_entry r=" << r << " target=" << target
       << " |short duals|=" << work.size() << "\n";
#endif
    std::unordered_set<MyMatrix<Tint>> seen;
    while (!work.empty()) {
      std::vector<MyVector<Tint>> tup = work.back();
      work.pop_back();
      MyMatrix<Tint> Y = MatrixFromVectorFamily(tup);
      MyMatrix<Tint> Ys = CanonicalizeSublatticeBasis(
          SaturationSpanOfRows(Y));
      if (seen.count(Ys) == 1) {
        continue;
      }
      seen.insert(Ys);
      int kW = Ys.rows();
      if (kW >= r) {
        result.fails.push_back({tup});
        continue;
      }
      n_trap += 1;
      if (n_trap > max_trap) {
        aborted = true;
        break;
      }
      MyMatrix<T> Ys_T = UniversalMatrixConversion<T, Tint>(Ys);
      MyMatrix<T> GramDualSection = Ys_T * G_S_inv * Ys_T.transpose();
      T loss;
      if (kW <= 3) {
        loss = LabelLatticeCovSqr<T, Tint, Tgroup>(GramDualSection, os);
      } else {
        LLLreduction<T, Tint> recLLL =
            LLLreducedBasis<T, Tint>(GramDualSection, os);
        auto iterL = map_loss.find(recLLL.GramMatRed);
        if (iterL != map_loss.end()) {
          loss = iterL->second;
        } else {
          loss = LabelLatticeCovSqr<T, Tint, Tgroup>(GramDualSection, os);
          map_loss[recLLL.GramMatRed] = loss;
        }
      }
      T sub_target = target - loss;
#ifdef DEBUG_IMINIMUM
      os << "IMINIMUM: trap dim=" << kW << " loss=" << loss
         << " sub_target=" << sub_target << "\n";
#endif
      // A tiny positive sub target is also turned into a failure
      // (outside the top section): the parent then joins the tuple into
      // a higher rank trap whose loss is computed directly, which is
      // tighter than the nested layer bounds. Failing is always sound.
      if (sub_target <= 0 ||
          (r < GramMat.rows() && sub_target < small_ratio * target)) {
        result.fails.push_back({tup});
        continue;
      }
      // The sub target is rounded down to 10 significant binary
      // digits: certifying a smaller target is a stronger statement,
      // so the rounding is conservative, and it collapses the
      // near-identical targets of the equivalent sections onto common
      // cache entries. The rounding is relative, so that it does not
      // depend on the scale of the lattice and never turns a positive
      // target into zero (an absolute grid did, making the
      // certification fail on scaled lattices).
      sub_target = RoundDownSignificantBits<T, Tint>(sub_target, 10);
      MyMatrix<Tint> K = CanonicalizeSublatticeBasis(NullspaceIntTrMat(Ys));
      MyMatrix<Tint> Ssub = CanonicalizeSublatticeBasis(
          MyMatrix<Tint>(K * S));
      IminimumBoundResult<Tint> sub =
          bound_rec(Ssub, sub_target);
      if (sub.fails.empty()) {
        continue;
      }
      // Conversion of the failing constraints from the dual
      // coordinates of the sub section to the dual coordinates of
      // the present section: through the common geometric
      // coordinates, y'' G_sub^{-1} Ssub for the vector and
      // c G S^T for the dual coordinates.
      MyMatrix<T> Ssub_T = UniversalMatrixConversion<T, Tint>(Ssub);
      MyMatrix<T> G_sub = Ssub_T * GramMat * Ssub_T.transpose();
      MyMatrix<T> Conv = Inverse(G_sub) * Ssub_T * GramMat * S_T.transpose();
      for (auto &ftup : sub.fails) {
        if (ftup.constraints.size() == 0) {
          result.fails.push_back({tup});
        } else {
          std::vector<MyVector<Tint>> newtup = tup;
          for (auto &ycon : ftup.constraints) {
            MyVector<T> ycon_T = UniversalVectorConversion<T, Tint>(ycon);
            MyVector<T> z = Conv.transpose() * ycon_T;
            newtup.push_back(PrimitiveIntegralRow<T, Tint>(z));
          }
          work.push_back(newtup);
        }
      }
    }
    if (!result.fails.empty() && !l_gen.empty() && !aborted) {
#ifdef DEBUG_IMINIMUM
      n_fail_rep += result.fails.size();
#endif
      result.fails = expand_fails(result.fails, l_gen);
#ifdef DEBUG_IMINIMUM
      n_fail_all += result.fails.size();
#endif
    }
    return {target, std::move(result), std::move(local_excs)};
  }
};

template <typename T, typename Tint> struct IminimumOrbitEntry {
  MyMatrix<Tint> representative;
  T det;
  T covsqr;
  size_t orbit_size;
};

template <typename T, typename Tint> struct IminimumResult {
  int n;
  int i;
  bool certified;
  // The certified value of mu_i(L)^2, or the best proven lower bound
  // when the certification did not succeed.
  T IminimumSqr;
  T MaxDetEnumerated;
  // The determinants of the exceptional directions of the run of
  // BOUND, all disposed of by the enumeration or by direct
  // computation of their value.
  std::vector<T> exceptional_dets;
  std::vector<IminimumOrbitEntry<T, Tint>> l_orbit;
  std::string failure_reason;
  // A rank i sublattice attaining IminimumSqr.
  MyMatrix<Tint> attaining;
};

// The full computation of mu_i(L)^2 with certificate.
// ---
// The certification BOUND(L, i, T) succeeds if and only if
// T > mu_{i+1}(L)^2 (in exact arithmetic, up to the cap on the number
// of traps): a failure exhibits a subspace W with
// mu(pi_W(L))^2 >= T and every direction V in W^perp has a value
// strictly above it, while for T > mu_{i+1}(L)^2 the only failure
// mechanism at the top level, T - mu(pi_W(L))^2 <= 0, cannot occur
// since mu(pi_W(L))^2 <= mu_{i+1}(L)^2 for every trap W.
// Hence the driver:
// * enumerates the rank i sublattices up to a determinant bound M,
//   doubled until the maximum R^2 of their values stabilizes;
// * runs BOUND(L, i, R^2). If it fails, then R^2 <= mu_{i+1}(L)^2, so
//   mu_{i+1}(L)^2 is computed (recursively, with its attaining rank
//   i+1 sublattice U) and R^2 is raised to the best value of the
//   rank i sublattices of U, which is strictly above mu_{i+1}(L)^2;
//   BOUND then succeeds;
// * disposes of the exceptions: those of determinant at most M are
//   covered by the enumeration, the others have their value computed,
//   and if one exceeds R^2 then R^2 is raised to it and BOUND is run
//   again. The set of directions of value above the first R^2 is
//   finite, so this terminates, with R^2 = mu_i(L)^2.
template <typename T, typename Tint, typename Tgroup>
IminimumResult<T, Tint>
ComputeIminimumCertified(MyMatrix<T> const &GramMat, int const &i,
                         std::ostream &os) {
  int n = GramMat.rows();
  size_t max_attempt = 100;
  size_t max_trap = 1000000;
  // The starting determinant bound: the minimal determinant of a
  // rank i sublattice, so that the enumeration is nonempty.
  ResultKRankinMinOrbits<T, Tint> res_min =
      Rankin_k_minimum_orbits<T, Tint, Tgroup>(GramMat, i, os);
  T MaxDet = res_min.min;
  std::unordered_map<MyMatrix<Tint>, T> map_covsqr;
  // Values of the exceptions by isometry class of the projection.
  std::unordered_map<MyMatrix<T>, T> map_iso;
  auto get_covsqr = [&](MyMatrix<Tint> const &X) -> T {
    MyMatrix<Tint> Xcan = CanonicalizeSublatticeBasis(X);
    auto iter = map_covsqr.find(Xcan);
    if (iter != map_covsqr.end()) {
      return iter->second;
    }
    MyMatrix<T> RedGram = GetProjectedGramMatrix(GramMat, Xcan);
    T covsqr = CoveringRadiusSquaredLowDim<T, Tint, Tgroup>(RedGram, os);
    map_covsqr[Xcan] = covsqr;
    return covsqr;
  };
  auto get_det = [&](MyMatrix<Tint> const &X) -> T {
    MyMatrix<T> X_T = UniversalMatrixConversion<T, Tint>(X);
    return DeterminantMat(MyMatrix<T>(X_T * GramMat * X_T.transpose()));
  };
  std::vector<IminimumOrbitEntry<T, Tint>> l_entry;
  T R2(0);
  MyMatrix<Tint> attaining;
  auto enumerate_at = [&](T const &M) -> void {
    std::vector<SublatticeOrbit<Tint>> l_orbit =
        Rankin_k_level_orbits<T, Tint, Tgroup>(GramMat, i, M, os);
    l_entry.clear();
    R2 = T(0);
    for (auto &eOrbit : l_orbit) {
      T det = get_det(eOrbit.representative);
      T covsqr = get_covsqr(eOrbit.representative);
      if (l_entry.empty() || covsqr > R2) {
        R2 = covsqr;
        attaining = eOrbit.representative;
      }
      l_entry.push_back(
          {eOrbit.representative, det, covsqr, eOrbit.orbit_size});
    }
  };
  // Stabilization of the candidate value: the determinant bound is
  // doubled until the maximum stops increasing, so that BOUND does not
  // run on a value that a slightly deeper enumeration already improves.
  enumerate_at(MaxDet);
  while (true) {
    T R2_prev = R2;
    MaxDet = T(2) * MaxDet;
    enumerate_at(MaxDet);
    if (R2 == R2_prev) {
      break;
    }
  }
#ifdef DEBUG_IMINIMUM
  os << "IMINIMUM: i=" << i << " |l_entry|=" << l_entry.size()
     << " MaxDet=" << MaxDet << " R2=" << R2 << "\n";
#endif
  auto get_failure = [&](std::string const &reason) -> IminimumResult<T, Tint> {
    return {n,  i,  false, R2, MaxDet, {}, l_entry,
            reason, attaining};
  };
  bool mu_next_used = false;
  for (size_t attempt = 0; attempt < max_attempt; attempt++) {
    IminimumBound<T, Tint, Tgroup> bnd(GramMat, i, max_trap, os);
    MyMatrix<Tint> S_top = IdentityMat<Tint>(n);
    IminimumBoundResult<Tint> res = bnd.bound_rec(S_top, R2);
#ifdef DEBUG_IMINIMUM
    os << "IMINIMUM: attempt=" << attempt << " R2=" << R2
       << " BOUND |fails|=" << res.fails.size()
       << " |exceptions|=" << bnd.exceptions.size()
       << " n_trap=" << bnd.n_trap << " n_compute=" << bnd.n_compute
       << " n_replay=" << bnd.n_replay << " n_class=" << bnd.classes.size()
       << " n_canon=" << bnd.n_canon << " n_stab=" << bnd.n_stab
       << " short=" << bnd.n_short_rep << "/" << bnd.n_short_all
       << " fails=" << bnd.n_fail_rep << "->" << bnd.n_fail_all << "\n";
#endif
    if (bnd.aborted) {
      return get_failure("the number of trap subspaces exceeded " +
                         std::to_string(max_trap));
    }
    if (res.fails.size() > 0) {
      // The failure proves R2 <= mu_{i+1}(L)^2.
      if (mu_next_used || i + 1 >= n) {
        // R2 is already above mu_{i+1}(L)^2 (for i = n - 1 this is
        // mu_n = 0), so this contradicts the theory.
        return get_failure("BOUND failed although R2 > mu_{i+1}^2, which "
                           "should not happen");
      }
      IminimumResult<T, Tint> res_next =
          ComputeIminimumCertified<T, Tint, Tgroup>(GramMat, i + 1, os);
      if (!res_next.certified) {
        return get_failure("the certification of mu_{i+1} failed: " +
                           res_next.failure_reason);
      }
      mu_next_used = true;
      // The rank i sublattices of the attaining U, obtained by dropping
      // one vector of its basis (a subset of a basis of a saturated
      // sublattice is saturated), all have a value strictly above
      // mu_{i+1}(L)^2.
      MyMatrix<Tint> const &U = res_next.attaining;
      for (int j = 0; j <= i; j++) {
        MyMatrix<Tint> V(i, n);
        int pos = 0;
        for (int u = 0; u <= i; u++) {
          if (u != j) {
            V.row(pos) = U.row(u);
            pos++;
          }
        }
        T val = get_covsqr(V);
#ifdef SANITY_CHECK_IMINIMUM
        if (val <= res_next.IminimumSqr) {
          std::cerr << "IMINIMUM: a direction in the attaining U of mu_{i+1} "
                       "has value " << val << " <= mu_{i+1}^2 = "
                    << res_next.IminimumSqr << "\n";
          throw TerminalException{1};
        }
#endif
        if (val > R2) {
          R2 = val;
          attaining = CanonicalizeSublatticeBasis(V);
        }
      }
#ifdef DEBUG_IMINIMUM
      os << "IMINIMUM: BOUND failed, mu_{i+1}^2=" << res_next.IminimumSqr
         << " raised R2=" << R2 << "\n";
#endif
      continue;
    }
    // Disposal of the exceptions. The trap reduction transports the
    // exceptional directions by automorphisms of the full lattice, so
    // the values of the listed representatives settle their whole
    // classes. R2 is at least the maximum over the full enumeration up
    // to MaxDet, so an exceptional determinant at most MaxDet is
    // automatically covered; an exception beyond it has its exact
    // value computed directly.
    // Only the question val > R2 matters, so an exception whose Babai
    // upper bound is at most R2 is dismissed without the exact value.
    // The value only depends on the isometry class of the projection
    // pi_{V^perp}(L), so the remaining ones are evaluated once per
    // isometry class (keyed by the canonical form of the projected
    // Gram matrix), which covers in particular the Aut(L) orbits.
    std::set<T> set_exc_det;
    T BadVal(0);
    MyMatrix<Tint> BadX;
    size_t n_bad = 0;
    [[maybe_unused]] size_t n_filtered = 0;
    [[maybe_unused]] size_t n_iso_hit = 0;
    [[maybe_unused]] size_t n_exact = 0;
    for (auto &X : bnd.exceptions) {
      T det = get_det(X);
      set_exc_det.insert(det);
      if (det <= MaxDet) {
        continue;
      }
      MyMatrix<T> RedGram = LLLreducedBasis<T, Tint>(
          GetProjectedGramMatrix(GramMat, X), os).GramMatRed;
      T ub = CoveringRadiusSquaredUpperBound<T, Tint, Tgroup>(RedGram, os);
      if (ub <= R2) {
        n_filtered += 1;
        continue;
      }
      T val;
      if (RedGram.rows() <= 4) {
        // The closed forms (rank at most 3) and the Delaunay
        // tessellation in rank 4 of the LLL reduced Gram matrix are
        // cheaper than a canonical form.
        val = CoveringRadiusSquaredLowDim<T, Tint, Tgroup>(RedGram, os);
        n_exact += 1;
      } else {
        MyMatrix<Tint> B =
            ComputeCanonicalForm<T, Tint, Tgroup>(RedGram, os);
        MyMatrix<T> B_T = UniversalMatrixConversion<T, Tint>(B);
        MyMatrix<T> key = B_T * RedGram * B_T.transpose();
        auto iter = map_iso.find(key);
        if (iter != map_iso.end()) {
          val = iter->second;
          n_iso_hit += 1;
        } else {
          val = CoveringRadiusSquaredLowDim<T, Tint, Tgroup>(RedGram, os);
          map_iso[key] = val;
          n_exact += 1;
        }
      }
#ifdef SANITY_CHECK_IMINIMUM
      if (val > ub || val != get_covsqr(X)) {
        std::cerr << "IMINIMUM: exception value " << val
                  << " inconsistent (bound " << ub << ")\n";
        throw TerminalException{1};
      }
#endif
      if (val > R2) {
        n_bad += 1;
        if (val > BadVal) {
          BadVal = val;
          BadX = X;
        }
      }
    }
#ifdef DEBUG_IMINIMUM
    os << "IMINIMUM: disposal |exceptions|=" << bnd.exceptions.size()
       << " filtered=" << n_filtered << " iso_hit=" << n_iso_hit
       << " exact=" << n_exact << " n_bad=" << n_bad << "\n";
#endif
    if (n_bad == 0) {
      std::vector<T> exceptional_dets(set_exc_det.begin(), set_exc_det.end());
#ifdef SANITY_CHECK_IMINIMUM
      if (get_covsqr(attaining) != R2) {
        std::cerr << "IMINIMUM: the certified value is not attained\n";
        throw TerminalException{1};
      }
#endif
      return {n,  i,  true, R2, MaxDet, std::move(exceptional_dets),
              std::move(l_entry), "", attaining};
    }
    // An exceptional direction has a value above the candidate: it is
    // an actual direction, so R2 is raised to its value. The values
    // above the first R2 form a finite set, so this terminates.
#ifdef DEBUG_IMINIMUM
    os << "IMINIMUM: n_bad=" << n_bad << " BadVal=" << BadVal << "\n";
#endif
    R2 = BadVal;
    attaining = BadX;
  }
  return get_failure("the maximal number of attempts was reached");
}

// clang-format off
#endif  // SRC_DELAUNAY_IMINIMUM_H_
// clang-format on
