// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_IGUSA_IGUSA_FACET_ENUM_H_
#define SRC_IGUSA_IGUSA_FACET_ENUM_H_

// clang-format off
#include "igusa_facet.h"
#include "LatticeStabEquiCan.h"
#include "SignatureSymmetric.h"
#include "Tspace_Generation.h"
#include "fractions.h"
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_IGUSA_FACET_ENUM
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_IGUSA_FACET_ENUM
#endif

#ifdef TIMINGS
#define TIMINGS_IGUSA_FACET_ENUM
#endif

/*
  Enumeration of the facets of P = conv(I_n) centered on the facets, for the
  full space of symmetric matrices (T-space "Classic").

  Structure of the facets (lifting lemma). A facet tr(F X) >= c has F
  positive semidefinite. Let W be the saturation of the image of F, of rank
  r, with basis B (r x n). Then F = B^T F0 B with F0 positive definite and
  tr(F X) = tr(F0 B X B^T) depends only on the restriction of X to W.
  Every form of I_r is such a restriction, so tr(F0 Y) >= c is valid on
  I_r, and it is a facet of conv(I_r). Conversely every facet of conv(I_r)
  with F0 positive definite lifts to a facet of conv(I_n). So the orbits of
  facets of conv(I_n) are the orbits of the full rank facets of conv(I_r),
  r <= n, and the full rank facets are the bounded ones. A facet is thus
  identified by (r, c, canonical form of F0).

  The adjacency decomposition is done on the full rank facets:
  * Inc(F) by igusa_facet_incidence (finite since F is positive definite);
  * the orbits under Stab(F) = Aut(F) of the facets of the polytope
    conv(Inc(F)), the ridges of P in the facet;
  * for each ridge, with g >= 0 on Inc(F) and g = 0 on the ridge, the
    adjacent facet g + s f >= 0, f = tr(F X) - c, for the smallest s making
    it valid on I (igusa_facet_flip);
  * the type of the adjacent facet: full rank (a new facet of conv(I_n) to
    process, if not equivalent to a known one) or of rank r < n (a lift of
    a full rank facet of conv(I_r)).
  The adjacent facets of rank < n are recorded but not processed: their
  incidence is infinite.
 */

// Scale (F, rhs) by a positive factor so that F is integral with coprime
// entries.
template <typename T>
std::pair<MyMatrix<T>, T> igusa_normalize_facet(MyMatrix<T> const &F,
                                                T const &rhs) {
  FractionMatrix<T> fr = RemoveFractionMatrixPlusCoeff(F);
  return {fr.TheMat, fr.TheMult * rhs};
}

/*
  For F positive semidefinite and rational: B, a basis (rows) of the
  saturation W of the image of F, and F0 positive definite with
  F = B^T F0 B. Then tr(F X) = tr(F0 B X B^T).
 */
template <typename T> struct IgusaImageFactorization {
  MyMatrix<T> B;
  MyMatrix<T> F0;
};

template <typename T>
IgusaImageFactorization<T> igusa_image_factorization(MyMatrix<T> const &F) {
  MyMatrix<T> B = IntegralSpaceSaturation(RowReduction(F));
  MyMatrix<T> BBt = B * B.transpose();
  MyMatrix<T> BBt_inv = Inverse(BBt);
  MyMatrix<T> F0 = BBt_inv * B * F * B.transpose() * BBt_inv;
#ifdef SANITY_CHECK_IGUSA_FACET_ENUM
  if (B.transpose() * F0 * B != F) {
    std::cerr << "IGUSA_FACET_ENUM: F is not B^T F0 B\n";
    throw TerminalException{1};
  }
#endif
  return {B, F0};
}

template <typename T> struct IgusaFacetType {
  int rank;
  T rhs;
  // F0 on a basis of W, integral with coprime entries
  MyMatrix<T> F0;
  // rank, rhs and canonical form of F0: the key of the orbit
  std::string key;
};

template <typename T, typename Tint, typename Tgroup>
IgusaFacetType<T> igusa_facet_type(MyMatrix<T> const &F, T const &rhs,
                                   std::ostream &os) {
  IgusaImageFactorization<T> fact = igusa_image_factorization(F);
  int r = fact.B.rows();
  MyMatrix<T> const &F0 = fact.F0;
  std::pair<MyMatrix<T>, T> pair = igusa_normalize_facet(F0, rhs);
  // ComputeCanonicalForm gives the canonical basis B; the canonical form
  // is B F0 B^T
  MyMatrix<Tint> B_can =
      ComputeCanonicalForm<T, Tint, Tgroup>(pair.first, os);
  MyMatrix<T> B_can_T = UniversalMatrixConversion<T, Tint>(B_can);
  MyMatrix<T> can = B_can_T * pair.first * B_can_T.transpose();
  std::ostringstream os_key;
  os_key << r << " " << pair.second << " " << StringMatrixGAP(can);
  return {r, pair.second, pair.first, os_key.str()};
}

/*
  The generators g of the common stabilizer of the matrices M of ListM, which
  are functionals on the forms (they transform as M -> g^T M g), acting on
  the forms by X -> g X g^T. The first matrix has to be positive definite.
 */
template <typename T, typename Tint, typename Tgroup>
std::vector<MyMatrix<Tint>>
igusa_functional_stabilizer(std::vector<MyMatrix<T>> const &ListM,
                            std::ostream &os) {
  std::vector<MyMatrix<Tint>> l_h =
      ArithmeticAutomorphismGroupMultiple<T, Tint, Tgroup>(ListM, os).ListGen;
  std::vector<MyMatrix<Tint>> l_g;
  for (auto &h : l_h) {
    MyMatrix<T> h_T = UniversalMatrixConversion<T, Tint>(h);
    bool is_left = true, is_right = true;
    for (auto &M : ListM) {
      if (h_T.transpose() * M * h_T != M) {
        is_left = false;
      }
      if (h_T * M * h_T.transpose() != M) {
        is_right = false;
      }
    }
    if (is_left) {
      l_g.push_back(h);
    } else if (is_right) {
      l_g.push_back(h.transpose());
    } else {
      std::cerr << "IGUSA_FACET_ENUM: not a common automorphism\n";
      throw TerminalException{1};
    }
  }
  return l_g;
}

template <typename T, typename Tint, typename Tgroup>
std::vector<MyMatrix<Tint>> igusa_facet_stabilizer(MyMatrix<T> const &F,
                                                   std::ostream &os) {
  return igusa_functional_stabilizer<T, Tint, Tgroup>({F}, os);
}

template <typename T> struct IgusaRidge {
  Face face;
  // g(0) + sum_j g(j+1) x_j, >= 0 on Inc(F) and = 0 on the ridge
  MyVector<T> g;
};

/*
  The orbits under the stabilizer of the facets of conv(Inc(F)). The
  points x of Inc(F) lie in the hyperplane f(x) = 0: the dual description is
  done on independent columns of the rows (1, x), and the inequality is
  extended by zero on the other columns, which gives the same values on
  the points.
 */
template <typename T, typename Tint, typename Tgroup>
std::vector<IgusaRidge<T>>
igusa_facet_ridges(IgusaSpace<T, Tint> const &space,
                   std::vector<MyVector<T>> const &l_x,
                   std::vector<MyMatrix<Tint>> const &l_g, Tgroup &GRP_out,
                   std::ostream &os, bool trivial_group_dd = false) {
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
  int dim = space.dim;
  int n_pt = l_x.size();
  MyMatrix<T> EXT(n_pt, dim + 1);
  std::map<MyVector<T>, int> map_pt;
  for (int i = 0; i < n_pt; i++) {
    EXT(i, 0) = T(1);
    for (int j = 0; j < dim; j++) {
      EXT(i, j + 1) = l_x[i](j);
    }
    map_pt[l_x[i]] = i;
  }
  std::vector<Telt> l_gens;
  for (auto &g : l_g) {
    MyMatrix<T> g_T = UniversalMatrixConversion<T, Tint>(g);
    std::vector<Tidx> eList(n_pt);
    for (int i = 0; i < n_pt; i++) {
      MyMatrix<T> X = igusa_matrix(space, l_x[i]);
      MyMatrix<T> Y = g_T * X * g_T.transpose();
      MyVector<T> y = igusa_coordinates(space, Y);
      eList[i] = map_pt.at(y);
    }
    l_gens.push_back(Telt(eList));
  }
  Tgroup GRP(l_gens, n_pt);
  GRP_out = GRP;
#ifdef DEBUG_IGUSA_FACET_ENUM
  os << "IGUSA_FACET_ENUM: igusa_facet_ridges n_pt=" << n_pt
     << " |GRP|=" << GRP.size() << " gens=";
  for (auto &g : l_gens) {
    os << " " << g;
  }
  os << "\n";
#endif
  // If the environment variable IGUSA_DUMP_DUALDESC is set, the input of
  // the dual description is written to $IGUSA_DUMP_DUALDESC.ext and .grp
  // (the formats of POLY_SerialDualDesc), for a separate computation.
  if (char const *prefix = std::getenv("IGUSA_DUMP_DUALDESC")) {
    std::string pre(prefix);
    WriteMatrixFile(pre + ".ext", EXT);
    std::ofstream os_grp(pre + ".grp");
    os_grp << n_pt << " " << l_gens.size() << "\n";
    for (auto &g : l_gens) {
      for (int i = 0; i < n_pt; i++) {
        os_grp << " " << static_cast<int>(g.at(static_cast<Tidx>(i)));
      }
      os_grp << "\n";
    }
  }
  // With trivial_group_dd, the dual description is done without the group
  // and the facets are then reduced to orbits by their canonical images:
  // for a ridge of 103 points inside the lift of F_14 with a group of order
  // 240 the dual description with the group used more than 10 GB, against
  // 7 ms and 237 facets without it.
  vectface vf(n_pt);
  // Not for a large group, where the symmetric method is the one to use
  // (the facet Psi_w of the lift of F_5 has 2430 points and a group of order
  // 103680, and the dual description without the group passed 7 GB).
  if (trivial_group_dd && GRP.size() <= 5000) {
    Tgroup GRP_triv(std::vector<Telt>{}, n_pt);
    vectface vf_all = DualDescriptionStandard(EXT, GRP_triv, os);
    std::set<Face> set_can;
    for (auto &face : vf_all) {
      Face can = GRP.CanonicalImage(face);
      if (set_can.count(can) == 0) {
        set_can.insert(can);
        vf.push_back(can);
      }
    }
  } else {
    vf = DualDescriptionStandard(EXT, GRP, os);
  }
  SelectionRowCol<T> eSelect = TMat_SelectRowCol(EXT);
  std::vector<int> const &cols = eSelect.ListColSelect;
  MyMatrix<T> EXTsel = SelectColumn(EXT, cols);
  std::vector<IgusaRidge<T>> l_ridge;
  for (auto &face : vf) {
    MyVector<T> ineq_sel = FindFacetInequality(EXTsel, face);
    MyVector<T> g = ZeroVector<T>(dim + 1);
    for (size_t k = 0; k < cols.size(); k++) {
      g(cols[k]) = ineq_sel(k);
    }
    l_ridge.push_back({face, g});
  }
  return l_ridge;
}

/*
  The facets of the polytope conv(l_Y) of symmetric r x r matrices, as
  inequalities h(0) + sum_{i<=j} h(k) Y_ij >= 0 on the upper triangular
  entries (the coordinates of the dual description; the facet inequality is
  computed on independent columns and extended by zero). Empty if the
  polytope is a point.
 */
template <typename T, typename Tgroup>
std::vector<MyVector<T>>
igusa_polytope_facets(std::vector<MyMatrix<T>> const &l_Y, std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  int n_pt = l_Y.size();
  if (n_pt <= 1) {
    return {};
  }
  int r = l_Y[0].rows();
  int dim = r * (r + 1) / 2;
  MyMatrix<T> EXT(n_pt, dim + 1);
  for (int i = 0; i < n_pt; i++) {
    EXT(i, 0) = T(1);
    int k = 1;
    for (int a = 0; a < r; a++) {
      for (int b = a; b < r; b++) {
        EXT(i, k) = l_Y[i](a, b);
        k++;
      }
    }
  }
  SelectionRowCol<T> eSelect = TMat_SelectRowCol(EXT);
  std::vector<int> const &cols = eSelect.ListColSelect;
  if (cols.size() <= 1) {
    return {};
  }
  MyMatrix<T> EXTsel = SelectColumn(EXT, cols);
  Tgroup GRP(std::vector<Telt>{}, n_pt);
  vectface vf = DualDescriptionStandard(EXTsel, GRP, os);
  std::vector<MyVector<T>> l_ineq;
  for (auto &face : vf) {
    MyVector<T> ineq_sel = FindFacetInequality(EXTsel, face);
    MyVector<T> h = ZeroVector<T>(dim + 1);
    for (size_t k = 0; k < cols.size(); k++) {
      h(cols[k]) = ineq_sel(k);
    }
    l_ineq.push_back(h);
  }
  return l_ineq;
}

// The value of h(0) + sum_{i<=j} h(k) Y_ij
template <typename T>
T igusa_eval_upper(MyVector<T> const &h, MyMatrix<T> const &Y) {
  int r = Y.rows();
  T val = h(0);
  int k = 1;
  for (int a = 0; a < r; a++) {
    for (int b = a; b < r; b++) {
      val += h(k) * Y(a, b);
      k++;
    }
  }
  return val;
}

/*
  An X in I_n with the restriction B X B^T = Y, for B (r x n) primitive and
  Y in I_r.
 */
template <typename T>
MyMatrix<T> igusa_extend_form(MyMatrix<T> const &B, MyMatrix<T> const &Y) {
  int r = B.rows();
  int n = B.cols();
  MyMatrix<T> Compl = SubspaceCompletionInt(B, n);
  MyMatrix<T> U(n, n);
  for (int i = 0; i < r; i++) {
    U.row(i) = B.row(i);
  }
  for (int i = 0; i < n - r; i++) {
    U.row(r + i) = Compl.row(i);
  }
  MyMatrix<T> Z = IdentityMat<T>(n);
  for (int i = 0; i < r; i++) {
    for (int j = 0; j < r; j++) {
      Z(i, j) = Y(i, j);
    }
  }
  MyMatrix<T> Uinv = Inverse(U);
  return Uinv * Z * Uinv.transpose();
}

/*
  A face of P given by the equality tr(G X) = cG, where tr(G X) >= cG is a
  facet of P (G positive semidefinite). Without it, the whole of P.
 */
template <typename T> struct IgusaFaceRestriction {
  bool active;
  MyMatrix<T> G;
  T cG;
};

// The points X and X + t v v^T for the smallest power of two t with h < 0.
template <typename T, typename Tint>
MyMatrix<T> igusa_ray_violation(IgusaSpace<T, Tint> const &space,
                                MyVector<T> const &h, MyMatrix<T> const &M,
                                MyVector<Tint> const &v,
                                MyMatrix<T> const &Ridge0) {
  MyMatrix<T> vvT = ZeroMatrix<T>(space.n, space.n);
  for (int i = 0; i < space.n; i++) {
    for (int j = 0; j < space.n; j++) {
      vvT(i, j) = UniversalScalarConversion<T, Tint>(v(i) * v(j));
    }
  }
  T Mv = EvaluationQuadForm<T, Tint>(M, v);
  T h0 = ILP_EvaluateRow(h, igusa_coordinates(space, Ridge0));
  T t = T(1);
  while (h0 + t * Mv >= 0) {
    t *= T(2);
  }
  return Ridge0 + t * vvT;
}

/*
  If h(x) = h(0) + sum_j h(j+1) x_j >= 0 is valid on I_n (on the points of
  the face if face.active), returns none. Otherwise returns such a point X
  with h(X) < 0. Ridge0 is a point of the face with h(Ridge0) = 0.
 */
template <typename T, typename Tint>
std::optional<MyMatrix<T>>
igusa_violating_point(IgusaSpace<T, Tint> &space, MyVector<T> const &h,
                      MyMatrix<T> const &Ridge0,
                      IgusaFaceRestriction<T> const &face, std::ostream &os) {
  int dim = space.dim;
  MyMatrix<T> M = igusa_functional_matrix(space, h);
  MyMatrix<T> NoIneq(0, dim + 1);
  MyMatrix<T> NoEqua(0, dim + 1);
  if (face.active) {
    // On the face, h can be changed by multiples of tr(G X) - cG.
    MyVector<T> fG = igusa_trace_function(space, face.G);
    fG(0) = -face.cG;
    MyMatrix<T> Equa(1, dim + 1);
    for (int j = 0; j <= dim; j++) {
      Equa(0, j) = fG(j);
    }
    T lambda(0);
    for (int iter = 0; iter < 60; iter++) {
      MyMatrix<T> Ml = M + lambda * face.G;
      if (IsPositiveDefinite(Ml, os)) {
        MyVector<T> hl = h + lambda * fG;
        igusa_insert_seed_cuts(space, Ml, os);
        std::optional<IgusaMinimum<T>> opt =
            igusa_integral_minimization(space, hl, NoIneq, Equa, os);
        IgusaMinimum<T> res = unfold_opt(opt, "The face is not empty");
        if (res.value < 0) {
          return igusa_matrix(space, res.x);
        }
        return {};
      }
      lambda = (lambda == 0) ? T(1) : T(2) * lambda;
    }
    // M is not positive definite on the kernel of G: a vector v of that
    // kernel with M[v] < 0 gives the recession direction v v^T of the face.
    MyMatrix<T> K = NullspaceIntMat(face.G);
    MyMatrix<T> MK = K * M * K.transpose();
    if (IsPositiveSemiDefinite(MK, os)) {
      std::cerr << "IGUSA_FACET_ENUM: degenerate functional on the face\n";
      throw TerminalException{1};
    }
    MyVector<Tint> vK = igusa_non_positive_vector<T, Tint>(MK, T(0), os);
    MyVector<T> vK_T = UniversalVectorConversion<T, Tint>(vK);
    MyVector<T> v_T = K.transpose() * vK_T;
    MyVector<Tint> v = UniversalVectorConversion<Tint, T>(v_T);
    return igusa_ray_violation(space, h, M, v, Ridge0);
  }
  if (IsPositiveDefinite(M, os)) {
    igusa_insert_seed_cuts(space, M, os);
    std::optional<IgusaMinimum<T>> opt =
        igusa_integral_minimization(space, h, NoIneq, NoEqua, os);
    IgusaMinimum<T> res = unfold_opt(opt, "The minimum over I");
    if (res.value < 0) {
      return igusa_matrix(space, res.x);
    }
    return {};
  }
  if (!IsPositiveSemiDefinite(M, os)) {
    MyVector<Tint> v = igusa_non_positive_vector<T, Tint>(M, T(0), os);
    return igusa_ray_violation(space, h, M, v, Ridge0);
  }
  // M positive semidefinite and singular: restrict to the image W of M, on
  // an LLL reduced basis: M0' = P M0 P^T and B' = P^{-T} B. For a badly
  // reduced M0 the minimum over I_r is at a form with large entries, and
  // the cutting planes need many steps with large numbers.
  IgusaImageFactorization<T> fact = igusa_image_factorization(M);
  LLLreduction<T, Tint> lll = LLLreducedBasis<T, Tint>(fact.F0, os);
  MyMatrix<T> P = UniversalMatrixConversion<T, Tint>(lll.Pmat);
  MyMatrix<T> B = Inverse(P).transpose() * fact.B;
  int r = B.rows();
  MyMatrix<T> const &M0 = lll.GramMatRed;
  LinSpaceMatrix<T> LinSpa_r = ComputeCanonicalSpace<T>(r);
  IgusaSpace<T, Tint> space_r =
      build_igusa_space<T, Tint>(LinSpa_r, space.params, os);
  igusa_insert_initial_cuts(space_r);
  igusa_insert_seed_cuts(space_r, M0, os);
  MyVector<T> h_r = igusa_trace_function(space_r, M0);
  h_r(0) = h(0);
  std::optional<IgusaMinimum<T>> opt =
      igusa_integral_minimization(space_r, h_r, NoIneq, NoEqua, os);
  IgusaMinimum<T> res = unfold_opt(opt, "The minimum over I_r");
  if (res.value < 0) {
    MyMatrix<T> Y = igusa_matrix(space_r, res.x);
    return igusa_extend_form(B, Y);
  }
  return {};
}

/*
  The threshold a0 = inf { a : M + a F is positive definite on K }, with K
  the rows of a basis of the subspace (the identity if K has no row), F
  positive semidefinite and positive definite on K: returns a_lo < a0 <= a_hi
  with a_hi - a_lo <= 2^-40 (exact rationals, by bisection).
 */
template <typename T>
std::pair<T, T> igusa_pd_threshold(MyMatrix<T> const &M, MyMatrix<T> const &F,
                                   MyMatrix<T> const &K, std::ostream &os) {
  auto is_pd = [&](T const &a) -> bool {
    MyMatrix<T> Ma = M + a * F;
    if (K.rows() == 0) {
      return IsPositiveDefinite(Ma, os);
    }
    MyMatrix<T> MaK = K * Ma * K.transpose();
    return IsPositiveDefinite(MaK, os);
  };
  T a_lo(-1), a_hi(1);
  while (!is_pd(a_hi)) {
    a_hi *= T(2);
  }
  while (is_pd(a_lo)) {
    a_lo *= T(2);
  }
  T eps = T(1);
  for (int i = 0; i < 40; i++) {
    eps /= T(2);
  }
  while (a_hi - a_lo > eps) {
    T a_mid = (a_lo + a_hi) / T(2);
    if (is_pd(a_mid)) {
      a_hi = a_mid;
    } else {
      a_lo = a_mid;
    }
  }
  return {a_lo, a_hi};
}

// The simplest rational (first continued fraction approximant) in [a, b].
template <typename T> T igusa_simplest_rational(T const &a, T const &b) {
  for (auto &q : get_sequence_continuous_fraction_approximant(b)) {
    if (a <= q && q <= b) {
      return q;
    }
  }
  return b;
}

template <typename T> struct IgusaFlipResult {
  MyMatrix<T> F;
  T rhs;
  // true if no point beyond the threshold was found: the new inequality has
  // a singular matrix (on the kernel of G for a rotation inside a face)
  bool degenerate;
};

/*
  The rotation of the hyperplane tr(F X) = rhs around the face where g = 0:
  the inequality g + s f >= 0, f = tr(F X) - rhs, for the smallest s >= 0
  such that it is valid on I, or on the points of the face if face.active.
  This gives the facet of P adjacent along a ridge, or, on a facet of P,
  the facet of that facet adjacent along a face of codimension 3. The s is
  increased by the points X violating g + s f >= 0 (s := -g(X) / f(X)).
  If F is positive definite they are first looked for in the bounded region
  f <= K; otherwise g has to be positive definite, so that g + s f is.
  The oracle, if given, decides whether a singular candidate tr(M X) >= c
  at the threshold is valid on I (true, false, or none if it cannot tell).
 */
template <typename T>
using IgusaThresholdOracle =
    std::function<std::optional<bool>(MyMatrix<T> const &, T const &)>;

template <typename T, typename Tint>
IgusaFlipResult<T>
igusa_facet_flip(IgusaSpace<T, Tint> &space, MyMatrix<T> const &F,
                 T const &rhs, MyVector<T> const &g,
                 MyMatrix<T> const &Ridge0,
                 IgusaFaceRestriction<T> const &face, std::ostream &os,
                 IgusaThresholdOracle<T> const &oracle = {}) {
  int dim = space.dim;
  MyVector<T> f = igusa_trace_function(space, F);
  f(0) = -rhs;
  bool F_pd = IsPositiveDefinite(F, os);
  T K = rhs;
  // The matrix of the result is positive semidefinite (on the kernel of G
  // for a face): s is at least the threshold a0 of g + a f, and starting
  // just above it keeps all the functionals g + s f coercive.
  MyMatrix<T> Mg = igusa_functional_matrix(space, g);
  MyMatrix<T> Kface(0, space.n);
  if (face.active) {
    Kface = NullspaceIntMat(face.G);
  }
  std::pair<T, T> thr = igusa_pd_threshold(Mg, F, Kface, os);
  // Start at a distance delta = 1 above the threshold, where the problems
  // are well conditioned; if no point violates there, s* is below and the
  // distance is halved, down to 2^-10, below which the result is taken at
  // the threshold (a matrix with a kernel).
  T delta(1);
  T delta_min(1);
  for (int i = 0; i < 10; i++) {
    delta_min /= T(2);
  }
  // The simplest rational above the threshold: thr.second comes from a
  // bisection and has a denominator 2^40, which would make the coefficients
  // of all the integer programs of the flip about 2^40 times larger.
  // The result at the threshold a0, if g + a0 f is valid: then s* = a0 and
  // the matrix of the result is singular (a lift of a facet of smaller
  // rank). Only for a facet of P, where a0 is rational and found as the
  // simplest rational of the interval.
  auto flip_at_threshold = [&]() -> std::optional<IgusaFlipResult<T>> {
    if (face.active) {
      return {};
    }
    T q = igusa_simplest_rational(thr.first, thr.second);
    MyVector<T> hq = g + q * f;
    MyMatrix<T> Mq = igusa_functional_matrix(space, hq);
    if (!IsPositiveSemiDefinite(Mq, os) || IsPositiveDefinite(Mq, os)) {
      return {};
    }
    T rhs_q = -hq(0);
    std::optional<bool> opt_valid;
    if (oracle) {
      opt_valid = oracle(Mq, rhs_q);
    }
#ifdef SANITY_CHECK_IGUSA_FACET_ENUM
    if (opt_valid) {
      bool valid_min =
          !igusa_violating_point(space, hq, Ridge0, face, os).has_value();
      if (valid_min != *opt_valid) {
        std::cerr << "IGUSA_FACET_ENUM: the oracle and the minimization "
                     "disagree at the threshold\n";
        throw TerminalException{1};
      }
    }
#endif
    if (!opt_valid) {
      opt_valid = !igusa_violating_point(space, hq, Ridge0, face, os).has_value();
    }
    if (!*opt_valid) {
      return {};
    }
    std::pair<MyMatrix<T>, T> pair = igusa_normalize_facet(Mq, rhs_q);
#ifdef DEBUG_IGUSA_FACET_ENUM
    os << "IGUSA_FACET_ENUM: flip at the threshold s=" << q << "\n";
#endif
    return IgusaFlipResult<T>{pair.first, pair.second, false};
  };
  // Tested as soon as no point violates at the first s (then s* <= s):
  // otherwise s* = a0 is only reached after the halvings of delta, by
  // integer programs that get harder as the functional gets closer to a
  // singular one. Not before: when the result is of full rank, the test can
  // be expensive (a minimization over I_r with r = n - 1) and is useless.
  bool threshold_tested = false;
  bool seeded_F = false;
  T s = igusa_simplest_rational(thr.second, T(thr.second + delta));
#ifdef DEBUG_IGUSA_FACET_ENUM
  {
    auto max_digits = [](MyVector<T> const &v) -> size_t {
      size_t len = 0;
      for (int j = 0; j < v.size(); j++) {
        std::ostringstream os_v;
        os_v << v(j);
        len = std::max(len, os_v.str().size());
      }
      return len;
    };
    os << "IGUSA_FACET_ENUM: flip start, max digits of g=" << max_digits(g)
       << " of f=" << max_digits(f) << " threshold in [" << thr.first << ", "
       << thr.second << "] s=" << s << "\n";
  }
#endif
  bool updated = false;
  MyMatrix<T> Equa(0, dim + 1);
  if (face.active) {
    MyVector<T> fG = igusa_trace_function(space, face.G);
    Equa = MyMatrix<T>(1, dim + 1);
    for (int j = 0; j <= dim; j++) {
      Equa(0, j) = fG(j);
    }
    Equa(0, 0) = -face.cG;
  }
#ifdef DEBUG_IGUSA_FACET_ENUM
  size_t iter = 0;
#endif
  auto update = [&](MyMatrix<T> const &X) -> void {
    MyVector<T> x = igusa_coordinates(space, X);
    T fX = ILP_EvaluateRow(f, x);
    T gX = ILP_EvaluateRow(g, x);
    if (fX <= 0) {
      std::cerr << "IGUSA_FACET_ENUM: a violating point on the facet\n";
      throw TerminalException{1};
    }
    s = -gX / fX;
    updated = true;
  };
  while (true) {
#ifdef DEBUG_IGUSA_FACET_ENUM
    iter++;
#endif
    MyVector<T> h = g + s * f;
    if (F_pd) {
      // The cuts of the pool have to make the linear programs bounded from
      // the start: otherwise each unbounded ray gives one cut, and with an
      // almost empty pool (incidences read from disk, no minimization done
      // before) that takes thousands of exact linear programs. The seed
      // cuts of F and of h (positive definite for s above the threshold).
      if (!seeded_F) {
        igusa_insert_seed_cuts(space, F, os);
        seeded_F = true;
      }
      MyMatrix<T> Mh = igusa_functional_matrix(space, h);
      if (IsPositiveDefinite(Mh, os)) {
        igusa_insert_seed_cuts(space, Mh, os);
      }
      // the bounded region f <= K
      MyMatrix<T> Ineq(1, dim + 1);
      Ineq(0, 0) = K - f(0);
      for (int j = 0; j < dim; j++) {
        Ineq(0, j + 1) = -f(j + 1);
      }
      std::optional<IgusaMinimum<T>> opt =
          igusa_integral_minimization(space, h, Ineq, Equa, os);
      IgusaMinimum<T> res = unfold_opt(opt, "The bounded region is not empty");
      if (res.value < 0) {
        update(igusa_matrix(space, res.x));
        continue;
      }
    }
    std::optional<MyMatrix<T>> opt_X =
        igusa_violating_point(space, h, Ridge0, face, os);
    if (opt_X) {
      update(*opt_X);
      K *= T(2);
      continue;
    }
    if (!updated && !threshold_tested) {
      threshold_tested = true;
      std::optional<IgusaFlipResult<T>> opt_thr = flip_at_threshold();
      if (opt_thr) {
        return *opt_thr;
      }
    }
    if (!updated && delta > delta_min) {
      delta /= T(2);
      s = igusa_simplest_rational(thr.second, T(thr.second + delta));
      continue;
    }
    if (!updated) {
      // No point beyond the threshold: the result is at the threshold a0,
      // with a singular matrix (already tested above for a facet of P).
      T q = igusa_simplest_rational(thr.first, thr.second);
      MyVector<T> hq = g + q * f;
      MyMatrix<T> Mq = igusa_functional_matrix(space, hq);
#ifdef DEBUG_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: flip degenerate\n";
#endif
      return {Mq, -hq(0), true};
    }
    // The validity of g + s f is checked again in a space with the initial
    // cuts only: the integer programs are solved by SCIP in floating point,
    // and with the large pool of cuts of a long walk the check above has
    // been seen to miss violating forms (a flip inside a facet of rank 6
    // returned tr(F X) >= 51 while the minimum over I is 50).
    {
      IgusaSpace<T, Tint> fresh = space;
      igusa_reset_cuts(fresh);
      std::optional<MyMatrix<T>> opt_check =
          igusa_violating_point(fresh, h, Ridge0, face, os);
      if (opt_check) {
#ifdef DEBUG_IGUSA_FACET_ENUM
        os << "IGUSA_FACET_ENUM: flip, the check with the initial cuts found "
              "a violating form\n";
#endif
        update(*opt_check);
        K *= T(2);
        continue;
      }
    }
    MyMatrix<T> G = igusa_functional_matrix(space, h);
#ifdef DEBUG_IGUSA_FACET_ENUM
    os << "IGUSA_FACET_ENUM: flip done, iter=" << iter << " s=" << s << "\n";
#endif
    T rhs_new = -h(0);
    std::pair<MyMatrix<T>, T> pair = igusa_normalize_facet(G, rhs_new);
    return {pair.first, pair.second, false};
  }
}

template <typename T> struct IgusaFacetOrbitEntry {
  MyMatrix<T> F;
  T rhs;
  std::string key;
  int n_inc;
  std::string stab_size;
  int n_ridge_orbit;
  // all the flips of the facet are done
  bool done;
  // for each orbit of ridges: the size of the ridge and the key and rank
  // of the adjacent facet
  std::vector<int> l_ridge_size;
  std::vector<std::string> l_adj_key;
  std::vector<int> l_adj_rank;
  std::vector<T> l_adj_rhs;
};

/*
  A bounded ridge R of P inside a facet tr(G X) >= cG of rank < n:
  Inc(R) = { X in I : tr(G X) = cG, tr(H X) = cH } with H positive definite
  and tr(H X) >= cH valid on the points of the facet G. R lies in exactly
  two facets of P, G and Q, and R = G cap Q, so the pair (R, G) is the pair
  of facets (G, Q): its orbit under GL_n(Z) is identified by the canonical
  form of the pair (G + Q, G), both transforming as M -> g^T M g, with
  G + Q positive definite and integral. (The pair (S^{-1}, G), S the sum of
  the forms of Inc(R), also identifies it, but S^{-1} has denominators of
  the order of det S, about 10^11 for a ridge of 33 forms of rank 7, and the
  canonical form then steps through the norms by about 10^-11.) H is Q if
  Q is positive definite, G + Q otherwise.
 */
template <typename T> struct IgusaRidgeEntry {
  MyMatrix<T> G;
  T cG;
  MyMatrix<T> Q;
  T cQ;
  MyMatrix<T> H;
  T cH;
  // the points of the ridge, computed when it is processed if inc_known is
  // false (a ridge whose other facet Q has lower rank can be large, for
  // instance the 1134 vertices of Psi_w for the lift of F_11)
  std::vector<MyMatrix<T>> l_inc;
  bool inc_known;
  std::string key;
  int n_subridge_orbit;
  int n_unbounded;
  // all the faces of codimension 3 of the ridge are processed
  bool done;
  // processed only after all the others (for instance a ridge whose dual
  // description is out of reach)
  bool postponed = false;
};

template <typename T, typename Tint, typename Tgroup>
std::string igusa_ridge_key(MyMatrix<T> const &G, MyMatrix<T> const &Q,
                            std::ostream &os) {
  MyMatrix<T> K = G + Q;
  std::vector<MyMatrix<T>> ListM{K, G};
  MyMatrix<Tint> B = ComputeCanonicalFormMultiple<T, Tint, Tgroup>(ListM, os);
  MyMatrix<T> B_T = UniversalMatrixConversion<T, Tint>(B);
  std::ostringstream os_key;
  MyMatrix<T> K_can = B_T * K * B_T.transpose();
  MyMatrix<T> G_can = B_T * G * B_T.transpose();
  os_key << StringMatrixGAP(K_can) << " " << StringMatrixGAP(G_can);
  return os_key.str();
}

template <typename T, typename Tint, typename Tgroup>
std::vector<MyMatrix<Tint>> igusa_ridge_stabilizer(MyMatrix<T> const &G,
                                                   MyMatrix<T> const &Q,
                                                   std::ostream &os) {
  std::vector<MyMatrix<T>> ListM{MyMatrix<T>(G + Q), G};
  return igusa_functional_stabilizer<T, Tint, Tgroup>(ListM, os);
}

/*
  The incidences of the full rank facets already computed, by orbit. For a
  facet equivalent to a known one, the incident forms are mapped by an
  isometry instead of being recomputed: if h^T F h = F_rep, then
  X -> h X h^T maps Inc(F_rep) onto Inc(F).
 */
/*
  The incidences by orbit of facets. If dir is set, they are also kept on
  disk, one file per orbit (the matrices F, (rhs) and the incident forms, in
  the ListMatrix format), read at the start and written when computed, so
  that they are computed once over all the runs. Any list of points of I
  whose convex hull is conv Inc(F) can be stored there (for example the
  vertices of the face): the ridges are the same.
 */
template <typename T> using IgusaIncidenceFunction =
    std::function<std::vector<MyMatrix<T>>(MyMatrix<T> const &, T const &)>;

template <typename T, typename Tint, typename Tgroup> struct IgusaIncidenceCache {
  std::map<std::string, std::pair<MyMatrix<T>, std::vector<MyMatrix<T>>>> map;
  std::string dir;
  // If set, computes a list of points of I with convex hull conv Inc(F)
  // (for example the vertices of the face) instead of igusa_facet_incidence
  IgusaIncidenceFunction<T> compute;

  static std::string file_name(std::string const &key) {
    // FNV-1a, stable over the runs and the machines
    uint64_t h = 14695981039346656037ULL;
    for (unsigned char c : key) {
      h ^= c;
      h *= 1099511628211ULL;
    }
    char buf[32];
    std::snprintf(buf, sizeof(buf), "inc_%016llx.txt",
                  static_cast<unsigned long long>(h));
    return buf;
  }

  void load(std::ostream &os) {
    if (dir.empty()) {
      return;
    }
    std::filesystem::create_directories(dir);
    [[maybe_unused]] size_t n_read = 0;
    for (auto const &entry : std::filesystem::directory_iterator(dir)) {
      std::string path = entry.path().string();
      std::string name = entry.path().filename().string();
      if (name.rfind("inc_", 0) != 0 || entry.path().extension() != ".txt") {
        continue;
      }
      std::vector<MyMatrix<T>> l_mat = ReadListMatrixFile<T>(path);
      if (l_mat.size() < 2 || l_mat[1].rows() != 1 || l_mat[1].cols() != 1) {
        std::cerr << "IGUSA_FACET_ENUM: wrong format of " << path << "\n";
        throw TerminalException{1};
      }
      MyMatrix<T> const &F = l_mat[0];
      T rhs = l_mat[1](0, 0);
      std::vector<MyMatrix<T>> l_inc(l_mat.begin() + 2, l_mat.end());
      for (auto &X : l_inc) {
        if (frobenius_inner(F, X) != rhs) {
          std::cerr << "IGUSA_FACET_ENUM: a stored point is not incident in "
                    << path << "\n";
          throw TerminalException{1};
        }
      }
      IgusaFacetType<T> type = igusa_facet_type<T, Tint, Tgroup>(F, rhs, os);
      map[type.key] = {F, l_inc};
      n_read++;
    }
#ifdef DEBUG_IGUSA_FACET_ENUM
    os << "IGUSA_FACET_ENUM: " << n_read << " incidences read from " << dir
       << "\n";
#endif
  }

  void store(std::string const &key, MyMatrix<T> const &F, T const &rhs,
             std::vector<MyMatrix<T>> const &l_inc) {
    if (dir.empty()) {
      return;
    }
    std::vector<MyMatrix<T>> l_mat{F, MyMatrix<T>(1, 1)};
    l_mat[1](0, 0) = rhs;
    l_mat.insert(l_mat.end(), l_inc.begin(), l_inc.end());
    std::string path = dir + "/" + file_name(key);
    std::string tmp = path + ".tmp";
    WriteListMatrixFile(tmp, l_mat);
    std::rename(tmp.c_str(), path.c_str());
  }

  std::vector<MyMatrix<T>> get(IgusaSpace<T, Tint> &space, MyMatrix<T> const &F,
                               T const &rhs, std::ostream &os) {
    std::pair<MyMatrix<T>, T> pair = igusa_normalize_facet(F, rhs);
    IgusaFacetType<T> type =
        igusa_facet_type<T, Tint, Tgroup>(pair.first, pair.second, os);
    auto iter = map.find(type.key);
    if (iter == map.end()) {
#ifdef TIMINGS_IGUSA_FACET_ENUM
      MicrosecondTime time_inc;
#endif
      IgusaFacetIncidence<T> inc;
      if (compute) {
        inc.l_incident = compute(pair.first, pair.second);
        for (auto &X : inc.l_incident) {
          if (frobenius_inner(pair.first, X) != pair.second) {
            std::cerr << "IGUSA_FACET_ENUM: a computed point is not "
                         "incident\n";
            throw TerminalException{1};
          }
        }
      } else {
        inc = igusa_facet_incidence(space, pair.first, pair.second, os);
      }
      map[type.key] = {pair.first, inc.l_incident};
      store(type.key, pair.first, pair.second, inc.l_incident);
#ifdef TIMINGS_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: incidence computed, rhs=" << pair.second
         << " |Inc|=" << inc.l_incident.size() << " |cache|=" << map.size()
         << " time=" << time_inc << "\n";
#endif
      return inc.l_incident;
    }
    MyMatrix<T> const &Frep = iter->second.first;
    std::optional<MyMatrix<Tint>> opt =
        ArithmeticEquivalence<T, Tint, Tgroup>(pair.first, Frep, os);
    MyMatrix<Tint> P = unfold_opt(opt, "The facets are equivalent");
    MyMatrix<T> P_T = UniversalMatrixConversion<T, Tint>(P);
    MyMatrix<T> h;
    if (P_T * pair.first * P_T.transpose() == Frep) {
      h = P_T.transpose();
    } else if (P_T.transpose() * pair.first * P_T == Frep) {
      h = P_T;
    } else {
      std::cerr << "IGUSA_FACET_ENUM: the equivalence does not map F\n";
      throw TerminalException{1};
    }
    std::vector<MyMatrix<T>> l_inc;
    for (auto &X : iter->second.second) {
      l_inc.push_back(h * X * h.transpose());
    }
#ifdef SANITY_CHECK_IGUSA_FACET_ENUM
    for (auto &Y : l_inc) {
      if (frobenius_inner(pair.first, Y) != pair.second) {
        std::cerr << "IGUSA_FACET_ENUM: a mapped point is not incident\n";
        throw TerminalException{1};
      }
    }
#endif
    return l_inc;
  }
};

template <typename T> struct IgusaFacetEnumResult {
  std::vector<IgusaFacetOrbitEntry<T>> l_facet;
  std::vector<IgusaRidgeEntry<T>> l_ridge;
};

/*
  The options of igusa_facet_enumeration.
  * full_rank_only: only the flips between full rank facets.
  * checkpoint_file: the lists, rewritten as the run goes (the ridges in
    checkpoint_file + ".ridges", which ListInitRidge can read back).
  * n_processed_init: the first that many initial facets are done.
  * ListLowerRank, complete_up_to: the full rank facets of conv(I_r), complete
    for all r <= complete_up_to (the threshold oracle of the flips).
  * lower_ranks: the ranks r of the facets G of lower rank in which the walk
    on the facets of G is done (the ridges of P in G). For each facet of the
    list ListLowerRank of a rank in lower_ranks, its lift G and the facet
    Psi_w = G cap {X[e_{r+1}] = 1} of G (Proposition PROP_initial_facet)
    start that walk. Only r = n - 1 is supported: then the facets of G that
    are not vertical have full rank, hence are bounded, and the unbounded
    ones are the lifts of the facets of the polytope Phi_0. For r < n - 1
    the facets of G of rank between r + 1 and n - 1 are unbounded and the
    walk needs the recursion into them.
  * ListInitRidge: ridges (G, cG, Q, cQ, done) to start from, as written in
    checkpoint_file + ".ridges".
  * incidence_dir, incidence_function: see IgusaIncidenceCache.
 */
template <typename T> struct IgusaRidgeInit {
  MyMatrix<T> G;
  T cG;
  MyMatrix<T> Q;
  T cQ;
  bool done;
  bool postponed;
};

template <typename T> struct IgusaFacetEnumOptions {
  bool full_rank_only = false;
  std::string checkpoint_file;
  size_t n_processed_init = 0;
  std::vector<std::pair<MyMatrix<T>, T>> ListLowerRank;
  int complete_up_to = 0;
  std::set<int> lower_ranks;
  // whether the facets Psi_w start the walks (they can be large: other
  // starting ridges come from the flips of the full rank facets)
  bool seed_initial_facets = true;
  std::vector<IgusaRidgeInit<T>> ListInitRidge;
  std::string incidence_dir;
  IgusaIncidenceFunction<T> incidence_function;
  // The vertices of the face (F0, c) of P_r, F0 of rank r < n positive
  // definite (none if not set): with it, the faces of codimension 3 that
  // lie in a vertical facet of G (the lift of a facet of Phi_0) are
  // recognized without a flip.
  IgusaIncidenceFunction<T> lower_vertex_function;
};

/*
  The adjacency decomposition on the full rank facets and on the bounded
  ridges inside the facets of lower rank, starting from ListInit, up to
  max_obj processed objects (0: no limit). The first n_processed_init
  orbits of ListInit are taken as already processed, to resume a walk with
  full_rank_only from a checkpoint (whose list is in the processing order).
  ListLowerRank: the orbits of full rank facets of conv(I_r), complete for
  all r <= complete_up_to. A flip whose result is singular, of rank r, is
  the lift of a full rank facet of conv(I_r) (lifting theorem), so for
  r <= complete_up_to the candidate at the threshold is valid if and only
  if its orbit is in the list, which replaces a minimization over I_r.
  * A full rank facet: Inc(F), the orbits of ridges, and the adjacent facet
    along each of them. A full rank one is inserted; along a ridge R with a
    facet G of lower rank, the bounded ridge (R, G) is inserted.
  * A bounded ridge (R, G): the orbits of facets S of the polytope R, and for
    each one the other ridge R' of G containing S, by a rotation inside the
    hyperplane of G. If R' is bounded, it is inserted, and so is the facet
    of P on the other side of R' (or the bounded ridge (R', Q) if that
    facet Q is of lower rank).
 */
template <typename T>
void WriteFacetOrbitsGAP(std::ostream &os_out,
                         IgusaFacetEnumResult<T> const &result);

template <typename T, typename Tint, typename Tgroup>
IgusaFacetEnumResult<T>
igusa_facet_enumeration(IgusaSpace<T, Tint> &space,
                        std::vector<std::pair<MyMatrix<T>, T>> const &ListInit,
                        int max_obj, std::ostream &os,
                        IgusaFacetEnumOptions<T> const &opt) {
  bool full_rank_only = opt.full_rank_only;
  std::string const &checkpoint_file = opt.checkpoint_file;
  size_t n_processed_init = opt.n_processed_init;
  std::vector<std::pair<MyMatrix<T>, T>> const &ListLowerRank =
      opt.ListLowerRank;
  int complete_up_to = opt.complete_up_to;
  std::string const &incidence_dir = opt.incidence_dir;
  IgusaIncidenceFunction<T> const &incidence_function =
      opt.incidence_function;
  int n = space.n;
  for (int r : opt.lower_ranks) {
    if (r != n - 1) {
      std::cerr << "IGUSA_FACET_ENUM: the walk inside the facets of rank " << r
                << " needs the recursion into their unbounded facets, only "
                   "the rank n-1="
                << (n - 1) << " is supported\n";
      throw TerminalException{1};
    }
  }
  IgusaFacetEnumResult<T> result;
  std::vector<IgusaFacetOrbitEntry<T>> &l_orbit = result.l_facet;
  std::vector<IgusaRidgeEntry<T>> &l_ridge_obj = result.l_ridge;
  std::map<std::string, int> map_key;
  std::map<std::string, int> map_ridge_key;
  IgusaFaceRestriction<T> no_face{false, {}, T(0)};
  IgusaIncidenceCache<T, Tint, Tgroup> cache;
  cache.dir = incidence_dir;
  cache.compute = incidence_function;
  cache.load(os);
  std::set<std::string> lower_rank_keys;
  for (auto &pair : ListLowerRank) {
    IgusaFacetType<T> type =
        igusa_facet_type<T, Tint, Tgroup>(pair.first, pair.second, os);
    if (type.rank > complete_up_to) {
      std::cerr << "IGUSA_FACET_ENUM: a facet of rank " << type.rank
                << " in the list of the facets of rank at most "
                << complete_up_to << "\n";
      throw TerminalException{1};
    }
    lower_rank_keys.insert(type.key);
  }
  IgusaThresholdOracle<T> oracle;
  if (complete_up_to > 0) {
    oracle = [&](MyMatrix<T> const &M, T const &c) -> std::optional<bool> {
      IgusaFacetType<T> type = igusa_facet_type<T, Tint, Tgroup>(M, c, os);
      if (type.rank > complete_up_to) {
        return {};
      }
      bool valid = lower_rank_keys.count(type.key) > 0;
#ifdef DEBUG_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: oracle at the threshold, rank=" << type.rank
         << " valid=" << valid << "\n";
#endif
      return valid;
    };
  }
  auto f_insert = [&](MyMatrix<T> const &F, T const &rhs) -> void {
    IgusaFacetType<T> type = igusa_facet_type<T, Tint, Tgroup>(F, rhs, os);
    if (type.rank < n || map_key.count(type.key) > 0) {
      return;
    }
    map_key[type.key] = l_orbit.size();
    std::pair<MyMatrix<T>, T> pair = igusa_normalize_facet(F, rhs);
    IgusaFacetOrbitEntry<T> entry;
    entry.F = pair.first;
    entry.rhs = pair.second;
    entry.key = type.key;
    // The incidence decides the order of processing; it is kept in the
    // cache for the processing.
    entry.n_inc = cache.get(space, entry.F, entry.rhs, os).size();
    // set when the facet is processed
    entry.stab_size = "unset";
    entry.n_ridge_orbit = -1;
    entry.done = false;
    l_orbit.push_back(entry);
  };
  // The ridge R = G cap Q inside the facet G of lower rank, Q the other
  // facet of P containing R.
  auto f_insert_ridge =
      [&](MyMatrix<T> const &G, T const &cG, MyMatrix<T> const &Q,
          T const &cQ,
          std::optional<std::vector<MyMatrix<T>>> const &opt_inc) -> void {
    // With full_rank_only the walk stays on the full rank facets: the
    // bounded ridges inside the facets of lower rank are not processed, and
    // otherwise only those inside the facets of the ranks of lower_ranks.
    if (full_rank_only || opt.lower_ranks.count(RankMat(G)) == 0) {
      return;
    }
    std::pair<MyMatrix<T>, T> pairG = igusa_normalize_facet(G, cG);
    std::pair<MyMatrix<T>, T> pairQ = igusa_normalize_facet(Q, cQ);
    std::string key =
        igusa_ridge_key<T, Tint, Tgroup>(pairG.first, pairQ.first, os);
    if (map_ridge_key.count(key) > 0) {
      return;
    }
    // a positive definite functional, valid on the points of G and tight
    // exactly on R
    MyMatrix<T> H = pairQ.first;
    T cH = pairQ.second;
    if (!IsPositiveDefinite(H, os)) {
      H = pairG.first + pairQ.first;
      cH = pairG.second + pairQ.second;
    }
    map_ridge_key[key] = l_ridge_obj.size();
    std::vector<MyMatrix<T>> l_inc;
    if (opt_inc) {
      l_inc = *opt_inc;
    }
    l_ridge_obj.push_back({pairG.first, pairG.second, pairQ.first,
                           pairQ.second, H, cH, l_inc, opt_inc.has_value(),
                           key, 0, 0, false});
  };
  // The points of the ridge G cap Q: the face of the valid pair
  // (G + Q, cG + cQ), positive definite, through the cache (so the same
  // method as for the facets, and kept on disk).
  auto ridge_incidence = [&](MyMatrix<T> const &G, T const &cG,
                             MyMatrix<T> const &Q,
                             T const &cQ) -> std::vector<MyMatrix<T>> {
    MyMatrix<T> GQ = G + Q;
    return cache.get(space, GQ, T(cG + cQ), os);
  };
  // The points of Inc(F) where g = 0
  auto get_face = [&](std::vector<MyMatrix<T>> const &l_inc,
                      Face const &face) -> std::vector<MyMatrix<T>> {
    std::vector<MyMatrix<T>> l_ret;
    for (size_t i = 0; i < l_inc.size(); i++) {
      if (face[i] == 1) {
        l_ret.push_back(l_inc[i]);
      }
    }
    return l_ret;
  };
  auto get_coords = [&](std::vector<MyMatrix<T>> const &l_inc)
      -> std::vector<MyVector<T>> {
    std::vector<MyVector<T>> l_x;
    for (auto &X : l_inc) {
      l_x.push_back(igusa_coordinates(space, X));
    }
    return l_x;
  };
  for (auto &pair : ListInit) {
    f_insert(pair.first, pair.second);
  }
  // The starting ridges: those of a previous run, then the facets Psi_w of
  // the lifts of the facets of lower rank of the ranks of lower_ranks.
  for (auto &ri : opt.ListInitRidge) {
    size_t pos = l_ridge_obj.size();
    // the points: those of Q on the hyperplane of G if Q has full rank
    // (cached), otherwise computed when the ridge is processed
    std::optional<std::vector<MyMatrix<T>>> opt_inc;
    if (!ri.done && RankMat(ri.Q) == n) {
      std::vector<MyMatrix<T>> l_on_G;
      for (auto &X : cache.get(space, ri.Q, ri.cQ, os)) {
        if (frobenius_inner(ri.G, X) == ri.cG) {
          l_on_G.push_back(X);
        }
      }
      opt_inc = l_on_G;
    }
    f_insert_ridge(ri.G, ri.cG, ri.Q, ri.cQ, opt_inc);
    if (l_ridge_obj.size() > pos) {
      l_ridge_obj[pos].done = ri.done;
      l_ridge_obj[pos].postponed = ri.postponed;
    }
  }
  if (!full_rank_only && opt.seed_initial_facets) {
    for (auto &pair : ListLowerRank) {
      int r = pair.first.rows();
      if (opt.lower_ranks.count(r) == 0) {
        continue;
      }
      MyMatrix<T> G = ZeroMatrix<T>(n, n);
      for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++) {
          G(i, j) = pair.first(i, j);
        }
      }
      // the other facet through Psi_w: X[e_{r+1}] >= 1
      MyMatrix<T> Q = ZeroMatrix<T>(n, n);
      Q(r, r) = T(1);
#ifdef DEBUG_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: initial facet Psi_w of the lift of a facet of "
            "rank "
         << r << " rhs=" << pair.second << "\n";
#endif
      f_insert_ridge(G, pair.second, Q, T(1), std::nullopt);
    }
  }
  // The current list, rewritten after each processed object and, during
  // the flips of a facet, at most once a minute (through a temporary file,
  // so that an interruption leaves a complete file).
  auto last_write = std::chrono::steady_clock::now();
  auto write_checkpoint = [&]() -> void {
    if (checkpoint_file.empty()) {
      return;
    }
    last_write = std::chrono::steady_clock::now();
    std::string tmp = checkpoint_file + ".tmp";
    {
      std::ofstream os_out(tmp);
      WriteFacetOrbitsGAP(os_out, result);
    }
    std::rename(tmp.c_str(), checkpoint_file.c_str());
    if (!l_ridge_obj.empty()) {
      // G, (cG), Q, (cQ), (done) for each ridge, ListMatrix format
      std::vector<MyMatrix<T>> l_mat;
      for (auto &e : l_ridge_obj) {
        MyMatrix<T> cG(1, 1), cQ(1, 1), done(1, 1);
        cG(0, 0) = e.cG;
        cQ(0, 0) = e.cQ;
        done(0, 0) = e.done ? T(1) : (e.postponed ? T(2) : T(0));
        l_mat.push_back(e.G);
        l_mat.push_back(cG);
        l_mat.push_back(e.Q);
        l_mat.push_back(cQ);
        l_mat.push_back(done);
      }
      std::string file_r = checkpoint_file + ".ridges";
      WriteListMatrixFile(file_r + ".tmp", l_mat);
      std::rename((file_r + ".tmp").c_str(), file_r.c_str());
    }
  };
  if (n_processed_init > l_orbit.size()) {
    std::cerr << "IGUSA_FACET_ENUM: n_processed_init=" << n_processed_init
              << " is larger than the number of initial orbits "
              << l_orbit.size() << "\n";
    throw TerminalException{1};
  }
  for (size_t i = 0; i < n_processed_init; i++) {
    l_orbit[i].done = true;
  }
  // The facet processed next is the one of lowest incidence that is not
  // done: the flips are as hard on all facets, while the dual description
  // of conv Inc(F) grows quickly with the incidence, so that a facet whose
  // dual description is out of reach comes last and does not stop the
  // others.
  auto next_facet = [&]() -> std::optional<size_t> {
    std::optional<size_t> best;
    for (size_t i = 0; i < l_orbit.size(); i++) {
      if (!l_orbit[i].done &&
          (!best || l_orbit[i].n_inc < l_orbit[*best].n_inc)) {
        best = i;
      }
    }
    return best;
  };
  auto next_inc_string = [&]() -> std::string {
    std::optional<size_t> opt = next_facet();
    if (!opt) {
      return "none";
    }
    return std::to_string(l_orbit[*opt].n_inc);
  };
  // The same for the ridges: the one of lowest incidence not done, the
  // ridges whose incidence is not computed yet coming last.
  auto next_ridge = [&]() -> std::optional<size_t> {
    std::optional<size_t> best;
    for (size_t i = 0; i < l_ridge_obj.size(); i++) {
      auto const &e = l_ridge_obj[i];
      if (e.done || !e.inc_known || e.postponed) {
        continue;
      }
      if (!best || e.l_inc.size() < l_ridge_obj[*best].l_inc.size()) {
        best = i;
      }
    }
    if (best) {
      return best;
    }
    for (size_t i = 0; i < l_ridge_obj.size(); i++) {
      if (!l_ridge_obj[i].done && !l_ridge_obj[i].postponed) {
        return i;
      }
    }
    for (size_t i = 0; i < l_ridge_obj.size(); i++) {
      if (!l_ridge_obj[i].done) {
        return i;
      }
    }
    return {};
  };
  int n_obj = 0;
  while (true) {
    std::optional<size_t> opt_facet = next_facet();
    std::optional<size_t> opt_ridge = next_ridge();
    if (!opt_facet && !opt_ridge) {
      break;
    }
    if (max_obj > 0 && n_obj >= max_obj) {
      break;
    }
    n_obj++;
    if (opt_facet) {
      // A full rank facet. The pool of cuts is restarted for each facet: the
      // flips insert the seed cuts they need, and a pool growing over the
      // whole run made the flips 25 times slower after 600 flips.
      igusa_reset_cuts(space);
      size_t i_facet = *opt_facet;
      MyMatrix<T> F = l_orbit[i_facet].F;
      T rhs = l_orbit[i_facet].rhs;
      IgusaFacetIncidence<T> inc;
      inc.l_incident = cache.get(space, F, rhs, os);
      std::vector<MyMatrix<Tint>> l_g =
          igusa_facet_stabilizer<T, Tint, Tgroup>(F, os);
      Tgroup GRP;
      std::vector<IgusaRidge<T>> l_ridge = igusa_facet_ridges<T, Tint, Tgroup>(
          space, get_coords(inc.l_incident), l_g, GRP, os);
      std::ostringstream os_size;
      os_size << GRP.size();
      l_orbit[i_facet].stab_size = os_size.str();
      l_orbit[i_facet].n_ridge_orbit = l_ridge.size();
      write_checkpoint();
      [[maybe_unused]] size_t i_ridge = 0;
      for (auto &ridge : l_ridge) {
        MyMatrix<T> Ridge0 = inc.l_incident[ridge.face.find_first()];
#ifdef DEBUG_IGUSA_FACET_ENUM
        os << "IGUSA_FACET_ENUM: facet " << i_facet << " ridge " << i_ridge
           << "/" << l_ridge.size() << " |ridge|=" << ridge.face.count()
           << " flip\n";
#endif
        i_ridge++;
#ifdef TIMINGS_IGUSA_FACET_ENUM
        MicrosecondTime time_flip;
#endif
        IgusaFlipResult<T> flip =
            igusa_facet_flip(space, F, rhs, ridge.g, Ridge0, no_face, os,
                             oracle);
#ifdef TIMINGS_IGUSA_FACET_ENUM
        os << "IGUSA_FACET_ENUM: |flip|=" << time_flip << "\n";
#endif
#ifdef DEBUG_IGUSA_FACET_ENUM
        {
          T max_coeff(0);
          for (int a = 0; a < flip.F.rows(); a++) {
            for (int b = 0; b < flip.F.cols(); b++) {
              T val = T_abs(flip.F(a, b));
              if (val > max_coeff) {
                max_coeff = val;
              }
            }
          }
          os << "IGUSA_FACET_ENUM: flip result rank=" << RankMat(flip.F)
             << " rhs=" << flip.rhs << " max coeff=" << max_coeff << "\n";
        }
#endif
        if (flip.degenerate) {
          std::cerr << "IGUSA_FACET_ENUM: degenerate flip of a facet\n";
          throw TerminalException{1};
        }
        std::pair<MyMatrix<T>, T> adj{flip.F, flip.rhs};
        IgusaFacetType<T> type =
            igusa_facet_type<T, Tint, Tgroup>(adj.first, adj.second, os);
        l_orbit[i_facet].l_ridge_size.push_back(ridge.face.count());
        l_orbit[i_facet].l_adj_key.push_back(type.key);
        l_orbit[i_facet].l_adj_rank.push_back(type.rank);
        l_orbit[i_facet].l_adj_rhs.push_back(type.rhs);
        if (type.rank == n) {
          f_insert(adj.first, adj.second);
        } else {
          f_insert_ridge(adj.first, adj.second, F, rhs,
                         get_face(inc.l_incident, ridge.face));
        }
        if (std::chrono::steady_clock::now() - last_write >
            std::chrono::seconds(60)) {
          write_checkpoint();
        }
      }
      l_orbit[i_facet].done = true;
      os << "IGUSA_FACET_ENUM: facet " << i_facet << " rhs=" << rhs
         << " |Inc|=" << l_orbit[i_facet].n_inc
         << " |Stab on Inc|=" << l_orbit[i_facet].stab_size
         << " ridge orbits=" << l_orbit[i_facet].n_ridge_orbit
         << " |facets|=" << l_orbit.size() << " |ridges|=" << l_ridge_obj.size()
         << " |Inc| of the next=" << next_inc_string()
         << " |cuts|=" << space.ListCutIneq.rows() << "\n";
      write_checkpoint();
      continue;
    }
    // A bounded ridge (R, G) inside the facet G of lower rank
    igusa_reset_cuts(space);
    size_t pos_ridge = *opt_ridge;
    if (!l_ridge_obj[pos_ridge].inc_known) {
      IgusaRidgeEntry<T> &e = l_ridge_obj[pos_ridge];
      e.l_inc = ridge_incidence(e.G, e.cG, e.Q, e.cQ);
      e.inc_known = true;
      write_checkpoint();
    }
    IgusaRidgeEntry<T> obj = l_ridge_obj[pos_ridge];
    IgusaFaceRestriction<T> face{true, obj.G, obj.cG};
#ifdef DEBUG_IGUSA_FACET_ENUM
    os << "IGUSA_FACET_ENUM: ridge " << pos_ridge << " start, |Inc|="
       << obj.l_inc.size() << "\n";
#endif
    std::vector<MyMatrix<Tint>> l_g =
        igusa_ridge_stabilizer<T, Tint, Tgroup>(obj.G, obj.Q, os);
#ifdef DEBUG_IGUSA_FACET_ENUM
    os << "IGUSA_FACET_ENUM: ridge " << pos_ridge
       << " stabilizer, |gens|=" << l_g.size() << "\n";
#endif
    Tgroup GRP;
    std::vector<IgusaRidge<T>> l_sub = igusa_facet_ridges<T, Tint, Tgroup>(
        space, get_coords(obj.l_inc), l_g, GRP, os, true);
#ifdef DEBUG_IGUSA_FACET_ENUM
    os << "IGUSA_FACET_ENUM: ridge " << pos_ridge
       << " dual description, |orbits|=" << l_sub.size() << "\n";
#endif
    int n_unbounded = 0;
    // The vertical facets of G are the lifts of the facets of the polytope
    // Phi_0, with rho(X) = B X B^T: a face T of codimension 3 in R lies in a
    // vertical facet iff the rho(X), X in T, lie on a facet of Phi_0 (R is
    // not vertical, so that facet is then R'), and R' is then unbounded.
    IgusaImageFactorization<T> factG = igusa_image_factorization(obj.G);
    std::vector<MyVector<T>> l_facet_phi0;
    bool has_phi0 = false;
    if (opt.lower_vertex_function) {
      std::vector<MyMatrix<T>> l_Y0 =
          opt.lower_vertex_function(factG.F0, obj.cG);
      l_facet_phi0 = igusa_polytope_facets<T, Tgroup>(l_Y0, os);
      has_phi0 = true;
#ifdef DEBUG_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: Phi_0 of G: |vertices|=" << l_Y0.size()
         << " |facets|=" << l_facet_phi0.size() << "\n";
#endif
    }
    auto is_vertical = [&](Face const &face) -> bool {
      std::vector<MyMatrix<T>> l_rho;
      for (size_t i = 0; i < obj.l_inc.size(); i++) {
        if (face[i] == 1) {
          l_rho.push_back(factG.B * obj.l_inc[i] * factG.B.transpose());
        }
      }
      for (auto &h : l_facet_phi0) {
        bool all_zero = true;
        for (auto &Y : l_rho) {
          if (igusa_eval_upper(h, Y) != 0) {
            all_zero = false;
            break;
          }
        }
        if (all_zero) {
          return true;
        }
      }
      return false;
    };
    for (auto &sub : l_sub) {
      MyMatrix<T> Ridge0 = obj.l_inc[sub.face.find_first()];
      if (has_phi0 && is_vertical(sub.face)) {
        n_unbounded++;
        continue;
      }
#ifdef TIMINGS_IGUSA_FACET_ENUM
      MicrosecondTime time_rot;
#endif
      // the other ridge R' of G through the subridge
      IgusaFlipResult<T> flip_rot =
          igusa_facet_flip(space, obj.H, obj.cH, sub.g, Ridge0, face, os);
#ifdef TIMINGS_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: |rotation in G|=" << time_rot << "\n";
#endif
      if (flip_rot.degenerate) {
        // R' has a singular functional on the kernel of G: it is unbounded
#ifdef SANITY_CHECK_IGUSA_FACET_ENUM
        if (has_phi0) {
          std::cerr << "IGUSA_FACET_ENUM: an unbounded R' not recognized as "
                       "vertical\n";
          throw TerminalException{1};
        }
#endif
        n_unbounded++;
        continue;
      }
      std::pair<MyMatrix<T>, T> rot{flip_rot.F, flip_rot.rhs};
      // R' is bounded (the rotation is not degenerate): its functional is
      // positive definite modulo G, and rot + lambda G is positive definite
      // above a threshold. A small lambda keeps the slack of the incidence
      // computation small.
#ifdef DEBUG_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: step bounded test\n";
#endif
      MyMatrix<T> NoK(0, n);
      std::pair<T, T> thr_l = igusa_pd_threshold(rot.first, obj.G, NoK, os);
      // an integer at distance at least 1 above the threshold, so that Hp is
      // well conditioned
      T lambda_int = UniversalFloorScalarInteger<T, T>(thr_l.second) + T(2);
      std::optional<T> opt_lambda = lambda_int;
      MyMatrix<T> Hp = rot.first + (*opt_lambda) * obj.G;
      T cHp = rot.second + (*opt_lambda) * obj.cG;
      // The facet of P on the other side of R' first: it needs only the
      // inequality of R' and a point of R' (the points of the subridge are
      // in R'). Then Inc(R') is Inc(H'') on the hyperplane of G if H'' has
      // full rank (fast, since H'' is a facet), or the incidence of the
      // valid inequality tr((G + Q) X) >= cG + cQ, positive definite and
      // tight exactly on R', if the facet Q on the other side has lower
      // rank.
#ifdef DEBUG_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: step flip across R'\n";
#endif
      MyVector<T> gp = igusa_trace_function(space, Hp);
      gp(0) = -cHp;
#ifdef TIMINGS_IGUSA_FACET_ENUM
      MicrosecondTime time_adj;
#endif
      IgusaFlipResult<T> flip_adj = igusa_facet_flip(
          space, obj.G, obj.cG, gp, Ridge0, no_face, os, oracle);
#ifdef TIMINGS_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: |flip across R'|=" << time_adj << "\n";
#endif
      if (flip_adj.degenerate) {
        std::cerr << "IGUSA_FACET_ENUM: degenerate flip from a ridge\n";
        throw TerminalException{1};
      }
      std::pair<MyMatrix<T>, T> adj{flip_adj.F, flip_adj.rhs};
      IgusaFacetType<T> type =
          igusa_facet_type<T, Tint, Tgroup>(adj.first, adj.second, os);
#ifdef DEBUG_IGUSA_FACET_ENUM
      os << "IGUSA_FACET_ENUM: step incidence of R', adjacent rank="
         << type.rank << "\n";
#endif
      // The points of R': those of the full rank facet on the other side on
      // the hyperplane of G (fast, cached), or, if that facet has lower
      // rank, computed when R' is processed.
      std::optional<std::vector<MyMatrix<T>>> l_incp;
      if (type.rank == n) {
        std::vector<MyMatrix<T>> l_inc_adj =
            cache.get(space, adj.first, adj.second, os);
        std::vector<MyMatrix<T>> l_on_G;
        for (auto &X : l_inc_adj) {
          if (frobenius_inner(obj.G, X) == obj.cG) {
            l_on_G.push_back(X);
          }
        }
        l_incp = l_on_G;
      }
      // R' = G cap adj, seen from G and, if adj has lower rank, from adj
      f_insert_ridge(obj.G, obj.cG, adj.first, adj.second, l_incp);
      if (type.rank == n) {
        f_insert(adj.first, adj.second);
      } else {
        f_insert_ridge(adj.first, adj.second, obj.G, obj.cG, l_incp);
      }
    }
    l_ridge_obj[pos_ridge].n_subridge_orbit = l_sub.size();
    l_ridge_obj[pos_ridge].n_unbounded = n_unbounded;
    l_ridge_obj[pos_ridge].done = true;
    size_t n_ridge_done = 0;
    for (auto &e : l_ridge_obj) {
      if (e.done) {
        n_ridge_done++;
      }
    }
    os << "IGUSA_FACET_ENUM: ridge " << pos_ridge << " rank(G)="
       << RankMat(obj.G) << " cG=" << obj.cG << " |Inc|=" << obj.l_inc.size()
       << " |Stab|=" << GRP.size() << " subridge orbits=" << l_sub.size()
       << " unbounded=" << n_unbounded << " |facets|=" << l_orbit.size()
       << " |ridges|=" << l_ridge_obj.size() << " done=" << n_ridge_done
       << "\n";
    write_checkpoint();
  }
  return result;
}

template <typename T>
void WriteFacetOrbitsGAP(std::ostream &os_out,
                         IgusaFacetEnumResult<T> const &result) {
  os_out << "return rec(ListFacet:=[";
  for (size_t i = 0; i < result.l_facet.size(); i++) {
    auto const &e = result.l_facet[i];
    if (i > 0) {
      os_out << ",\n";
    }
    os_out << "rec(F:=";
    WriteMatrixGAP(os_out, e.F);
    T max_coeff(0);
    for (int a = 0; a < e.F.rows(); a++) {
      for (int b = 0; b < e.F.cols(); b++) {
        T val = T_abs(e.F(a, b));
        if (val > max_coeff) {
          max_coeff = val;
        }
      }
    }
    os_out << ", rhs:=" << e.rhs << ", rank:=" << RankMat(e.F)
           << ", MaxCoeff:=" << max_coeff << ", nInc:=" << e.n_inc
           << ", StabSizeOnInc:=" << e.stab_size
           << ", nRidgeOrbit:=" << e.n_ridge_orbit
           << ", done:=" << (e.done ? "true" : "false") << ", ListAdjacent:=[";
    for (size_t k = 0; k < e.l_adj_key.size(); k++) {
      if (k > 0) {
        os_out << ", ";
      }
      os_out << "rec(RidgeSize:=" << e.l_ridge_size[k]
             << ", rank:=" << e.l_adj_rank[k] << ", rhs:=" << e.l_adj_rhs[k]
             << ")";
    }
    os_out << "])";
  }
  os_out << "],\n ListRidgeInLowerRankFacet:=[";
  for (size_t i = 0; i < result.l_ridge.size(); i++) {
    auto const &e = result.l_ridge[i];
    if (i > 0) {
      os_out << ",\n";
    }
    os_out << "rec(G:=";
    WriteMatrixGAP(os_out, e.G);
    os_out << ", cG:=" << e.cG << ", nInc:="
           << (e.inc_known ? static_cast<int>(e.l_inc.size()) : -1)
           << ", nSubridgeOrbit:=" << e.n_subridge_orbit
           << ", nUnbounded:=" << e.n_unbounded
           << ", done:=" << (e.done ? "true" : "false") << ")";
  }
  os_out << "]);\n";
}

inline FullNamelist NAMELIST_GetStandard_IGUSA_FACET_ENUMERATION() {
  std::map<std::string, SingleBlock> ListBlock;
  {
    std::map<std::string, std::string> ListStringValues;
    std::map<std::string, int> ListIntValues;
    std::map<std::string, bool> ListBoolValues;
    ListStringValues["arithmetic"] =
        default_rational_integer_arithmetic_by_library();
    ListStringValues["IlpMethod"] = "default";
    ListStringValues["OutFile"] = "stderr";
    // The initial full rank facets: a list of matrices F (ListMatrix
    // format) and, in FileInitialRhs, the list of the right hand sides
    ListStringValues["FileInitialFacets"] = "unset";
    ListStringValues["FileInitialRhs"] = "unset";
    // Stop after processing that many objects, facets of full rank and
    // bounded ridges in the facets of lower rank (0: no limit)
    ListIntValues["MaxOrbit"] = 0;
    // The first that many initial facets are taken as already processed,
    // to resume a walk with FullRankOnly from the list of a CheckpointFile
    ListIntValues["NumberProcessedInit"] = 0;
    // The full rank facets of conv(I_r) for all r <= LowerRankCompleteUpTo
    // (a list of matrices of various sizes and their right hand sides):
    // the flips to a lift of one of them are decided by the list instead of
    // a minimization over I_r (0: not used)
    ListIntValues["LowerRankCompleteUpTo"] = 0;
    ListStringValues["FileLowerRankFacets"] = "unset";
    ListStringValues["FileLowerRankRhs"] = "unset";
    // If set, the incidences of the facets are kept in that directory, one
    // file per orbit, and reused over the runs
    ListStringValues["IncidenceDirectory"] = "unset";
    // The ranks of the facets G of lower rank in which the walk on the
    // facets of G is done, separated by spaces (only n-1 is supported); it
    // starts from the facets Psi_w of the lifts of the facets of
    // FileLowerRankFacets of these ranks. Not used with FullRankOnly.
    ListStringValues["LowerRankRidgeRanks"] = "";
    // The ridges of a previous run (CheckpointFile + ".ridges")
    ListStringValues["FileInitialRidges"] = "unset";
    // Whether the walks in the facets of LowerRankRidgeRanks start from the
    // facets Psi_w (they can be large); the flips of the full rank facets to
    // facets of lower rank also give starting ridges
    ListBoolValues["SeedInitialFacets"] = true;
    // If set, the representatives of the vertices of conv(I_n) (ListMatrix
    // format): the incidences are then the vertices of the faces, by the
    // vertex search of igusa_face_vertices, much faster
    ListStringValues["FileVertexRepresentatives"] = "unset";
    // The representatives of the vertices of conv(I_r) for the ranks r of
    // LowerRankRidgeRanks (ListMatrix format, matrices of several sizes):
    // the vertical facets of the facets G of lower rank are then recognized
    // without a flip
    ListStringValues["FileVertexRepresentativesLower"] = "unset";
    // Only the adjacencies between full rank facets: the bounded ridges in
    // the facets of lower rank, the expensive part, are skipped. The result
    // is then the component of the initial facets in that graph.
    ListBoolValues["FullRankOnly"] = false;
    // If set, the current list of orbits is written there after each
    // processed object, in the format of OutFile
    ListStringValues["CheckpointFile"] = "unset";
    SingleBlock BlockDATA;
    BlockDATA.setListStringValues(ListStringValues);
    BlockDATA.setListIntValues(ListIntValues);
    BlockDATA.setListBoolValues(ListBoolValues);
    ListBlock["DATA"] = BlockDATA;
  }
  ListBlock["TSPACE"] = SINGLEBLOCK_Get_Tspace_Description();
  return FullNamelist(ListBlock);
}

// clang-format off
#endif  // SRC_IGUSA_IGUSA_FACET_ENUM_H_
// clang-format on
