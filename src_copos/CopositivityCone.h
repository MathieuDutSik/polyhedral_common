// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_COPOS_COPOSITIVITYCONE_H_
#define SRC_COPOS_COPOSITIVITYCONE_H_

// clang-format off
#include "Copositivity.h"
#include "GRP_GroupFct.h"
#include "GRP_GroupFile.h"
#include "PERM_Fct.h"
#include "POLY_DirectDualDesc.h"
#include "POLY_DirectTriangulation.h"
#include "POLY_LinearProgramming.h"
#include "POLY_RedundancyElimination.h"
#include <map>
#include <optional>
#include <string>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_COPOSITIVITY_CONE
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_COPOSITIVITY_CONE
#endif

/*
  The copositivity of a symmetric matrix A on a polyhedral cone C, and the
  enumeration up to symmetry of the integral vectors x of C with A[x] <= B.

  The cone C is given by its extreme rays r_1, ..., r_m (the rows of EXT,
  integral and primitive) and spans R^n; the lattice is Z^n. The group GRP
  acts on the rays by permutations, each permutation sigma being induced by
  a matrix g of GL_n(Z) with r_i g = r_{sigma(i)} and g A g^T = A (checked
  by CheckConeSymmetryInput). Then A[x g] = A[x] and C g = C.

  The cone is covered by the images under GRP of simplicial cones, the pieces,
  and each piece is the initial basis of the subdivision tree of
  Copositivity.h. The pieces are built by the recursion on the faces F of C,
  with H the stabilizer in GRP of the flag C = F_0 > F_1 > ... > F = F_k of
  faces chosen so far, and b_0, ..., b_{k-1} their barycenters:
  - If H has at least min_split_group_size elements: the barycenter b_F, the
    primitive vector of the sum of the rays of F, is fixed by H, since GRP
    permutes the primitive rays. The cone over F is the union of the cones
    over b_F and the facets of F, and those come in orbits under H: the
    recursion goes on with one facet F' per orbit and the stabilizer of F'
    in H.
  - Otherwise the face F is triangulated directly (a simplicial face is its
    own triangulation), and each simplex S gives the piece spanned by
    b_0, ..., b_{k-1} and the rays of S.
  With the default min_split_group_size = 2, the recursion goes on until H
  is trivial, and the result is a subdivision of C invariant under GRP whose
  pieces are pairwise inequivalent with a trivial stabilizer. A vector in the
  interior of such a piece is then the only element of its orbit in the
  union of the pieces, and only the vectors on the boundary of a piece need a
  canonical form (ConeVectorCanonicalForm). When the recursion is stopped
  earlier, the triangulation of F does not respect H and all the vectors of
  the piece are reduced by the canonical form.

  The recursion stops at the latest on the faces of dimension one: an
  element fixing the barycenters and a ray fixes n independent vectors.
 */
struct ConeDecompositionOptions {
  // The faces whose stabilizer has fewer elements are triangulated directly.
  // The value 2 splits as long as the stabilizer is not trivial.
  size_t min_split_group_size = 2;
  std::string dual_desc_prog = "cdd";
  std::string triangulation_prog = "lrs";
};

template <typename Tint> struct ConePiece {
  // The n generators of the simplicial cone, as rows.
  MyMatrix<Tint> basis;
  // Whether two vectors of the interior of the piece are never equivalent
  // and the interior meets no image of another piece.
  bool unique_interior;
};

template <typename T, typename Tint, typename Tgroup>
std::vector<ConePiece<Tint>>
SymmetricConeDecomposition(MyMatrix<Tint> const &EXT, Tgroup const &GRP,
                           ConeDecompositionOptions const &opts,
                           std::ostream &os) {
  using TintGroup = typename Tgroup::Tint;
  int m = EXT.rows();
  int n = EXT.cols();
  MyMatrix<T> EXT_T = UniversalMatrixConversion<T, Tint>(EXT);
  TintGroup min_split(opts.min_split_group_size);
  std::vector<ConePiece<Tint>> l_piece;
  auto insert_piece = [&](std::vector<MyVector<Tint>> const &l_apex,
                          std::vector<int> const &l_ray,
                          bool const &unique_interior) -> void {
    MyMatrix<Tint> basis(n, n);
    int pos = 0;
    for (auto const &apex : l_apex) {
      AssignMatrixRow(basis, pos, apex);
      pos++;
    }
    for (int i_ray : l_ray) {
      for (int i = 0; i < n; i++)
        basis(pos, i) = EXT(i_ray, i);
      pos++;
    }
#ifdef SANITY_CHECK_COPOSITIVITY_CONE
    if (pos != n || RankMat(basis) != n) {
      std::cerr << "COPCONE: the piece has " << pos << " generators of rank "
                << RankMat(basis) << " instead of n=" << n << "\n";
      throw TerminalException{1};
    }
#endif
    l_piece.push_back({std::move(basis), unique_interior});
  };
  auto recursion = [&](auto &self, Face const &F, Tgroup const &H,
                       std::vector<MyVector<Tint>> const &l_apex) -> void {
    std::vector<int> l_ray = FaceToVector<int>(F);
    MyMatrix<T> EXT_F = SelectRow(EXT_T, l_ray);
    int dim = RankMat(EXT_F);
    bool trivial = H.size() == 1;
#ifdef DEBUG_COPOSITIVITY_CONE
    os << "COPCONE: depth=" << l_apex.size() << " |F|=" << l_ray.size()
       << " dim=" << dim << " |H|=" << H.size() << "\n";
#endif
#ifdef SANITY_CHECK_COPOSITIVITY_CONE
    if (int(l_apex.size()) + dim != n) {
      std::cerr << "COPCONE: the face of dimension " << dim << " at depth "
                << l_apex.size() << " does not complete a basis, n=" << n
                << "\n";
      throw TerminalException{1};
    }
    if (dim == 1 && !trivial) {
      std::cerr << "COPCONE: the stabilizer of a flag down to a ray has "
                << H.size() << " elements\n";
      throw TerminalException{1};
    }
#endif
    if (trivial || H.size() < min_split) {
      if (int(l_ray.size()) == dim) {
        insert_piece(l_apex, l_ray, trivial);
        return;
      }
      MyMatrix<T> EXT_F_red = ColumnReduction(EXT_F);
      for (auto const &simplex :
           DirectTriangulation(EXT_F_red, opts.triangulation_prog, os)) {
        std::vector<int> l_sub;
        for (int i : simplex)
          l_sub.push_back(l_ray[i]);
        insert_piece(l_apex, l_sub, trivial);
      }
      return;
    }
    MyVector<T> bary = ZeroVector<T>(n);
    for (int i_ray : l_ray)
      bary += GetMatrixRow(EXT_T, i_ray);
    std::vector<MyVector<Tint>> l_apex_next = l_apex;
    l_apex_next.push_back(
        UniversalVectorConversion<Tint, T>(RemoveFractionVector(bary)));
    MyMatrix<T> EXT_F_red = ColumnReduction(EXT_F);
    vectface vf_local =
        DirectFacetComputationIncidence(EXT_F_red, opts.dual_desc_prog, os);
    vectface vf_global(m);
    for (auto const &f_local : vf_local) {
      Face f_global(m);
      for (size_t i = 0; i < l_ray.size(); i++)
        if (f_local[i] == 1)
          f_global[l_ray[i]] = 1;
      vf_global.push_back(f_global);
    }
    vectface vf_orbit = OrbitSplittingSet(vf_global, H);
#ifdef DEBUG_COPOSITIVITY_CONE
    os << "COPCONE: |facets|=" << vf_local.size()
       << " |orbits|=" << vf_orbit.size() << "\n";
#endif
    for (auto const &f_orbit : vf_orbit) {
      Tgroup H_facet = H.Stabilizer_OnSets(f_orbit);
      self(self, f_orbit, H_facet, l_apex_next);
    }
  };
  Face F_full(m);
  for (int i = 0; i < m; i++)
    F_full[i] = 1;
  recursion(recursion, F_full, GRP, {});
#ifdef DEBUG_COPOSITIVITY_CONE
  os << "COPCONE: |pieces|=" << l_piece.size() << "\n";
#endif
  return l_piece;
}

/*
  A canonical form of the vectors of R^n under GRP.

  With R the matrix of the rays and M = R^T R, which satisfies g^T M g = M
  for the matrices g of the group since R g is R with its rows permuted, the
  map x -> phi_x = R M^{-1} x^T is injective (R has rank n) and equivariant:
  phi_{x g}(sigma(j)) = phi_x(j). So the orbit of x is determined by the
  orbit of the function phi_x on the rays. Its canonical form is obtained by
  canonicalizing the level sets of phi_x in the order of the values: the
  first one by GRP, then the next one by the stabilizer of the first, and so
  on. The stabilizer of the last level set reached is the one of x.
 */
template <typename T, typename Tint, typename Tgroup>
struct ConeVectorCanonicalForm {
  using TintGroup = typename Tgroup::Tint;
  using Telt = typename Tgroup::Telt;
  struct Result {
    std::vector<T> key;
    TintGroup stabilizer_size;
  };
  Tgroup const &GRP;
  MyMatrix<T> Proj;
  ConeVectorCanonicalForm(MyMatrix<Tint> const &EXT, Tgroup const &GRP)
      : GRP(GRP) {
    MyMatrix<T> R = UniversalMatrixConversion<T, Tint>(EXT);
    MyMatrix<T> M = R.transpose() * R;
    Proj = R * Inverse(M);
  }
  Result get(MyVector<Tint> const &x) const {
    int m = Proj.rows();
    MyVector<T> x_T = UniversalVectorConversion<T, Tint>(x);
    MyVector<T> phi_vect = Proj * x_T;
    std::vector<T> phi(m);
    for (int j = 0; j < m; j++)
      phi[j] = phi_vect(j);
    std::vector<T> values = phi;
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end()), values.end());
    Tgroup H = GRP;
    // The last level set is the complement of the others.
    for (size_t i_val = 0; i_val + 1 < values.size(); i_val++) {
      if (H.size() == 1)
        break;
      Face S(m);
      for (int j = 0; j < m; j++)
        if (phi[j] == values[i_val])
          S[j] = 1;
      Face S_can = H.CanonicalImage(S);
      std::optional<Telt> opt = H.RepresentativeAction_OnSets(S, S_can);
#ifdef SANITY_CHECK_COPOSITIVITY_CONE
      if (!opt) {
        std::cerr << "COPCONE: the canonical image of a level set is not in "
                     "its orbit\n";
        throw TerminalException{1};
      }
#endif
      Telt const &g = *opt;
      std::vector<T> phi_img(m);
      for (int j = 0; j < m; j++)
        phi_img[g.at(j)] = phi[j];
      phi = std::move(phi_img);
      H = H.Stabilizer_OnSets(S_can);
    }
    return {std::move(phi), H.size()};
  }
};

/*
  The check of the input of the cone programs. The rays have to be integral,
  primitive, extreme rays of a pointed cone of full dimension, and every
  generator of the group has to be induced by a matrix of GL_n(Z) preserving
  A. The message of the first failure is returned.
 */
template <typename T, typename Tint, typename Tgroup>
std::optional<std::string>
CheckConeSymmetryInput(MyMatrix<T> const &eSymmMat, MyMatrix<T> const &EXT,
                       Tgroup const &GRP, std::ostream &os) {
  int m = EXT.rows();
  int n = EXT.cols();
  if (eSymmMat.rows() != n || eSymmMat.cols() != n)
    return "the matrix is not of the dimension of the rays";
  if (!IsSymmetricMatrix(eSymmMat))
    return "the matrix is not symmetric";
  if (!IsIntegralMatrix(EXT))
    return "the rays are not integral";
  for (int i = 0; i < m; i++) {
    MyVector<T> V = GetMatrixRow(EXT, i);
    if (IsZeroVector(V))
      return "the ray " + std::to_string(i) + " is zero";
    if (RemoveFractionVector(V) != V)
      return "the ray " + std::to_string(i) + " is not primitive";
  }
  if (RankMat(EXT) != n)
    return "the rays do not span R^n";
  if (SearchPositiveRelationSimple_Direct(EXT, os).eTestExist)
    return "the cone is not pointed";
  if (int(get_non_redundant_indices(EXT, os).size()) != m)
    return "the rays are not all extreme rays";
  if (int(GRP.n_act()) != m)
    return "the group acts on " + std::to_string(GRP.n_act()) +
           " points instead of the " + std::to_string(m) + " rays";
  FindTransformationSolver<T> solver(EXT);
  for (auto const &eGen : GRP.GeneratorsOfGroup()) {
    std::optional<MyMatrix<T>> opt = solver.solve_general(EXT, eGen);
    if (!opt)
      return "a generator is not induced by a linear map of the rays";
    MyMatrix<T> const &g = *opt;
    if (!IsIntegralMatrix(g) || T_abs(DeterminantMat(g)) != 1)
      return "a generator is not induced by a matrix of GL_n(Z)";
    if (g * eSymmMat * g.transpose() != eSymmMat)
      return "a generator does not preserve the matrix";
  }
  return {};
}

template <typename T, typename Tint, typename Tgroup> struct ConeInput {
  MyMatrix<T> eSymmMat;
  MyMatrix<Tint> EXT;
  Tgroup GRP;
};

/*
  The reading of the input of the cone programs: the matrix, the rays (made
  primitive) and the group acting on the rays, checked completely.
 */
template <typename T, typename Tint, typename Tgroup>
ConeInput<T, Tint, Tgroup> ReadConeInput(std::string const &FileMat,
                                         std::string const &FileEXT,
                                         std::string const &FileGRP,
                                         std::ostream &os) {
  MyMatrix<T> eSymmMat = ReadMatrixFile<T>(FileMat);
  MyMatrix<T> EXT_pre = ReadMatrixFile<T>(FileEXT);
  Tgroup GRP = ReadGroupFile<Tgroup>(FileGRP);
  MyMatrix<T> EXT = EXT_pre;
  for (int i = 0; i < EXT.rows(); i++) {
    MyVector<T> V = GetMatrixRow(EXT_pre, i);
    if (!IsZeroVector(V))
      AssignMatrixRow(EXT, i, RemoveFractionVector(V));
  }
  std::optional<std::string> opt =
      CheckConeSymmetryInput<T, Tint, Tgroup>(eSymmMat, EXT, GRP, os);
  if (opt) {
    std::cerr << "COPCONE: the input " << FileMat << " " << FileEXT << " "
              << FileGRP << " is not valid: " << *opt << "\n";
    throw TerminalException{1};
  }
  return {std::move(eSymmMat), UniversalMatrixConversion<Tint, T>(EXT),
          std::move(GRP)};
}

/*
  The (strict) copositivity of eSymmMat on the cone: it holds if and only if
  it holds on every piece, since the images of the pieces cover the cone and
  the matrix is invariant. Each piece is tested with its reductions and its
  tree (TestCopositivity with the piece as initial basis).
 */
template <typename T, typename Tint>
CopositivityTestResult<Tint>
TestCopositivityConePieces(MyMatrix<T> const &eSymmMat,
                           std::vector<ConePiece<Tint>> const &l_piece,
                           bool const &strict, std::ostream &os) {
  for (auto const &piece : l_piece) {
    CopositivityTestResult<Tint> res =
        strict ? TestStrictCopositivity<T, Tint>(eSymmMat, piece.basis, os)
               : TestCopositivity<T, Tint>(eSymmMat, piece.basis, os);
    if (!res.test)
      return res;
  }
  return {true, "all pieces of the cone", {}};
}

template <typename T, typename Tint, typename TintGroup>
struct ConeVectorOrbit {
  MyVector<Tint> vect;
  T norm;
  TintGroup orbit_size;
};

template <typename T, typename Tint, typename TintGroup>
struct ConeShortVectorOrbitsResult {
  // Whether the matrix is strictly copositive on the cone. Otherwise
  // violation holds a vector of the cone with A[x] <= 0, and the list of
  // orbits is empty.
  CopositivityTestResult<Tint> violation;
  size_t n_piece;
  std::vector<ConeVectorOrbit<T, Tint, TintGroup>> l_orbit;
};

/*
  The orbits of the non-zero integral vectors x of the cone with
  A[x] <= MaxNorm. The strict copositivity is checked first on all the
  pieces: it is what makes the enumeration in the pieces finite.
 */
template <typename T, typename Tint, typename Tgroup>
ConeShortVectorOrbitsResult<T, Tint, typename Tgroup::Tint>
ConeShortVectorOrbits(MyMatrix<T> const &eSymmMat, MyMatrix<Tint> const &EXT,
                      Tgroup const &GRP, T const &MaxNorm,
                      ConeDecompositionOptions const &opts, std::ostream &os) {
  using TintGroup = typename Tgroup::Tint;
  std::vector<ConePiece<Tint>> l_piece =
      SymmetricConeDecomposition<T, Tint, Tgroup>(EXT, GRP, opts, os);
  CopositivityTestResult<Tint> res_test =
      TestCopositivityConePieces(eSymmMat, l_piece, true, os);
  if (!res_test.test)
    return {res_test, l_piece.size(), {}};
  ConeVectorCanonicalForm<T, Tint, Tgroup> can_form(EXT, GRP);
  TintGroup grp_size = GRP.size();
  std::vector<ConeVectorOrbit<T, Tint, TintGroup>> l_orbit;
  std::map<std::vector<T>, size_t> map_key;
  for (auto const &piece : l_piece) {
    MyMatrix<T> basis_inv =
        Inverse(UniversalMatrixConversion<T, Tint>(piece.basis));
    CopositivityEnumResult<Tint> res_enum =
        EnumerateCopositiveShortVector<T, Tint>(eSymmMat, piece.basis, MaxNorm,
                                                os);
#ifdef SANITY_CHECK_COPOSITIVITY_CONE
    if (!res_enum.test) {
      std::cerr << "COPCONE: the enumeration failed on a strictly copositive "
                   "piece\n";
      throw TerminalException{1};
    }
#endif
    for (auto const &x : res_enum.TotalListVect) {
      if (IsZeroVector(x))
        continue;
      T norm = EvaluationQuadForm<T, Tint>(eSymmMat, x);
      bool is_interior = false;
      if (piece.unique_interior) {
        MyVector<T> lambda =
            basis_inv.transpose() * UniversalVectorConversion<T, Tint>(x);
        is_interior = true;
        for (int i = 0; i < lambda.size(); i++)
          if (lambda(i) <= 0)
            is_interior = false;
      }
      if (is_interior) {
        l_orbit.push_back({x, norm, grp_size});
        continue;
      }
      typename ConeVectorCanonicalForm<T, Tint, Tgroup>::Result res_can =
          can_form.get(x);
      if (map_key.count(res_can.key) == 1)
        continue;
      map_key[res_can.key] = l_orbit.size();
      l_orbit.push_back({x, norm, grp_size / res_can.stabilizer_size});
    }
  }
#ifdef DEBUG_COPOSITIVITY_CONE
  os << "COPCONE: |pieces|=" << l_piece.size() << " |orbits|=" << l_orbit.size()
     << " |boundary orbits|=" << map_key.size() << "\n";
#endif
#ifdef SANITY_CHECK_COPOSITIVITY_CONE_EXTENSIVE
  std::cerr << "COPCONE: SANITY_CHECK_COPOSITIVITY_CONE_EXTENSIVE, comparing "
               "with the enumeration over a triangulation without the group\n";
  {
    using Tidx = typename Tgroup::Telt::Tidx;
    // With the trivial group, the cone is triangulated directly.
    Tgroup GRP_triv(Tidx(EXT.rows()));
    std::vector<ConePiece<Tint>> l_piece_raw =
        SymmetricConeDecomposition<T, Tint, Tgroup>(EXT, GRP_triv, opts, os);
    std::map<std::vector<T>, TintGroup> map_raw;
    for (auto const &piece : l_piece_raw) {
      CopositivityEnumResult<Tint> res_enum =
          EnumerateCopositiveShortVector<T, Tint>(eSymmMat, piece.basis,
                                                  MaxNorm, os);
      for (auto const &x : res_enum.TotalListVect) {
        if (IsZeroVector(x))
          continue;
        typename ConeVectorCanonicalForm<T, Tint, Tgroup>::Result res_can =
            can_form.get(x);
        map_raw[res_can.key] = grp_size / res_can.stabilizer_size;
      }
    }
    std::map<std::vector<T>, TintGroup> map_sym;
    for (auto const &orbit : l_orbit) {
      typename ConeVectorCanonicalForm<T, Tint, Tgroup>::Result res_can =
          can_form.get(orbit.vect);
      if (map_sym.count(res_can.key) == 1) {
        std::cerr << "COPCONE: two orbit representatives are equivalent\n";
        throw TerminalException{1};
      }
      map_sym[res_can.key] = orbit.orbit_size;
    }
    if (map_raw != map_sym) {
      std::cerr << "COPCONE: the orbits differ, |raw|=" << map_raw.size()
                << " |sym|=" << map_sym.size() << "\n";
      throw TerminalException{1};
    }
  }
  std::cerr << "COPCONE: SANITY_CHECK_COPOSITIVITY_CONE_EXTENSIVE, done\n";
#endif
  return {res_test, l_piece.size(), std::move(l_orbit)};
}

template <typename T, typename Tint, typename TintGroup>
void WriteConeShortVectorOrbits(
    std::ostream &os_out, std::string const &OutFormat,
    ConeShortVectorOrbitsResult<T, Tint, TintGroup> const &res) {
  CopositivityTestResult<Tint> const &viol = res.violation;
  if (OutFormat == "classic") {
    if (!viol.test) {
      os_out << "The matrix is not strictly copositive on the cone\n";
      os_out << "Nature of violation=" << viol.strNature << "\n";
      os_out << "V=";
      WriteVectorNoDim(os_out, viol.eVectResult1);
      return;
    }
    os_out << "nbPiece=" << res.n_piece << " nbOrbit=" << res.l_orbit.size()
           << "\n";
    for (auto const &orbit : res.l_orbit) {
      os_out << "norm=" << orbit.norm << " orbitSize=" << orbit.orbit_size
             << " V=";
      WriteVectorNoDim(os_out, orbit.vect);
    }
    return;
  }
  if (OutFormat == "GAP") {
    os_out << "return rec(isStrictlyCopositive:=" << GAP_logical(viol.test);
    if (!viol.test) {
      os_out << ", nature:=\"" << viol.strNature << "\"";
      os_out << ", V:=" << StringVectorGAP(viol.eVectResult1) << ");\n";
      return;
    }
    os_out << ", nbPiece:=" << res.n_piece << ", ListOrbit:=[";
    bool is_first = true;
    for (auto const &orbit : res.l_orbit) {
      if (!is_first)
        os_out << ",\n";
      is_first = false;
      os_out << "rec(vect:=" << StringVectorGAP(orbit.vect)
             << ", norm:=" << orbit.norm
             << ", orbitSize:=" << orbit.orbit_size << ")";
    }
    os_out << "]);\n";
    return;
  }
  std::cerr << "COPCONE: WriteConeShortVectorOrbits: no matching entry for "
               "OutFormat="
            << OutFormat << ", the possibilities are classic and GAP\n";
  throw TerminalException{1};
}

// clang-format off
#endif  // SRC_COPOS_COPOSITIVITYCONE_H_
// clang-format on
