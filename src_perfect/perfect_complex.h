// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_PERFECT_PERFECT_COMPLEX_H_
#define SRC_PERFECT_PERFECT_COMPLEX_H_

// clang-format off>
#include "perfect_tspace.h"
#include "triples.h"
#include "SparseChainSolver.h"
#include "FiniteMatrixGroupTest.h"
#include "MatrixGroupNest.h"
#include "MatrixGroupSimplification.h"
#include "SignatureSymmetric.h"
#include "boost_serialization.h"
#include <boost/dynamic_bitset/serialization.hpp>
#include <Eigen/IterativeLinearSolvers>
#include <fstream>
#include <functional>
// clang-format on

#ifdef SANITY_CHECK
#define SANITY_CHECK_PERFECT_COMPLEX
#endif

#ifdef DEBUG
#define DEBUG_PERFECT_COMPLEX
#endif


/*
  Construction of the perfect form complex.
  We compute the faces of the oerfect domain
  and check for equivalence.

  There are two options.
  + Computes all the faces.
  + Computes only the well rounded faces.

  Basic algorithm:
  + From the perfect cone, build the facets.
  + Check the facets for equivalence.
  + After one level is computed, go to the
    next one.
  + We also need to have the stabilizers
    . To know which are orientable for the
      homology group.
    . To compute the lower faces.

  The main difficulty is the test of equivalence.
  There are two methods:
  + For the well rounded faces, computing
    could be done with the classic algorithm.
    It has some advantages, but it is not
    necessarily the fastest algorithm since
    computing equivalences requires a partition
    backtrack call. Other inconveniences:
    . It does not work with degenerate faces.
    . The quadratic form used for the computation
      is not necessarily well defined as we
      experienced when working on that issue
      in GAP.
  + For the other faces we can apply the
    algorithm of using the top dimensional
    faces.
    That algorithm has several advantages:
    . We can work with degenerate faces.
    . We can work with stabilizers having
      infinite size.
    . No backtracking algorithm is required
      for computing equivalence.
    . The inconvenience is that we would need
      to store all the triples.

  Therefore, we use the second algorithm

  - - - - - - - - - - - - -

  Computation of a partial contracting homotopy.

  The complex is acyclic: every cycle c (d c = 0, and for the vertices
  a sum of coefficients equal to 0) is a boundary. A contracting
  homotopy, in the classical sense, is a Z-linear map h defined on all
  the chains with d h + h d = 1 - eta epsilon. What we compute is a
  partial contracting homotopy: it is defined only on the cycles and
  returns one chain c' with d c' = c. It is not linear: the solution is
  chosen for each cycle (as small as we can), not cell by cell.
 */

//
// The top dimensional complex
//

template<typename T, typename Tint_impl, typename Tgroup_impl>
struct PerfectFormInfoForComplex {
  using Tint = Tint_impl;
  using Tgroup = Tgroup_impl;
  using Telt = typename Tgroup::Telt;
  using TintGroup = typename Tgroup::Tint;
  MyMatrix<T> gram;
  MyMatrix<Tint> EXT; // Not necessarily full-dimensional
  std::optional<PreImagerElementContainer<Tint, Telt, TintGroup>> opt_pre_imager;
  Tgroup GRP_ext; // Group acting on the shortest vectors
  std::vector<sing_adj<Tint>> l_sing_adj;
  // find_matrix(x) is a pure function of (this cone, x), but it is one of the
  // hottest operations of the complex enumeration: it is called once per
  // spanning-list candidate (and again inside canonicalize_triple), and the
  // spanning-list BFS revisits the same cone -- and thus the same group
  // elements -- for the many faces that touch it. Realising a permutation as an
  // integer matrix (FindTransformation, an integer linear solve) is expensive,
  // so we memoize it. The cache is transient state, not part of the value, so
  // it is neither serialized nor compared.
  mutable std::unordered_map<Telt, MyMatrix<Tint>> find_matrix_cache{};
  MyMatrix<Tint> find_matrix(Telt const& x, [[maybe_unused]] std::ostream& os) const {
    auto iter = find_matrix_cache.find(x);
    if (iter != find_matrix_cache.end()) {
      return iter->second;
    }
    auto compute=[&]() -> MyMatrix<Tint> {
      if (opt_pre_imager) {
        PreImagerElementContainer<Tint, Telt, TintGroup> const& pre_imager = *opt_pre_imager;
        std::optional<MyMatrix<Tint>> opt = pre_imager.get_preimage(x);
        return unfold_opt(opt, "The element elt should belong to the group");
      }
      return FindTransformation(EXT, EXT, x);
    };
    MyMatrix<Tint> M = compute();
#ifdef SANITY_CHECK_PERFECT_COMPLEX
    Telt x_img = get_elt_from_matrix<Tint,Telt>(M, EXT, os);
    if (x_img != x) {
      std::cerr << "PERFCOMP: Inconsistency in the pre_image computation\n";
      throw TerminalException{1};
    }
#endif
    find_matrix_cache.emplace(x, M);
    return M;
  }
  // Orbit of an adjacency facet under GRP_ext, keyed by the facet. This is the
  // expensive part of FindContainingOrbit and depends only on (this cone,
  // facet); the spanning-list BFS calls it once per (triple, adjacency), so the
  // same (cone, facet) orbit is recomputed for every one of the many faces that
  // touch this cone. Memoizing collapses that to one computation per facet.
  mutable std::unordered_map<Face, std::vector<std::pair<Face, Telt>>> orbit_cache{};
  std::vector<std::pair<Face, Telt>> const& orbit_representatives(Face const& set1) const {
    auto iter = orbit_cache.find(set1);
    if (iter != orbit_cache.end()) {
      return iter->second;
    }
    std::vector<std::pair<Face, Telt>> res = OrbitFacesRepresentatives(GRP_ext, set1);
    auto ret = orbit_cache.emplace(set1, std::move(res));
    return ret.first->second;
  }
  // l_sing_adj holds one facet per orbit under GRP_ext. The full list of
  // facets with the adjacent cones is obtained by applying the group: if
  // EXT_j eMat is the neighbor across the facet f and g maps f to f' then
  // EXT_j eMat g is the neighbor across f'. It is memoized since it is
  // needed by every walk through the complex.
  mutable std::optional<std::vector<sing_adj<Tint>>> full_adj_cache{};
  std::vector<sing_adj<Tint>> const& full_adjacencies(std::ostream& os) const {
    if (full_adj_cache) {
      return *full_adj_cache;
    }
    std::vector<sing_adj<Tint>> l_full;
    for (auto & adj: l_sing_adj) {
      std::vector<std::pair<Face, Telt>> const& l_orbit = orbit_representatives(adj.f_ext);
      for (auto & pair: l_orbit) {
        MyMatrix<Tint> eMat = adj.eMat * find_matrix(pair.second, os);
        sing_adj<Tint> adj_full{adj.jCone, pair.first, std::move(eMat)};
        l_full.emplace_back(std::move(adj_full));
      }
    }
    full_adj_cache = std::move(l_full);
    return *full_adj_cache;
  }
};

namespace boost::serialization {
template <class Archive, typename T, typename Tint, typename Tgroup>
inline void save(Archive &ar, PerfectFormInfoForComplex<T, Tint, Tgroup> const &val,
                 [[maybe_unused]] const unsigned int version) {
  bool has_pre_imager = val.opt_pre_imager.has_value();
  ar &make_nvp("gram", val.gram);
  ar &make_nvp("EXT", val.EXT);
  ar &make_nvp("GRP_ext", val.GRP_ext);
  ar &make_nvp("l_sing_adj", val.l_sing_adj);
  ar &make_nvp("has_pre_imager", has_pre_imager);
  if (has_pre_imager) {
    std::vector<MyMatrix<Tint>> l_matr =
        val.opt_pre_imager->get_list_matr_gens();
    ar &make_nvp("l_matr", l_matr);
  }
}

template <class Archive, typename T, typename Tint, typename Tgroup>
inline void load(Archive &ar, PerfectFormInfoForComplex<T, Tint, Tgroup> &val,
                 [[maybe_unused]] const unsigned int version) {
  bool has_pre_imager = false;
  ar &make_nvp("gram", val.gram);
  ar &make_nvp("EXT", val.EXT);
  ar &make_nvp("GRP_ext", val.GRP_ext);
  ar &make_nvp("l_sing_adj", val.l_sing_adj);
  ar &make_nvp("has_pre_imager", has_pre_imager);
  if (has_pre_imager) {
    std::vector<MyMatrix<Tint>> l_matr;
    ar &make_nvp("l_matr", l_matr);
    if (l_matr.empty()) {
      std::cerr << "PERFCOMP: Missing l_matr for preimage reconstruction\n";
      throw TerminalException{1};
    }
    using Telt = typename Tgroup::Telt;
    using TintGroup = typename Tgroup::Tint;
    std::vector<Telt> l_perm =
        get_list_elt_from_list_matrices<Tint, Telt>(l_matr, val.EXT, std::cerr);
    MyMatrix<Tint> id = IdentityMat<Tint>(val.EXT.cols());
    val.opt_pre_imager = PreImagerElementContainer<Tint, Telt, TintGroup>(
        l_matr, l_perm, id);
  } else {
    val.opt_pre_imager = {};
  }
}

template <class Archive, typename T, typename Tint, typename Tgroup>
inline void serialize(Archive &ar, PerfectFormInfoForComplex<T, Tint, Tgroup> &val,
                      const unsigned int version) {
  split_free(ar, val, version);
}
}  // namespace boost::serialization

struct PerfectComplexOptions {
  bool only_well_rounded;
  bool compute_boundary;
  bool compute_partial_contracting_homotopy;
  // If false, only the perfect forms (level 0) are computed.
  bool compute_complex;
};

inline bool PerfectComplexOptionsEqual(PerfectComplexOptions const &a,
                                       PerfectComplexOptions const &b) {
  if (a.only_well_rounded != b.only_well_rounded)
    return false;
  if (a.compute_boundary != b.compute_boundary)
    return false;
  if (a.compute_partial_contracting_homotopy != b.compute_partial_contracting_homotopy)
    return false;
  if (a.compute_complex != b.compute_complex)
    return false;
  return true;
}

namespace boost::serialization {
template <class Archive>
inline void serialize(Archive &ar, PerfectComplexOptions &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("only_well_rounded", val.only_well_rounded);
  ar &make_nvp("compute_boundary", val.compute_boundary);
  ar &make_nvp("compute_partial_contracting_homotopy", val.compute_partial_contracting_homotopy);
  ar &make_nvp("compute_complex", val.compute_complex);
}
}  // namespace boost::serialization


template<typename T, typename Tint, typename Tgroup>
struct PerfectComplexTopDimInfo {
  std::vector<PerfectFormInfoForComplex<T,Tint,Tgroup>> l_perfect;
  LinSpaceMatrix<T> LinSpa;
  PerfectComplexOptions pco;
};

namespace boost::serialization {
template <class Archive, typename T, typename Tint, typename Tgroup>
inline void serialize(Archive &ar, PerfectComplexTopDimInfo<T, Tint, Tgroup> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("l_perfect", val.l_perfect);
  ar &make_nvp("LinSpa", val.LinSpa);
  ar &make_nvp("pco", val.pco);
}
}  // namespace boost::serialization



template<typename T, typename Tint, typename Tgroup>
PerfectComplexTopDimInfo<T,Tint,Tgroup> generate_perfect_complex_top_dim_info(std::vector<DatabaseEntry_Serial<PerfectTspace_Obj<T,Tint,Tgroup>,PerfectTspace_AdjO<Tint>>> const& l_tot, LinSpaceMatrix<T> const& LinSpa, PerfectComplexOptions const& pco, std::ostream& os) {
  using Telt = typename Tgroup::Telt;
  using TintGroup = typename Tgroup::Tint;
  std::vector<PerfectFormInfoForComplex<T,Tint,Tgroup>> l_perfect;
  for (auto & ePerf: l_tot) {
    std::vector<sing_adj<Tint>> l_sing_adj;
    for (auto & eAdj: ePerf.ListAdj) {
      size_t jCone = eAdj.iOrb;
      Face f_ext = eAdj.x.eInc;
      // This inverse is because the eBigMat is acting on perfect forms
      // but for the complex, we work on vector configurations.
      MyMatrix<Tint> eMat = Inverse(eAdj.x.eBigMat);
      sing_adj<Tint> adj{jCone, f_ext, eMat};
      l_sing_adj.emplace_back(std::move(adj));
    }
    MyMatrix<Tint> EXT = conversion_and_duplication<Tint, Tint>(ePerf.x.tsp.rec_shv.SHV);
    // In some cases, EXT is not full dimensional. We need an alternate strategy for that.
    std::optional<PreImagerElementContainer<Tint, Telt, TintGroup>> opt_pre_imager;
    if (RankMat(EXT) < EXT.cols()) {
      std::vector<MyMatrix<Tint>> const& l_matr = ePerf.x.GRP_matr;
      std::vector<Telt> l_perm = get_list_elt_from_list_matrices<Tint,Telt>(l_matr, EXT, os);
      MyMatrix<Tint> id = IdentityMat<Tint>(EXT.cols());
      opt_pre_imager = PreImagerElementContainer<Tint, Telt, TintGroup>(l_matr, l_perm, id);
    }
    Tgroup const& GRP_ext = ePerf.x.GRP;
    PerfectFormInfoForComplex<T,Tint,Tgroup> perfect{ePerf.x.Gram, std::move(EXT), opt_pre_imager, GRP_ext, std::move(l_sing_adj)};
    l_perfect.emplace_back(std::move(perfect));
  }
  return {std::move(l_perfect), LinSpa, pco};
}

struct OrientationInfo {
  int sign;
  std::vector<int> ListRowSelect;
  std::vector<int> ListColSelect;
};

namespace boost::serialization {
template <class Archive>
inline void serialize(Archive &ar, OrientationInfo &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("sign", val.sign);
  ar &make_nvp("ListRowSelect", val.ListRowSelect);
  ar &make_nvp("ListColSelect", val.ListColSelect);
}
}  // namespace boost::serialization


//
// The intermediate dimensional faces.
// This is the orientation coming from the 
//

/*
  An interior point of a cell, in the coordinates selected by or_info: the
  sum of the q(v) of the rows of EXT that or_info selects.
 */
template<typename T, typename Tint>
MyVector<T> get_cell_interior_point(MyMatrix<Tint> const& EXT, OrientationInfo const& or_info,
                                    std::vector<MyMatrix<T>> const& ListMat) {
  int n_row = or_info.ListRowSelect.size();
  int n_col = or_info.ListColSelect.size();
  MyVector<T> interior_pt = ZeroVector<T>(n_col);
  for (int i_row=0; i_row<n_row; i_row++) {
    int j_row = or_info.ListRowSelect[i_row];
    MyVector<Tint> V = GetMatrixRow(EXT, j_row);
    for (int i_col=0; i_col<n_col; i_col++) {
      int i_mat = or_info.ListColSelect[i_col];
      T scal = EvaluationQuadForm<T,Tint>(ListMat[i_mat], V);
      interior_pt(i_col) += scal;
    }
  }
  return interior_pt;
}

template<typename T, typename Tint, typename Tgroup>
struct FacePerfectComplex {
  std::vector<triple<Tint>> l_triple; // The containing triples.
  std::vector<MyMatrix<Tint>> l_gens; // generating set of the stabilizer
  MyMatrix<Tint> EXT; // The list of vectors of the perfect form.
  Tgroup GRP_ext; // Group acting on the vectors (NOT on the rays of the cone)
  bool is_well_rounded;
  OrientationInfo or_info; // The info for determining the orientation.
  bool is_orientable; // Whether the cell was orientable.
  MyVector<T> get_interior_point(std::vector<MyMatrix<T>> const& ListMat) const {
    return get_cell_interior_point(EXT, or_info, ListMat);
  }
};

namespace boost::serialization {
template <class Archive, typename T, typename Tint, typename Tgroup>
inline void serialize(Archive &ar, FacePerfectComplex<T, Tint, Tgroup> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("l_triple", val.l_triple);
  ar &make_nvp("l_gens", val.l_gens);
  ar &make_nvp("EXT", val.EXT);
  ar &make_nvp("GRP_ext", val.GRP_ext);
  ar &make_nvp("is_well_rounded", val.is_well_rounded);
  ar &make_nvp("or_info", val.or_info);
  ar &make_nvp("is_orientable", val.is_orientable);
}
}  // namespace boost::serialization



template<typename T, typename Tint, typename Tgroup>
struct FacesPerfectComplex {
  std::vector<FacePerfectComplex<T,Tint,Tgroup>> l_faces;
};

namespace boost::serialization {
template <class Archive, typename T, typename Tint, typename Tgroup>
inline void serialize(Archive &ar, FacesPerfectComplex<T, Tint, Tgroup> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("l_faces", val.l_faces);
}
}  // namespace boost::serialization



template<typename T, typename Tint>
OrientationInfo get_orientation_info(MyMatrix<Tint> const& EXT, std::vector<MyMatrix<T>> const& ListMat) {
  int n_row = EXT.rows();
  int n_mat = ListMat.size();
  MyMatrix<T> MatScal(n_row, n_mat);
  for (int i_row=0; i_row<n_row; i_row++) {
    MyVector<Tint> V = GetMatrixRow(EXT, i_row);
    for (int i_mat=0; i_mat<n_mat; i_mat++) {
      T scal = EvaluationQuadForm<T,Tint>(ListMat[i_mat], V);
      MatScal(i_row, i_mat) = scal;
    }
  }
  SelectionRowCol<T> eSelect = TMat_SelectRowCol(MatScal);
  int dim = eSelect.ListRowSelect.size();
  MyMatrix<T> M(dim, dim);
  for (int i=0; i<dim; i++) {
    for (int j=0; j<dim; j++) {
      int i2 = eSelect.ListRowSelect[i];
      int j2 = eSelect.ListColSelect[j];
      M(i, j) = MatScal(i2, j2);
    }
  }
  T det = DeterminantMat(M);
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  if (det == 0) {
    std::cerr << "PERFCOMP: determinant is 0, big error A\n";
    throw TerminalException{1};
  }
#endif
  int sign = 1;
  if (det < 0) {
    sign = -1;
  }
  return {sign, std::move(eSelect.ListRowSelect), std::move(eSelect.ListColSelect)};
}





template<typename T, typename Tint>
int get_face_orientation(MyMatrix<Tint> const& EXT, std::vector<MyMatrix<T>> const& ListMat,
                         OrientationInfo const& or_info, MyMatrix<Tint> const& t) {
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  int n_row = EXT.rows();
  std::unordered_set<MyVector<Tint>> set;
  for (int i_row=0; i_row<n_row; i_row++) {
    MyVector<Tint> V = GetMatrixRow(EXT, i_row);
    set.insert(V);
  }
  for (int i_row=0; i_row<n_row; i_row++) {
    MyVector<Tint> V = GetMatrixRow(EXT, i_row);
    MyVector<Tint> Vimg = t.transpose() * V;
    if (!set.contains(Vimg)) {
      std::cerr << "PERFCOMP: Vimg should belong to V\n";
      throw TerminalException{1};
    }
  }
#endif
  int dim = or_info.ListRowSelect.size();
  MyMatrix<T> M(dim, dim);
  for (int i=0; i<dim; i++) {
    int i_row = or_info.ListRowSelect[i];
    MyVector<Tint> V = GetMatrixRow(EXT, i_row);
    MyVector<Tint> Vimg = t.transpose() * V;
    for (int j=0; j<dim; j++) {
      int i_mat = or_info.ListColSelect[j];
      T scal = EvaluationQuadForm<T,Tint>(ListMat[i_mat], Vimg);
      M(i, j) = scal;
    }
  }
  T det = DeterminantMat(M);
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  if (det == 0) {
    std::cerr << "PERFCOMP: determinant is 0, big error B\n";
    throw TerminalException{1};
  }
#endif
  if (det > 0) {
    return or_info.sign;
  } else {
    return -or_info.sign;
  }
}

template<typename T, typename Tint>
bool is_face_orientable(MyMatrix<Tint> const& EXT, std::vector<MyMatrix<T>> const& ListMat,
                        OrientationInfo const& or_info, std::vector<MyMatrix<Tint>> const& l_t) {
  for (auto & t: l_t) {
    int sign = get_face_orientation(EXT, ListMat, or_info, t);
    if (sign == -1) {
      return false;
    }
  }
  return true;
}

/*
  The sign of a facet in the boundary of a cell. The facet is the image
  EXT_low M (the rows v M) of a cell of the lower level with vectors EXT_low
  and orientation or_info_low, and interior_pt is an interior point of the
  cell (get_interior_point). The sign compares the orientation of the basis
  made of the oriented basis of the facet followed by interior_pt with the
  orientation or_info_up of the cell.
 */
template<typename T, typename Tint>
int get_boundary_sign(std::vector<MyMatrix<T>> const& ListMat, MyVector<T> const& interior_pt,
                      OrientationInfo const& or_info_up, MyMatrix<Tint> const& EXT_low,
                      OrientationInfo const& or_info_low, MyMatrix<Tint> const& M) {
  int dim = or_info_up.ListRowSelect.size();
  MyMatrix<T> Mat(dim, dim);
  for (int i=0; i<dim; i++) {
    Mat(dim-1, i) = interior_pt(i);
  }
  for (int u=0; u<dim-1; u++) {
    int i_row = or_info_low.ListRowSelect[u];
    MyVector<Tint> V = GetMatrixRow(EXT_low, i_row);
    MyVector<Tint> Vimg = M.transpose() * V;
    for (int i_col=0; i_col<dim; i_col++) {
      int i_mat = or_info_up.ListColSelect[i_col];
      T scal = EvaluationQuadForm<T,Tint>(ListMat[i_mat], Vimg);
      Mat(u, i_col) = scal;
    }
  }
  T det = DeterminantMat(Mat);
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  if (det == 0) {
    std::cerr << "PERFCOMP: determinant is 0, big error C\n";
    throw TerminalException{1};
  }
#endif
  int sign = or_info_up.sign;
  if (det > 0) {
    return sign;
  } else {
    return -sign;
  }
}


template<typename T, typename Tint, typename Tgroup>
FacesPerfectComplex<T,Tint,Tgroup> get_first_step_perfect_complex_enumeration(PerfectComplexTopDimInfo<T,Tint,Tgroup> const& pctdi, std::ostream & os) {
  using Telt = typename Tgroup::Telt;
  std::vector<FacePerfectComplex<T,Tint,Tgroup>> l_faces;
  int n = pctdi.LinSpa.n;
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: get_first_step_perfect_complex_enumeration n=" << n << "\n";
#endif
  auto get_l_triple=[&](size_t i_domain) -> std::vector<triple<Tint>> {
    int n_ext = pctdi.l_perfect[i_domain].EXT.rows();
    Face f_ext(n_ext);
    for (int i_ext=0; i_ext<n_ext; i_ext++) {
      f_ext[i_ext] = 1;
    }
    MyMatrix<Tint> eMat = IdentityMat<Tint>(n);
    triple<Tint> t{i_domain, f_ext, eMat};
    return {t};
  };
  auto get_l_gens=[&](size_t i_domain) -> std::vector<MyMatrix<Tint>> {
    std::vector<MyMatrix<Tint>> l_gens;
    PerfectFormInfoForComplex<T,Tint,Tgroup> const& top = pctdi.l_perfect[i_domain];
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: |top.GRP_ext|=" << top.GRP_ext.size() << "\n";
#endif
    std::vector<Telt> l_elt = top.GRP_ext.SmallGeneratingSet();
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: |l_elt|=" << l_elt.size() << "\n";
#endif
    for (auto & ePermGen: l_elt) {
      MyMatrix<Tint> eMatrGen = top.find_matrix(ePermGen, os);
      l_gens.push_back(eMatrGen);
    }
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: Returning l_gens\n";
#endif
    return l_gens;
  };
  auto get_or_info=[&](size_t i_domain) -> OrientationInfo {
    MyMatrix<Tint> const& EXT = pctdi.l_perfect[i_domain].EXT;
    std::vector<MyMatrix<T>> const& ListMat = pctdi.LinSpa.ListMat;
    return get_orientation_info(EXT, ListMat);
  };
  auto get_is_orientable=[&](size_t i_domain, std::vector<MyMatrix<Tint>> const& l_gens, OrientationInfo const& or_info) -> bool {
    MyMatrix<Tint> const& EXT = pctdi.l_perfect[i_domain].EXT;
    std::vector<MyMatrix<T>> const& ListMat = pctdi.LinSpa.ListMat;
    return is_face_orientable(EXT, ListMat, or_info, l_gens);
  };
  size_t n_domain = pctdi.l_perfect.size();
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: get_first_step n_domain=" << n_domain << "\n";
#endif
  for (size_t i_domain=0; i_domain<n_domain; i_domain++) {
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: get_first_step i_domain=" << i_domain << " / " << n_domain << "\n";
#endif
    std::vector<triple<Tint>> l_triple = get_l_triple(i_domain);
    std::vector<MyMatrix<Tint>> l_gens = get_l_gens(i_domain);
    MyMatrix<Tint> const& EXT = pctdi.l_perfect[i_domain].EXT;
    Tgroup const& GRP_ext = pctdi.l_perfect[i_domain].GRP_ext;
    bool is_well_rounded = true; // Yes, the top dimensional cells are well rounded.
    OrientationInfo or_info = get_or_info(i_domain);
    bool is_orientable = get_is_orientable(i_domain, l_gens, or_info);
    FacePerfectComplex<T,Tint,Tgroup> face{l_triple, l_gens, EXT, GRP_ext, is_well_rounded, or_info, is_orientable};
    l_faces.push_back(face);
  }
  FacesPerfectComplex<T,Tint,Tgroup> pfc{l_faces};
  return pfc;
}

template<typename Tint>
struct BoundEntry {
  int iOrb;
  int sign;
  MyMatrix<Tint> M;
};

namespace boost::serialization {
template <class Archive, typename Tint>
inline void serialize(Archive &ar, BoundEntry<Tint> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("iOrb", val.iOrb);
  ar &make_nvp("sign", val.sign);
  ar &make_nvp("M", val.M);
}
}  // namespace boost::serialization

/*
  The facets of a cell in the orbit of one facet under the stabilizer of
  the cell, as boundary entries: the facet incd_sma, the image EXT_low M of
  the cell iOrb of the lower level, with the sign sign. The generators of
  the stabilizer are given by their matrices l_gens (acting by v -> v g),
  their action l_gens_perm on the facets of the cell, and their orientation
  signs l_gens_sign. The entries are in the order in which the orbit is
  generated, starting with the given facet.
 */
template<typename Tint, typename Telt>
std::pair<std::vector<Face>, std::vector<BoundEntry<Tint>>>
get_boundary_orbit(int const& iOrb, Face const& incd_sma, int const& sign, MyMatrix<Tint> const& M,
                   std::vector<MyMatrix<Tint>> const& l_gens, std::vector<Telt> const& l_gens_perm,
                   std::vector<int> const& l_gens_sign) {
  std::unordered_set<Face> set_faces_gen;
  std::vector<Face> l_faces_gen;
  std::vector<BoundEntry<Tint>> l_bound;
  auto insert_entry=[&](Face const& new_incd_sma, int const& new_sign, MyMatrix<Tint> const& new_mat) -> void {
    if (set_faces_gen.insert(new_incd_sma).second) {
      l_faces_gen.push_back(new_incd_sma);
      BoundEntry<Tint> be{iOrb, new_sign, new_mat};
      l_bound.push_back(be);
    }
  };
  insert_entry(incd_sma, sign, M);
  size_t n_gen = l_gens.size();
  size_t start = 0;
  while(true) {
    size_t len = l_faces_gen.size();
    for (size_t u=start; u<len; u++) {
      for (size_t i_gen=0; i_gen<n_gen; i_gen++) {
        Face new_incd_sma = OnFace(l_faces_gen[u], l_gens_perm[i_gen]);
        int new_sign = l_bound[u].sign * l_gens_sign[i_gen];
        MyMatrix<Tint> new_mat = l_bound[u].M * l_gens[i_gen];
        insert_entry(new_incd_sma, new_sign, new_mat);
      }
    }
    start = len;
    if (start == l_faces_gen.size()) {
      break;
    }
  }
  return {std::move(l_faces_gen), std::move(l_bound)};
}


template<typename Tint>
struct ListBoundEntry {
  std::vector<BoundEntry<Tint>> l_bound;
};

namespace boost::serialization {
template <class Archive, typename Tint>
inline void serialize(Archive &ar, ListBoundEntry<Tint> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("l_bound", val.l_bound);
}
}  // namespace boost::serialization


template<typename Tint>
struct FullBoundary {
  std::vector<ListBoundEntry<Tint>> ll_bound;
};

namespace boost::serialization {
template <class Archive, typename Tint>
inline void serialize(Archive &ar, FullBoundary<Tint> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("ll_bound", val.ll_bound);
}
}  // namespace boost::serialization



template<typename T, typename Tint, typename Tgroup>
struct ResultStepEnumeration {
  FacesPerfectComplex<T,Tint,Tgroup> level;
  std::optional<FullBoundary<Tint>> boundary;
};

template<typename Tint, typename Telt>
struct ElementMapper {
private:
  MyMatrix<Tint> EXT;
  ContainerMatrix<Tint> cont;
public:
  ElementMapper(MyMatrix<Tint> const& _EXT) : EXT(_EXT), cont(EXT) {
  }
  Telt map_elt(MyMatrix<Tint> const& M) const {
    using Tidx = typename Telt::Tidx;
    int n_ext = EXT.rows();
    std::vector<Tidx> v(n_ext);
    for (int u=0; u<n_ext; u++) {
      MyVector<Tint> V1 = GetMatrixRow(EXT, u);
      MyVector<Tint> V2 = M.transpose() * V1;
      std::optional<size_t> opt = cont.GetIdx_v(V2);
      size_t pos = unfold_opt(opt, "PERFCOMPL: Failed to find the index");
      v[u] = pos;
    }
    Telt elt(v);
    return elt;
  }
};


/*
  Tjhis is an entry of the chain complex.
  * iOrb is the entry into the list of orbits of the specified dimension
  * M is the mapping matrix.
  * value is the coefficient.

  So, what we will have for a chain is some expression of the form
  sum_i value_i F_{iOrb(i)} M_i
  For the corresponding vector std::vector<PerfectFaceEntry>
  iOrb_i is the i-th entry into the list of orbit
  value_i is the i-th coefficient
  M_i is the i-th mapping matrix in the vector.
  ----
  We can have
  5 F_1 M_1 + 34 F_1 M_2
  one-edge + another edge

  ----
  If an entry has a coefficient 0, then we drop it from the vector.
  Also: If we have have two cells occurring but with different
  coefficient, we write their sum.
  5 F_1 M + 4 F_1 M = 9 F_1 M.

 */
template<typename T, typename Tint>
struct PerfectFaceEntry {
  int iOrb;
  T value;
  MyMatrix<Tint> M;
};

namespace boost::serialization {
template <class Archive, typename T, typename Tint>
inline void serialize(Archive &ar, PerfectFaceEntry<T, Tint> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("iOrb", val.iOrb);
  ar &make_nvp("value", val.value);
  ar &make_nvp("M", val.M);
}
}  // namespace boost::serialization

template<typename T, typename Tint>
PerfectFaceEntry<T,Tint> ReadPerfectFaceEntry(std::istream& is) {
  int iOrb;
  T value;
  is >> iOrb;
  is >> value;
  MyMatrix<Tint> M = ReadMatrix<Tint>(is);
  return {iOrb, value, std::move(M)};
}

template<typename T, typename Tint>
std::vector<PerfectFaceEntry<T,Tint>> ReadListPerfectFaceEntry(std::istream& is) {
  int len_chain;
  is >> len_chain;
  std::vector<PerfectFaceEntry<T, Tint>> chain;
  for (int i_ent=0; i_ent<len_chain; i_ent++) {
    PerfectFaceEntry<T, Tint> pfe = ReadPerfectFaceEntry<T,Tint>(is);
    chain.push_back(pfe);
  }
  return chain;
}

template<typename T, typename Tint>
void WritePerfectFaceEntryGAP(std::ostream& os_out, PerfectFaceEntry<T,Tint> const& r) {
  int iOrb = r.iOrb + 1;
  os_out << "rec(iOrb:=" << iOrb << ", value:=" << r.value << ", M:=";
  WriteMatrixGAP(os_out, r.M);
  os_out << ")";
}

template<typename T, typename Tint>
void WriteListPerfectFaceEntryGAP(std::ostream& os_out, std::vector<PerfectFaceEntry<T,Tint>> const& chain) {
  os_out << "[";
  size_t len_chain = chain.size();
  for (size_t u=0; u<len_chain; u++) {
    if (u>0) {
      os_out << ",\n";
    }
    WritePerfectFaceEntryGAP(os_out, chain[u]);
  }
  os_out << "]";
}


template<typename T, typename Tint, typename Tgroup>
ResultStepEnumeration<T,Tint,Tgroup> compute_next_level(PerfectComplexTopDimInfo<T,Tint,Tgroup> const& pctdi, FacesPerfectComplex<T,Tint,Tgroup> const& level, std::ostream & os) {
  using Telt = typename Tgroup::Telt;
  int n = pctdi.LinSpa.n;
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: compute_next_level, start, n=" << n << "\n";
  int i_level = 0;
  if (!level.l_faces.empty()) {
    int dim_spa = pctdi.LinSpa.ListMat.size();
    int dim_ext = level.l_faces[0].or_info.ListRowSelect.size();
    i_level = dim_spa - dim_ext;
  }
#endif
  std::vector<FacePerfectComplex<T,Tint,Tgroup>> l_faces;
  std::vector<ListBoundEntry<Tint>> ll_bound;
  // Index of every (iCone, f_ext) pair appearing in any already inserted
  // face's spanning list of triples, mapping to the index of the face it
  // belongs to and a representative triple matrix for that (iCone, f_ext).
  // This turns find_matching_entry from an O(|l_faces| * avg |l_triple|)
  // scan (redone for every facet processed) into an O(1) average lookup.
  // By construction the spanning lists of distinct faces are disjoint
  // (each face is one equivalence class), so first-inserted-wins via
  // try_emplace faithfully matches the original first-match scan order.
  std::unordered_map<size_t, std::unordered_map<Face, std::pair<int, MyMatrix<Tint>>>> map_triple_index;
  auto index_face_triples=[&](int i_domain, std::vector<triple<Tint>> const& l_triple) -> void {
    for (auto const& tri : l_triple) {
      map_triple_index[tri.iCone].try_emplace(tri.f_ext, i_domain, tri.eMat);
    }
  };
  auto find_matching_entry=[&](triple<Tint> const& t) -> std::optional<std::pair<int,MyMatrix<Tint>>> {
    auto iter1 = map_triple_index.find(t.iCone);
    if (iter1 == map_triple_index.end()) {
      return {};
    }
    auto iter2 = iter1->second.find(t.f_ext);
    if (iter2 == iter1->second.end()) {
      return {};
    }
    int i_domain = iter2->second.first;
    MyMatrix<Tint> const& eMat1 = iter2->second.second;
    MyMatrix<Tint> M = Inverse(eMat1) * t.eMat;
    std::pair<int,MyMatrix<Tint>> p{i_domain, M};
    return p;
  };
  using Tfull_triple = std::pair<std::vector<triple<Tint>>, std::vector<MyMatrix<Tint>>>;
  auto need_opt_t=[&]([[maybe_unused]] PerfectBoundednessProperty const& pbp, [[maybe_unused]] triple<Tint> const& t) -> bool {
#ifdef SANITY_CHECK_PERFECT_COMPLEX_EXTENSIVE
    std::cerr << "PERFCOMP: Returning true because we want to compute whether the group is finite\n";
    Tfull_triple pair = get_spanning_list_triple(pctdi.l_perfect, t, os);
    std::vector<MyMatrix<Tint>> l_matr = pair.second;
    std::string Prefix = "FinitenessMatrixGroupTest_" + std::to_string(l_matr.size()) + "_n" + std::to_string(n) + "_";
    std::string FileOut = FILE_FindAvailableFileFromPrefix(Prefix);
    bool write_test_case = false;
    if (write_test_case) {
      bool is_finite = test_finiteness_group<T,Tint>(l_matr, os);
      std::ofstream os_out(FileOut);
      os_out << "return rec(GRPmatr:=";
      WriteListMatrixGAP(os_out, l_matr);
      os_out << ", is_finite:=" << GAP_logical(is_finite) << ");\n";
    } else {
      WriteListMatrixFile(FileOut, l_matr);
    }
    return true;
#else
    if (pbp.bounded_self_dual) {
      return false;
    }
    if (pbp.bounded_spanning) {
      return false;
    }
    return true;
#endif
  };
  auto f_is_well_rounded=[&](triple<Tint> const& t, std::optional<Tfull_triple> & opt_t, PerfectBoundednessProperty & pbp) -> bool {
    if (need_opt_t(pbp, t)) {
      Tfull_triple pair = get_spanning_list_triple(pctdi.l_perfect, t, os);
      bool is_finite = test_finiteness_group<T,Tint>(pair.second, os);
      pbp.bounded_finite_stabilizer = is_finite;
      opt_t = pair;
    }
    // That check is really cheap. Do it all the time.
    check_pbp(pbp);
    return get_result(pbp);
  };
  auto is_insertable=[&](bool is_well_rounded) -> bool {
    if (pctdi.pco.only_well_rounded) {
      return is_well_rounded;
    }
    return true;
  };
  auto get_initial_triple=[&](FacePerfectComplex<T,Tint,Tgroup> const& face, Face const& eIncd) -> triple<Tint> {
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: get_initial_triple, step 1 |face.l_triple|=" << face.l_triple.size() << "\n";
#endif
    triple<Tint> const& t_big = face.l_triple[0];
    size_t iCone = t_big.iCone;
    int n_ext = pctdi.l_perfect[iCone].EXT.rows();
    Face f(n_ext);
    size_t index = 0;
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: get_initial_triple, step 6\n";
    os << "PERFCOMP: get_initial_triple, |t_big.f_ext|=" << t_big.f_ext.size() << " / " << t_big.f_ext.count() << "\n";
    os << "PERFCOMP: get_initial_triple, |eIncd|=" << eIncd.size() << " / " << eIncd.count() << "\n";
#endif
    for (int i=0; i<n_ext; i++) {
      if (t_big.f_ext[i] == 1) {
        if (eIncd[index] == 1) {
          f[i] = 1;
        }
        index += 1;
      }
    }
    triple<Tint> t{iCone, f, t_big.eMat};
    triple<Tint> t_can = canonicalize_triple(pctdi.l_perfect, t, os);
    return t_can;
  };
  auto f_insert=[&](triple<Tint> const& t, std::optional<Tfull_triple> & opt_t, bool const& is_well_rounded) -> std::pair<int, MyMatrix<Tint>> {
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: f_insert, step 1\n";
#endif
    std::optional<std::pair<int,MyMatrix<Tint>>> opt = find_matching_entry(t);
    if (opt) {
      return *opt;
    }
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: f_insert, step 3\n";
#endif
    if (!opt_t) {
      opt_t = get_spanning_list_triple(pctdi.l_perfect, t, os);
    }
    Tfull_triple const& pair = *opt_t;
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: f_insert, step 4\n";
#endif
    int iCone = t.iCone;
    int n_ext = t.f_ext.count();
    int n_ext_big = pctdi.l_perfect[iCone].EXT.rows();
    MyMatrix<Tint> EXT(n_ext, n);
    int pos = 0;
    for (int i_big=0; i_big<n_ext_big; i_big++) {
      if (t.f_ext[i_big] == 1) {
        MyVector<Tint> V1 = GetMatrixRow(pctdi.l_perfect[iCone].EXT, i_big);
        MyVector<Tint> V2 = t.eMat.transpose() * V1;
        AssignMatrixRow(EXT, pos, V2);
        pos += 1;
      }
    }
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: f_insert, step 5\n";
#endif
    ElementMapper<Tint,Telt> elt_mapper(EXT);
    std::vector<Telt> l_gens;
    for (auto & eMatrGen: pair.second) {
      Telt elt = elt_mapper.map_elt(eMatrGen);
      l_gens.emplace_back(std::move(elt));
    }
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: f_insert, step 7\n";
#endif
    Tgroup GRP_ext(l_gens, n_ext);
    OrientationInfo or_info = get_orientation_info(EXT, pctdi.LinSpa.ListMat);
    bool is_orientable = is_face_orientable(EXT, pctdi.LinSpa.ListMat, or_info, pair.second);
    FacePerfectComplex<T,Tint,Tgroup> face{
      pair.first,
      pair.second,
      EXT,
      GRP_ext,
      is_well_rounded,
      or_info,
      is_orientable};
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: f_insert, step 8\n";
#endif
    int i_domain = l_faces.size();
    l_faces.push_back(face);
    index_face_triples(i_domain, pair.first);
    MyMatrix<Tint> M = IdentityMat<Tint>(n);
    std::pair<int, MyMatrix<Tint>> p{i_domain, M};
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: f_insert, step 9\n";
#endif
    return p;
  };
  MyVector<T> interior_pt;
  std::vector<Telt> l_gens_perm;
  std::vector<int> l_gens_sign;
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  std::unordered_set<MyVector<Tint>> set_EXT;
#endif
  auto get_sign=[&](MyVector<T> const& interior_pt, FacePerfectComplex<T,Tint,Tgroup> const& face, std::pair<int, MyMatrix<Tint>> const& p) -> int {
    int iOrb = p.first;
#ifdef SANITY_CHECK_PERFECT_COMPLEX
    int dim = face.or_info.ListRowSelect.size();
    for (int u=0; u<dim-1; u++) {
      int i_row = l_faces[iOrb].or_info.ListRowSelect[u];
      MyVector<Tint> V = GetMatrixRow(l_faces[iOrb].EXT, i_row);
      MyVector<Tint> Vimg = p.second.transpose() * V;
      if (!set_EXT.contains(Vimg)) {
        std::cerr << "PERFCOMP: The vector does not belong to set\n";
        throw TerminalException{1};
      }
    }
#endif
    return get_boundary_sign(pctdi.LinSpa.ListMat, interior_pt, face.or_info,
                             l_faces[iOrb].EXT, l_faces[iOrb].or_info, p.second);
  };
  auto initial_boundary_setup=[&](size_t const& i, RyshkovGRP<T, Tgroup> const& cone) -> void {
    FacePerfectComplex<T,Tint,Tgroup> const& face = level.l_faces[i];
    interior_pt = face.get_interior_point(pctdi.LinSpa.ListMat);
    l_gens_perm.clear();
    l_gens_sign.clear();
    ElementMapper<Tint,Telt> elt_mapper(face.EXT);
    for (auto & eMatrGen: face.l_gens) {
      Telt elt1 = elt_mapper.map_elt(eMatrGen);
      Telt elt2 = cone.map_elt(elt1);
      int sign = get_face_orientation(face.EXT, pctdi.LinSpa.ListMat, face.or_info, eMatrGen);
      l_gens_perm.push_back(elt2);
      l_gens_sign.push_back(sign);
    }
#ifdef SANITY_CHECK_PERFECT_COMPLEX
    set_EXT.clear();
    for (int i_row=0; i_row<face.EXT.rows(); i_row++) {
      MyVector<Tint> V = GetMatrixRow(face.EXT, i_row);
      set_EXT.insert(V);
    }
#endif
  };
  auto append_boundary=[&](size_t const& i, std::pair<int,MyMatrix<Tint>> const& p,
                           [[maybe_unused]] RyshkovGRP<T, Tgroup> const& cone,
                           Face const& incd_sma, std::vector<BoundEntry<Tint>> & l_bound) -> void {
    FacePerfectComplex<T,Tint,Tgroup> const& face = level.l_faces[i];
    int sign = get_sign(interior_pt, face, p);
    std::pair<std::vector<Face>, std::vector<BoundEntry<Tint>>> orbit =
      get_boundary_orbit(p.first, incd_sma, sign, p.second, face.l_gens, l_gens_perm, l_gens_sign);
    for (auto & be: orbit.second) {
#ifdef SANITY_CHECK_PERFECT_COMPLEX
      MyMatrix<Tint> EXTimg = l_faces[be.iOrb].EXT * be.M;
      for (int iRow=0; iRow<EXTimg.rows(); iRow++) {
        MyVector<Tint> Vimg = GetMatrixRow(EXTimg, iRow);
        if (!set_EXT.contains(Vimg)) {
          std::cerr << "PERFCOMP: The vector should belong to the image\n";
          throw TerminalException{1};
        }
      }
#endif
      l_bound.push_back(be);
    }
#ifdef SANITY_CHECK_PERFECT_COMPLEX
    using TintGroup = typename Tgroup::Tint;
    Tgroup stab = cone.GRPsub.Stabilizer_OnSets(incd_sma);
    TintGroup size1 = cone.GRPsub.size() / stab.size();
    TintGroup size2 =
        UniversalScalarConversion<TintGroup, uint64_t>(static_cast<uint64_t>(orbit.first.size()));
    if (size1 != size2) {
      std::cerr << "PERFCOMP: Inconsistent orbit sizes size1=" << size1 << " size2=" << size2 << "\n";
      throw TerminalException{1};
    }
#endif
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: append_boundary l_sign=";
    for (auto &be: orbit.second) {
      os << " " << be.sign;
    }
    os << "\n";
#endif
  };
  for (size_t i=0; i<level.l_faces.size(); i++) {
    FacePerfectComplex<T,Tint,Tgroup> const& face = level.l_faces[i];
    std::vector<BoundEntry<Tint>> l_bound;
    MyMatrix<T> EXT_T = UniversalMatrixConversion<T,Tint>(face.EXT);
    RyshkovGRP<T, Tgroup> cone =
      GetNakedPerfectCone_GRP<T, Tgroup>(pctdi.LinSpa, EXT_T, face.GRP_ext, os);
    if (pctdi.pco.compute_boundary) {
      initial_boundary_setup(i, cone);
    }
    for (auto& incd_sma: cone.ListIncd) {
      Face incd_big = get_big_incd(cone, incd_sma);
      MyMatrix<Tint> EXTincd = SelectRow(face.EXT, incd_big);
      PerfectBoundednessProperty pbp = initial_bounded_property(pctdi.LinSpa, EXTincd, os);
      std::optional<Tfull_triple> opt_t;
      triple<Tint> t = get_initial_triple(face, incd_big);
      bool is_well_rounded = f_is_well_rounded(t, opt_t, pbp);
#ifdef DEBUG_PERFECT_COMPLEX
      os << "PERFCOMP: pbp=" << to_string(pbp) << "\n";
#endif
      if (is_insertable(is_well_rounded)) {
        std::pair<int, MyMatrix<Tint>> p = f_insert(t, opt_t, is_well_rounded);
        if (pctdi.pco.compute_boundary) {
          append_boundary(i, p, cone, incd_sma, l_bound);
        }
      }
    }
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: i_level=" << i_level << " i=" << i
       << " |cone|=" << cone.PerfDomEXT.rows()
       << " |GRPsub|=" << cone.GRPsub.size()
       << " |ListIncd|=" << cone.ListIncd.size()
       << " |l_bound|=" << l_bound.size() << "\n";
    os << "PERFCOMP: i_level=" << i_level << " i=" << i << " status=";
    for (auto & e_sign: l_gens_sign) {
      os << " " << e_sign;
    }
    os << "\n";
#endif
#ifdef SANITY_CHECK_PERFECT_COMPLEX
    if (pctdi.pco.compute_boundary && !pctdi.pco.only_well_rounded) {
      std::vector<Telt> gens;
      Tgroup GRPtriv(gens, cone.PerfDomEXT.rows());
      vectface ListIncd_triv =
        DualDescriptionStandard<T, Tgroup>(cone.PerfDomEXT, GRPtriv, os);
      size_t size1 = ListIncd_triv.size();
      size_t size2 = l_bound.size();
      if (size1 != size2) {
        std::cerr << "PERFCOMP: inconsistent size size1=" << size1 << " size2=" << size2 << "\n";
        throw TerminalException{1};
      }
    }
#endif
    if (pctdi.pco.compute_boundary) {
      ListBoundEntry<Tint> lbe{l_bound};
      ll_bound.push_back(lbe);
    }
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: compute_next_level, before exit\n";
#endif
  FacesPerfectComplex<T,Tint,Tgroup> pfc{l_faces};
  if (pctdi.pco.compute_boundary) {
    FullBoundary<Tint> boundary{ll_bound};
    return {pfc, boundary};
  } else {
    return {pfc, {}};
  }
}

template<typename Tint>
struct PerfectFace {
  int iOrb;
  MyMatrix<Tint> M;
};

namespace boost::serialization {
template <class Archive, typename Tint>
inline void serialize(Archive &ar, PerfectFace<Tint> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("iOrb", val.iOrb);
  ar &make_nvp("M", val.M);
}
}  // namespace boost::serialization


template<typename Tint>
struct TopDimensional {
  std::vector<std::vector<PerfectFace<Tint>>> ll_faces;
};

namespace boost::serialization {
template <class Archive, typename Tint>
inline void serialize(Archive &ar, TopDimensional<Tint> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("ll_faces", val.ll_faces);
}
}  // namespace boost::serialization



template<typename T, typename Tint, typename Tgroup>
struct FullComplexEnumeration {
  PerfectComplexTopDimInfo<T,Tint,Tgroup> pctdi;
  std::vector<FacesPerfectComplex<T,Tint,Tgroup>> levels;
  std::vector<FullBoundary<Tint>> boundaries;
  std::vector<TopDimensional<Tint>> l_topdims;
};

namespace boost::serialization {
template <class Archive, typename T, typename Tint, typename Tgroup>
inline void serialize(Archive &ar, FullComplexEnumeration<T, Tint, Tgroup> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("pctdi", val.pctdi);
  ar &make_nvp("levels", val.levels);
  ar &make_nvp("boundaries", val.boundaries);
  ar &make_nvp("l_topdims", val.l_topdims);
}
}  // namespace boost::serialization

template<typename T, typename Tint, typename Tgroup>
void write_fce_to_file(std::string const &file,
                       FullComplexEnumeration<T, Tint, Tgroup> const &fce) {
  std::ofstream ofs(file);
  boost::archive::text_oarchive oa(ofs);
  oa << fce;
}

template<typename T, typename Tint, typename Tgroup>
FullComplexEnumeration<T, Tint, Tgroup> read_fce_from_file(
    std::string const &file) {
  FullComplexEnumeration<T, Tint, Tgroup> fce;
  std::ifstream ifs(file);
  boost::archive::text_iarchive ia(ifs);
  ia >> fce;
  return fce;
}

template<typename T>
MyMatrix<T> tot_set(MyMatrix<T> const& EXTin) {
  std::set<MyVector<T>> set;
  int dim = EXTin.cols();
  auto f_insert=[&](int i_row) -> void {
    for (int i=0; i<dim; i++) {
      if (EXTin(i_row, i) > 0) {
        MyVector<T> V = GetMatrixRow(EXTin, i_row);
        set.insert(V);
        return;
      }
    }
  };
  for (int i_row=0; i_row<EXTin.rows(); i_row++) {
    f_insert(i_row);
  }
  MyMatrix<T> M(set.size(), EXTin.cols());
  int pos = 0;
  for (auto & V: set) {
    AssignMatrixRow(M, pos, V);
    pos += 1;
  }
  return M;
}

template<typename T, typename Tint, typename Tgroup>
triple<Tint> get_one_triple(FullComplexEnumeration<T, Tint, Tgroup> const& fce,
                            MyMatrix<Tint> const& EXT, std::ostream& os) {
  LinSpaceMatrix<T> const& LinSpa = fce.pctdi.LinSpa;
  std::optional<MyMatrix<T>> opt_init =
      is_bounded_face_iterative<T, Tint>(LinSpa, EXT, os);
  MyMatrix<T> Mat_pd_ext = unfold_opt(opt_init, "Failed to get a pos def matrix with that minimum");
  Tshortest<T, Tint> rec_shv_in = T_ShortestVectorHalf<T, Tint>(Mat_pd_ext, os);
  Mat_pd_ext = Mat_pd_ext / rec_shv_in.min;
  rec_shv_in.min = T(1);
  std::pair<MyMatrix<T>, Tshortest<T, Tint>> pair = GetOnePerfectForm_Kernel<T, Tint>(LinSpa.ListMat, Mat_pd_ext, rec_shv_in, os);
  MyMatrix<T> const& eMatPerf = pair.first;
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  bool test = IsPositiveDefinite(eMatPerf, os);
  if (!test) {
    std::cerr << "PERFCOMP: eMatPerf should be positive definite\n";
    throw TerminalException{1};
  }
#endif
  Tshortest<T, Tint> const& rec_shv = pair.second;
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: rec_shv.min=" << rec_shv.min << "\n";
#endif
  MyMatrix<T> SHV1_T = conversion_and_duplication<T, Tint>(rec_shv.SHV);
  MyMatrix<T> SHVfd1_T;
  bool test1 = IsFullDimZbasis(rec_shv.SHV, os);
  if (!test1) {
    MyMatrix<Tint> SHVfd1_Tint = ExtractInvariantVectorFamilyFullRank<T,Tint>(eMatPerf, os);
    SHVfd1_T = UniversalMatrixConversion<T, Tint>(SHVfd1_Tint);
  }
  //  size_t hash1 = SimplePerfect_Invariant<T, Tint>(seed, data.LinSpa, x.Gram, x.rec_shv, os);
  MyMatrix<T> EXT_T = UniversalMatrixConversion<T, Tint>(EXT);
  size_t n_perfect = fce.pctdi.l_perfect.size();
  for (size_t i_cone = 0; i_cone < n_perfect; i_cone++) {
    PerfectFormInfoForComplex<T, Tint, Tgroup> const& cone =
        fce.pctdi.l_perfect[i_cone];
    MyMatrix<T> SHV2_T = UniversalMatrixConversion<T, Tint>(cone.EXT);
    if (SHV1_T.rows() != SHV2_T.rows()) {
#ifdef DEBUG_PERFECT_COMPLEX
      os << "PERFCOMP: The vector configuration SHV1_T and SHV2_T have different size\n";
#endif
      continue;
    }
    bool test2 = IsFullDimZbasis(SHV2_T, os);
    if (test1 != test2) {
#ifdef DEBUG_PERFECT_COMPLEX
      os << "PERFCOMP: We have test1=" << test1 << " test2=" << test2 << "\n";
#endif
      continue;
    }
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: i_cone=" << i_cone << " |SHV1_T|=" << SHV1_T.rows() << " |SHV2_T|=" << SHV2_T.rows() << "\n";
    bool test_pd1 = IsPositiveDefinite(cone.gram, os);
    bool test_pd2 = IsPositiveDefinite(eMatPerf, os);
    os << "PERFCOMP: IsPosDef(cone.gram)=" << test_pd1 << "\n";
    os << "PERFCOMP:  IsPosDef(eMatPerf)=" << test_pd2 << "\n";
    os << "PERFCOMP: rank(SHV1_T)=" << RankMat(SHV1_T) << " rank(SHV2_T)=" << RankMat(SHV2_T) << "\n";
    os << "PERFCOMP: cone.gram=\n";
    WriteMatrix(os, cone.gram);
    os << "PERFCOMP: eMatPerf=\n";
    WriteMatrix(os, eMatPerf);
    os << "PERCOMP: Before LINSPA_TestEquivalenceGramMatrix_SHV\n";
#endif
    std::optional<MyMatrix<T>> CommonGramMat;
    auto f_get_equiv=[&]() -> std::optional<MyMatrix<T>> {
      if (SHVfd1_T.rows() == 0) {
#ifdef DEBUG_PERFECT_COMPLEX
        os << "PERFCOMP: f_get_equiv case 1\n";
#endif
        return LINSPA_TestEquivalenceGramMatrix_SHV<T, Tgroup>(
            LinSpa, eMatPerf, cone.gram, SHV1_T, SHV2_T, CommonGramMat, os);
      } else {
#ifdef DEBUG_PERFECT_COMPLEX
        os << "PERFCOMP: f_get_equiv case 2\n";
#endif
        MyMatrix<Tint> SHVfd2_Tint = ExtractInvariantVectorFamilyFullRank<T,Tint>(cone.gram, os);
        MyMatrix<T> SHVfd2_T = UniversalMatrixConversion<T, Tint>(SHVfd2_Tint);
        return LINSPA_TestEquivalenceGramMatrix_SHV<T, Tgroup>(
            LinSpa, eMatPerf, cone.gram, SHVfd1_T, SHVfd2_T, CommonGramMat, os);
      }
    };
    std::optional<MyMatrix<T>> opt = f_get_equiv();
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERCOMP: After LINSPA_TestEquivalenceGramMatrix_SHV\n";
#endif
    if (!opt) {
#ifdef DEBUG_PERFECT_COMPLEX
      os << "PERFCOMP: Not equivalent\n";
#endif
      continue;
    }
    MyMatrix<T> const& P = *opt;
    MyMatrix<T> P_inv_T = Inverse(P).transpose();
    ContainerMatrix<T> cont(SHV2_T);
    Face f_ext(SHV2_T.rows());
    for (int i_row = 0; i_row < EXT_T.rows(); i_row++) {
      MyVector<T> V = GetMatrixRow(EXT_T, i_row);
      MyVector<T> V_top = P_inv_T * V;
      std::optional<size_t> opt_idx = cont.GetIdx_v(V_top);
      if (!opt_idx) {
        std::cerr << "PERFCOMP: Failed to match vector in perfect cone\n";
        throw TerminalException{1};
      }
      f_ext[*opt_idx] = 1;
    }
    MyMatrix<Tint> P_tint = UniversalMatrixConversion<Tint, T>(P);
    triple<Tint> t{i_cone, f_ext, P_tint};
    return canonicalize_triple(fce.pctdi.l_perfect, t, os);
  }
  std::cerr << "We should never reach that stage in get_one_triple\n";
  throw TerminalException{1};
}

template<typename T, typename Tint, typename Tgroup>
std::pair<std::vector<triple<Tint>>, std::vector<MyMatrix<Tint>>>
compute_stabilizer_ext(FullComplexEnumeration<T, Tint, Tgroup> const& fce,
                       MyMatrix<Tint> const& EXT, std::ostream& os) {
  triple<Tint> t = get_one_triple<T,Tint,Tgroup>(fce, EXT, os);
  std::pair<std::vector<triple<Tint>>, std::vector<MyMatrix<Tint>>> pair = get_spanning_list_triple(fce.pctdi.l_perfect, t, os);
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  {
    MyMatrix<Tint> EXT_s = tot_set(EXT);
    for (auto & eGen: pair.second) {
      MyMatrix<Tint> EXT_img = EXT * eGen;
      MyMatrix<Tint> EXT_img_s = tot_set(EXT_img);
      if (EXT_img_s != EXT_s) {
        std::cerr << "PERFCOMP: The matrix is not an equivalence\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  return pair;
}

template<typename Tint>
struct FceFaceSearch {
  int index;
  int iOrb;
  MyMatrix<Tint> M;
};

template<typename T, typename Tint, typename Tgroup>
FceFaceSearch<Tint> fce_face_search(FullComplexEnumeration<T, Tint, Tgroup> const& fce, MyMatrix<Tint> const& EXT, std::ostream& os) {
  triple<Tint> t2 = get_one_triple(fce, EXT, os);
  int n_mat = fce.pctdi.LinSpa.ListMat.size();
  MyMatrix<T> ScalMat = get_scal_mat(fce.pctdi.LinSpa.ListMat, EXT);
  int index = n_mat - RankMat(ScalMat);
  int n_levels = fce.levels.size();
  if (index >= n_levels) {
    std::cerr << "TSPACE: fce_face_search, index=" << index << " but only " << n_levels << " levels were computed (ComputeComplex = F?)\n";
    throw TerminalException{1};
  }
  int n_orb = fce.levels[index].l_faces.size();
  for (int iOrb=0; iOrb<n_orb; iOrb++) {
    std::vector<triple<Tint>> const& l_triple1 = fce.levels[index].l_faces[iOrb].l_triple;
    std::optional<MyMatrix<Tint>> opt = test_triple_in_listtriple(fce.pctdi.l_perfect, l_triple1, t2, os);
    if (opt) {
      MyMatrix<Tint> const& M = *opt;
      return {index, iOrb, M};
    }
  }
  std::cerr << "TSPACE: Failed to find a matching entry in fce_face_search\n";
  throw TerminalException{1};
}




// Collect generators from equivalences and stabilizers, then reduce them.
template<typename T, typename Tint, typename Tgroup>
std::vector<MyMatrix<Tint>> get_reduced_generators_fce(
    FullComplexEnumeration<T, Tint, Tgroup> const& fce, std::ostream& os) {
  std::vector<MyMatrix<Tint>> list_gen;
  // Stabilizers of the top-dimensional cones and the adjacency
  // elements mapping a cone to its neighbors. Together they generate
  // the group since the complex is connected.
  for (auto &cone : fce.pctdi.l_perfect) {
    for (auto &ePerm : cone.GRP_ext.GeneratorsOfGroup()) {
      MyMatrix<Tint> eMatr = cone.find_matrix(ePerm, os);
      list_gen.push_back(eMatr);
    }
    for (auto &adj : cone.l_sing_adj) {
      list_gen.push_back(adj.eMat);
    }
  }
  // Stabilizer generators from faces.
  for (auto &face : fce.levels[0].l_faces) {
    for (auto &eGen : face.l_gens) {
      list_gen.push_back(eGen);
    }
  }
  if (list_gen.empty()) {
    return list_gen;
  }
  return ExhaustiveReductionComplexityGroupMatrix(list_gen, os);
}


template<typename T, typename Tint, typename Tgroup>
std::optional<MyMatrix<Tint>>
find_equivalence_ext(FullComplexEnumeration<T, Tint, Tgroup> const& fce,
                     MyMatrix<Tint> const& EXT1,
                     MyMatrix<Tint> const& EXT2,
                     std::ostream& os) {
  triple<Tint> t1 = get_one_triple<T,Tint,Tgroup>(fce, EXT1, os);
  triple<Tint> t2 = get_one_triple<T,Tint,Tgroup>(fce, EXT2, os);
  std::vector<triple<Tint>> l_triple1 = get_spanning_list_triple(fce.pctdi.l_perfect, t1, os).first;
  std::optional<MyMatrix<Tint>> opt = test_triple_in_listtriple(fce.pctdi.l_perfect, l_triple1, t2, os);
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  if (opt) {
    MyMatrix<Tint> const& P = *opt;
    MyMatrix<Tint> EXT1_img = EXT1 * P;
    MyMatrix<Tint> EXT1_img_s = tot_set(EXT1_img);
    MyMatrix<Tint> EXT2_s = tot_set(EXT2);
    if (EXT1_img_s != EXT2_s) {
      std::cerr << "PERFCOMP: EXT1 is not mapped to EXT2 by P\n";
      throw TerminalException{1};
    }
  }
#endif
  return opt;
}

template<typename T, typename Tint, typename Tgroup>
std::pair<std::vector<MyMatrix<Tint>>, std::vector<PerfectFace<Tint>>> get_all_upper_faces(FullComplexEnumeration<T, Tint, Tgroup> const& fce,
                                                                                           int index, int iOrb, [[maybe_unused]] std::ostream& os) {
  std::vector<MyMatrix<Tint>> const& l_gens = fce.levels[index].l_faces[iOrb].l_gens;
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  bool test = test_finiteness_group<T,Tint>(l_gens, os);
  if (!test) {
    std::cerr << "PERFCOMP: The group is not finite.\n";
    std::cerr << "PERFCOMP: Therefore, the set of containing faces is infinite and cannot be enumerated\n";
    throw TerminalException{1};
  }
#endif
  std::vector<MyMatrix<Tint>> list_upper_ext;
  std::unordered_set<MyMatrix<Tint>> set_ext;
  std::vector<PerfectFace<Tint>> list_upper_mapping;
  auto f_insert=[&](int const& jOrb, MyMatrix<Tint> const& Pins) -> void {
    MyMatrix<Tint> const& EXT_upp = fce.levels[index-1].l_faces[jOrb].EXT;
    MyMatrix<Tint> EXTins = EXT_upp * Pins;
    MyMatrix<Tint> EXTcan = tot_set(EXTins);
    if (set_ext.contains(EXTcan)) {
      return;
    }
    size_t s_len = list_upper_ext.size();
    auto g_insert=[&](MyMatrix<Tint> const& P) -> void {
      MyMatrix<Tint> EXTins = EXT_upp * P;
      MyMatrix<Tint> EXTcan = tot_set(EXTins);
      if (set_ext.insert(EXTcan).second) {
#ifdef SANITY_CHECK_PERFECT_COMPLEX
        {
          ContainerMatrix<Tint> cont(EXTins);
          MyMatrix<Tint> const& EXT_curr = fce.levels[index].l_faces[iOrb].EXT;
          if (!cont.contains_mat(EXT_curr)) {
            std::cerr << "PERFCOMP: The matrix should be contained in the other\n";
            throw TerminalException{1};
          }
        }
#endif
#ifdef DEBUG_PERFECT_COMPLEX
        os << "PERFCOMP: |list_upper_ext|=" << list_upper_ext.size() << " |EXTins|=" << EXTins.rows() << "\n";
#endif
        list_upper_ext.push_back(EXTins);
        PerfectFace<Tint> pf{jOrb, P};
        list_upper_mapping.push_back(pf);
      }
    };
    g_insert(Pins);
    size_t start = 0;
    while (true) {
      size_t len = list_upper_ext.size() - s_len;
      for (size_t i=start; i<len; i++) {
        for (auto & eGen: l_gens) {
          MyMatrix<Tint> P = list_upper_mapping[i + s_len].M * eGen;
          g_insert(P);
        }
      }
      start = len;
      if (start + s_len == list_upper_ext.size()) {
        break;
      }
    }
  };
  int mOrb = fce.levels[index-1].l_faces.size();
  for (int jOrb=0; jOrb<mOrb; jOrb++) {
    for (auto& t: fce.boundaries[index-1].ll_bound[jOrb].l_bound) {
      if (t.iOrb == iOrb) {
        MyMatrix<Tint> InvMat = Inverse(t.M);
        f_insert(jOrb, InvMat);
      }
    }
  }
  return {std::move(list_upper_ext), std::move(list_upper_mapping)};
}



template<typename T, typename Tint, typename Tgroup>
FullComplexEnumeration<T,Tint,Tgroup> full_perfect_complex_enumeration(std::vector<DatabaseEntry_Serial<PerfectTspace_Obj<T,Tint,Tgroup>,PerfectTspace_AdjO<Tint>>> const& l_tot, LinSpaceMatrix<T> const& LinSpa, PerfectComplexOptions const& pco, std::ostream& os) {
  using Telt = typename Tgroup::Telt;
  PerfectComplexTopDimInfo<T,Tint,Tgroup> pctdi = generate_perfect_complex_top_dim_info(l_tot, LinSpa, pco, os);
#ifdef DEBUG_PERFECT_COMPLEX_DIMENSION
  os << "PERFCOMP: We have pctdi, |pctdi.l_perfect|=" << pctdi.l_perfect.size() << "\n";
#endif
  int dim_spa = LinSpa.ListMat.size();
  FacesPerfectComplex<T,Tint,Tgroup> level = get_first_step_perfect_complex_enumeration(pctdi, os);
#ifdef DEBUG_PERFECT_COMPLEX_DIMENSION
  os << "PERFCOMP: We have the first level |level|=" << level.l_faces.size() << "\n";
#endif
  std::vector<FacesPerfectComplex<T,Tint,Tgroup>> levels{level};
  std::vector<FullBoundary<Tint>> boundaries;
  // Without the complex, only the level of the perfect forms is built.
  int n_level = pco.compute_complex ? dim_spa : 1;
  for (int i=1; i<n_level; i++) {
    ResultStepEnumeration<T,Tint,Tgroup> result = compute_next_level(pctdi, levels[i-1], os);
#ifdef DEBUG_PERFECT_COMPLEX_DIMENSION
    int n_orientable = 0;
    for (auto & ent: result.level.l_faces) {
      if (ent.is_orientable) {
        n_orientable += 1;
      }
    }
    os << "PERFCOMP: i=" << i << " |result.level|=" << result.level.l_faces.size() << " n_orientable=" << n_orientable << "\n";
#endif
    levels.push_back(result.level);
    if (result.boundary) {
      boundaries.push_back(*result.boundary);
    }
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: We have levels / boundaries\n";
#endif
  std::vector<TopDimensional<Tint>> l_topdims;
  if (pco.compute_partial_contracting_homotopy) {
    size_t n_perfect = pctdi.l_perfect.size();
    size_t dim = levels.size();
    std::vector<PerfectFace<Tint>> l_faces;
    TopDimensional<Tint> top{std::vector<std::vector<PerfectFace<Tint>>>(dim, l_faces)};
    l_topdims = std::vector<TopDimensional<Tint>>(n_perfect, top);
    struct PairPermMatr {
      Telt ePerm;
      MyMatrix<Tint> eMatr;
    };
    std::vector<std::vector<PairPermMatr>> ll_pair;
    for (auto & ePerfect: pctdi.l_perfect) {
      std::vector<PairPermMatr> l_pair;
      for (auto & ePerm: ePerfect.GRP_ext.GeneratorsOfGroup()) {
        MyMatrix<Tint> eMatr = ePerfect.find_matrix(ePerm, os);
        PairPermMatr pair{ePerm, eMatr};
        l_pair.push_back(pair);
      }
      ll_pair.push_back(l_pair);
    }
    for (size_t i_dim=0; i_dim<dim; i_dim++) {
      FacesPerfectComplex<T,Tint,Tgroup> const& level = levels[i_dim];
      int n_face = level.l_faces.size();
      for (int i_face=0; i_face<n_face; i_face++) {
        FacePerfectComplex<T,Tint,Tgroup> const& face = level.l_faces[i_face];
        for (auto & triple: face.l_triple) {
          size_t i_perfect = triple.iCone;
          std::unordered_set<Face> set;
          std::vector<Face> l_set;
          std::vector<PerfectFace<Tint>>& l_pf = l_topdims[i_perfect].ll_faces[i_dim];
          size_t n_exist = l_pf.size();
          auto g_insert=[&](Face const& f, MyMatrix<Tint> const& M) -> void {
            if (set.insert(f).second) {
              l_set.push_back(f);
              PerfectFace<Tint> pf{i_face, M};
#ifdef SANITY_CHECK_PERFECT_COMPLEX
              int n_vert = pctdi.l_perfect[i_perfect].EXT.rows();
              Face f_img(n_vert);
              std::unordered_map<MyVector<Tint>, int> map;
              for (int i_vert=0; i_vert<n_vert; i_vert++) {
                MyVector<Tint> V = GetMatrixRow(pctdi.l_perfect[i_perfect].EXT, i_vert);
                map[V] = i_vert;
              }
              MyMatrix<Tint> const& EXT1 = levels[i_dim].l_faces[i_face].EXT;
              MyMatrix<Tint> EXT2 = EXT1 * M;
              for (int i_row=0; i_row<EXT2.rows(); i_row++) {
                MyVector<Tint> V = GetMatrixRow(EXT2, i_row);
                if (!map.contains(V)) {
                  std::cerr << "The vector V does not belong to the set. Please correct\n";
                  throw TerminalException{1};
                }
                int pos = map.at(V);
                f_img[pos] = 1;
              }
              if (f != f_img) {
                std::cerr << "PERFCOMP: f is different from f_img\n";
                throw TerminalException{1};
              }
#endif
              l_pf.push_back(pf);
            }
          };
          MyMatrix<Tint> fMat = Inverse(triple.eMat);
          g_insert(triple.f_ext, fMat);
          size_t start = 0;
          while(true) {
            size_t len = l_pf.size() - n_exist;
            for (size_t u=start; u<len; u++) {
              for (auto & pair: ll_pair[i_perfect]) {
                Face set_img = OnFace(l_set[u], pair.ePerm);
#ifdef DEBUG_PERFECT_COMPLEX
                os << "PERFCOMP: n_exist=" << n_exist << " |l_pf|=" << l_pf.size() << "\n";
                os << "PERFCOMP: l_pf[n_exist + u].M=\n";
                WriteMatrix(os, l_pf[n_exist + u].M);
                os << "PERFCOMP: pair.eMatr=\n";
                WriteMatrix(os, pair.eMatr);
#endif
                MyMatrix<Tint> M_img = l_pf[n_exist + u].M * pair.eMatr;
                g_insert(set_img, M_img);
              }
            }
            start = len;
            if (n_exist + start == l_pf.size()) {
              break;
            }
          }
        }
      }
    }
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: full_perfect_complex_enumeration, we have l_topdims\n";
    for (size_t i_perfect=0; i_perfect<n_perfect; i_perfect++) {
      os << "i_perfect=" << i_perfect << " ll_faces =";
      for (auto & l_face: l_topdims[i_perfect].ll_faces) {
        os << " " << l_face.size();
      }
      os << "\n";
    }
#endif
#ifdef SANITY_CHECK_PERFECT_COMPLEX
    for (size_t i_perfect=0; i_perfect<n_perfect; i_perfect++) {
      for (size_t i_dim=0; i_dim<dim; i_dim++) {
        std::unordered_set<MyMatrix<Tint>> set;
        for (auto & ent: l_topdims[i_perfect].ll_faces[i_dim]) {
          MyMatrix<Tint> const& EXT1 = levels[i_dim].l_faces[ent.iOrb].EXT;
          MyMatrix<Tint> EXT2 = EXT1 * ent.M;
          MyMatrix<Tint> EXT3 = tot_set(EXT2);
          set.insert(EXT3);
        }
        size_t size1 = set.size();
        size_t size2 = l_topdims[i_perfect].ll_faces[i_dim].size();
        if (size1 != size2) {
          std::cerr << "PERFCOMP: We have duplication, size1=" << size1 << " size2=" << size2 << "\n";
          throw TerminalException{1};
        }
      }
    }
#endif
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: We have l_topdims\n";
#endif
  return {pctdi, levels, boundaries, l_topdims};
}


/*
  A chain of the cells of one level, built by adding multiples of images
  F M of cells F: the images that are equal as sets are merged, with the
  sign of the orientation. The cells are given by f_cell, which returns the
  vectors and the orientation of the cell iOrb of the level.
 */
template<typename Tint>
struct CellView {
  // The vectors of the cell.
  std::reference_wrapper<MyMatrix<Tint> const> EXT;
  // The orientation of the cell.
  std::reference_wrapper<OrientationInfo const> or_info;
};

template<typename T, typename Tint>
struct CellChainBuilder {
  using Fcell = std::function<CellView<Tint>(int const&)>;
private:
  std::unordered_map<MyMatrix<Tint>, size_t> map_ext_set;
  std::vector<MyMatrix<T>> const& ListMat;
  Fcell f_cell;
  std::ostream& os;
public:
  std::vector<PerfectFaceEntry<T, Tint>> chain;
  CellChainBuilder(std::vector<MyMatrix<T>> const& _ListMat, Fcell _f_cell, std::ostream& _os) : ListMat(_ListMat), f_cell(_f_cell), os(_os) {
  }
  void f_insert(T const& value, int const& iOrb, MyMatrix<Tint> const& M) {
    CellView<Tint> cell = f_cell(iOrb);
    MyMatrix<Tint> const& EXT1 = cell.EXT;
    OrientationInfo const& or_info = cell.or_info;
    MyMatrix<Tint> EXT2 = EXT1 * M;
    MyMatrix<Tint> EXT3 = tot_set(EXT2);
    size_t& idx = map_ext_set[EXT3];
    if (idx == 0) {
      // This cell was not already present. So, we insert it.
      // Here M will be the reference mapping for future comparison.
      idx = map_ext_set.size();
      PerfectFaceEntry<T, Tint> fe{iOrb, value, M};
      chain.emplace_back(std::move(fe));
    } else {
      // The cell is already present. But what is the sign?
      //
      // We already have alpha F M_1
      // We are adding beta F M_2
      // Since we are in this section we know that F M_1 = F M_2 as a set
      // But we could have F M_1 = sign F M_2 with sign = -1 for the orientation.
      // F M_1 = sign F M_2    <=> F = sign F t     with    t = M_2 M_1^(-1)
      // And now we need to determine if t reverses the orientation.
      // So we call get_face_orientation which gets us the signs.
      MyMatrix<Tint> t = chain[idx - 1].M * Inverse(M);
      int sign = get_face_orientation(EXT1, ListMat, or_info, t);
      chain[idx - 1].value += sign * value;
    }
  }
  std::vector<PerfectFaceEntry<T, Tint>> get_faces() const {
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: ChainBuilder get_faces |chain|=" << chain.size() << "\n";
#endif
    std::vector<PerfectFaceEntry<T, Tint>> chain_ret;
    for (auto & fe: chain) {
      if (fe.value != 0) {
        chain_ret.push_back(fe);
      }
    }
    return chain_ret;
  }
  bool is_zero_chain() const {
    for (auto & fe: chain) {
      if (fe.value != 0) {
        return false;
      }
    }
    return true;
  }
};

// The chains of the level index of the full complex.
template<typename T, typename Tint, typename Tgroup>
struct ChainBuilder : public CellChainBuilder<T, Tint> {
  ChainBuilder(int index, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::ostream& os)
    : CellChainBuilder<T, Tint>(fce.pctdi.LinSpa.ListMat,
                                [&fce, index](int const& iOrb) -> CellView<Tint> {
                                  FacePerfectComplex<T,Tint,Tgroup> const& face = fce.levels[index].l_faces[iOrb];
                                  return {std::cref(face.EXT), std::cref(face.or_info)};
                                }, os) {
  }
};


template<typename T, typename Tint, typename Tgroup>
bool is_equal_chain(std::vector<PerfectFaceEntry<T, Tint>> const& chain1, std::vector<PerfectFaceEntry<T, Tint>> const& chain2, int const& index, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::ostream& os) {
  ChainBuilder<T,Tint,Tgroup> chain_builder(index, fce, os);
  for (auto & fe: chain1) {
    chain_builder.f_insert(fe.value, fe.iOrb, fe.M);
  }
  for (auto & fe: chain2) {
    chain_builder.f_insert(-fe.value, fe.iOrb, fe.M);
  }
  return chain_builder.is_zero_chain();
}

template<typename T, typename Tint, typename Tgroup>
std::vector<PerfectFaceEntry<T, Tint>> chain_simplification(int const& index, std::vector<PerfectFaceEntry<T, Tint>> const& chain, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::ostream& os) {
  ChainBuilder<T,Tint,Tgroup> chain_builder(index, fce, os);
  for (auto & fe: chain) {
    chain_builder.f_insert(fe.value, fe.iOrb, fe.M);
  }
  return chain_builder.get_faces();
}

// Compute the boundary d(c) for c a part of the full complex.
template<typename T, typename Tint, typename Tgroup>
std::vector<PerfectFaceEntry<T, Tint>> chain_boundary(int const& index, std::vector<PerfectFaceEntry<T, Tint>> const& chain, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::ostream& os) {
  ChainBuilder<T,Tint,Tgroup> chain_builder(index+1, fce, os);
  FullBoundary<Tint> const& bnd = fce.boundaries[index];
  for (auto & fe: chain) {
    int iOrb = fe.iOrb;
    for (auto & ebnd: bnd.ll_bound[iOrb].l_bound) {
      T value = fe.value * ebnd.sign;
      MyMatrix<Tint> M = ebnd.M * fe.M;
#ifdef DEBUG_PERFECT_COMPLEX
      os << "PERFCOMP: chain_boundary fe.value=" << fe.value << " sign=" << ebnd.sign << "\n";
#endif
      chain_builder.f_insert(value, ebnd.iOrb, M);
    }
  }
  return chain_builder.get_faces();
}

// We should have d_{i+1}(d_i(c)) = 0 consistently.
template<typename T, typename Tint, typename Tgroup>
bool is_product_zero(int const& index, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::ostream& os) {
  int nOrb = fce.levels[index].l_faces.size();
  int n = fce.pctdi.LinSpa.n;
#ifdef DEBUG_PERFECT_COMPLEX
  {
    size_t tot_dim = fce.boundaries.size();
    os << "PERFCOMP: tot_dim=" << tot_dim << "\n";
    for (size_t i_dim=0; i_dim<tot_dim; i_dim++) {
      FullBoundary<Tint> const& bnd = fce.boundaries[i_dim];
      size_t n_orb = bnd.ll_bound.size();
      os << "PERFCOMP: i_dim=" << i_dim << " n_orb=" << n_orb << "\n";
      for (size_t i_orb=0; i_orb<n_orb; i_orb++) {
        os << "PERFCOMP:   i_orb=" << i_orb << " status=";
        for (auto & ebnd: bnd.ll_bound[i_orb].l_bound) {
          os << " " << ebnd.sign;
        }
        os << "\n";
      }
    }
  }
#endif
  for (int iOrb=0; iOrb<nOrb; iOrb++) {
    PerfectFaceEntry<T, Tint> fe{iOrb, T(1), IdentityMat<Tint>(n)};
    std::vector<PerfectFaceEntry<T, Tint>> chain1{fe};
    std::vector<PerfectFaceEntry<T, Tint>> chain2 = chain_boundary(index, chain1, fce, os);
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: We have chain2\n";
#endif
    std::vector<PerfectFaceEntry<T, Tint>> chain3 = chain_boundary(index+1, chain2, fce, os);
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: We have chain3\n";
#endif
    if (!chain3.empty()) {
#ifdef DEBUG_PERFECT_COMPLEX
      os << "PERFCOMP: |chain1|=" << chain1.size() << "\n";
      os << "PERFCOMP: |chain2|=" << chain2.size() << "\n";
      os << "PERFCOMP: |chain3|=" << chain3.size() << " values=";
      for (auto& fe: chain3) {
        os << " " << fe.value;
      }
      os << "\n";
      os << "PERFCOMP: not zero at i=" << index << " iOrb=" << iOrb << "\n";
#endif
      return false;
    }
  }
  return true;
}

template<typename T, typename Tint, typename Tgroup>
bool are_product_zeros(FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::ostream& os) {
  int dim_spa = fce.pctdi.LinSpa.ListMat.size();
  for (int index=0; index<dim_spa-2; index++) {
    bool test = is_product_zero(index, fce, os);
    if (!test) {
      return false;
    }
  }
  return true;
}

template<typename T, typename Tint, typename Tgroup>
struct ComplexBuilder {
private:
  std::unordered_map<MyMatrix<Tint>, size_t> map_ext_set;
  int index;
  FullComplexEnumeration<T,Tint,Tgroup> const& fce;
  std::ostream& os;
public:
  std::vector<PerfectFace<Tint>> faces;
  ComplexBuilder(int _index, FullComplexEnumeration<T,Tint,Tgroup> const& _fce, std::ostream& _os) : index(_index), fce(_fce), os(_os) {
  }
  void f_insert(int const& iOrb, MyMatrix<Tint> const& M) {
    FacePerfectComplex<T,Tint,Tgroup> const& face = fce.levels[index].l_faces[iOrb];
    MyMatrix<Tint> const& EXT1 = face.EXT;
    MyMatrix<Tint> EXT2 = EXT1 * M;
    MyMatrix<Tint> EXT3 = tot_set(EXT2);
    size_t& idx = map_ext_set[EXT3];
    if (idx == 0) {
      idx = map_ext_set.size();
      PerfectFace<Tint> pf{iOrb, M};
      faces.emplace_back(std::move(pf));
    }
  }
  int dimension() const {
    return faces.size();
  }
  std::vector<PerfectFace<Tint>> const& get_faces() const {
    return faces;
  }
  // The position and sign if the cell is present, nothing otherwise.
  std::optional<std::pair<size_t, int>> find_position(int const& iOrb, MyMatrix<Tint> const& M) const {
    FacePerfectComplex<T,Tint,Tgroup> const& face = fce.levels[index].l_faces[iOrb];
    MyMatrix<Tint> EXT2 = face.EXT * M;
    MyMatrix<Tint> EXT3 = tot_set(EXT2);
    auto iter = map_ext_set.find(EXT3);
    if (iter == map_ext_set.end()) {
      return {};
    }
    size_t idx = iter->second;
    MyMatrix<Tint> t = faces[idx - 1].M * Inverse(M);
    int sign = get_face_orientation(face.EXT, fce.pctdi.LinSpa.ListMat, face.or_info, t);
    std::pair<size_t, int> pair{idx - 1, sign};
    return pair;
  }
  std::pair<size_t, int> get_position(int const& iOrb, MyMatrix<Tint> const& M) const {
    FacePerfectComplex<T,Tint,Tgroup> const& face = fce.levels[index].l_faces[iOrb];
    MyMatrix<Tint> const& EXT1 = face.EXT;
    OrientationInfo const& or_info = face.or_info;
    std::vector<MyMatrix<T>> const& ListMat = fce.pctdi.LinSpa.ListMat;
    MyMatrix<Tint> EXT2 = EXT1 * M;
    MyMatrix<Tint> EXT3 = tot_set(EXT2);
#ifdef SANITY_CHECK_PERFECT_COMPLEX
    if (!map_ext_set.contains(EXT3)) {
      std::cerr << "PERFCOMP: We fail to find EXT3 in map_ext_set\n";
      std::cerr << "PERFCOMP: |map_ext_set|=" << map_ext_set.size() << "\n";
      std::unordered_map<int, size_t> map_siz;
      for (auto & kv: map_ext_set) {
        map_siz[kv.first.rows()] += 1;
      }
      for (auto & kv: map_siz) {
        std::cerr << "size " << kv.first << " attained " << kv.second << " times\n";
      }
      throw TerminalException{1};
    }
#endif
    size_t idx = map_ext_set.at(EXT3);
    MyMatrix<Tint> t = faces[idx - 1].M * Inverse(M);;
    int sign = get_face_orientation(EXT1, ListMat, or_info, t);
    size_t pos = idx - 1;
    return {pos, sign};
  }
};



template<typename Tint>
struct TopPerfectCone {
  int i_perfect;
  MyMatrix<Tint> M;
};


/*
  The options of the covering method. By default the covering grows by
  whole rings of neighbors and the eliminations are not bounded. With
  guided_growth it grows first by the cones around the obstruction to the
  solution (see partial_contracting_homotopy_specified), and with
  clean_failure a CoveringFailure is thrown when an exact elimination needs
  more than max_entries_exact entries or the covering more than max_top
  cones, instead of using the memory or stopping the program.
 */
struct CoveringOptions {
  bool guided_growth = false;
  bool clean_failure = false;
  size_t max_entries_exact = std::numeric_limits<size_t>::max();
  size_t max_top = 20000;
  // The largest number of unknowns of a system, beyond which the covering
  // fails (with clean_failure).
  size_t max_unknowns = std::numeric_limits<size_t>::max();
  // Whether the L1 solver (floating point, then exact on the support) is
  // tried before the exact elimination: the elimination can blow up in
  // memory by the growth of the coefficients, which max_entries_exact does
  // not see.
  bool l1_first = false;
  // The iterations of the L1 solver (yall1) when l1_first is set.
  int max_l1_iter = 99999;
};

struct CoveringFailure {
  std::string message;
};

/*
  The L1 solution of x A = b: the support is found by yall1 in floating
  point and the system is then solved exactly on that support by the
  budgeted sparse elimination (the dense solve of AMP_SolutionSparseSystem
  builds matrices of the size of the equations squared). Nothing is
  returned if no exact solution is found on the support.
 */
template<typename T>
std::optional<MyVector<T>> l1_support_solve(MySparseMatrix<T> const& SpMat, MyVector<T> const& Bvect,
                                            size_t const& max_entries, int const& maxit, std::ostream& os) {
  MySparseMatrix<double> SpMat_d = UniversalSparseMatrixConversion<double,T>(SpMat);
  MyVector<double> Bvect_d = UniversalVectorConversion<double,T>(Bvect);
  MyVector<double> x_out = AMP_SolutionSparseSystem_d(SpMat_d, Bvect_d, maxit, os);
  SparseSolveResult<T> res = SparseSolutionMat_L1Support(SpMat, Bvect, x_out, {1e-4}, max_entries, os);
  if (res.status != SparseSolveStatus::Solved) {
    return {};
  }
  return res.sol;
}

/*
  chain is of index "index" and we are looking for a chain of index "index-1" which induces it.
  By index we mean of course, the index in the list, not the dimension
  ----
  Here we try to solve the equation in a specific set of top dimensional cells.
 */
template<typename T, typename Tint, typename Tgroup>
std::optional<std::vector<PerfectFaceEntry<T, Tint>>> partial_contracting_homotopy_specified(int const& index, std::vector<PerfectFaceEntry<T, Tint>> const& chain, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::vector<TopPerfectCone<Tint>> const& l_top, std::function<bool(MyMatrix<Tint> const&)> const& f_filter, std::ostream& os, std::optional<std::reference_wrapper<std::vector<PerfectFace<Tint>>>> const& l_obstruction = {}, CoveringOptions const& options = CoveringOptions()) {
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_specified, step 1, index=" << index << "\n";
#endif
  ComplexBuilder<T,Tint,Tgroup> cb1(index-1, fce, os);
  ComplexBuilder<T,Tint,Tgroup> cb2(index, fce, os);
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_specified, step 2 |l_top|=" << l_top.size() << "\n";
#endif
  for (auto &top: l_top) {
    int i_perfect = top.i_perfect;
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: partial_contracting_homotopy_specified, step 2.1 |ll_faces[index-1]|=" << fce.l_topdims[i_perfect].ll_faces[index-1].size() << "\n";
    os << "PERFCOMP: partial_contracting_homotopy_specified, step 2.1 |ll_faces[index]|=" << fce.l_topdims[i_perfect].ll_faces[index].size() << "\n";
#endif
    for (auto & face1: fce.l_topdims[i_perfect].ll_faces[index-1]) {
      int iOrb = face1.iOrb;
      MyMatrix<Tint> M = face1.M * top.M;
      MyMatrix<Tint> EXT = fce.levels[index-1].l_faces[iOrb].EXT * M;
      if (f_filter(EXT)) {
        cb1.f_insert(iOrb, M);
      }
    }
    for (auto & face2: fce.l_topdims[i_perfect].ll_faces[index]) {
      int iOrb = face2.iOrb;
      MyMatrix<Tint> M = face2.M * top.M;
      MyMatrix<Tint> EXT = fce.levels[index].l_faces[iOrb].EXT * M;
      if (f_filter(EXT)) {
        cb2.f_insert(iOrb, M);
      }
    }
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_specified, step 3\n";
#endif
  int dim1 = cb1.dimension();
  int dim2 = cb2.dimension();
  if (options.clean_failure && static_cast<size_t>(dim1) > options.max_unknowns) {
    throw CoveringFailure{"a covering system has " + std::to_string(dim1) + " unknowns, more than " +
                          std::to_string(options.max_unknowns)};
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_specified, step 4, dim1=" << dim1 << " dim2=" << dim2 << "\n";
#endif
  // Building the B vector which is solution of XA = B
  // We have nbRow (A) = dim1 and nbCol(A) = dim2;
  int nbRow = dim1;
  int nbCol = dim2;
  MyVector<T> Bvect = ZeroVector<T>(dim2);
  for (auto & fe: chain) {
    std::pair<size_t, int> p = cb2.get_position(fe.iOrb, fe.M);
    Bvect(p.first) = p.second * fe.value; // No duplication allowed in chain.
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_specified, step 5\n";
#endif
  // Now building the differential operator. Every face of a cell of the
  // covering is in the covering, so a face is missing only when f_filter
  // rejects it. If f_filter is closed under taking faces this does not
  // happen; otherwise (e.g. the well rounded cells) the rejected faces are
  // dropped and the system is the one of the quotient complex.
  std::vector<PerfectFace<Tint>> const& faces1 = cb1.get_faces();
  using T2 = Eigen::Triplet<T>;
  std::vector<T2> tripletList;
  for (int i1=0; i1<dim1; i1++) {
    PerfectFace<Tint> const& face1 = faces1[i1];
    int iRow = i1;
    for (auto & ebnd: fce.boundaries[index-1].ll_bound[face1.iOrb].l_bound) {
      MyMatrix<Tint> M = ebnd.M * face1.M;
      std::optional<std::pair<size_t, int>> opt_p = cb2.find_position(ebnd.iOrb, M);
      if (!opt_p) {
#ifdef SANITY_CHECK_PERFECT_COMPLEX
        MyMatrix<Tint> EXT = fce.levels[index].l_faces[ebnd.iOrb].EXT * M;
        if (f_filter(EXT)) {
          std::cerr << "PERFCOMP: A face accepted by the filter is missing from the covering\n";
          throw TerminalException{1};
        }
#endif
        continue;
      }
      std::pair<size_t, int> const& p = *opt_p;
      T value = T(p.second) * T(ebnd.sign);
      int iCol = p.first;
      T2 entry(iRow, iCol, value);
      tripletList.push_back(entry);
    }
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_specified, step 6\n";
#endif
  MySparseMatrix<T> SpMat(nbRow, nbCol);
  SpMat.setFromTriplets(tripletList.begin(), tripletList.end());
  auto count_nz=[](MyVector<T> const& v) -> int {
    int n_nz = 0;
    for (int i=0; i<v.size(); i++) {
      if (v(i) != 0) {
        n_nz += 1;
      }
    }
    return n_nz;
  };
  // The sparsity of the solution matters a lot: the chains found here are
  // the right hand sides of the next level and the coverings they need
  // grow with their support. Three cases:
  // (1) At the vertex level, a right hand side v1 - v2 is solved by a
  //     shortest path of edges (BFS in the covering).
  // (2) Otherwise the system is solved exactly, densely for the small
  //     ones and by sparse elimination otherwise, which also settles the
  //     consistency.
  // (3) A consistent system of moderate size is then passed to the L1
  //     solver (floating point, then exact solve on the support found)
  //     and its solution is kept if it has a smaller support.
  int n_levels = fce.levels.size();
  std::optional<MyVector<T>> opt;
  if (index == n_levels - 1 && chain.size() == 2 && chain[0].value + chain[1].value == 0 && T_abs(chain[0].value) == 1) {
    // The vertices of the edges and the adjacency
    std::vector<std::vector<std::pair<int,int>>> adj(nbCol);
    std::vector<std::vector<int>> edge_vert(nbRow);
    for (auto & t: tripletList) {
      edge_vert[t.row()].push_back(t.col());
    }
    for (int i1=0; i1<nbRow; i1++) {
      std::vector<int> const& lv = edge_vert[i1];
      if (lv.size() == 2 && lv[0] != lv[1]) {
        adj[lv[0]].push_back({lv[1], i1});
        adj[lv[1]].push_back({lv[0], i1});
      }
    }
    int v_start = cb2.get_position(chain[0].iOrb, chain[0].M).first;
    int v_end = cb2.get_position(chain[1].iOrb, chain[1].M).first;
    std::vector<int> prev_edge(nbCol, -1), prev_vert(nbCol, -1);
    std::vector<uint8_t> visited(nbCol, 0);
    std::vector<int> queue{v_start};
    visited[v_start] = 1;
    size_t pos = 0;
    while (pos < queue.size() && !visited[v_end]) {
      int v = queue[pos];
      pos += 1;
      for (auto & e: adj[v]) {
        if (!visited[e.first]) {
          visited[e.first] = 1;
          prev_edge[e.first] = e.second;
          prev_vert[e.first] = v;
          queue.push_back(e.first);
        }
      }
    }
    if (visited[v_end]) {
      std::vector<int> l_edge;
      int v = v_end;
      while (v != v_start) {
        l_edge.push_back(prev_edge[v]);
        v = prev_vert[v];
      }
      // The signs are obtained by solving the (tiny) system on the path.
      MyMatrix<T> Mpath = ZeroMatrix<T>(l_edge.size(), nbCol);
      for (auto & t: tripletList) {
        for (size_t u=0; u<l_edge.size(); u++) {
          if (t.row() == l_edge[u]) {
            Mpath(u, t.col()) += t.value();
          }
        }
      }
      std::optional<MyVector<T>> opt_path = SolutionMat(Mpath, Bvect);
      if (opt_path) {
        MyVector<T> sol = ZeroVector<T>(nbRow);
        for (size_t u=0; u<l_edge.size(); u++) {
          sol(l_edge[u]) = (*opt_path)(u);
        }
        opt = sol;
#ifdef DEBUG_PERFECT_COMPLEX
        os << "PERFCOMP: partial_contracting_homotopy_specified, shortest path of length " << l_edge.size() << "\n";
#endif
      }
    }
    if (!opt) {
      // No path in the covering: more cones are needed.
      return {};
    }
  } else {
    size_t n_ent = static_cast<size_t>(nbRow) * static_cast<size_t>(nbCol);
    size_t max_ent_dense = 40000;
    if (n_ent <= max_ent_dense) {
      MyMatrix<T> Mdense = MyMatrixFromSparseMatrix(SpMat);
      opt = SolutionMat(Mdense, Bvect);
    } else {
      if (options.l1_first && static_cast<size_t>(nbRow) <= 50000) {
        opt = l1_support_solve(SpMat, Bvect, options.max_entries_exact, options.max_l1_iter, os);
      }
    }
    if (!opt && n_ent > max_ent_dense) {
      SparseSolveResult<T> res = SparseSolutionMat_Exact_Budget(SpMat, Bvect, options.max_entries_exact, os);
      if (res.status == SparseSolveStatus::Aborted) {
        if (options.clean_failure) {
          throw CoveringFailure{"the exact elimination of a covering system of " + std::to_string(nbRow) +
                                " x " + std::to_string(nbCol) + " needs more than " +
                                std::to_string(options.max_entries_exact) + " entries"};
        }
        opt = SparseSolutionMat_Exact(SpMat, Bvect, os);
      } else if (res.status == SparseSolveStatus::Solved) {
        opt = res.sol;
      }
    }
    if (!opt) {
      if (l_obstruction) {
        // Where the covering is too small: the cells of index "index"
        // where the least squares residual r = B - X A is large. Since
        // A r = 0 and B r = |r|^2 > 0 it certifies that there is no
        // solution, and its support is where the filling has to go out of
        // the covering. Floating point is enough: it only guides the
        // growth of the covering.
        MySparseMatrix<double> SpMatT_d = UniversalSparseMatrixConversion<double,T>(SpMat).transpose();
        MyVector<double> Bvect_d = UniversalVectorConversion<double,T>(Bvect);
        Eigen::LeastSquaresConjugateGradient<MySparseMatrix<double>> lscg;
        lscg.setMaxIterations(2 * (nbRow + nbCol));
        lscg.compute(SpMatT_d);
        MyVector<double> x_d = lscg.solve(Bvect_d);
        MyVector<double> r_d = Bvect_d - SpMatT_d * x_d;
        double max_r = 0;
        for (int i2=0; i2<nbCol; i2++) {
          max_r = std::max(max_r, std::abs(r_d(i2)));
        }
        for (int i2=0; i2<nbCol; i2++) {
          if (std::abs(r_d(i2)) >= 0.5 * max_r && max_r > 0) {
            l_obstruction->get().push_back(cb2.faces[i2]);
          }
        }
#ifdef DEBUG_PERFECT_COMPLEX
        os << "PERFCOMP: partial_contracting_homotopy_specified, max residual=" << max_r
           << " |obstruction|=" << l_obstruction->get().size() << "\n";
#endif
      }
      return {};
    }
    size_t max_row_l1 = 50000;
    int n_nz_exact = count_nz(*opt);
    if (static_cast<size_t>(nbRow) <= max_row_l1 && n_nz_exact > 1) {
      std::optional<MyVector<T>> opt_l1;
      if (options.l1_first) {
        // The solution comes from the L1 solver already, or the L1 solver
        // failed on this system.
      } else {
        opt_l1 = AMP_SolutionSparseSystem(SpMat, Bvect, os);
      }
      if (opt_l1) {
        int n_nz_l1 = count_nz(*opt_l1);
#ifdef DEBUG_PERFECT_COMPLEX
        os << "PERFCOMP: partial_contracting_homotopy_specified, n_nz exact=" << n_nz_exact << " L1=" << n_nz_l1 << "\n";
#endif
        if (n_nz_l1 < n_nz_exact) {
          opt = opt_l1;
        }
      }
    }
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_specified, step 7\n";
#endif
  MyVector<T> const& eSol1 = *opt;

  std::vector<PerfectFaceEntry<T, Tint>> chain_ret;
  for (int i1=0; i1<dim1; i1++) {
    T val = eSol1(i1);
    if (val != 0) {
      PerfectFace<Tint> const& face1 = faces1[i1];
      PerfectFaceEntry<T,Tint> ent{face1.iOrb, val, face1.M};
      chain_ret.push_back(ent);
    }
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_specified, step 8\n";
#endif
  return chain_ret;
}






/*
  The covering starts from the top dimensional cells containing the cells
  of the chain and from the cells of l_top_seed (e.g. cells met by a
  geometric filling), and grows by adjacency until a solution is found.
 */
template<typename T, typename Tint, typename Tgroup>
std::vector<PerfectFaceEntry<T, Tint>> partial_contracting_homotopy_kernel(int const& index, std::vector<PerfectFaceEntry<T, Tint>> const& chain, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::function<bool(MyMatrix<Tint> const&)> const& f_filter, std::vector<TopPerfectCone<Tint>> const& l_top_seed, CoveringOptions const& options, std::ostream& os) {
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_kernel, step 1\n";
#endif
  std::unordered_set<MyMatrix<Tint>> set_ext;
  std::vector<MyMatrix<Tint>> list_ext;
  std::vector<TopPerfectCone<Tint>> l_top; // The covering top dimensional cells.
  auto f_insert=[&](TopPerfectCone<Tint> const& tpc) -> void {
    MyMatrix<Tint> EXT = fce.pctdi.l_perfect[tpc.i_perfect].EXT * tpc.M;
    MyMatrix<Tint> EXTcan = tot_set(EXT);
    if (set_ext.insert(EXTcan).second) {
      l_top.push_back(tpc);
    }
  };
  for (auto & pfe: chain) {
    std::vector<triple<Tint>> const& l_triple = fce.levels[index].l_faces[pfe.iOrb].l_triple;
    int i_perfect = l_triple[0].iCone;
    MyMatrix<Tint> M = l_triple[0].eMat * pfe.M;
    TopPerfectCone<Tint> tpc{i_perfect, M};
    f_insert(tpc);
  }
  for (auto & tpc: l_top_seed) {
    f_insert(tpc);
  }
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy_kernel, step 2 |l_top|=" << l_top.size() << "\n";
#endif
  size_t start = 0;
  // The covering grows exponentially with the flowering, so a runaway
  // search (for a chain which is not a boundary in the filtered complex)
  // is stopped rather than exhausting the memory.
  size_t max_top = options.max_top;
  while(true) {
    // A covering beyond the budget is not even built (a ring of neighbors
    // can multiply its size).
    if (options.clean_failure && l_top.size() > max_top) {
      throw CoveringFailure{"no solution found with at most " + std::to_string(max_top) + " covering cones"};
    }
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: partial_contracting_homotopy_kernel, start=" << start << "\n";
#endif
    std::vector<PerfectFace<Tint>> l_obstruction;
    std::optional<std::reference_wrapper<std::vector<PerfectFace<Tint>>>> opt_obstruction;
    if (options.guided_growth) {
      opt_obstruction = std::ref(l_obstruction);
    }
    std::optional<std::vector<PerfectFaceEntry<T, Tint>>> opt = partial_contracting_homotopy_specified(index, chain, fce, l_top, f_filter, os, opt_obstruction, options);
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: partial_contracting_homotopy_kernel, we have opt\n";
#endif
    if (opt) {
      return *opt;
    }
    size_t len = l_top.size();
    if (len > max_top) {
      if (options.clean_failure) {
        throw CoveringFailure{"no solution found with " + std::to_string(len) + " covering cones"};
      }
      std::cerr << "PERFCOMP: partial_contracting_homotopy_kernel, no solution found with " << len << " covering cones\n";
      throw TerminalException{1};
    }
    // The guided growth: the perfect cones containing the cells of the
    // obstruction. If it brings nothing new, the whole ring of neighbors.
    for (auto & pf: l_obstruction) {
      for (auto & t: fce.levels[index].l_faces[pf.iOrb].l_triple) {
        TopPerfectCone<Tint> tpc{static_cast<int>(t.iCone), t.eMat * pf.M};
        f_insert(tpc);
      }
    }
#ifdef DEBUG_PERFECT_COMPLEX
    os << "PERFCOMP: partial_contracting_homotopy_kernel, guided growth " << len << " -> " << l_top.size() << "\n";
#endif
    if (l_top.size() > len) {
      continue;
    }
    for (size_t u=start; u<len; u++) {
      int i_perfect = l_top[u].i_perfect;
      // All the neighbors are needed, not just one per orbit of facets.
      for (auto & sing_adj: fce.pctdi.l_perfect[i_perfect].full_adjacencies(os)) {
        int j_perfect = sing_adj.jCone;
        MyMatrix<Tint> M = sing_adj.eMat * l_top[u].M;
        TopPerfectCone<Tint> tpc{j_perfect, M};
        f_insert(tpc);
      }
    }
    start = len;
  }
}


template<typename T, typename Tint, typename Tgroup>
std::vector<PerfectFaceEntry<T, Tint>> partial_contracting_homotopy_kernel(int const& index, std::vector<PerfectFaceEntry<T, Tint>> const& chain, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::function<bool(MyMatrix<Tint> const&)> const& f_filter, std::ostream& os) {
  std::vector<TopPerfectCone<Tint>> l_top_seed;
  CoveringOptions options;
  return partial_contracting_homotopy_kernel(index, chain, fce, f_filter, l_top_seed, options, os);
}

/*
  The partial contracting homotopy: for a cycle chain (d(chain) = 0)
  of index "index", a chain x of index "index-1" with d(x) = chain.
  The solution is searched among the cells accepted by f_filter (which
  must accept the cells of the chain and be closed under taking faces,
  e.g. the cells whose vectors lie in a given subspace).
 */
template<typename T, typename Tint, typename Tgroup>
std::vector<PerfectFaceEntry<T, Tint>> partial_contracting_homotopy(int const& index, std::vector<PerfectFaceEntry<T, Tint>> const& chain, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::function<bool(MyMatrix<Tint> const&)> const& f_filter, std::ostream& os) {
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy, step 1\n";
#endif
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  // At the last level (the vertices) there is no boundary to check.
  if (index < static_cast<int>(fce.boundaries.size())) {
    std::vector<PerfectFaceEntry<T, Tint>> chain3 = chain_boundary(index, chain, fce, os);
    if (!chain3.empty()) {
      std::cerr << "PERFCOMP: The chain should have a zero boundary\n";
      throw TerminalException{1};
    }
  }
#endif
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy, step 2\n";
#endif
  std::vector<PerfectFaceEntry<T, Tint>> x = partial_contracting_homotopy_kernel(index, chain, fce, f_filter, os);
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy, step 3 |x|=" << x.size() << "\n";
#endif
#ifdef SANITY_CHECK_PERFECT_COMPLEX
  std::vector<PerfectFaceEntry<T, Tint>> x_img = chain_boundary(index - 1, x, fce, os);
  if (!is_equal_chain(x_img, chain, index, fce, os)) {
    std::cerr << "PERFCOMP: The proposed partial contracting homotopy is not a solution\n";
    throw TerminalException{1};
  }
#endif
#ifdef DEBUG_PERFECT_COMPLEX
  os << "PERFCOMP: partial_contracting_homotopy, step 4\n";
#endif
  return x;
}

template<typename T, typename Tint, typename Tgroup>
std::vector<PerfectFaceEntry<T, Tint>> partial_contracting_homotopy(int const& index, std::vector<PerfectFaceEntry<T, Tint>> const& chain, FullComplexEnumeration<T,Tint,Tgroup> const& fce, std::ostream& os) {
  std::function<bool(MyMatrix<Tint> const&)> f_filter = [](MyMatrix<Tint> const&) -> bool {
    return true;
  };
  return partial_contracting_homotopy(index, chain, fce, f_filter, os);
}

template <typename T, typename Tint, typename Tgroup>
FullComplexEnumeration<T, Tint, Tgroup> get_full_complex_enumeration_kernel(LinSpaceMatrix<T> const& LinSpa,
                                                                            PerfectComplexOptions const& pco,
                                                                            std::ostream& os) {
  using TintGroup = typename Tgroup::Tint;
  if (pco.compute_boundary && !pco.compute_complex) {
    std::cerr << "PERFCOMP: compute_boundary requires compute_complex\n";
    throw TerminalException{1};
  }
  int n = LinSpa.n;
  int dimEXT = LinSpa.ListMat.size();
  PolyHeuristicSerial<TintGroup> AllArr =
      AllStandardHeuristicSerial<T, TintGroup>(dimEXT, os);
  //
  RecordDualDescOperation<T, Tgroup> rddo(AllArr, os);
  bool keep_generators = false;
  bool reduce_gram_matrix = false;
  DataPerfectTspace<T, Tint, Tgroup> data{
      LinSpa, OnlineHierarchicalMatrixReduction<Tint>(n, std::cerr),
      keep_generators, reduce_gram_matrix, std::move(rddo)};
  using Tdata = DataPerfectTspaceFunc<T, Tint, Tgroup>;
  Tdata data_func{std::move(data)};
  using Tobj = typename Tdata::Tobj;
  using TadjO = typename Tdata::TadjO;
  using Tout = DatabaseEntry_Serial<Tobj, TadjO>;
  auto f_incorrect = [&]([[maybe_unused]] Tobj const &x) -> bool {
    return false;
  };
  int max_runtime_second = 0;
  std::optional<std::vector<Tout>> opt_l_tot =
      EnumerateAndStore_Serial<Tdata, decltype(f_incorrect)>(
          data_func, f_incorrect, max_runtime_second);
  std::vector<Tout> l_tot =
      unfold_opt(std::move(opt_l_tot),
                 "EnumerateAndStore_Serial (perfect complex)");
  os << "|l_tot|=" << l_tot.size() << "\n";
  FullComplexEnumeration<T, Tint, Tgroup> fce = full_perfect_complex_enumeration(l_tot, LinSpa, pco, os);
  if (pco.compute_boundary) {
    bool test = are_product_zeros(fce, os);
    os << "are_product_zeros, test=" << GAP_logical(test) << "\n";
    // The complex is not returned (and thus not cached) if the
    // boundaries are not a complex.
    if (!test) {
      std::cerr << "PERFCOMP: the products of successive boundary maps are not zero\n";
      throw TerminalException{1};
    }
  } else {
    os << "no boundary available\n";
  }
  return fce;
}

template <typename T, typename Tint, typename Tgroup>
bool is_correct_fce(FullComplexEnumeration<T, Tint, Tgroup> const& fce,
                    LinSpaceMatrix<T> const& LinSpa,
                    PerfectComplexOptions const& pco) {
  if (!LinSpaceMatrixEqual(LinSpa, fce.pctdi.LinSpa)) {
    return false;
  }
  if (!PerfectComplexOptionsEqual(pco, fce.pctdi.pco)) {
    return false;
  }
  return true;
}

// The complex read from CacheFile if it holds the one of (LinSpa, pco),
// otherwise computed and written there. CacheFile = "none" for no cache.
template <typename T, typename Tint, typename Tgroup>
FullComplexEnumeration<T, Tint, Tgroup> get_full_complex_enumeration(LinSpaceMatrix<T> const& LinSpa,
                                                                     PerfectComplexOptions const& pco,
                                                                     std::string const& CacheFile,
                                                                     std::ostream& os) {
  if (CacheFile == "none") {
    return get_full_complex_enumeration_kernel<T,Tint,Tgroup>(LinSpa, pco, os);
  }
  if (FILE_IsExistingFile(CacheFile)) {
    FullComplexEnumeration<T, Tint, Tgroup> fce = read_fce_from_file<T,Tint,Tgroup>(CacheFile);
    if (is_correct_fce(fce, LinSpa, pco)) {
      return fce;
    }
  }
  FullComplexEnumeration<T, Tint, Tgroup> fce = get_full_complex_enumeration_kernel<T,Tint,Tgroup>(LinSpa, pco, os);
  write_fce_to_file(CacheFile, fce);
  return fce;
}

// clang-format off
#endif  // SRC_PERFECT_PERFECT_COMPLEX_H_
// clang-format on
