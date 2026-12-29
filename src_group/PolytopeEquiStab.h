// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GROUP_POLYTOPEEQUISTAB_H_
#define SRC_GROUP_POLYTOPEEQUISTAB_H_

/*
  The code for working with polytope, canonical ordering of
  their vertices stabilizer.

  This is based on WeightMatrix and WeightMatrixSpecified
  codes.

  Other specific interest:
  ---Computing the integral stabilizers and computing the
  integral equivalence.
  ---Computing the integral subgroup rightcoset computations.
  ---For centrally symmetric polytope, implement the
  absolute value trick.

 */

// clang-format off
#include "MAT_MatrixInt.h"
#include "Timings.h"
#include "WeightMatrix.h"
#include "WeightMatrixLimited.h"
#include "WeightMatrixSpecified.h"
#include <limits>
#include <optional>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_POLYTOPE_EQUI_STAB
#define DEBUG_LIN_POLYTOPE_INTEGRAL_WMAT
#define DEBUG_POLYTOPE_EQUI_STAB_TRACK_ISOMORPHISM
#endif

#ifdef DISABLE_DEBUG_POLYTOPE_EQUI_STAB
#undef DEBUG_POLYTOPE_EQUI_STAB
#endif

#ifdef DISABLE_DEBUG_LIN_POLYTOPE_INTEGRAL_WMAT
#undef DEBUG_LIN_POLYTOPE_INTEGRAL_WMAT
#endif

#ifdef DISABLE_DEBUG_POLYTOPE_EQUI_STAB_TRACK_ISOMORPHISM
#undef DEBUG_POLYTOPE_EQUI_STAB_TRACK_ISOMORPHISM
#endif

#ifdef TIMINGS
#define TIMINGS_POLYTOPE_EQUI_STAB
#define TIMINGS_LIN_POLYTOPE_INTEGRAL_WMAT
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_POLYTOPE_EQUI_STAB
#define SANITY_CHECK_THRESHOLD_SCHEME
// #define SANITY_CHECK_THRESHOLD_SUBSET_SCHEME_STAB
// #define SANITY_CHECK_THRESHOLD_SUBSET_SCHEME_CANONIC
#endif

// TEST_GROUP_THRESHOLD lowers the threshold, so that the subset method is
// exercised by the small cases of the tests (THRESHOLD_INDIVIDUALIZATION_STAB
// is in WeightMatrixSpecified.h).
#ifdef TEST_GROUP_THRESHOLD
static const size_t THRESHOLD_USE_SUBSET_SCHEME_STAB = 100;
#else
static const size_t THRESHOLD_USE_SUBSET_SCHEME_STAB = 1000;
#endif
static const size_t THRESHOLD_USE_SUBSET_SCHEME_CANONIC = 1000;

static const size_t THRESHOLD_USE_SUBSET_SCHEME_TEST_CANONIC = 2;

//
// Equivalence of subsets and stabilizer of a WeightMatrix
//

template <typename T, typename Telt, typename Tidx_value>
std::optional<Telt>
TestEquivalenceSubset(WeightMatrix<true, T, Tidx_value> const &WMat,
                      Face const &f1, Face const &f2, std::ostream &os) {
  using Tidx = typename Telt::Tidx;
  size_t siz = WMat.GetWeightSize();
  size_t n = WMat.rows();
  auto g = [&](Face const &f, size_t iRow, size_t iCol) -> int {
    if (iRow < n && iCol < n)
      return WMat.GetValue(iRow, iCol);
    if (iRow == n && iCol == n)
      return siz + 2;
    if (iRow == n) {
      // Thus iCol < n.
      if (f[iCol] == 0)
        return siz;
      else
        return siz + 1;
    }
    // Last case: Necessarily we have iCol == n && iRow < n
    if (f[iRow] == 0)
      return siz;
    else
      return siz + 1;
  };
  WeightMatrix<true, int, Tidx_value> WMat1(
      n + 1, [&](size_t iRow, size_t iCol) -> int { return g(f1, iRow, iCol); },
      os);
  WeightMatrix<true, int, Tidx_value> WMat2(
      n + 1, [&](size_t iRow, size_t iCol) -> int { return g(f2, iRow, iCol); },
      os);
  std::optional<Telt> test =
      TestEquivalenceWeightMatrix_norenorm_perm<int, Telt>(WMat1, WMat2, os);
  if (!test)
    return {};
  Telt const &eElt = *test;
  std::vector<Tidx> eList(n);
  for (size_t i = 0; i < n; i++) {
    Tidx eVal = OnPoints(i, eElt);
    eList[i] = eVal;
  }
  Telt fElt(std::move(eList));
  return fElt;
}

template <typename T, typename Tgroup, typename Tidx_value>
Tgroup StabilizerSubset(WeightMatrix<true, T, Tidx_value> const &WMat,
                        Face const &f, std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
  using Tgr = GraphListAdj;
  size_t siz = WMat.GetWeightSize();
  size_t n = WMat.rows();
  auto g = [&](size_t iRow, size_t iCol) -> int {
    if (iRow < n && iCol < n)
      return WMat.GetValue(iRow, iCol);
    if (iRow == n && iCol == n)
      return siz + 2;
    if (iRow == n) {
      if (f[iCol] == 0)
        return siz;
      else
        return siz + 1;
    }
    // Last case: Necessarily we have iCol == n && iRow < n
    if (f[iRow] == 0)
      return siz;
    else
      return siz + 1;
  };
  WeightMatrix<true, int, Tidx_value> WMatW(n + 1, g, os);
  Tgroup GRP = GetStabilizerWeightMatrix<T, Tgr, Tgroup, Tidx_value>(WMatW, os);
  std::vector<Telt> ListPerm;
  for (auto &ePerm : GRP.GeneratorsOfGroup()) {
    std::vector<Tidx> eList(n);
    for (size_t i = 0; i < n; i++)
      eList[i] = OnPoints(i, ePerm);
    ListPerm.push_back(Telt(eList));
  }
  return Tgroup(ListPerm, n);
}

//
// The basic of EXT functionality
//

template <typename T> MyMatrix<T> Kernel_GetQmatrix(MyMatrix<T> const &TheEXT) {
  static_assert(is_ring_field<T>::value, "Requires T to be a field");
  size_t nbRow = TheEXT.rows();
  size_t nbCol = TheEXT.cols();
  MyMatrix<T> QMat(nbCol, nbCol);
  for (size_t iCol = 0; iCol < nbCol; iCol++) {
    for (size_t jCol = iCol; jCol < nbCol; jCol++) {
      T eSum(0);
      for (size_t iRow = 0; iRow < nbRow; iRow++)
        AddMul(eSum, TheEXT(iRow, jCol), TheEXT(iRow, iCol));
      QMat(iCol, jCol) = eSum;
      QMat(jCol, iCol) = eSum;
    }
  }
  return Inverse_destroy(QMat);
}

template <typename T>
  requires(is_ring_field<T>::value)
inline MyMatrix<T> GetQmatrix(MyMatrix<T> const &TheEXT,
                              [[maybe_unused]] std::ostream &os) {
  return Kernel_GetQmatrix(TheEXT);
}

template <typename T>
  requires(!is_ring_field<T>::value)
inline MyMatrix<T> GetQmatrix(MyMatrix<T> const &TheEXT,
                              [[maybe_unused]] std::ostream &os) {
  using Tfield = typename overlying_field<T>::field_type;
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  SecondTime time;
#endif

  MyMatrix<Tfield> TheEXT_F = UniversalMatrixConversion<Tfield, T>(TheEXT);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: UniversalMatrixConversion1|=" << time << "\n";
#endif

  MyMatrix<Tfield> Q_F = Kernel_GetQmatrix(TheEXT_F);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: Kernel_GetQmatrix|=" << time << "\n";
#endif

  MyMatrix<Tfield> Q_F_red = RemoveFractionMatrix(Q_F);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: RemoveFractionMatrix|=" << time << "\n";
#endif

  MyMatrix<T> RetMat = UniversalMatrixConversion<T, Tfield>(Q_F_red);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: UniversalMatrixConversion2|=" << time << "\n";
#endif
  return RetMat;
}

template <typename T>
MyMatrix<T> GetQmatrix_NotFullRank(MyMatrix<T> const &TheEXT,
                                   std::ostream &os) {
  std::vector<int> eList = ColumnReductionSet(TheEXT);
  int len = eList.size();
  int n_cols = TheEXT.cols();
  MyMatrix<T> TheEXT_red = SelectColumn(TheEXT, eList);
  MyMatrix<T> Qmat_red = GetQmatrix(TheEXT_red, os);
  MyMatrix<T> Qmat = ZeroMatrix<T>(n_cols, n_cols);
  for (int i = 0; i < len; i++) {
    int i2 = eList[i];
    for (int j = 0; j < len; j++) {
      int j2 = eList[j];
      Qmat(i2, j2) = Qmat_red(i, j);
    }
  }
  return Qmat;
}

template <typename T, typename Tidx, typename Treturn, typename F>
Treturn FCT_EXT_Qinput(MyMatrix<T> const &TheEXT, MyMatrix<T> const &Qinput,
                       F f) {
  uint64_t nbRow = TheEXT.rows();
  uint64_t max_val = std::numeric_limits<Tidx>::max();
  if (nbRow > max_val) {
    std::cerr
        << "PES: Error in FCT_EXT_Qinput due to too small coefficient range\n";
    std::cerr << "PES: nbRow=" << nbRow
              << " std::numeric_limits<Tidx>::max()=" << max_val << "\n";
    throw TerminalException{1};
  }
  size_t nbCol = TheEXT.cols();
  using Tfield = typename overlying_field<T>::field_type;
  MyVector<T> V(nbCol);
  MyVector<T> Vtr(nbCol);
  // Functions for computing the weighted matrix entries.
  auto f1 = [&](size_t iRow) -> void {
    for (size_t iCol = 0; iCol < nbCol; iCol++) {
      T eSum(0);
      for (size_t jCol = 0; jCol < nbCol; jCol++)
        AddMul(eSum, Qinput(iCol, jCol), TheEXT(iRow, jCol));
      V(iCol) = eSum;
    }
  };
  auto f2 = [&](size_t jRow) -> T {
    T eSum(0);
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      AddMul(eSum, V(iCol), TheEXT(jRow, iCol));
    return eSum;
  };
  // The transposed weights: f1tr(i) then f2tr(j) gives the f1(j) then f2(i)
  // value, so Qinput enters transposed. It only differs from f1 when Qinput
  // is not symmetric.
  auto f1tr = [&](size_t iRow) -> void {
    for (size_t iCol = 0; iCol < nbCol; iCol++) {
      T eSum(0);
      for (size_t jCol = 0; jCol < nbCol; jCol++)
        AddMul(eSum, Qinput(jCol, iCol), TheEXT(iRow, jCol));
      Vtr(iCol) = eSum;
    }
  };
  auto f2tr = [&](size_t jRow) -> T {
    T eSum(0);
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      AddMul(eSum, Vtr(iCol), TheEXT(jRow, iCol));
    return eSum;
  };
  // Preemptive check that the subset is adequate
  auto f3 = [&](std::vector<Tidx> const &Vsubset) -> bool {
    return IsSubsetFullRank<T, Tfield, Tidx>(TheEXT, Vsubset);
  };
  // Extension of the partial automorphism
  auto f4 = [&](const std::vector<Tidx> &Vsubset, const std::vector<Tidx> &Vin,
                const std::vector<std::vector<Tidx>> &ListBlocks)
      -> DataMapping<Tidx> {
    std::optional<MyMatrix<Tfield>> test1 =
        FindMatrixTransformationTest_Subset<T, Tfield, Tidx>(TheEXT, Vsubset,
                                                             Vin);
    Face block_status(ListBlocks.size());
    if (!test1)
      return {false, block_status, {}};
    return RepresentVertexPermutationTest_Blocks<T, Tfield, Tidx>(
        TheEXT, *test1, Vsubset, Vin, ListBlocks);
  };
  // Extension of the partial canonicalization
  auto f5 = [&](std::vector<Tidx> const &Vsubset,
                std::vector<Tidx> const &PartOrd) -> std::vector<Tidx> {
    return ExtendPartialCanonicalization<T, Tfield, Tidx>(TheEXT, Vsubset,
                                                          PartOrd);
  };
  bool is_symm = IsSymmetricMatrix(Qinput);
  return f(nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, is_symm);
}

template <typename T, typename Tidx, typename Treturn, typename F>
Treturn FCT_EXT_Qinv(MyMatrix<T> const &TheEXT, F f, std::ostream &os) {
  MyMatrix<T> Qmat = GetQmatrix(TheEXT, os);
  return FCT_EXT_Qinput<T, Tidx, Treturn, decltype(f)>(TheEXT, Qmat, f);
}

template <typename T, typename Tfield, typename Tidx>
std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>>
IsomorphismFromCanonicReord(const MyMatrix<T> &EXT1, const MyMatrix<T> &EXT2,
                            const std::vector<Tidx> &CanonicReord1,
                            const std::vector<Tidx> &CanonicReord2,
                            std::ostream &os) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: IsomorphismFromCanonicReord, begin\n";
#endif
  if (EXT1.rows() != EXT2.rows()) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
    os << "PES: IsomorphismFromCanonicReord, false by "
          "EXT1.rows()<>EXT2.rows()\n";
#endif
    return {};
  }
  size_t nbRow = EXT1.rows();
  // Building the combinatorial equivalence
  std::vector<Tidx> ListIdx(nbRow);
  for (size_t idx = 0; idx < nbRow; idx++)
    ListIdx[CanonicReord1[idx]] = CanonicReord2[idx];
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: IsomorphismFromCanonicReord, We have ListIdx\n";
#endif
  // Building the matrix equivalence
  MyMatrix<Tfield> Basis1 =
      GetBasisFromOrdering<T, Tfield, Tidx>(EXT1, CanonicReord1);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: IsomorphismFromCanonicReord, We have Basis1=\n";
  WriteMatrix(os, Basis1);
#endif
  MyMatrix<Tfield> Basis2 =
      GetBasisFromOrdering<T, Tfield, Tidx>(EXT2, CanonicReord2);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: IsomorphismFromCanonicReord, We have Basis2=\n";
  WriteMatrix(os, Basis2);
#endif
  MyMatrix<Tfield> P = Inverse(Basis1) * Basis2;
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: IsomorphismFromCanonicReord, We have P\n";
#endif
  // Now testing the obtained mappings
  bool test = CheckEquivalence(EXT1, EXT2, ListIdx, P, os);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: IsomorphismFromCanonicReord, test=" << test << "\n";
#endif
  if (!test) {
    // We fail the polytope equivalence
    return {};
  }
  std::pair<std::vector<Tidx>, MyMatrix<Tfield>> IsoInfo{ListIdx, P};
  return IsoInfo;
}

template <typename T, typename Tfield, typename Tidx>
std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>>
IsomorphismFromCanonicReord_GramMat(const MyMatrix<T> &EXT1,
                                    const MyMatrix<T> &GramMat1,
                                    const MyMatrix<T> &EXT2,
                                    const MyMatrix<T> &GramMat2,
                                    const std::vector<Tidx> &CanonicReord1,
                                    const std::vector<Tidx> &CanonicReord2,
                                    std::ostream &os) {
  size_t nbRow = EXT1.rows();
  // Building the combinatorial equivalence
  std::vector<Tidx> ListIdx(nbRow);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: |EXT1|=" << EXT1.rows() << " |EXT2|=" << EXT2.rows() << "\n";
  os << "PES: |CanonicRedord1|=" << CanonicReord1.size()
     << " |CanonicReord2|=" << CanonicReord2.size() << "\n";
  os << "PES: |GramMat1|=" << GramMat1.rows() << " / " << GramMat1.cols()
     << "\n";
  os << "PES: |GramMat2|=" << GramMat2.rows() << " / " << GramMat2.cols()
     << "\n";
#endif
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
  if (nbRow != CanonicReord1.size()) {
    std::cerr << "PES: nbRow=" << nbRow
              << " |CanonicReord1|=" << CanonicReord1.size() << "\n";
    std::cerr << "PES: CanonicReord1 should be of length nbRow\n";
    throw TerminalException{1};
  }
  if (nbRow != CanonicReord2.size()) {
    std::cerr << "PES: nbRow=" << nbRow
              << " |CanonicReord2|=" << CanonicReord2.size() << "\n";
    std::cerr << "PES: CanonicReord2 should be of length nbRow\n";
    throw TerminalException{1};
  }
#endif
  for (size_t idx = 0; idx < nbRow; idx++) {
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
    size_t pos = static_cast<size_t>(CanonicReord1[idx]);
    if (pos >= nbRow) {
      std::cerr << "PES: pos=" << pos << " nbRow=" << nbRow << "\n";
      std::cerr << "PES: CanonicReord1 entry is above the tange\n";
      throw TerminalException{1};
    }
#endif
    ListIdx[CanonicReord1[idx]] = CanonicReord2[idx];
  }
  // Building the matrix equivalence
  MyMatrix<Tfield> Basis1 =
      GetBasisFromOrdering<T, Tfield, Tidx>(EXT1, CanonicReord1);
  MyMatrix<Tfield> Basis2 =
      GetBasisFromOrdering<T, Tfield, Tidx>(EXT2, CanonicReord2);
  MyMatrix<Tfield> P = Inverse(Basis1) * Basis2;
  // Now testing the obtained mappings
  bool test = CheckEquivalence(EXT1, EXT2, ListIdx, P, os);
  if (!test) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB_TRACK_ISOMORPHISM
    os << "PES: We fail the polytope equivalence\n";
#endif
    return {};
  }
  // We check that EXT1 P = EXT2
  // EXT1 GramMat1 EXT1^T = EXT2 GramMat2 EXT2^T
  // EXT1 GramMat1 EXT1^T = EXT1 P GramMat2 P^T EXT1^T
  // So, GramMat1 = P GramMat2 P^T
  MyMatrix<Tfield> GramMat1_Tfield =
      UniversalMatrixConversion<Tfield, T>(GramMat1);
  MyMatrix<Tfield> GramMat2_Tfield =
      UniversalMatrixConversion<Tfield, T>(GramMat2);
  MyMatrix<Tfield> eProd = P * GramMat2_Tfield * P.transpose();
  if (eProd != GramMat1_Tfield) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB_TRACK_ISOMORPHISM
    os << "PES: We fail the Gram test\n";
#endif
    return {};
  }
#ifdef DEBUG_POLYTOPE_EQUI_STAB_TRACK_ISOMORPHISM
  os << "PES: We find an isomorphism\n";
#endif
  std::pair<std::vector<Tidx>, MyMatrix<Tfield>> IsoInfo{ListIdx, P};
  return IsoInfo;
}

template <typename T, typename Tidx_value>
WeightMatrix<true, T, Tidx_value>
GetSimpleWeightMatrix(MyMatrix<T> const &TheEXT, MyMatrix<T> const &Qinput,
                      std::ostream &os) {
  using Treturn = WeightMatrix<true, T, Tidx_value>;
  auto f = [&](size_t nbRow, auto f1, auto f2, [[maybe_unused]] auto f1tr,
               [[maybe_unused]] auto f2tr, [[maybe_unused]] auto f3,
               [[maybe_unused]] auto f4, [[maybe_unused]] auto f5,
               [[maybe_unused]] bool is_symm) -> Treturn {
    return WeightMatrix<true, T, Tidx_value>(nbRow, f1, f2, os);
  };
  //
  size_t n_rows = TheEXT.rows();
  auto f_dispatch = [&]<typename Tidx>() {
    return FCT_EXT_Qinput<T, Tidx, Treturn, decltype(f)>(TheEXT, Qinput, f);
  };
  return call_with_smallest_unsigned(
      n_rows, "GetSimpleWeightMatrix", f_dispatch);
}

template <typename T, typename Tidx_value>
WeightMatrix<true, T, Tidx_value> GetWeightMatrix(MyMatrix<T> const &TheEXT,
                                                  std::ostream &os) {
  using Treturn = WeightMatrix<true, T, Tidx_value>;
  auto f = [&](size_t nbRow, auto f1, auto f2, [[maybe_unused]] auto f1tr,
               [[maybe_unused]] auto f2tr, [[maybe_unused]] auto f3,
               [[maybe_unused]] auto f4, [[maybe_unused]] auto f5,
               [[maybe_unused]] bool is_symm) -> Treturn {
    return WeightMatrix<true, T, Tidx_value>(nbRow, f1, f2, os);
  };
  //
  size_t n_rows = TheEXT.rows();
  auto f_dispatch = [&]<typename Tidx>() {
    return FCT_EXT_Qinv<T, Tidx, Treturn, decltype(f)>(TheEXT, f, os);
  };
  return call_with_smallest_unsigned(
      n_rows, "GetWeightMatrix", f_dispatch);
}

template <typename T>
WeightMatrixLimited<true, T> GetWeightMatrixLimited(MyMatrix<T> const &TheEXT,
                                                    size_t max_offdiag,
                                                    std::ostream &os) {
  using Treturn = WeightMatrixLimited<true, T>;
  auto f = [&](size_t nbRow, auto f1, auto f2, [[maybe_unused]] auto f1tr,
               [[maybe_unused]] auto f2tr, [[maybe_unused]] auto f3,
               [[maybe_unused]] auto f4, [[maybe_unused]] auto f5,
               [[maybe_unused]] bool is_symm) -> Treturn {
    return WeightMatrixLimited<true, T>(nbRow, f1, f2, max_offdiag, os);
  };
  using Tidx = size_t;
  return FCT_EXT_Qinv<T, Tidx, Treturn, decltype(f)>(TheEXT, f, os);
}

// The f_lift of a caller that has no exact extension from a spanning subset
// to the whole set: the individualization is then not run, since it takes a
// failed lift as a proof that two vertices are not in the same orbit (see
// GetStabilizerWeightMatrix_Individualization).
struct NoLift {};

/*
  The generators of the stabilizer of the weight matrix given by f1/f2, for
  the large sets (above THRESHOLD_USE_SUBSET_SCHEME_STAB): the subset
  method, and when it would need a subset above
  THRESHOLD_INDIVIDUALIZATION_STAB, the orbit-stabilizer computation by
  individualization, which also gives the order of the group
  |v0^G| |G_{v0}|: that order is the one of a permutation group of the
  points, computed from its action on them, and is returned. The
  individualization needs an exact f_lift, and is not run when the caller
  passes NoLift; when no value comes out, the subset method is run without
  limit as before.
  It does not build the weight matrix of the whole set, so it does not
  depend on the index type Tidx_value of its weights: the callers run it
  outside of their dispatch on Tidx_value, which would instantiate it once
  per index type.
 */
template <typename Tvalue, typename Tgroup, typename F1, typename F2,
          typename F1tr, typename F2tr, typename F3, typename F4, typename F5,
          typename Flift>
StabGeneratorsOrder<typename Tgroup::Telt::Tidx, typename Tgroup::Tint>
f_for_stab_heuristic(size_t nbRow, F1 f1, F2 f2, F1tr f1tr, F2tr f2tr, F3 f3,
                     F4 f4, [[maybe_unused]] F5 f5,
                     [[maybe_unused]] Flift f_lift, bool is_symm,
                     std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
  using Tint = typename Tgroup::Tint;
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: f_for_stab_heuristic: nbRow=" << nbRow << "\n";
#endif
  auto f_heuristic_limited =
      [&](size_t max_subset) -> std::optional<GraphGeneratorsOrder<Tidx>> {
    if (is_symm) {
      return GetStabilizerWeightMatrix_Heuristic_Limited<Tvalue, Tidx, true>(
          nbRow, f1, f2, f1tr, f2tr, f3, f4, max_subset, os);
    } else {
      return GetStabilizerWeightMatrix_Heuristic_Limited<Tvalue, Tidx, false>(
          nbRow, f1, f2, f1tr, f2tr, f3, f4, max_subset, os);
    }
  };
  auto f_individualization =
      [&]() -> std::optional<OrbitStabilizerGenerators<Tidx>> {
    if constexpr (!std::is_same_v<Flift, NoLift>) {
      if (is_symm) {
        return GetStabilizerWeightMatrix_Individualization<Tvalue, Tidx, true>(
            nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, f_lift, os);
      } else {
        return GetStabilizerWeightMatrix_Individualization<Tvalue, Tidx, false>(
            nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, f_lift, os);
      }
    } else {
      return {};
    }
  };
  // The generators of the subset method with the order of the graph of the
  // subset, which is the order of the group (see
  // GetStabilizerWeightMatrix_Heuristic_Limited).
  auto f_subset_result = [&](GraphGeneratorsOrder<Tidx> &&gens_order)
      -> StabGeneratorsOrder<Tidx, Tint> {
    Tint order = GetGraphGroupOrder<Tint>(gens_order);
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
    std::vector<Telt> LGen;
    for (auto &eList : gens_order.ListGen)
      LGen.emplace_back(Telt(eList));
    Tgroup GRP(LGen, Telt(static_cast<Tidx>(nbRow)));
    if (order != GRP.size()) {
      std::cerr << "PES: f_for_stab_heuristic, the order of the graph of the "
                   "subset "
                << order << " is not the one of the group " << GRP.size()
                << "\n";
      throw TerminalException{1};
    }
#endif
    return {std::move(gens_order.ListGen), order};
  };
  std::optional<GraphGeneratorsOrder<Tidx>> opt =
      f_heuristic_limited(THRESHOLD_INDIVIDUALIZATION_STAB);
  if (opt)
    return f_subset_result(std::move(*opt));
  std::optional<OrbitStabilizerGenerators<Tidx>> opt_os = f_individualization();
  if (opt_os) {
    // |G_{v0}| from its faithful action on the small S0 when available.
    bool use_S0 = opt_os->size_S0 > 0;
    std::vector<std::vector<Tidx>> const &ListGenStab =
        use_S0 ? opt_os->ListGenStabS0 : opt_os->ListGenStab;
    size_t n_act = use_S0 ? opt_os->size_S0 : nbRow;
    std::vector<Telt> LGenStab;
    for (auto &eList : ListGenStab)
      LGenStab.emplace_back(Telt(eList));
    Tgroup GRPstab(LGenStab, Telt(static_cast<Tidx>(n_act)));
    Tint order =
        UniversalScalarConversion<Tint, uint64_t>(static_cast<uint64_t>(opt_os->orbit_size)) * GRPstab.size();
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
    std::vector<Telt> LGen;
    for (auto &eList : opt_os->ListGen)
      LGen.emplace_back(Telt(eList));
    Tgroup GRP(LGen, Telt(static_cast<Tidx>(nbRow)));
    if (GRP.size() != order) {
      std::cerr << "PES: f_for_stab_heuristic, the order |v0^G| |G_{v0}|="
                << order << " is not the one of the generated group "
                << GRP.size() << "\n";
      throw TerminalException{1};
    }
#endif
    return {std::move(opt_os->ListGen), order};
  }
  return f_subset_result(std::move(*f_heuristic_limited(nbRow)));
}

// The generators of the stabilizer of the weight matrix given by f1/f2 for
// the small sets, from the graph of the whole weight matrix, with the order
// of the automorphism group of the graph (see
// GetStabilizerWeightMatrix_Kernel).
template <typename Tvalue, typename Tgroup, typename Tidx_value, typename F1,
          typename F2>
StabGeneratorsOrder<typename Tgroup::Telt::Tidx, typename Tgroup::Tint>
f_for_stab_kernel(size_t nbRow, F1 f1, F2 f2, bool is_symm, std::ostream &os) {
  using Tidx = typename Tgroup::Telt::Tidx;
  using Tint = typename Tgroup::Tint;
  using Tgr = GraphListAdj;
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: f_for_stab_kernel: nbRow=" << nbRow << "\n";
#endif
  if (is_symm) {
    WeightMatrix<true, Tvalue, Tidx_value> WMat(nbRow, f1, f2, os);
    return GetStabilizerWeightMatrix_Kernel<Tvalue, Tgr, Tidx, Tint, Tidx_value,
                                            true>(WMat, os);
  } else {
    WeightMatrix<false, Tvalue, Tidx_value> WMat(nbRow, f1, f2, os);
    return GetStabilizerWeightMatrix_Kernel<Tvalue, Tgr, Tidx, Tint, Tidx_value,
                                            false>(WMat, os);
  }
}

#ifdef SANITY_CHECK_THRESHOLD_SCHEME
// The subset method and the kernel give the same group.
template <typename Tgroup>
void check_threshold_scheme(
    std::vector<std::vector<typename Tgroup::Telt::Tidx>> const &ListGen1,
    std::vector<std::vector<typename Tgroup::Telt::Tidx>> const &ListGen2,
    size_t nbRow) {
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
  auto get_group =
      [&](std::vector<std::vector<Tidx>> const &ListGen) -> Tgroup {
    std::vector<Telt> LGen;
    for (auto &eList : ListGen)
      LGen.emplace_back(Telt(eList));
    return Tgroup(LGen, Telt(static_cast<Tidx>(nbRow)));
  };
  if (get_group(ListGen1) != get_group(ListGen2)) {
    std::cerr << "PES: The groups computed from the different scheme are not "
                 "coherent\n";
    throw TerminalException{1};
  }
}
#endif

template <typename T, typename Tgroup>
StabGeneratorsOrder<typename Tgroup::Telt::Tidx, typename Tgroup::Tint>
LinPolytope_Automorphism_GramMat_GensOrder_Heuristic(MyMatrix<T> const &EXT,
                                                     MyMatrix<T> const &GramMat,
                                                     std::ostream &os) {
  using Tidx = typename Tgroup::Telt::Tidx;
  using Treturn = StabGeneratorsOrder<Tidx, typename Tgroup::Tint>;
  using Tfield = typename overlying_field<T>::field_type;
  // The permutation of the points induced by the linear map sending the
  // points Vsrc[i] to Vdst[i], when it exists and permutes them. The
  // container of the points is built once for the repeated tests.
  ContainerMatrix<T> Cont(EXT);
  auto f_lift =
      [&](std::vector<Tidx> const &Vsrc,
          std::vector<Tidx> const &Vdst) -> std::optional<std::vector<Tidx>> {
    auto get_rows = [&](std::vector<Tidx> const &V) -> MyMatrix<Tfield> {
      MyMatrix<Tfield> M(V.size(), EXT.cols());
      for (size_t i = 0; i < V.size(); i++)
        for (int iCol = 0; iCol < EXT.cols(); iCol++)
          M(i, iCol) = UniversalScalarConversion<Tfield, T>(EXT(V[i], iCol));
      return M;
    };
    MyMatrix<Tfield> EXT1 = get_rows(Vsrc);
    MyMatrix<Tfield> EXT2 = get_rows(Vdst);
    auto f_id = [](int i) -> int { return i; };
    std::optional<MyMatrix<Tfield>> opt =
        FindTransformationGeneral_f(EXT1, EXT2, f_id);
    if (!opt)
      return {};
    return RepresentVertexPermutationTest_Cont<T, Tfield, Tidx>(EXT, Cont,
                                                                *opt);
  };
  auto f = [&](size_t nbRow, auto f1, auto f2, auto f1tr, auto f2tr, auto f3,
               auto f4, auto f5, bool is_symm) -> Treturn {
    return f_for_stab_heuristic<T, Tgroup, decltype(f1), decltype(f2),
                                decltype(f1tr), decltype(f2tr), decltype(f3),
                                decltype(f4), decltype(f5), decltype(f_lift)>(
        nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, f_lift, is_symm, os);
  };
  return FCT_EXT_Qinput<T, Tidx, Treturn, decltype(f)>(EXT, GramMat, f);
}

template <typename T, typename Tgroup, typename Tidx_value>
StabGeneratorsOrder<typename Tgroup::Telt::Tidx, typename Tgroup::Tint>
LinPolytope_Automorphism_GramMat_GensOrder_Kernel(MyMatrix<T> const &EXT,
                                                  MyMatrix<T> const &GramMat,
                                                  std::ostream &os) {
  using Tidx = typename Tgroup::Telt::Tidx;
  using Treturn = StabGeneratorsOrder<Tidx, typename Tgroup::Tint>;
  auto f = [&](size_t nbRow, auto f1, auto f2, [[maybe_unused]] auto f1tr,
               [[maybe_unused]] auto f2tr, [[maybe_unused]] auto f3,
               [[maybe_unused]] auto f4, [[maybe_unused]] auto f5,
               bool is_symm) -> Treturn {
    return f_for_stab_kernel<T, Tgroup, Tidx_value>(nbRow, f1, f2, is_symm, os);
  };
  return FCT_EXT_Qinput<T, Tidx, Treturn, decltype(f)>(EXT, GramMat, f);
}

// The generators of the automorphism group with its order (see
// f_for_stab_heuristic and f_for_stab_kernel). Only the kernel depends on
// the index type of the weights.
template <typename T, typename Tgroup>
StabGeneratorsOrder<typename Tgroup::Telt::Tidx, typename Tgroup::Tint>
LinPolytope_Automorphism_GramMat_GensOrder(MyMatrix<T> const &EXT,
                                           MyMatrix<T> const &GramMat,
                                           std::ostream &os) {
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  HumanTime time;
#endif
  size_t nbRow = EXT.rows();
  auto f_heuristic = [&]() {
    return LinPolytope_Automorphism_GramMat_GensOrder_Heuristic<T, Tgroup>(
        EXT, GramMat, os);
  };
  auto f_kernel = [&]() {
    size_t max_poss_val =
        weightmatrix_get_nb(IsSymmetricMatrix(GramMat), nbRow);
    auto f_dispatch = [&]<typename Tidx_value>() {
      return LinPolytope_Automorphism_GramMat_GensOrder_Kernel<T, Tgroup,
                                                               Tidx_value>(
          EXT, GramMat, os);
    };
    return call_with_smallest_unsigned(
        max_poss_val, "LinPolytope_Automorphism_GramMat_GensOrder", f_dispatch);
  };
#ifdef SANITY_CHECK_THRESHOLD_SCHEME
  check_threshold_scheme<Tgroup>(f_heuristic().ListGen, f_kernel().ListGen,
                                 nbRow);
#endif
  auto gens_order =
      (nbRow > THRESHOLD_USE_SUBSET_SCHEME_STAB) ? f_heuristic() : f_kernel();
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: LinPolytope_Automorphism_GramMat_GensOrder|=" << time << "\n";
#endif
  return gens_order;
}

template <typename T, typename Tgroup>
std::vector<typename Tgroup::Telt> LinPolytope_Automorphism_GramMat_LGen(MyMatrix<T> const &EXT,
                                                                         MyMatrix<T> const &GramMat,
                                                                         std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  std::vector<Telt> LGen;
  for (auto &eList :
       LinPolytope_Automorphism_GramMat_GensOrder<T, Tgroup>(EXT, GramMat, os)
           .ListGen)
    LGen.emplace_back(Telt(eList));
  return LGen;
}

// With the order of the group known (individualization), its stabilizer
// chain is built by the randomized construction, which stops at that order.
template <typename T, typename Tgroup>
Tgroup LinPolytope_Automorphism_GramMat(MyMatrix<T> const &EXT,
                                        MyMatrix<T> const &GramMat,
                                        std::ostream &os) {
  using Tidx = typename Tgroup::Telt::Tidx;
  StabGeneratorsOrder<Tidx, typename Tgroup::Tint> gens_order =
      LinPolytope_Automorphism_GramMat_GensOrder<T, Tgroup>(EXT, GramMat, os);
  return GroupFromStabGeneratorsOrder<Tgroup>(gens_order, EXT.rows());
}


template <typename T, typename Tgroup>
std::vector<typename Tgroup::Telt> LinPolytope_Automorphism_LGen(MyMatrix<T> const &EXT, std::ostream &os) {
  MyMatrix<T> EXTred = ColumnReduction(EXT);
  MyMatrix<T> Qmat = GetQmatrix(EXTred, os);
  return LinPolytope_Automorphism_GramMat_LGen<T, Tgroup>(EXTred, Qmat, os);
}

template <typename T, typename Tgroup>
Tgroup LinPolytope_Automorphism(MyMatrix<T> const &EXT, std::ostream &os) {
  MyMatrix<T> EXTred = ColumnReduction(EXT);
  MyMatrix<T> Qmat = GetQmatrix(EXTred, os);
  return LinPolytope_Automorphism_GramMat<T, Tgroup>(EXTred, Qmat, os);
}

// The canonical ordering with the generators of the automorphism group: by
// the subset method above threshold, from the graph of the whole weight
// matrix otherwise.
template <typename Tvalue, typename Tidx, typename Tidx_value, typename F1,
          typename F2, typename F1tr, typename F2tr, typename F3, typename F4,
          typename F5>
std::pair<std::vector<Tidx>, std::vector<std::vector<Tidx>>>
f_for_canonic_group(size_t nbRow, F1 f1, F2 f2, F1tr f1tr, F2tr f2tr, F3 f3,
                    F4 f4, F5 f5, bool is_symm, size_t threshold,
                    std::ostream &os) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: f_for_canonic: nbRow=" << nbRow << " threshold=" << threshold
     << " is_symm=" << is_symm << "\n";
#endif
  //  using Tgr = GraphBitset;
  using Tgr = GraphListAdj;
  if (nbRow > threshold) {
    if (is_symm) {
      return GetGroupCanonicalizationVector_Heuristic<Tvalue, Tidx, true>(
                 nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, os);
    } else {
      return GetGroupCanonicalizationVector_Heuristic<Tvalue, Tidx, false>(
                 nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, os);
    }
  } else {
    if (is_symm) {
      WeightMatrix<true, Tvalue, Tidx_value> WMat(nbRow, f1, f2, os);
      WMat.ReorderingSetWeight();
      return GetGroupCanonicalizationVector_Kernel<Tvalue, Tgr, Tidx,
                                                   Tidx_value, true>(WMat, os);
    } else {
      WeightMatrix<false, Tvalue, Tidx_value> WMat(nbRow, f1, f2, os);
      WMat.ReorderingSetWeight();
      return GetGroupCanonicalizationVector_Kernel<Tvalue, Tgr, Tidx,
                                                   Tidx_value, false>(WMat, os);
    }
  }
}

template <typename Tvalue, typename Tidx, typename Tidx_value, typename F1,
          typename F2, typename F1tr, typename F2tr, typename F3, typename F4,
          typename F5>
std::vector<Tidx> f_for_canonic(size_t nbRow, F1 f1, F2 f2, F1tr f1tr,
                                F2tr f2tr, F3 f3, F4 f4, F5 f5, bool is_symm,
                                size_t threshold, std::ostream &os) {
  return f_for_canonic_group<Tvalue, Tidx, Tidx_value>(nbRow, f1, f2, f1tr,
                                                       f2tr, f3, f4, f5,
                                                       is_symm, threshold, os)
      .first;
}

template <typename T, typename Tidx, typename Tidx_value>
std::vector<Tidx> LinPolytope_CanonicOrdering_GramMat_Tidx_value(
    MyMatrix<T> const &EXT, MyMatrix<T> const &GramMat, size_t threshold,
    std::ostream &os) {
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  SecondTime time;
#endif

  using Treturn = std::vector<Tidx>;
  auto f = [&](size_t nbRow, auto f1, auto f2, auto f1tr, auto f2tr, auto f3,
               auto f4, auto f5, bool is_symm) -> Treturn {
    return f_for_canonic<T, Tidx, Tidx_value, decltype(f1), decltype(f2),
                         decltype(f1tr), decltype(f2tr), decltype(f3),
                         decltype(f4), decltype(f5)>(
        nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, is_symm, threshold, os);
  };
  std::vector<Tidx> CanonicOrd =
      FCT_EXT_Qinput<T, Tidx, Treturn, decltype(f)>(EXT, GramMat, f);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: FCT_EXT_Qinput|=" << time << "\n";
#endif
  return CanonicOrd;
}

template <typename T, typename Tidx>
std::vector<Tidx>
LinPolytope_CanonicOrdering_GramMat(MyMatrix<T> const &EXT,
                                    MyMatrix<T> const &GramMat,
                                    size_t threshold, std::ostream &os) {
  size_t nbRow = EXT.rows();
  size_t max_poss_val =
      weightmatrix_get_nb(IsSymmetricMatrix(GramMat), nbRow);
  auto f_dispatch = [&]<typename Tidx_value>() {
    return LinPolytope_CanonicOrdering_GramMat_Tidx_value<T, Tidx, Tidx_value>(
        EXT, GramMat, threshold, os);
  };
  return call_with_smallest_unsigned(
      max_poss_val, "LinPolytope_CanonicOrdering_GramMat", f_dispatch);
}

template <typename T, typename Tidx>
std::vector<Tidx> LinPolytope_CanonicOrdering(MyMatrix<T> const &EXT,
                                              size_t threshold,
                                              std::ostream &os) {
  MyMatrix<T> EXTred = ColumnReduction(EXT);
  MyMatrix<T> Qmat = GetQmatrix(EXTred, os);
  return LinPolytope_CanonicOrdering_GramMat<T, Tidx>(EXTred, Qmat, threshold,
                                                      os);
}

// The canonical ordering with the generators of the automorphism group (see
// f_for_canonic_group), the subset method being used above threshold.
template <typename T, typename Tidx>
std::pair<std::vector<Tidx>, std::vector<std::vector<Tidx>>>
LinPolytope_CanonicOrderingGroup(MyMatrix<T> const &EXT, size_t threshold,
                                 std::ostream &os) {
  using Treturn = std::pair<std::vector<Tidx>, std::vector<std::vector<Tidx>>>;
  MyMatrix<T> EXTred = ColumnReduction(EXT);
  MyMatrix<T> Qmat = GetQmatrix(EXTred, os);
  size_t max_poss_val =
      weightmatrix_get_nb(IsSymmetricMatrix(Qmat), EXTred.rows());
  auto f_dispatch = [&]<typename Tidx_value>() -> Treturn {
    auto f = [&](size_t nbRow, auto f1, auto f2, auto f1tr, auto f2tr,
                 auto f3, auto f4, auto f5, bool is_symm) -> Treturn {
      return f_for_canonic_group<T, Tidx, Tidx_value, decltype(f1),
                                 decltype(f2), decltype(f1tr), decltype(f2tr),
                                 decltype(f3), decltype(f4), decltype(f5)>(
          nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, is_symm, threshold, os);
    };
    return FCT_EXT_Qinput<T, Tidx, Treturn, decltype(f)>(EXTred, Qmat, f);
  };
  return call_with_smallest_unsigned(
      max_poss_val, "LinPolytope_CanonicOrderingGroup", f_dispatch);
}

template <typename T, typename Tidx>
MyMatrix<T> LinPolytope_CanonicForm_Tidx(MyMatrix<T> const &EXT,
                                         size_t threshold, std::ostream &os) {
  size_t n_rows = EXT.rows();
  size_t n_cols = EXT.cols();
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  SecondTime time;
#endif
  std::vector<Tidx> CanonicOrd =
      LinPolytope_CanonicOrdering<T, Tidx>(EXT, threshold, os);
  MyMatrix<T> EXTreord(n_rows, n_cols);
  for (size_t i_row = 0; i_row < n_rows; i_row++) {
    size_t j_row = CanonicOrd[i_row];
    EXTreord.row(i_row) = EXT.row(j_row);
  }
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: CanonicOrdering + EXTreord|=" << time << "\n";
#endif

  MyMatrix<T> RedMat = CanonicalizeOrderedMatrix(EXTreord);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: CanonicalizeOrderedMatrix|=" << time << "\n";
#endif
  return RedMat;
}

template <typename T>
MyMatrix<T> LinPolytope_CanonicForm(MyMatrix<T> const &EXT, size_t threshold,
                                    std::ostream &os) {
  size_t n_rows = EXT.rows();
  auto f_dispatch = [&]<typename Tidx>() {
    return LinPolytope_CanonicForm_Tidx<T, Tidx>(EXT, threshold, os);
  };
  return call_with_smallest_unsigned(
      n_rows, "LinPolytope_CanonicForm", f_dispatch);
}

template <typename T>
void check_iso_info_coherence(std::optional<T> const &IsoInfo1,
                              std::optional<T> const &IsoInfo2,
                              std::string const &context) {
  if (!IsoInfo1 && IsoInfo2) {
    std::cerr << "PES: IsoInfo1 fails to find isomorphism, but IsoInfo2 does\n";
    std::cerr << "PES: context=" << context << "\n";
    throw TerminalException{1};
  }
  if (IsoInfo1 && !IsoInfo2) {
    std::cerr << "PES: IsoInfo1 finds isomorphism but IsoInfo2 does not\n";
    std::cerr << "PES: context=" << context << "\n";
    throw TerminalException{1};
  }
}

template <typename T, typename Tidx>
std::optional<std::vector<Tidx>>
LinPolytope_Isomorphism(const MyMatrix<T> &EXT1, const MyMatrix<T> &EXT2,
                        std::ostream &os) {
  using Tfield = typename overlying_field<T>::field_type;
  if (EXT1.rows() != EXT2.rows()) {
    return {};
  }
  auto f_eval = [&](size_t threshold)
      -> std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> {
    std::vector<Tidx> CanonicReord1 =
        LinPolytope_CanonicOrdering<T, Tidx>(EXT1, threshold, os);
    std::vector<Tidx> CanonicReord2 =
        LinPolytope_CanonicOrdering<T, Tidx>(EXT2, threshold, os);
    return IsomorphismFromCanonicReord<T, Tfield, Tidx>(
        EXT1, EXT2, CanonicReord1, CanonicReord2, os);
  };
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> IsoInfo =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_CANONIC);
#ifdef SANITY_CHECK_THRESHOLD_SUBSET_SCHEME_CANONIC
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> IsoInfo_B =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_TEST_CANONIC);
  check_iso_info_coherence(IsoInfo, IsoInfo_B, "LinPolytope_Isomorphism");
#endif
  if (!IsoInfo)
    return {};
  return IsoInfo->first;
}

template <typename T, typename Tidx>
std::optional<std::vector<Tidx>> LinPolytope_Isomorphism_GramMat(
    const MyMatrix<T> &EXT1, const MyMatrix<T> &GramMat1,
    const MyMatrix<T> &EXT2, const MyMatrix<T> &GramMat2, std::ostream &os) {
  using Tfield = typename overlying_field<T>::field_type;
  if (EXT1.rows() != EXT2.rows()) {
    return {};
  }
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: |EXT1|=" << EXT1.rows() << " |EXT2|=" << EXT2.rows() << "\n";
#endif
  auto f_eval = [&](size_t threshold)
      -> std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> {
    std::vector<Tidx> CanonicReord1 =
        LinPolytope_CanonicOrdering_GramMat<T, Tidx>(EXT1, GramMat1, threshold,
                                                     os);
    std::vector<Tidx> CanonicReord2 =
        LinPolytope_CanonicOrdering_GramMat<T, Tidx>(EXT2, GramMat2, threshold,
                                                     os);
    return IsomorphismFromCanonicReord_GramMat<T, Tfield, Tidx>(
        EXT1, GramMat1, EXT2, GramMat2, CanonicReord1, CanonicReord2, os);
  };
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> IsoInfo =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_CANONIC);
#ifdef SANITY_CHECK_THRESHOLD_SUBSET_SCHEME_CANONIC
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> IsoInfo_B =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_TEST_CANONIC);
  check_iso_info_coherence(IsoInfo, IsoInfo_B,
                           "LinPolytope_Isomorphism_GramMat");
#endif
  if (!IsoInfo)
    return {};
  return IsoInfo->first;
}

template <typename T>
bool is_family_symmmetric(std::vector<MyMatrix<T>> const &ListMat) {
  for (auto &eMat : ListMat) {
    if (!IsSymmetricMatrix(eMat)) {
      return false;
    }
  }
  return true;
}

template <typename T> struct ListMatSymm_Vdiag_WeightMat {
  MyMatrix<T> const &EXT;
  std::vector<MyMatrix<T>> const &ListMat;
  std::vector<T> const &Vdiag;
  int nbRow;
  int nbCol;
  int nMat;
  MyMatrix<T> MatV;
  MyMatrix<T> MatVtr;
  std::vector<T> LScal;
  int i_set;
  int i_set_tr;
  ListMatSymm_Vdiag_WeightMat(MyMatrix<T> const &_EXT,
                              std::vector<MyMatrix<T>> const &_ListMat,
                              std::vector<T> const &_Vdiag)
      : EXT(_EXT), ListMat(_ListMat), Vdiag(_Vdiag), nbRow(EXT.rows()),
        nbCol(EXT.cols()), nMat(ListMat.size()), MatV(nMat, nbCol),
        MatVtr(nMat, nbCol), LScal(nMat + 1) {}
  void f1(int i) {
    for (int iMat = 0; iMat < nMat; iMat++) {
      for (int iCol = 0; iCol < nbCol; iCol++) {
        T eSum(0);
        for (int jCol = 0; jCol < nbCol; jCol++) {
          AddMul(eSum, ListMat[iMat](jCol, iCol), EXT(i, jCol));
        }
        MatV(iMat, iCol) = eSum;
      }
    }
    i_set = i;
  }
  std::vector<T> f2(int j) {
    for (int iMat = 0; iMat < nMat; iMat++) {
      T eSum(0);
      for (int iCol = 0; iCol < nbCol; iCol++)
        AddMul(eSum, MatV(iMat, iCol), EXT(j, iCol));
      LScal[iMat] = eSum;
    }
    T eVal(0);
    if (i_set == j)
      eVal = Vdiag[j];
    LScal[nMat] = eVal;
    return LScal;
  }
  void f1tr(int i) {
    for (int iMat = 0; iMat < nMat; iMat++) {
      for (int iCol = 0; iCol < nbCol; iCol++) {
        T eSum(0);
        for (int jCol = 0; jCol < nbCol; jCol++) {
          AddMul(eSum, ListMat[iMat](iCol, jCol), EXT(i, jCol));
        }
        MatVtr(iMat, iCol) = eSum;
      }
    }
    i_set_tr = i;
  }
  std::vector<T> f2tr(int j) {
    for (int iMat = 0; iMat < nMat; iMat++) {
      T eSum(0);
      for (int iCol = 0; iCol < nbCol; iCol++)
        AddMul(eSum, MatVtr(iMat, iCol), EXT(j, iCol));
      LScal[iMat] = eSum;
    }
    T eVal(0);
    if (i_set_tr == j)
      eVal = Vdiag[j];
    LScal[nMat] = eVal;
    return LScal;
  }
};

template <typename T> struct ListMat_Vdiag_WeightMat {
  MyMatrix<T> const &EXT;
  std::vector<MyMatrix<T>> const &ListMat;
  std::vector<T> const &Vdiag;
  int nbRow;
  int nbCol;
  int nMat;
  MyMatrix<T> MatV;
  std::vector<T> LScal;
  int i_set;
  ListMat_Vdiag_WeightMat(MyMatrix<T> const &_EXT,
                          std::vector<MyMatrix<T>> const &_ListMat,
                          std::vector<T> const &_Vdiag)
      : EXT(_EXT), ListMat(_ListMat), Vdiag(_Vdiag), nbRow(EXT.rows()),
        nbCol(EXT.cols()), nMat(ListMat.size()), MatV(nMat, nbCol),
        LScal(nMat + 1) {}
  void f1(int i) {
    if (i < nbRow) {
      // Needed only for the upper part of the matrix
      for (int iMat = 0; iMat < nMat; iMat++) {
        for (int iCol = 0; iCol < nbCol; iCol++) {
          T eSum = 0;
          for (int jCol = 0; jCol < nbCol; jCol++) {
            AddMul(eSum, ListMat[iMat](jCol, iCol), EXT(i, jCol));
          }
          MatV(iMat, iCol) = eSum;
        }
      }
    }
    i_set = i;
  }
  std::vector<T> f2(int j) {
    int pos_j = j / nbRow;
    int j_red = j % nbRow;
    int pos_i = i_set / nbRow;
    if (pos_i == pos_j) {
      for (int iMat = 1; iMat < nMat; iMat++)
        LScal[iMat] = 0;
      if (pos_i == 0) {
        LScal[0] = 0;
      } else {
        LScal[0] = 1;
      }
    } else {
      for (int iMat = 0; iMat < nMat; iMat++) {
        T eSum = 0;
        for (int iCol = 0; iCol < nbCol; iCol++)
          AddMul(eSum, MatV(iMat, iCol), EXT(j_red, iCol));
        LScal[iMat] = eSum;
      }
    }
    T eVal = 0;
    if (i_set == j)
      eVal = Vdiag[j_red];
    LScal[nMat] = eVal;
    return LScal;
  }
};

template <typename T, typename Tfield, typename Tidx>
DataMapping<Tidx> ExtendPartialAutomorphism(
    MyMatrix<T> const &EXT, const std::vector<Tidx> &Vsubset,
    const std::vector<Tidx> &Vin,
    const std::vector<std::vector<Tidx>> &ListBlocks,
    [[maybe_unused]] const std::vector<MyMatrix<T>> &ListMat,
    [[maybe_unused]] std::ostream &os) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: Before FindMatrixTransformationTest_Subset\n";
#endif
  std::optional<MyMatrix<Tfield>> test1 =
      FindMatrixTransformationTest_Subset<T, Tfield, Tidx>(EXT, Vsubset, Vin);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: After test1=" << test1.has_value() << "\n";
#endif
  Face block_status(ListBlocks.size());
  if (!test1) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
    os << "PES: f4 exit false 1\n";
#endif
    return {false, block_status, {}};
  }
  const MyMatrix<Tfield> &P = *test1;
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
  for (auto &eMat : ListMat) {
    MyMatrix<Tfield> eMat_F = UniversalMatrixConversion<Tfield, T>(eMat);
    MyMatrix<Tfield> eProd = P * eMat_F * TransposedMat(P);
    if (!TestEqualityMatrix(eProd, eMat_F)) {
      std::cerr
          << "PES: The matrix P should preserve the matrices at this point\n";
      throw TerminalException{1};
    }
  }
#endif
  return RepresentVertexPermutationTest_Blocks<T, Tfield, Tidx>(
      EXT, P, Vsubset, Vin, ListBlocks);
}

// This a piece of code used for purposes of
// ---Computation of automorphism group
// ---Computing canonicalization
// ---(Testing isomorphism) unsure because canonicalization
//    does the job.
// ---Computation of the weight matrix.
//
// The code isusing a strategy of subset where subsets are
// used for equivalence and then we see if the conclusion
// reached can be used to get a general conclusion.
//
// The input of the function is:
// ---TheEXT: The polytope in input.
// ---ListMat: The list of matrices
//    Whether they are symmetric or not is an issue.
// ---Vdiag: The list of diagonal values.
// ---f: The funciton doing the actual processing
//    That takes nbRow and 5 functions f1, f2, f3,
//    f4, f5:
//    ---f1: Set up for the computation of the row
//       of a WeightMatrix
//    ---f2: The computation of the row of the
//       WeightMatrix
//    ---f3: Test whether a subset is acceptable
//       or not for testing isomorphism
//    ---f4: for a transformation on a subset
//       returns the following.
//       --correct: bool, whether it is indeed an
//         equivalence of the full set
//       --block_status: Whether the blocks are
//         preserved or not. So, to know which can be
//         used for extension
//       --eGen: The global transformation of the index
//         if correct=true.
//    ---f5: The input is a canonicalization of
//       a subset and returns from this a canonicalization
//       of the full set.
//
// Logic for how to handle the symmetry:
// ---If ListMat is symmetric then the formalism is quite
//    clear.
// ---For non-symmetric matrices, we have to assume that
//    one matrix (assumed to be the first) is non-degenerate.
// ---Shall we assume that one matrix is positive definite?
//    Statement in question: If (v_i), (v'_i) are full
//    dimensional vector family and Q, Q' are non-degenerate
//    matrices. If c_ij = v_i Q v_j and c'_ij = v'_i Q' v'_j
//    if c_ij = c'_ij then there exist a matrix A such that
//    v'_i A = v_i and A Q A^T = Q'.
//    Proof: If P is the matrix formed with rows the vectors
//    v_i and P' the matrix formed with rows the vectors v'_i
//    then we have P Q P^T = P' Q' P'^T.
//    assuming without loss of generality that the first n
//    rows of P are linearly independent, we obtain P_red, P'_red
//    the restricted matrix obtained by selecting those n rows
//    then we get P_red Q P_red^T = P'_red Q' P'_red^T.
//    So, P_red and P'_red are invertible and we define
//    A = P'_red^{-1} P_red we get A Q A^T = Q'.
//    So, we get P'_red A = P_red which results in v'_i A = v_i
//    for the first n vectors.
//    For the other vectors we have if we write
//    delta = v'_k A - v_k the following equality
//    For i <= n we have
//    delta Q v^T_i = v'_k A Q v^T_i - v_k Q v^T_i
//                  = v'_k A Q A^T v'_i^T - c_{k,i}
//                  = v'_k Q' v'_i^T - c_{k,i}
//                  = c'_{k,i} - c_{k,i} = 0
//    So, delta being orthogonal to a basis of v_i and Q
//    non-degenerate, delta = 0 and v'_k A = v_k for all k.
// ---So, the first matrix should be symmetric non-degenerate
// ---How can we handle the non-symmetric case?
//    ---Working with the overgraph with twice as many vertices
//       is the way to go.
//    ---However, with the subset system, we need to see where
//       we are doing that folding.
//    ---After reflection, when we do the subsetting, it has
//       to respect the partitioning. So, the subsetting has
//       to be done before the folding.
//    ---In other words, the folding is done at the same step
//       as when e go from edge colored to vertex colored
//       graphs.
//
// ---ListMat is assumed to be symmetric
// ---Note that EXT does not have to be of full rank.
//    It makes perfect sense to compute some group
//    and get it only as permutation group.
template <typename T, typename Tfield, typename Tidx, typename Treturn,
          typename F>
Treturn FCT_ListMat_Vdiag(MyMatrix<T> const &EXT,
                          std::vector<MyMatrix<T>> const &ListMat,
                          std::vector<T> const &Vdiag, F f,
                          [[maybe_unused]] std::ostream &os) {
  bool is_symm = is_family_symmmetric(ListMat);
  size_t nbRow = EXT.rows();
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: FCT_ListMat_Vdiag: is_symm=" << is_symm << " nbRow=" << nbRow
     << "\n";
#endif
  size_t max_val = std::numeric_limits<Tidx>::max();
  if (nbRow > max_val) {
    std::cerr << "PES: Error in FCT_ListMat_Vdiag due to too small coefficient "
                 "range\n";
    std::cerr << "PES: nbRow=" << nbRow
              << " std::numeric_limits<Tidx>::max()=" << max_val << "\n";
    throw TerminalException{1};
  }
  // The lambda for the construction of the weight matrix.
  ListMatSymm_Vdiag_WeightMat lms(EXT, ListMat, Vdiag);
  auto f1 = [&](size_t iRow) -> void { lms.f1(iRow); };
  auto f2 = [&](size_t jRow) -> std::vector<T> { return lms.f2(jRow); };
  auto f1tr = [&](size_t iRow) -> void { lms.f1tr(iRow); };
  auto f2tr = [&](size_t jRow) -> std::vector<T> { return lms.f2tr(jRow); };
  // Preemptive check that the subset is adequate
  auto f3 = [&](std::vector<Tidx> const &Vsubset) -> bool {
    return IsSubsetFullRank<T, Tfield, Tidx>(EXT, Vsubset);
  };
  // Extension of the partial automorphism
  auto f4 = [&](const std::vector<Tidx> &Vsubset, const std::vector<Tidx> &Vin,
                const std::vector<std::vector<Tidx>> &ListBlocks)
      -> DataMapping<Tidx> {
    return ExtendPartialAutomorphism<T, Tfield, Tidx>(EXT, Vsubset, Vin,
                                                      ListBlocks, ListMat, os);
  };
  // Extension of the partial canonicalization
  auto f5 = [&](std::vector<Tidx> const &Vsubset,
                std::vector<Tidx> const &PartOrd) -> std::vector<Tidx> {
    return ExtendPartialCanonicalization<T, Tfield, Tidx>(EXT, Vsubset,
                                                          PartOrd);
  };
  return f(nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, is_symm);
}

template <typename T, typename Tfield, typename Tidx, typename Tidx_value>
WeightMatrix<true, std::vector<T>, Tidx_value>
GetWeightMatrix_ListMat_Vdiag(MyMatrix<T> const &TheEXT,
                              std::vector<MyMatrix<T>> const &ListMat,
                              std::vector<T> const &Vdiag, std::ostream &os) {
  using Treturn = WeightMatrix<true, std::vector<T>, Tidx_value>;
  auto f = [&](size_t nbRow, auto f1, auto f2, [[maybe_unused]] auto f1tr,
               [[maybe_unused]] auto f2tr, [[maybe_unused]] auto f3,
               [[maybe_unused]] auto f4, [[maybe_unused]] auto f5,
               [[maybe_unused]] bool is_symm) -> Treturn {
    return WeightMatrix<true, std::vector<T>, Tidx_value>(nbRow, f1, f2, os);
  };
  return FCT_ListMat_Vdiag<T, Tfield, Tidx, Treturn, decltype(f)>(
      TheEXT, ListMat, Vdiag, f, os);
}

template <bool is_symm, typename T, typename Tfield, typename Tidx_value>
size_t GetInvariant_ListMat_Vdiag_Tidx_value_bool(
    size_t const &seed, MyMatrix<T> const &EXT,
    std::vector<MyMatrix<T>> const &ListMat, std::vector<T> const &Vdiag,
    std::ostream &os) {
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  HumanTime time;
#endif
  int nbRow = EXT.rows();
  ListMatSymm_Vdiag_WeightMat lms(EXT, ListMat, Vdiag);
  auto f1 = [&](size_t iRow) -> void { lms.f1(iRow); };
  auto f2 = [&](size_t jRow) -> std::vector<T> { return lms.f2(jRow); };
  WeightMatrix<is_symm, std::vector<T>, Tidx_value> WMat(nbRow, f1, f2, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: WMat|=" << time << "\n";
#endif
  WMat.ReorderingSetWeight();
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: ReorderingSetWeight|=" << time << "\n";
#endif
  size_t hash = ComputeHashWeightMatrix_up_to_equiv(WMat, seed);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: hash|=" << time << "\n";
#endif
  return hash;
}

template <typename T, typename Tfield, typename Tidx_value>
size_t GetInvariant_ListMat_Vdiag_Tidx_value(
    size_t const &seed, MyMatrix<T> const &EXT,
    std::vector<MyMatrix<T>> const &ListMat, std::vector<T> const &Vdiag,
    std::ostream &os) {
  bool is_symm = is_family_symmmetric(ListMat);
  if (is_symm) {
    return GetInvariant_ListMat_Vdiag_Tidx_value_bool<true, T, Tfield,
                                                      Tidx_value>(
        seed, EXT, ListMat, Vdiag, os);
  } else {
    return GetInvariant_ListMat_Vdiag_Tidx_value_bool<false, T, Tfield,
                                                      Tidx_value>(
        seed, EXT, ListMat, Vdiag, os);
  }
}

template <typename T, typename Tfield>
size_t GetInvariant_ListMat_Vdiag(size_t const &seed, MyMatrix<T> const &EXT,
                                  std::vector<MyMatrix<T>> const &ListMat,
                                  std::vector<T> const &Vdiag,
                                  std::ostream &os) {
  size_t nbRow = EXT.rows();
  size_t max_poss_val =
      weightmatrix_get_nb(is_family_symmmetric(ListMat), nbRow);
  auto f_dispatch = [&]<typename Tidx_value>() {
    return GetInvariant_ListMat_Vdiag_Tidx_value<T, Tfield, Tidx_value>(
        seed, EXT, ListMat, Vdiag, os);
  };
  return call_with_smallest_unsigned(
      max_poss_val, "GetInvariant_ListMat_Vdiag", f_dispatch);
}

template <typename T, typename Tfield, typename Tgroup>
StabGeneratorsOrder<typename Tgroup::Telt::Tidx, typename Tgroup::Tint>
GetListGenAutomorphism_ListMat_Vdiag_Heuristic(
    MyMatrix<T> const &EXT, std::vector<MyMatrix<T>> const &ListMat,
    std::vector<T> const &Vdiag, std::ostream &os) {
  using Tidx = typename Tgroup::Telt::Tidx;
  using Treturn = StabGeneratorsOrder<Tidx, typename Tgroup::Tint>;
  auto f = [&](size_t nbRow, auto f1, auto f2, auto f1tr, auto f2tr, auto f3,
               auto f4, auto f5, bool is_symm) -> Treturn {
    // The weights are vectors, which are not individualized.
    NoLift f_lift;
    return f_for_stab_heuristic<std::vector<T>, Tgroup, decltype(f1),
                                decltype(f2), decltype(f1tr), decltype(f2tr),
                                decltype(f3), decltype(f4), decltype(f5),
                                decltype(f_lift)>(nbRow, f1, f2, f1tr, f2tr, f3,
                                                  f4, f5, f_lift, is_symm, os);
  };
  return FCT_ListMat_Vdiag<T, Tfield, Tidx, Treturn, decltype(f)>(EXT, ListMat,
                                                                  Vdiag, f, os);
}

template <typename T, typename Tfield, typename Tgroup, typename Tidx_value>
StabGeneratorsOrder<typename Tgroup::Telt::Tidx, typename Tgroup::Tint>
GetListGenAutomorphism_ListMat_Vdiag_Kernel(
    MyMatrix<T> const &EXT, std::vector<MyMatrix<T>> const &ListMat,
    std::vector<T> const &Vdiag, std::ostream &os) {
  using Tidx = typename Tgroup::Telt::Tidx;
  using Treturn = StabGeneratorsOrder<Tidx, typename Tgroup::Tint>;
  auto f = [&](size_t nbRow, auto f1, auto f2, [[maybe_unused]] auto f1tr,
               [[maybe_unused]] auto f2tr, [[maybe_unused]] auto f3,
               [[maybe_unused]] auto f4, [[maybe_unused]] auto f5,
               bool is_symm) -> Treturn {
    return f_for_stab_kernel<std::vector<T>, Tgroup, Tidx_value>(nbRow, f1, f2,
                                                                 is_symm, os);
  };
  return FCT_ListMat_Vdiag<T, Tfield, Tidx, Treturn, decltype(f)>(EXT, ListMat,
                                                                  Vdiag, f, os);
}

/*
  The generators of the automorphism group of the configuration with the
  order of the group they generate (see StabGeneratorsOrder). Only the
  kernel depends on the index type of the weights (see
  f_for_stab_heuristic).
 */
template <typename T, typename Tfield, typename Tgroup>
StabGeneratorsOrder<typename Tgroup::Telt::Tidx, typename Tgroup::Tint>
GetListGenAutomorphism_ListMat_Vdiag_GensOrder(
    MyMatrix<T> const &EXT, std::vector<MyMatrix<T>> const &ListMat,
    std::vector<T> const &Vdiag, std::ostream &os) {
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  SecondTime time;
#endif
  size_t nbRow = EXT.rows();
  auto f_heuristic = [&]() {
    return GetListGenAutomorphism_ListMat_Vdiag_Heuristic<T, Tfield, Tgroup>(
        EXT, ListMat, Vdiag, os);
  };
  auto f_kernel = [&]() {
    size_t max_val_poss =
        weightmatrix_get_nb(is_family_symmmetric(ListMat), nbRow);
    auto f_dispatch = [&]<typename Tidx_value>() {
      return GetListGenAutomorphism_ListMat_Vdiag_Kernel<T, Tfield, Tgroup,
                                                         Tidx_value>(
          EXT, ListMat, Vdiag, os);
    };
    return call_with_smallest_unsigned(
        max_val_poss, "GetListGenAutomorphism_ListMat_Vdiag", f_dispatch);
  };
#ifdef SANITY_CHECK_THRESHOLD_SCHEME
  check_threshold_scheme<Tgroup>(f_heuristic().ListGen, f_kernel().ListGen,
                                 nbRow);
#endif
  auto gens_order =
      (nbRow > THRESHOLD_USE_SUBSET_SCHEME_STAB) ? f_heuristic() : f_kernel();
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: GetListGenAutomorphism_ListMat_Vdiag|=" << time << "\n";
#endif
  return gens_order;
}

template <typename T, typename Tfield, typename Tgroup>
std::vector<std::vector<typename Tgroup::Telt::Tidx>>
GetListGenAutomorphism_ListMat_Vdiag(MyMatrix<T> const &EXT,
                                     std::vector<MyMatrix<T>> const &ListMat,
                                     std::vector<T> const &Vdiag,
                                     std::ostream &os) {
  return GetListGenAutomorphism_ListMat_Vdiag_GensOrder<T, Tfield, Tgroup>(
             EXT, ListMat, Vdiag, os)
      .ListGen;
}

template <typename T, typename Tfield, typename Tidx, typename Tidx_value>
std::vector<Tidx> Canonicalization_ListMat_Vdiag_Tidx_value(
    MyMatrix<T> const &EXT, std::vector<MyMatrix<T>> const &ListMat,
    std::vector<T> const &Vdiag, size_t threshold, std::ostream &os) {
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  SecondTime time;
#endif
  using Treturn = std::vector<Tidx>;
  auto f = [&](size_t nbRow, auto f1, auto f2, auto f1tr, auto f2tr, auto f3,
               auto f4, auto f5, [[maybe_unused]] bool is_symm) -> Treturn {
    return f_for_canonic<std::vector<T>, Tidx, Tidx_value, decltype(f1),
                         decltype(f2), decltype(f1tr), decltype(f2tr),
                         decltype(f3), decltype(f4), decltype(f5)>(
        nbRow, f1, f2, f1tr, f2tr, f3, f4, f5, is_symm, threshold, os);
  };
  Treturn CanonicReord =
      FCT_ListMat_Vdiag<T, Tfield, Tidx, Treturn, decltype(f)>(EXT, ListMat,
                                                               Vdiag, f, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: Canonicalization_ListMat_Vdiag|=" << time << "\n";
#endif
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  int n_ext = EXT.rows();
  if (n_ext < 200) {
    os << "PES: Canonicalization_ListMat_Vdiag_Tidx_value, matrix of scalar "
          "product, n_ext="
       << n_ext << "\n";
    std::vector<Tidx> CanonicReordRev(n_ext);
    for (int i = 0; i < n_ext; i++) {
      CanonicReordRev[CanonicReord[i]] = i;
    }
    MyMatrix<T> const &M = RemoveFractionMatrix(ListMat[0]);
    std::vector<T> list_scal;
    for (int i = 0; i < n_ext; i++) {
      for (int j = 0; j < n_ext; j++) {
        int i_img = CanonicReord[i];
        int j_img = CanonicReord[j];
        MyVector<T> V1 = GetMatrixRow(EXT, i_img);
        MyVector<T> V2 = GetMatrixRow(EXT, j_img);
        T scal = ScalarProductQuadForm(M, V1, V2);
        list_scal.push_back(scal);
        os << " " << scal;
      }
      os << "\n";
    }
    size_t hash = std::hash<std::vector<T>>()(list_scal);
    os << "PES: Canonicalization_ListMat_Vdiag_Tidx_value, hash=" << hash
       << "\n";
  }
#endif
  return CanonicReord;
}

template <typename T, typename Tfield, typename Tidx>
std::vector<Tidx> Canonicalization_ListMat_Vdiag(
    MyMatrix<T> const &EXT, std::vector<MyMatrix<T>> const &ListMat,
    std::vector<T> const &Vdiag, size_t threshold, std::ostream &os) {
  size_t nbRow = EXT.rows();
  size_t max_poss_val =
      weightmatrix_get_nb(is_family_symmmetric(ListMat), nbRow);
  auto f_dispatch = [&]<typename Tidx_value>() {
    return Canonicalization_ListMat_Vdiag_Tidx_value<T, Tfield, Tidx, Tidx_value>(
        EXT, ListMat, Vdiag, threshold, os);
  };
  return call_with_smallest_unsigned(
      max_poss_val, "Canonicalization_ListMat_Vdiag", f_dispatch);
}

template <typename T, typename Tfield, typename Tidx, typename Tidx_value>
std::optional<std::vector<Tidx>> TestEquivalence_ListMat_Vdiag_Tidx_value(
    MyMatrix<T> const &EXT1, std::vector<MyMatrix<T>> const &ListMat1,
    std::vector<T> const &Vdiag1, MyMatrix<T> const &EXT2,
    std::vector<MyMatrix<T>> const &ListMat2, std::vector<T> const &Vdiag2,
    std::ostream &os) {
  if (EXT1.rows() != EXT2.rows()) {
    return {};
  }
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  SecondTime time;
#endif
  size_t nbRow = EXT1.rows();
  using Tret = std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>>;
  auto f_eval = [&](size_t threshold)
      -> Tret {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
    os << "PES: TestEquivalence_ListMat_Vdiag_Tidx_value, f_eval, step 1\n";
#endif
    std::vector<Tidx> CanonicReord1 =
        Canonicalization_ListMat_Vdiag<T, Tfield, Tidx>(EXT1, ListMat1, Vdiag1,
                                                        threshold, os);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
    os << "PES: TestEquivalence_ListMat_Vdiag_Tidx_value, f_eval, step 2\n";
#endif
    std::vector<Tidx> CanonicReord2 =
        Canonicalization_ListMat_Vdiag<T, Tfield, Tidx>(EXT2, ListMat2, Vdiag2,
                                                        threshold, os);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
    os << "PES: TestEquivalence_ListMat_Vdiag_Tidx_value, f_eval, step 3\n";
#endif
    Tret ret_val = IsomorphismFromCanonicReord<T, Tfield, Tidx>(
        EXT1, EXT2, CanonicReord1, CanonicReord2, os);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
    os << "PES: TestEquivalence_ListMat_Vdiag_Tidx_value, f_eval, step 4\n";
#endif
    return ret_val;
  };
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> IsoInfo =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_CANONIC);
#ifdef SANITY_CHECK_THRESHOLD_SUBSET_SCHEME_CANONIC
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> IsoInfo_B =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_TEST_CANONIC);
  check_iso_info_coherence(IsoInfo, IsoInfo_B,
                           "TestEquivalence_ListMat_Vdiag_Tidx_value");
#endif
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: We have IsoInfo\n";
#endif
  if (!IsoInfo) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
    os << "PES: Not equiv from IsomorphismFromCanonicReord\n";
#endif
    return {};
  }
  const std::vector<Tidx> &eList = IsoInfo->first;
  MyMatrix<Tfield> P = Inverse(IsoInfo->second);
  // The checks below are basically needed:
  // ---If we used a ListMat with ListMat.size() == 1 and it is
  // (sum_i v_i^T v_i)^{-1} then the success of the computation
  // IsomorphismFromCanonicReord is equivalent to the resolution
  // of the problems.
  // ---However, for more than 1 matrix, more is needed.
  // And so in the end it is better to check everything, if only
  // to be safe.
  size_t nMat = ListMat1.size();
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: nMat=" << nMat << "\n";
#endif
  for (size_t iMat = 0; iMat < nMat; iMat++) {
    MyMatrix<Tfield> eMat1 =
        UniversalMatrixConversion<Tfield, T>(ListMat1[iMat]);
    MyMatrix<Tfield> eMat2 =
        UniversalMatrixConversion<Tfield, T>(ListMat2[iMat]);
    MyMatrix<Tfield> eProd = P * eMat1 * TransposedMat(P);
    if (!TestEqualityMatrix(eProd, eMat2)) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
      os << "PES: Not equiv from TestEqualityMatrix from iMat=" << iMat << "/"
         << nMat << "\n";
#endif
      return {};
    }
  }
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: Pass the ListMat1 / ListMat2 checks\n";
#endif
  Tidx nbRow_tidx = nbRow;
  for (Tidx i1 = 0; i1 < nbRow_tidx; i1++) {
    Tidx i2 = eList[i1];
    if (Vdiag1[i1] != Vdiag2[i2]) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
      os << "PES: Not equiv from Vdiag1 different from Vdiag2\n";
#endif
      return {};
    }
  }
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: Before returning eList\n";
#endif
  return eList;
}

template <typename T, typename Tfield, typename Tidx>
std::optional<std::vector<Tidx>> TestEquivalence_ListMat_Vdiag(
    MyMatrix<T> const &EXT1, std::vector<MyMatrix<T>> const &ListMat1,
    std::vector<T> const &Vdiag1, MyMatrix<T> const &EXT2,
    std::vector<MyMatrix<T>> const &ListMat2, std::vector<T> const &Vdiag2,
    std::ostream &os) {
  if (EXT1.rows() != EXT2.rows()) {
    return {};
  }
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: Beginning of TestEquivalence_ListMat_Vdiag nbRow=" << EXT1.rows()
     << "\n";
#endif
  if (EXT1.rows() != EXT2.rows()) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB
    os << "PES: Not equiv because |EXT1|=" << EXT1.rows()
       << " |EXT2|=" << EXT2.rows() << "\n";
#endif
    return {};
  }
  size_t nbRow = EXT1.rows();
  bool is_symm = is_family_symmmetric(ListMat1) && is_family_symmmetric(ListMat2);
  size_t max_poss_val = weightmatrix_get_nb(is_symm, nbRow);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: max_poss_val=" << max_poss_val << "\n";
#endif
  auto f_dispatch = [&]<typename Tidx_value>() {
    return TestEquivalence_ListMat_Vdiag_Tidx_value<T, Tfield, Tidx, Tidx_value>(
        EXT1, ListMat1, Vdiag1, EXT2, ListMat2, Vdiag2, os);
  };
  return call_with_smallest_unsigned(
      max_poss_val, "TestEquivalence_ListMat_Vdiag", f_dispatch);
}

//
// The antipodal configurations and the absolute trick
//

template <typename T, typename Tidx_value> struct WeightMatrixAbs {
  Tidx_value positionZero;
  Face ArrSigns;
  WeightMatrix<true, T, Tidx_value> WMat;
};

/*
  The absolute trick for a family of vectors closed under v -> -v and a list
  of SYMMETRIC matrices, the family being given by one representative per
  antipodal pair.

  Replacing v by -v negates every scalar product v.M.w at once, so the vector
  of scalar products is defined up to a global sign. Normalizing that sign,
  here by making the first nonzero entry positive and recording whether the
  entry had to be flipped, gives a weight that does not depend on which
  representative of the pair was picked. The graph is then built on the pairs
  rather than on the vectors, which is half the rows, so a quarter of the
  weight matrix entries and a quarter of the graph vertices on top of what
  the symmetry of the matrices already saves.

  What is lost is that the graph no longer sees the signs, so it can have
  automorphisms that do not lift to the signed configuration. The caller has
  to test for that, as LinPolytopeAntipodalIntegral_CanonicForm_AbsTrick
  does, and fall back when the test fails. The entries whose weight is the
  zero vector carry no sign information, which is what positionZero marks.
 */
/*
  The two steps that every user of the absolute trick has to perform once the
  weight matrix has been canonicalized.

  The graph is built from |v.M.w| and does not see the signs, so it can carry
  automorphisms that do not lift to the signed configuration, and the signs
  themselves have to be recovered by propagation. Both can fail, and a caller
  that cannot conclude has to fall back on the whole family rather than
  return something that is not canonical.
 */

/*
  The lift of a generator of the automorphism group of the absolute graph to
  a signed permutation of the whole family, the vectors being indexed with
  [0, nbRow) for the chosen representatives and [nbRow, 2 nbRow) for their
  negatives. Nothing when the generator does not lift, which happens because
  the absolute graph does not see the signs and can carry more automorphisms
  than the signed configuration.

  A sign is propagated from the first row and the propagation is checked
  never to contradict itself. In V, 0 is unassigned, 1 and 3 are positive, 2
  and 4 negative, and 3 and 4 mark a treated row.
 */
template <typename T, typename Tidx, typename Tidx_value>
std::optional<std::vector<Tidx>>
AbsTrick_LiftGenerator(WeightMatrixAbs<T, Tidx_value> const &WMatAbs,
                       std::vector<Tidx> const &eGen, size_t nbRow) {
  std::vector<uint8_t> V(nbRow, 0);
  std::vector<Tidx> eGenRet(2 * nbRow, 0);
  auto setSign = [&](size_t const &idx, uint8_t const &val) -> void {
    if (val == 1) {
      eGenRet[idx] = eGen[idx];
      eGenRet[idx + nbRow] = eGen[idx] + nbRow;
    } else {
      eGenRet[idx] = eGen[idx] + nbRow;
      eGenRet[idx + nbRow] = eGen[idx];
    }
    V[idx] = val;
  };
  setSign(0, 1);
  while (true) {
    bool IsFinished = true;
    for (size_t i = 0; i < nbRow; i++) {
      uint8_t val = V[i];
      if (val < 3 && val != 0) {
        IsFinished = false;
        V[i] = val + 2;
        size_t iImg = eGen[i];
        // The index of (i, j) in the symmetric storage, followed along the
        // row: consecutive for j <= i, then increasing by j + 1.
        size_t idx1 = (i * (i + 1)) / 2;
        for (size_t j = 0; j < nbRow; j++) {
          if (j > 0) {
            idx1 += (j <= i) ? 1 : j;
          }
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
          if (idx1 != weightmatrix_idx<true>(nbRow, i, j)) {
            std::cerr << "PES: AbsTrick_LiftGenerator, wrong incremental "
                         "index\n";
            throw TerminalException{1};
          }
#endif
          size_t jImg = eGen[j];
          Tidx_value pos = WMatAbs.WMat.GetValueAtIndex(idx1);
          if (pos != WMatAbs.positionZero) {
            size_t idx2 = weightmatrix_idx<true>(nbRow, iImg, jImg);
            bool ChgSign = WMatAbs.ArrSigns[idx1] ^ WMatAbs.ArrSigns[idx2];
            uint8_t valJ;
            if ((ChgSign && val == 1) || (!ChgSign && val == 2)) {
              valJ = 2;
            } else {
              valJ = 1;
            }
            if (V[j] == 0) {
              setSign(j, valJ);
            } else {
              if ((valJ % 2) != (V[j] % 2)) {
                return {};
              }
            }
          }
        }
      }
    }
    if (IsFinished) {
      break;
    }
  }
  /*
    A row the propagation never reached has no determined image sign, and
    eGenRet would carry a hole there rather than a permutation. That happens
    when the entries carrying sign information do not connect the family, an
    orthogonal sum being the standard case, so the lift is declined.
   */
  for (size_t i = 0; i < nbRow; i++) {
    if (V[i] == 0) {
      return {};
    }
  }
  return eGenRet;
}

/*
  The lifts of all the generators, together with the sign changes that the
  graph cannot see. Nothing as soon as one generator does not lift: the ones
  that do form a subgroup whose generators are not available here, so the
  trick cannot conclude.

  The map Aut(configuration) -> Aut(absolute graph) has as kernel the sign
  changes preserving every scalar product, that is the assignments of +-1 to
  the rows that are constant on each connected component of "this entry
  carries sign information", the entries away from positionZero. So the
  kernel has order 2^c with c the number of components, not 2, and it is
  generated by the flip of each component. Adding only the global v -> -v
  returns too small a group as soon as the configuration is disconnected:
  on diag(1, 4, 9) every off diagonal product vanishes, the absolute graph
  on the three pairs has no automorphism at all, and the answer would be a
  group of order 2 where the truth is 8.
 */
template <typename Tidx> struct AbsTrickLift {
  // The lifts of the generators of the graph, followed by the n_comp flips.
  std::vector<std::vector<Tidx>> ListGen;
  // The number of connected components, the kernel being of order 2^n_comp.
  size_t n_comp;
};

// The lifted generators completed by the flip of each connected component,
// shared by the two ways of lifting.
template <typename T, typename Tidx, typename Tidx_value>
AbsTrickLift<Tidx>
AbsTrick_AddComponentFlips(WeightMatrixAbs<T, Tidx_value> const &WMatAbs,
                           std::vector<std::vector<Tidx>> &&ListGenRet,
                           size_t nbRow) {
  // The connected components of "this entry carries sign information". The
  // diagonal is skipped, an entry relating a row to itself says nothing
  // about relative signs.
  std::vector<int> comp(nbRow, -1);
  int n_comp = 0;
  for (size_t i = 0; i < nbRow; i++) {
    if (comp[i] != -1) {
      continue;
    }
    comp[i] = n_comp;
    std::vector<size_t> stack{i};
    while (!stack.empty()) {
      size_t u = stack.back();
      stack.pop_back();
      for (size_t v = 0; v < nbRow; v++) {
        if (comp[v] == -1 && u != v &&
            WMatAbs.WMat.GetValue(u, v) != WMatAbs.positionZero) {
          comp[v] = n_comp;
          stack.push_back(v);
        }
      }
    }
    n_comp++;
  }
  // One flip per component. With a single component this is the global
  // v -> -v and nothing more.
  for (int i_comp = 0; i_comp < n_comp; i_comp++) {
    std::vector<Tidx> eGenSign(2 * nbRow, 0);
    for (size_t iRow = 0; iRow < nbRow; iRow++) {
      if (comp[iRow] == i_comp) {
        eGenSign[iRow] = iRow + nbRow;
        eGenSign[nbRow + iRow] = iRow;
      } else {
        eGenSign[iRow] = iRow;
        eGenSign[nbRow + iRow] = iRow + nbRow;
      }
    }
    ListGenRet.push_back(eGenSign);
  }
  return AbsTrickLift<Tidx>{std::move(ListGenRet),
                            static_cast<size_t>(n_comp)};
}

template <typename T, typename Tidx, typename Tidx_value>
std::optional<AbsTrickLift<Tidx>>
AbsTrick_LiftGenerators(WeightMatrixAbs<T, Tidx_value> const &WMatAbs,
                        std::vector<std::vector<Tidx>> const &ListGen,
                        size_t nbRow) {
  std::vector<std::vector<Tidx>> ListGenRet;
  for (auto &eGen : ListGen) {
    std::optional<std::vector<Tidx>> opt =
        AbsTrick_LiftGenerator<T, Tidx, Tidx_value>(WMatAbs, eGen, nbRow);
    if (!opt) {
      return {};
    }
    ListGenRet.push_back(*opt);
  }
  return AbsTrick_AddComponentFlips<T, Tidx, Tidx_value>(
      WMatAbs, std::move(ListGenRet), nbRow);
}

/*
  What the linear lifts of all the generators share: the solver on the
  family over the field, the family and the forms there, and, over the
  rationals, the family and the forms over the integers (each form up to a
  positive multiple, which the test A M A^T = M ignores), for the checks of
  the lifts without the normalization of a fraction at every operation: they
  were 12% of the enumeration of the identity of rank 4 over the cubic field
  of discriminant 229, on the forms of rank 12.
 */
template <typename Tfield> struct AbsTrickLinearData {
  using Tring = typename underlying_ring<Tfield>::ring_type;
  // SHV_f before the solver, which refers to it: the struct does not move
  MyMatrix<Tfield> SHV_f;
  FindTransformationSolver<Tfield> solver;
  std::vector<MyMatrix<Tfield>> ListMat_f;
  MyMatrix<Tring> SHV_r;
  std::vector<MyMatrix<Tring>> ListMat_r;
  template <typename Tint, typename Tval>
  AbsTrickLinearData(MyMatrix<Tint> const &SHVhalf,
                     std::vector<MyMatrix<Tval>> const &ListMat)
      : SHV_f(UniversalMatrixConversion<Tfield, Tint>(SHVhalf)),
        solver(SHV_f) {
    for (auto &M : ListMat) {
      ListMat_f.push_back(UniversalMatrixConversion<Tfield, Tval>(M));
    }
    if constexpr (is_implementation_of_Q<Tfield>::value) {
      SHV_r = UniversalMatrixConversion<Tring, Tint>(SHVhalf);
      for (auto &M_f : ListMat_f) {
        ListMat_r.push_back(RemoveFractionMatrixPlusCoeffRing(M_f).TheMat);
      }
    }
  }
  AbsTrickLinearData(AbsTrickLinearData const &) = delete;
  AbsTrickLinearData &operator=(AbsTrickLinearData const &) = delete;
};

/*
  Whether the matrix A maps the family SHV to W and preserves the forms,
  over the integers for the rationals: with A = A_r / m, SHV_r A_r = m W_r
  and A_r M_r A_r^T = m^2 M_r, row by row with an exit at the first
  mismatch.
 */
template <typename Tfield>
bool AbsTrickLinearCheck(AbsTrickLinearData<Tfield> const &data,
                         MyMatrix<Tfield> const &A, MyMatrix<Tfield> const &W,
                         std::vector<bool> const &negated,
                         std::vector<size_t> const &img) {
  if constexpr (is_implementation_of_Q<Tfield>::value) {
    using Tring = typename underlying_ring<Tfield>::ring_type;
    FractionMatrixRing<Tfield> fa = RemoveFractionMatrixPlusCoeffRing(A);
    MyMatrix<Tring> const &A_r = fa.TheMat;
    // A_r = TheMult * A, with TheMult = TheMult_num / TheMult_den
    Tring m_num = GetNumerator_z(fa.TheMult);
    Tring m_den = GetDenominator_z(fa.TheMult);
    size_t nbRow = data.SHV_r.rows();
    int n = A_r.cols();
    MyVector<Tring> row(n);
    for (size_t i = 0; i < nbRow; i++) {
      // the row i of SHV_r A_r, against m W_i = m (+-) SHV_r.row(img[i])
      for (int j = 0; j < n; j++) {
        Tring sum(0);
        for (int k = 0; k < n; k++) {
          sum += data.SHV_r(i, k) * A_r(k, j);
        }
        Tring target = data.SHV_r(img[i], j) * m_num;
        if (negated[i]) {
          target = -target;
        }
        if (sum * m_den != target) {
          return false;
        }
      }
    }
    Tring m2_num = m_num * m_num;
    Tring m2_den = m_den * m_den;
    for (auto const &M_r : data.ListMat_r) {
      MyMatrix<Tring> P = A_r * M_r * A_r.transpose();
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
          if (P(i, j) * m2_den != M_r(i, j) * m2_num) {
            return false;
          }
        }
      }
    }
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
    bool field_ok = data.SHV_f * A == W;
    for (auto const &M : data.ListMat_f) {
      field_ok = field_ok && A * M * A.transpose() == M;
    }
    if (!field_ok) {
      std::cerr << "PES: AbsTrickLinearCheck, the check over the ring "
                   "accepts a lift that the field rejects\n";
      throw TerminalException{1};
    }
#endif
    return true;
  } else {
    if (data.SHV_f * A != W) {
      return false;
    }
    for (auto const &M : data.ListMat_f) {
      if (A * M * A.transpose() != M) {
        return false;
      }
    }
    return true;
  }
}

/*
  The lift of a generator by linear algebra, for a family SHVhalf of full rank
  together with its forms ListMat. AbsTrick_LiftGenerator propagates the signs
  and checks them on every pair, which is quadratic in the family. Here the
  signs are propagated only until every row has one, the propagation being the
  same; then the signed permutation is accepted when the matrix A realizing it
  on a basis of rows maps every vector of the family to its signed image and
  preserves every form, A M A^T = M. That is a check linear in the family.

  The two accept the same lifts. If the signs agree with the weights on every
  pair, the signed permutation preserves every scalar product, so the linear
  map it defines on the family (of full rank) exists and preserves the forms.
  Conversely, if A maps v_i to its signed image w_i and preserves the forms,
  then <w_i, w_j> = <v_i A, v_j A> = <v_i, v_j> for every pair, which is the
  agreement of the signs. A row the propagation does not reach declines the
  lift in both.

  The solver is built once on the family over the field, for all generators.
 */
template <typename Tfield, typename T, typename Tidx, typename Tidx_value>
std::optional<std::vector<Tidx>> AbsTrick_LiftGenerator_Linear(
    WeightMatrixAbs<T, Tidx_value> const &WMatAbs,
    std::vector<Tidx> const &eGen, size_t nbRow,
    AbsTrickLinearData<Tfield> const &data) {
  MyMatrix<Tfield> const &SHV_f = data.SHV_f;
  // The sign of the image of each row: 0 unassigned, 1 positive, 2 negative.
  std::vector<uint8_t> V(nbRow, 0);
  std::vector<size_t> queue{0};
  V[0] = 1;
  size_t n_assigned = 1;
  for (size_t pos_q = 0; pos_q < queue.size() && n_assigned < nbRow; pos_q++) {
    size_t i = queue[pos_q];
    uint8_t val = V[i];
    size_t iImg = eGen[i];
    for (size_t j = 0; j < nbRow && n_assigned < nbRow; j++) {
      if (V[j] != 0) {
        continue;
      }
      size_t idx1 = weightmatrix_idx<true>(nbRow, i, j);
      if (WMatAbs.WMat.GetValueAtIndex(idx1) == WMatAbs.positionZero) {
        continue;
      }
      size_t idx2 = weightmatrix_idx<true>(nbRow, iImg, eGen[j]);
      bool ChgSign = WMatAbs.ArrSigns[idx1] ^ WMatAbs.ArrSigns[idx2];
      V[j] = ((ChgSign && val == 1) || (!ChgSign && val == 2)) ? 2 : 1;
      queue.push_back(j);
      n_assigned++;
    }
  }
  if (n_assigned < nbRow) {
    return {};
  }
  // The signed images w_i of the rows, and the matrix realizing them.
  int n = SHV_f.cols();
  MyMatrix<Tfield> W(nbRow, n);
  std::vector<Tidx> eGenRet(2 * nbRow, 0);
  std::vector<bool> negated(nbRow);
  std::vector<size_t> img(nbRow);
  for (size_t i = 0; i < nbRow; i++) {
    size_t iImg = eGen[i];
    negated[i] = V[i] != 1;
    img[i] = iImg;
    if (V[i] == 1) {
      eGenRet[i] = iImg;
      eGenRet[i + nbRow] = iImg + nbRow;
      W.row(i) = SHV_f.row(iImg);
    } else {
      eGenRet[i] = iImg + nbRow;
      eGenRet[i + nbRow] = iImg;
      W.row(i) = -SHV_f.row(iImg);
    }
  }
  auto f_id = [](int iRow) -> int { return iRow; };
  std::optional<MyMatrix<Tfield>> opt_A =
      data.solver.solve_field_raw_f(W, f_id);
  if (!opt_A) {
    return {};
  }
  if (!AbsTrickLinearCheck(data, *opt_A, W, negated, img)) {
    return {};
  }
  return eGenRet;
}

/*
  The lifts of all the generators by linear algebra, for a family of full
  rank with its forms, the same as AbsTrick_LiftGenerators returns (checked
  against it under SANITY_CHECK_POLYTOPE_EQUI_STAB); the pairwise lift serves
  a family that is not of full rank.
 */
template <typename T, typename Tval, typename Tint, typename Tidx,
          typename Tidx_value>
std::optional<AbsTrickLift<Tidx>> AbsTrick_LiftGenerators_ListMat(
    WeightMatrixAbs<T, Tidx_value> const &WMatAbs,
    std::vector<std::vector<Tidx>> const &ListGen, size_t nbRow,
    MyMatrix<Tint> const &SHVhalf, std::vector<MyMatrix<Tval>> const &ListMat) {
  using Tfield = typename overlying_field<Tval>::field_type;
  AbsTrickLinearData<Tfield> data(SHVhalf, ListMat);
  if (!data.solver.full_rank) {
    return AbsTrick_LiftGenerators<T, Tidx, Tidx_value>(WMatAbs, ListGen,
                                                         nbRow);
  }
  std::vector<std::vector<Tidx>> ListGenRet;
  bool all_lift = true;
  for (auto &eGen : ListGen) {
    std::optional<std::vector<Tidx>> opt =
        AbsTrick_LiftGenerator_Linear<Tfield, T, Tidx, Tidx_value>(
            WMatAbs, eGen, nbRow, data);
    if (!opt) {
      all_lift = false;
      break;
    }
    ListGenRet.push_back(*opt);
  }
  std::optional<AbsTrickLift<Tidx>> result;
  if (all_lift) {
    result = AbsTrick_AddComponentFlips<T, Tidx, Tidx_value>(
        WMatAbs, std::move(ListGenRet), nbRow);
  }
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
  std::optional<AbsTrickLift<Tidx>> result_pair =
      AbsTrick_LiftGenerators<T, Tidx, Tidx_value>(WMatAbs, ListGen, nbRow);
  bool same = result.has_value() == result_pair.has_value();
  if (same && result) {
    same = result->ListGen == result_pair->ListGen &&
           result->n_comp == result_pair->n_comp;
  }
  if (!same) {
    std::cerr << "PES: AbsTrick_LiftGenerators_ListMat, the linear and the "
                 "pairwise lifts differ\n";
    throw TerminalException{1};
  }
#endif
  return result;
}

// Whether every generator lifts, for the callers that only need to know.
template <typename T, typename Tidx, typename Tidx_value>
bool AbsTrick_TestLiftGenerators(
    WeightMatrixAbs<T, Tidx_value> const &WMatAbs,
    std::vector<std::vector<Tidx>> const &ListGen, size_t nbRow) {
  for (auto &eGen : ListGen) {
    if (!AbsTrick_LiftGenerator<T, Tidx, Tidx_value>(WMatAbs, eGen, nbRow)) {
      return false;
    }
  }
  return true;
}

// Whether every generator lifts, by linear algebra when the family has full
// rank, for the callers that only need to know.
template <typename T, typename Tval, typename Tint, typename Tidx,
          typename Tidx_value>
bool AbsTrick_TestLiftGenerators_ListMat(
    WeightMatrixAbs<T, Tidx_value> const &WMatAbs,
    std::vector<std::vector<Tidx>> const &ListGen, size_t nbRow,
    MyMatrix<Tint> const &SHVhalf, std::vector<MyMatrix<Tval>> const &ListMat) {
  using Tfield = typename overlying_field<Tval>::field_type;
  AbsTrickLinearData<Tfield> data(SHVhalf, ListMat);
  if (!data.solver.full_rank) {
    return AbsTrick_TestLiftGenerators<T, Tidx, Tidx_value>(WMatAbs, ListGen,
                                                            nbRow);
  }
  bool all_lift = true;
  for (auto &eGen : ListGen) {
    if (!AbsTrick_LiftGenerator_Linear<Tfield, T, Tidx, Tidx_value>(
            WMatAbs, eGen, nbRow, data)) {
      all_lift = false;
      break;
    }
  }
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
  if (all_lift != AbsTrick_TestLiftGenerators<T, Tidx, Tidx_value>(
                      WMatAbs, ListGen, nbRow)) {
    std::cerr << "PES: AbsTrick_TestLiftGenerators_ListMat, the linear and "
                 "the pairwise tests differ\n";
    throw TerminalException{1};
  }
#endif
  return all_lift;
}

/*
  The sign of each row, indexed by its CANONICAL position, propagated along
  the entries whose weight is not the zero one, those being the only ones
  that relate two signs. Everything is scanned in canonical order, so the
  answer depends only on the configuration and not on the order the rows
  happened to arrive.

  Only the entries away from positionZero carry sign information, so the
  propagation can fail to reach every row: on an orthogonal sum every off
  diagonal scalar product vanishes and nothing is related to anything,
  diag(1, 4, 9) being the smallest example. The remaining signs are then not
  determined, and this returns nothing rather than picking them from the
  arbitrary representatives.

  Only relative signs matter, the first canonical row being pinned to +1.
 */
template <typename T, typename Tidx, typename Tidx_value>
std::optional<std::vector<int>>
AbsTrick_GetSigns(WeightMatrixAbs<T, Tidx_value> const &WMatAbs,
                  std::vector<Tidx> const &CanonicOrd, size_t nbRow) {
  std::vector<int> ListSigns(nbRow, 0);
  ListSigns[0] = 1;
  auto SetSign = [&](size_t const &i_row) -> bool {
    size_t i_row_orig = CanonicOrd[i_row];
    for (size_t k_row = 0; k_row < nbRow; k_row++) {
      if (k_row != i_row && ListSigns[k_row] != 0) {
        size_t k_row_orig = CanonicOrd[k_row];
        if (WMatAbs.WMat.GetValue(i_row_orig, k_row_orig) !=
            WMatAbs.positionZero) {
          size_t idx = weightmatrix_idx<true>(nbRow, i_row_orig, k_row_orig);
          bool ChgSign = WMatAbs.ArrSigns[idx];
          int ValSign = 1 - 2 * static_cast<int>(ChgSign);
          ListSigns[i_row] = ValSign * ListSigns[k_row];
          return true;
        }
      }
    }
    return false;
  };
  while (true) {
    int nbUndone = 0;
    int nbAssigned = 0;
    for (size_t i_row = 0; i_row < nbRow; i_row++) {
      if (ListSigns[i_row] == 0) {
        nbUndone++;
        if (SetSign(i_row)) {
          nbAssigned++;
        }
      }
    }
    if (nbUndone == 0) {
      break;
    }
    if (nbAssigned == 0) {
      return {};
    }
  }
  return ListSigns;
}

template <typename T, typename Tint, typename Tidx_value>
WeightMatrixAbs<std::vector<T>, Tidx_value>
T_TranslateToMatrixAntipodal_AbsTrick_ListMat_SHV(
    std::vector<MyMatrix<T>> const &ListMat, MyMatrix<Tint> const &SHV,
    std::ostream &os) {
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
  for (auto &eMat : ListMat) {
    if (!IsSymmetricMatrix(eMat)) {
      std::cerr << "PES: T_TranslateToMatrixAntipodal_AbsTrick_ListMat_SHV "
                << "requires symmetric matrices\n";
      throw TerminalException{1};
    }
  }
#endif
  size_t nbPair = SHV.rows();
  size_t nbMat = ListMat.size();
  size_t n_ent = (nbPair * (nbPair + 1)) / 2;
  std::vector<Tidx_value> INP_TheMat(n_ent);
  Face ArrSigns(n_ent);
  std::vector<std::vector<T>> INP_ListWeight;
  // A weight gets the index of its first appearance whatever the container,
  // and the weights are reordered at the end, so a hash map serves.
  std::unordered_map<std::vector<T>, Tidx_value> ValueMap;
  Tidx_value idxWeight = 0;
  Tidx_value miss_val = std::numeric_limits<Tidx_value>::max();
  Tidx_value positionZero = miss_val;
  auto set_entry = [&](size_t iRow, size_t jRow, Tidx_value pos,
                       bool eChg) -> void {
    size_t idx = weightmatrix_idx<true>(nbPair, iRow, jRow);
    INP_TheMat[idx] = pos;
    ArrSigns[idx] = eChg;
  };
  // The family over T. The two products below mix a Gram entry with a vector
  // entry, and there is no operator between T and Tint for a T that is not a
  // plain rational. Converting here rather than in the loops costs one
  // nbPair x n conversion instead of one per entry of the weight matrix,
  // which is quadratic in nbPair.
  MyMatrix<T> SHV_T = UniversalMatrixConversion<T, Tint>(SHV);
  // The scalar products are the entries of SHV M SHV^T, computed as matrix
  // products a block of pairs at a time, as in T_TranslateToMatrix_ListMat_SHV:
  // the pairs [b0, b1) against the pairs below b1, which are the ones read for
  // them, the weight matrix being symmetric.
  size_t const block_size = 64;
  std::vector<MyMatrix<T>> ListSHVM(nbMat);
  for (size_t iMat = 0; iMat < nbMat; iMat++) {
    ListSHVM[iMat] = SHV_T * ListMat[iMat];
  }
  std::vector<MyMatrix<T>> ListBlock(nbMat);
  size_t b0 = 0;
  std::vector<T> ListScal(nbMat);
  for (size_t iPair = 0; iPair < nbPair; iPair++) {
    if (iPair % block_size == 0) {
      b0 = iPair;
      size_t b1 = std::min(nbPair, b0 + block_size);
      for (size_t iMat = 0; iMat < nbMat; iMat++) {
        ListBlock[iMat] = ListSHVM[iMat].middleRows(b0, b1 - b0) *
                          SHV_T.topRows(b1).transpose();
      }
    }
    for (size_t jPair = 0; jPair <= iPair; jPair++) {
      for (size_t iMat = 0; iMat < nbMat; iMat++) {
        ListScal[iMat] = ListBlock[iMat](iPair - b0, jPair);
      }
      // Normalize the global sign on the first nonzero entry.
      bool ChgSign = false;
      bool is_zero = true;
      for (size_t iMat = 0; iMat < nbMat; iMat++) {
        if (ListScal[iMat] != 0) {
          is_zero = false;
          if (ListScal[iMat] < 0) {
            ChgSign = true;
          }
          break;
        }
      }
      if (ChgSign) {
        for (size_t iMat = 0; iMat < nbMat; iMat++) {
          ListScal[iMat] = -ListScal[iMat];
        }
      }
      Tidx_value &value = ValueMap[ListScal];
      if (value == 0) {
        if (positionZero == miss_val && is_zero) {
          positionZero = idxWeight;
        }
        idxWeight++;
        value = idxWeight;
        INP_ListWeight.push_back(ListScal);
      }
      Tidx_value pos = value - 1;
      set_entry(iPair, jPair, pos, ChgSign);
    }
  }
  bool weight_ordered = false;
  WeightMatrix<true, std::vector<T>, Tidx_value> WMat(
      nbPair, INP_TheMat, INP_ListWeight, weight_ordered, os);
  positionZero = WMat.ReorderingSetWeight_specificPosition(positionZero);
  return {positionZero, std::move(ArrSigns), std::move(WMat)};
}

template <typename T, typename Tidx_value>
WeightMatrixAbs<T, Tidx_value> GetSimpleWeightMatrixAntipodal_AbsTrick(
    MyMatrix<T> const &TheEXT, MyMatrix<T> const &Qmat, std::ostream &os) {
  static_assert(is_totally_ordered<T>::value,
                "Requires T to be a totally ordered field");
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  SecondTime time;
#endif
  size_t nbPair = TheEXT.rows();
  size_t nbCol = TheEXT.cols();
  size_t n_ent = (nbPair * (nbPair + 1)) / 2;
  std::vector<Tidx_value> INP_TheMat(n_ent);
  Face ArrSigns(n_ent);
  std::vector<T> INP_ListWeight;
  std::unordered_map<T, Tidx_value> ValueMap;
  Tidx_value idxWeight = 0;
  Tidx_value miss_val = std::numeric_limits<Tidx_value>::max();
  Tidx_value positionZero = miss_val;
  //
  auto set_entry = [&](size_t iRow, size_t jRow, Tidx_value pos,
                       bool eChg) -> void {
    size_t idx = weightmatrix_idx<true>(nbPair, iRow, jRow);
    INP_TheMat[idx] = pos;
    ArrSigns[idx] = eChg;
  };
  MyVector<T> V(nbCol);
  for (size_t iPair = 0; iPair < nbPair; iPair++) {
    for (size_t iCol = 0; iCol < nbCol; iCol++) {
      T eSum = 0;
      for (size_t jCol = 0; jCol < nbCol; jCol++)
        AddMul(eSum, Qmat(iCol, jCol), TheEXT(iPair, jCol));
      V(iCol) = eSum;
    }
    for (size_t jPair = 0; jPair <= iPair; jPair++) {
      T eScal = 0;
      for (size_t iCol = 0; iCol < nbCol; iCol++)
        AddMul(eScal, V(iCol), TheEXT(jPair, iCol));
      bool ChgSign = false;
      if (eScal < 0) {
        eScal = -eScal;
        ChgSign = true;
      }
      Tidx_value &value = ValueMap[eScal];
      if (value == 0) {
        // This is a missing value
        if (positionZero == miss_val && eScal == 0)
          positionZero = idxWeight;
        idxWeight++;
        value = idxWeight;
        INP_ListWeight.push_back(eScal);
      }
      Tidx_value pos = value - 1;
      set_entry(iPair, jPair, pos, ChgSign);
    }
  }
  /* This cannot be simplified be a classic constructor
     WeightMatrix(nbRow,f1,f2)
     because we also need to compute the positionZero and the ArrSigns. */
  bool weight_ordered = false;
  WeightMatrix<true, T, Tidx_value> WMat(nbPair, INP_TheMat, INP_ListWeight,
                                         weight_ordered, os);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: Before positionZero=" << positionZero << "\n";
#endif
  positionZero = WMat.ReorderingSetWeight_specificPosition(positionZero);
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: After positionZero=" << positionZero << "\n";
#endif
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: GetSimpleWeightMatrixAntipodal_AbsTrick|=" << time << "\n";
#endif
  return {positionZero, std::move(ArrSigns), std::move(WMat)};
}

template <typename T, typename Tidx_value>
WeightMatrix<true, T, Tidx_value>
GetSimpleWeightMatrixAntipodal(MyMatrix<T> const &TheEXT,
                               MyMatrix<T> const &Qmat, std::ostream &os) {
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  SecondTime time;
#endif
  size_t nbPair = TheEXT.rows();
  size_t nbCol = TheEXT.cols();
  size_t INP_nbRow = 2 * nbPair;
  size_t nb = nbPair * (2 * nbPair + 1);
  std::vector<Tidx_value> INP_TheMat(nb);
  std::vector<T> INP_ListWeight;
  std::unordered_map<T, Tidx_value> ValueMap;
  Tidx_value idxWeight = 0;
  //
  auto set_entry = [&](size_t iRow, size_t jRow, Tidx_value pos) -> void {
    size_t idx = weightmatrix_idx<true>(2 * nbPair, iRow, jRow);
    INP_TheMat[idx] = pos;
  };
  MyVector<T> V(nbCol);
  for (size_t iPair = 0; iPair < nbPair; iPair++) {
    for (size_t iCol = 0; iCol < nbCol; iCol++) {
      T eSum = 0;
      for (size_t jCol = 0; jCol < nbCol; jCol++)
        AddMul(eSum, Qmat(iCol, jCol), TheEXT(iPair, jCol));
      V(iCol) = eSum;
    }
    for (size_t jPair = 0; jPair <= iPair; jPair++) {
      T eSum1 = 0;
      for (size_t iCol = 0; iCol < nbCol; iCol++)
        AddMul(eSum1, V(iCol), TheEXT(jPair, iCol));
      T eSum2 = -eSum1;
      Tidx_value &value1 = ValueMap[eSum1];
      if (value1 == 0) {
        // This is a missing value
        idxWeight++;
        value1 = idxWeight;
        INP_ListWeight.push_back(eSum1);
      }
      Tidx_value &value2 = ValueMap[eSum2];
      if (value2 == 0) {
        // This is a missing value
        idxWeight++;
        value2 = idxWeight;
        INP_ListWeight.push_back(eSum2);
      }
      Tidx_value pos1 = value1 - 1;
      Tidx_value pos2 = value2 - 1;
      set_entry(2 * iPair, 2 * jPair, pos1);
      set_entry(2 * iPair + 1, 2 * jPair, pos2);
      set_entry(2 * iPair, 2 * jPair + 1, pos2);
      set_entry(2 * iPair + 1, 2 * jPair + 1, pos1);
    }
  }
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: GetSimpleWeightMatrixAntipodal|=" << time << "\n";
#endif
  bool weight_ordered = false;
  return WeightMatrix<true, T, Tidx_value>(INP_nbRow, INP_TheMat,
                                           INP_ListWeight, weight_ordered, os);
}

template <typename T, typename Tidx_value>
WeightMatrix<true, T, Tidx_value>
GetWeightMatrixAntipodal(MyMatrix<T> const &TheEXT, std::ostream &os) {
  MyMatrix<T> Qmat = GetQmatrix(TheEXT, os);
  return GetSimpleWeightMatrixAntipodal<T, Tidx_value>(TheEXT, Qmat, os);
}

template <typename T> void SignRenormalizationMatrix(MyMatrix<T> &M) {
  size_t nbRow = M.rows();
  size_t n = M.cols();
  auto get_need_chgsign = [&](int const &iRow) -> bool {
    for (size_t i = 0; i < n; i++) {
      T eVal = M(iRow, i);
      if (eVal != 0) {
        return eVal < 0;
      }
    }
    return false;
  };
  for (size_t iRow = 0; iRow < nbRow; iRow++) {
    if (get_need_chgsign(iRow)) {
      for (size_t i = 0; i < n; i++)
        M(iRow, i) = -M(iRow, i);
    }
  }
}

/*
  Consider the case of the A2 root system with vectors
  \pm (1,0), \pm (0,1), \pm (1,1).
  If we consider the automorphisms of this vector configuration what we get is:
  ---Rotation by 2pi / 6 : Define subgroup of size 6
  ---Symmetry by axis.
  All together the group is of size 12.
  ----
  If we consider the absolute graph formed by the 3 vectors: (1,0), (0,1) and
  (1,1) then we get that this system defined a complete graph on 3 elements. So
  the group is of size 6. So, we indeed have the equality G = {\pm Id} x
  G_{abs}.
  ---
  The following holds:
  ---The construction of the weight matrix and so on means that orthogonal
  transformation on the vectors are not a problem.
  ---Since the absolute graph is the complete graph, we obtain that any ordering
  of the vector is possible by the canonicalization code.
  ---Thus if we put the vectors (1,0), (0,1) and (1,1)
  then the absolute canonicalization code may return us
  {(1,0), (0,1), (1,1)} or {(1,0), (1,1), (0,1)}.
  I think the hermite normal form of those are different.
  So, the method does not work.
  ---But we may be able to do something better. We still have the signs
  to be assigned.
*/
template <typename Tint, typename Tidx_value>
std::optional<MyMatrix<Tint>>
LinPolytopeAntipodalIntegral_CanonicForm_AbsTrick_Tidx_value(
    MyMatrix<Tint> const &EXT, MyMatrix<Tint> const &Qmat, std::ostream &os) {
  using Tgr = GraphBitset;
  size_t nbRow = EXT.rows();
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  SecondTime time;
#endif
  WeightMatrixAbs<Tint, Tidx_value> WMatAbs =
      GetSimpleWeightMatrixAntipodal_AbsTrick<Tint, Tidx_value>(EXT, Qmat, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: GetSimpleWeightMatrixAntipodal_AbsTrick|=" << time << "\n";
#endif

  using Tidx = uint32_t;
  std::pair<std::vector<Tidx>, std::vector<std::vector<Tidx>>> ePair =
      GetGroupCanonicalizationVector_Kernel<Tint, Tgr, Tidx, Tidx_value>(
          WMatAbs.WMat, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: GetGroupCanonicalizationVector_Kernel|=" << time << "\n";
#endif

  // A generator of the absolute graph need not lift to the signed
  // configuration; when one does not, the trick cannot conclude.
  if (!AbsTrick_TestLiftGenerators<Tint, Tidx, Tidx_value>(WMatAbs,
                                                           ePair.second,
                                                           nbRow)) {
    return {};
  }
  //
  std::vector<Tidx> const &CanonicOrd = ePair.first;
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: GetCanonicalizationVector_Kernel|=" << time << "\n";
#endif

  size_t n_cols = EXT.cols();
  MyMatrix<Tint> EXTreord(nbRow, n_cols);
  std::optional<std::vector<int>> opt_signs =
      AbsTrick_GetSigns<Tint, Tidx, Tidx_value>(WMatAbs, CanonicOrd, nbRow);
  if (!opt_signs) {
    // The signs are not determined by the graph, see AbsTrick_GetSigns.
    return {};
  }
  std::vector<int> const &ListSigns = *opt_signs;
  for (size_t i_row = 0; i_row < nbRow; i_row++) {
    int j_row = CanonicOrd[i_row];
    int eSign = ListSigns[i_row];
    for (size_t i_col = 0; i_col < n_cols; i_col++)
      EXTreord(i_row, i_col) = eSign * EXT(j_row, i_col);
  }
#ifdef DEBUG_POLYTOPE_EQUI_STAB
  os << "PES: EXTreord=\n";
  WriteMatrix(os, EXTreord);
  WriteMatrixGAP(os, EXTreord);
  os << "\n";
#endif
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: EXTreord|=" << time << "\n";
#endif

  MyMatrix<Tint> RedMat = ComputeColHermiteNormalForm_second(EXTreord);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: ComputeColHermiteNormalForm|=" << time << "\n";
#endif
  SignRenormalizationMatrix(RedMat);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB
  os << "|PES: SignRenormalizationMatrix|=" << time << "\n";
#endif
  return RedMat;
}

template <typename Tint>
std::optional<MyMatrix<Tint>> LinPolytopeAntipodalIntegral_CanonicForm_AbsTrick(
    MyMatrix<Tint> const &EXT, MyMatrix<Tint> const &Qmat, std::ostream &os) {
  size_t nbRow = EXT.rows();
  // The absolute weight matrix is symmetric.
  size_t max_poss_val = weightmatrix_get_nb<true>(nbRow);
  auto f_dispatch = [&]<typename Tidx_value>() {
    return LinPolytopeAntipodalIntegral_CanonicForm_AbsTrick_Tidx_value<
        Tint, Tidx_value>(EXT, Qmat, os);
  };
  return call_with_smallest_unsigned(
      max_poss_val, "LinPolytopeAntipodalIntegral_CanonicForm_AbsTrick", f_dispatch);
}

//
// Several asymmetric matrices
//

/*
  With is_symm = false the matrices in ListMat do not have to be symmetric.

  With is_symm = true they do, and the caller has to know it: the weight
  matrix then keeps only the lower triangle, and the graph handed to nauty
  has nbRow + 2 vertices instead of 2 nbRow + 1. That is half the entries
  and half the vertices, so a quarter of the edges, and the edges are what
  the canonical labelling is bounded by. A Gram matrix is symmetric, so
  everything canonicalizing a lattice belongs on that side.
 */
template <bool is_symm, typename T, typename Tint, typename Tidx_value>
WeightMatrix<is_symm, std::vector<T>, Tidx_value>
T_TranslateToMatrix_ListMat_SHV(std::vector<MyMatrix<T>> const &ListMat,
                                MyMatrix<Tint> const &SHV, std::ostream &os) {
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
  if (is_symm) {
    for (auto &eMat : ListMat) {
      if (!IsSymmetricMatrix(eMat)) {
        std::cerr << "PES: T_TranslateToMatrix_ListMat_SHV was asked for a "
                  << "symmetric weight matrix but a matrix of ListMat is not "
                  << "symmetric\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  size_t nbRow = SHV.rows();
  size_t nbMat = ListMat.size();
  // The scalar products are the entries of SHV M SHV^T. They are computed by
  // matrix products, a block of rows at a time so that the memory stays that
  // of a block: the rows [b0, b1) against the columns f2 reads for them,
  // those below b1 in the symmetric case and all of them otherwise. This
  // relies on the order in which the WeightMatrix constructor calls f1, row
  // after row from 0. Tc is the type of the products: T, or int64_t when T
  // is an integer type and the bound below certifies that every product and
  // sum fits (the GMP matrix products dominated the canonical forms of the
  // rank 24 lattices).
  auto compute = [&]<typename Tc>(std::vector<MyMatrix<Tc>> const &ListMatC,
                                  MyMatrix<Tc> const &SHV_C)
      -> WeightMatrix<is_symm, std::vector<T>, Tidx_value> {
    size_t const block_size = 64;
    std::vector<MyMatrix<Tc>> ListSHVM(nbMat);
    for (size_t iMat = 0; iMat < nbMat; iMat++) {
      ListSHVM[iMat] = SHV_C * ListMatC[iMat];
    }
    std::vector<MyMatrix<Tc>> ListBlock(nbMat);
    size_t b0 = 0;
    size_t cur_row = 0;
    auto f1 = [&](size_t iRow) -> void {
      cur_row = iRow;
      if (iRow % block_size != 0) {
        return;
      }
      b0 = iRow;
      size_t b1 = std::min(nbRow, b0 + block_size);
      size_t n_col = is_symm ? b1 : nbRow;
      for (size_t iMat = 0; iMat < nbMat; iMat++) {
        ListBlock[iMat] = ListSHVM[iMat].middleRows(b0, b1 - b0) *
                          SHV_C.topRows(n_col).transpose();
      }
    };
    std::vector<T> ListScal(nbMat);
    // Returned by reference: the weight matrix copies it only for a new
    // weight.
    auto f2 = [&](size_t iCol) -> std::vector<T> const & {
      for (size_t iMat = 0; iMat < nbMat; iMat++) {
        ListScal[iMat] = UniversalScalarConversion<T, Tc>(
            ListBlock[iMat](cur_row - b0, iCol));
      }
      return ListScal;
    };
    return WeightMatrix<is_symm, std::vector<T>, Tidx_value>(nbRow, f1, f2,
                                                             os);
  };
  if constexpr (is_implementation_of_Z<T>::value) {
    // |(SHV M SHV^T)_ij| <= n^2 max|SHV|^2 max|M|, and the partial sums of
    // both products stay below it.
    Tint maxV(0);
    for (int i = 0; i < SHV.rows(); i++) {
      for (int k = 0; k < SHV.cols(); k++) {
        Tint a = T_abs(SHV(i, k));
        if (a > maxV) {
          maxV = a;
        }
      }
    }
    T maxM(0);
    for (auto const &eMat : ListMat) {
      for (int i = 0; i < eMat.rows(); i++) {
        for (int k = 0; k < eMat.cols(); k++) {
          T a = T_abs(eMat(i, k));
          if (a > maxM) {
            maxM = a;
          }
        }
      }
    }
    T n_T(SHV.cols());
    T maxV_T = UniversalScalarConversion<T, Tint>(maxV);
    T bound = n_T * n_T * maxV_T * maxV_T * maxM;
    T limit = UniversalScalarConversion<T, int64_t>(int64_t(1) << 62);
    if (bound < limit) {
      std::vector<MyMatrix<int64_t>> ListMat64;
      for (auto const &eMat : ListMat) {
        ListMat64.push_back(UniversalMatrixConversion<int64_t, T>(eMat));
      }
      return compute(ListMat64, UniversalMatrixConversion<int64_t, Tint>(SHV));
    }
  }
  // The family over T, for the same reason as in the antipodal variant above:
  // the products mix a Gram entry with a vector entry, and the conversion is
  // paid once for the family rather than once per entry of the weight matrix.
  return compute(ListMat, UniversalMatrixConversion<T, Tint>(SHV));
}

template <bool is_symmetric, typename T, typename Tidx_value>
WeightMatrix<is_symmetric, std::vector<T>, Tidx_value>
GetWeightMatrix_ListComm(MyMatrix<T> const &TheEXT, MyMatrix<T> const &GramMat,
                         std::vector<MyMatrix<T>> const &ListComm,
                         std::ostream &os) {
  size_t nbRow = TheEXT.rows();
  size_t nbCol = TheEXT.cols();
  size_t nbComm = ListComm.size();
  std::vector<MyMatrix<T>> ListProd;
  ListProd.push_back(GramMat);
  for (size_t iComm = 0; iComm < nbComm; iComm++) {
    MyMatrix<T> eProd = ListComm[iComm] * GramMat;
    ListProd.push_back(eProd);
  }
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB
  // A symmetric weight matrix keeps only the lower triangle, which is only
  // valid when every product is symmetric.
  if constexpr (is_symmetric) {
    for (auto &eProd : ListProd) {
      if (!IsSymmetricMatrix(eProd)) {
        std::cerr << "PES: GetWeightMatrix_ListComm was asked for a symmetric "
                     "weight matrix but a product is not symmetric\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  MyMatrix<T> M(nbComm + 1, nbCol);
  auto f1 = [&](size_t iRow) -> void {
    for (size_t iMat = 0; iMat <= nbComm; iMat++) {
      for (size_t iCol = 0; iCol < nbCol; iCol++) {
        T eSum = 0;
        for (size_t jCol = 0; jCol < nbCol; jCol++)
          AddMul(eSum, ListProd[iMat](iCol, jCol), TheEXT(iRow, jCol));
        M(iMat, iCol) = eSum;
      }
    }
  };
  std::vector<T> eVectSum(nbComm + 1);
  auto f2 = [&](size_t jRow) -> std::vector<T> {
    for (size_t iMat = 0; iMat <= nbComm; iMat++) {
      T eSum = 0;
      for (size_t iCol = 0; iCol < nbCol; iCol++)
        AddMul(eSum, TheEXT(jRow, iCol), M(iMat, iCol));
      eVectSum[iMat] = eSum;
    }
    return eVectSum;
  };
  return WeightMatrix<is_symmetric, std::vector<T>, Tidx_value>(nbRow, f1, f2,
                                                                os);
}

template <typename T, typename Tidx_value>
WeightMatrix<false, std::vector<T>, Tidx_value>
GetWeightMatrix_ListMatrix(std::vector<MyMatrix<T>> const &ListMatrix,
                           MyMatrix<T> const &TheEXT, std::ostream &os) {
  size_t nbRow = TheEXT.rows();
  size_t nbCol = TheEXT.cols();
  size_t nbMat = ListMatrix.size();
  MyMatrix<T> M(nbMat, nbCol);
  auto f1 = [&](size_t iRow) -> void {
    for (size_t iMat = 0; iMat < nbMat; iMat++) {
      for (size_t iCol = 0; iCol < nbCol; iCol++) {
        T eSum = 0;
        for (size_t jCol = 0; jCol < nbCol; jCol++)
          AddMul(eSum, ListMatrix[iMat](iCol, jCol), TheEXT(iRow, jCol));
        M(iMat, iCol) = eSum;
      }
    }
  };
  std::vector<T> eVectScal(nbMat);
  auto f2 = [&](size_t jRow) -> std::vector<T> {
    for (size_t iMat = 0; iMat < nbMat; iMat++) {
      T eSum = 0;
      for (size_t iCol = 0; iCol < nbCol; iCol++)
        AddMul(eSum, TheEXT(jRow, iCol), M(iMat, iCol));
      eVectScal[iMat] = eSum;
    }
    return eVectScal;
  };
  return WeightMatrix<false, std::vector<T>, Tidx_value>(nbRow, f1, f2, os);
}

//
// Various construction of weighted matrix
//

template <typename T, typename Tint, typename Tidx_value>
WeightMatrix<true, T, Tidx_value>
T_TranslateToMatrix_QM_SHV(MyMatrix<T> const &qMat, MyMatrix<Tint> const &SHV,
                           std::ostream &os) {
  size_t nbRow = SHV.rows();
  size_t n = qMat.rows();
  size_t INP_nbRow = nbRow;
  size_t nbPair = nbRow / 2;
  size_t nb = nbPair * (2 * nbPair + 1);
  std::vector<Tidx_value> INP_TheMat(nb);
  std::vector<T> INP_ListWeight;
  std::unordered_map<T, Tidx_value> ValueMap;
  Tidx_value idxWeight = 0;
  //
  auto set_entry = [&](size_t iRow, size_t iCol, Tidx_value val) -> void {
    size_t idx = weightmatrix_idx<true>(nbRow, iRow, iCol);
    INP_TheMat[idx] = val;
  };
  for (size_t iPair = 0; iPair < nbPair; iPair++) {
    MyVector<T> V(n);
    for (size_t i = 0; i < n; i++) {
      T eVal = 0;
      for (size_t j = 0; j < n; j++)
        AddMul(eVal, qMat(j, i), SHV(2 * iPair, j));
      V(i) = eVal;
    }
    for (size_t jPair = 0; jPair <= iPair; jPair++) {
      T eScal = 0;
      for (size_t i = 0; i < n; i++)
        AddMul(eScal, V(i), SHV(2 * jPair, i));
      Tidx_value &value1 = ValueMap[eScal];
      if (value1 == 0) {
        // This is a missing value
        idxWeight++;
        value1 = idxWeight;
        INP_ListWeight.push_back(eScal);
      }
      Tidx_value &value2 = ValueMap[-eScal];
      if (value2 == 0) {
        // This is a missing value
        idxWeight++;
        value2 = idxWeight;
        INP_ListWeight.push_back(-eScal);
      }
      Tidx_value pos1 = value1 - 1;
      Tidx_value pos2 = value2 - 1;
      set_entry(2 * iPair, 2 * jPair, pos1);
      set_entry(2 * iPair + 1, 2 * jPair, pos2);
      set_entry(2 * iPair, 2 * jPair + 1, pos2);
      set_entry(2 * iPair + 1, 2 * jPair + 1, pos1);
    }
  }
  bool weight_ordered = false;
  return WeightMatrix<true, T, Tidx_value>(INP_nbRow, INP_TheMat,
                                           INP_ListWeight, weight_ordered, os);
}

// clang-format off
#endif  // SRC_GROUP_POLYTOPEEQUISTAB_H_
// clang-format on
