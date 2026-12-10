// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GROUP_POLYTOPEEQUISTABINT_H_
#define SRC_GROUP_POLYTOPEEQUISTABINT_H_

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
#include "MatrixGroup.h"
#include "PolytopeEquiStab.h"
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef TIMINGS
#define TIMINGS_POLYTOPE_EQUI_STAB_INT
#endif

#ifdef DEBUG
#define DEBUG_POLYTOPE_EQUI_STAB_INT
#endif

#ifdef DISABLE_DEBUG_POLYTOPE_EQUI_STAB_INT
#undef DEBUG_POLYTOPE_EQUI_STAB_INT
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_THRESHOLD_SUBSET_SCHEME_INT_CANONIC
#define SANITY_CHECK_POLYTOPE_EQUI_STAB_INT
#endif

/*
  Whether the whole configuration, the vectors, the matrices and the diagonal,
  has integral entries, and the conversions that follow.

  The weight matrix of a configuration is built out of the scalar products
  v A w and of the diagonal, so an integral configuration lets it be built
  over the ring rather than over the field. The weights are only ever compared
  with one another, an order that is the same in both, so the permutations
  found are the same. What differs is that a rational multiplication
  normalizes its result by a gcd and a ring one does not.
 */
template <typename T>
bool IsIntegralConfiguration(MyMatrix<T> const &SHV_T,
                             std::vector<MyMatrix<T>> const &ListMat,
                             std::vector<T> const &Vdiag) {
  if (!IsIntegralMatrix(SHV_T)) {
    return false;
  }
  for (auto &eMat : ListMat) {
    if (!IsIntegralMatrix(eMat)) {
      return false;
    }
  }
  for (auto &eVal : Vdiag) {
    if (!IsInteger(eVal)) {
      return false;
    }
  }
  return true;
}

template <typename Tring, typename T>
std::vector<MyMatrix<Tring>>
ConvertListMatToRing_PES(std::vector<MyMatrix<T>> const &ListMat) {
  std::vector<MyMatrix<Tring>> ListMatRet;
  ListMatRet.reserve(ListMat.size());
  for (auto &eMat : ListMat) {
    ListMatRet.push_back(UniversalMatrixConversion<Tring, T>(eMat));
  }
  return ListMatRet;
}

template <typename Tring, typename T>
std::vector<Tring> ConvertVdiagToRing(std::vector<T> const &Vdiag) {
  std::vector<Tring> VdiagRet;
  VdiagRet.reserve(Vdiag.size());
  for (auto &eVal : Vdiag) {
    VdiagRet.push_back(UniversalScalarConversion<Tring, T>(eVal));
  }
  return VdiagRet;
}

/*
  The permutation sending one configuration to the other, over the ring when
  both allow it. Only a permutation is returned, so the arithmetic it was
  found with does not reach the caller.
 */
template <typename T, typename Tfield, typename Tidx>
std::optional<std::vector<Tidx>> TestEquivalence_ListMat_Vdiag_ring(
    MyMatrix<T> const &SHV1_T, std::vector<MyMatrix<T>> const &ListMat1,
    std::vector<T> const &Vdiag1, MyMatrix<T> const &SHV2_T,
    std::vector<MyMatrix<T>> const &ListMat2, std::vector<T> const &Vdiag2,
    std::ostream &os) {
  using Tring = typename underlying_ring<T>::ring_type;
  if constexpr (!std::is_same_v<T, Tring>) {
    if (IsIntegralConfiguration(SHV1_T, ListMat1, Vdiag1) &&
        IsIntegralConfiguration(SHV2_T, ListMat2, Vdiag2)) {
      return TestEquivalence_ListMat_Vdiag<Tring, Tfield, Tidx>(
          UniversalMatrixConversion<Tring, T>(SHV1_T),
          ConvertListMatToRing_PES<Tring, T>(ListMat1),
          ConvertVdiagToRing<Tring, T>(Vdiag1),
          UniversalMatrixConversion<Tring, T>(SHV2_T),
          ConvertListMatToRing_PES<Tring, T>(ListMat2),
          ConvertVdiagToRing<Tring, T>(Vdiag2), os);
    }
  }
  return TestEquivalence_ListMat_Vdiag<T, Tfield, Tidx>(
      SHV1_T, ListMat1, Vdiag1, SHV2_T, ListMat2, Vdiag2, os);
}

/*
  The permutation generators of the automorphism group of a configuration,
  over the ring when the configuration allows it. Only permutations are
  returned, so the arithmetic they were found with does not reach the caller.
 */
template <typename T, typename Tfield, typename Tgroup>
StabGeneratorsOrder<typename Tgroup::Telt::Tidx, typename Tgroup::Tint>
GetListGenAutomorphism_ListMat_Vdiag_ring(
    MyMatrix<T> const &SHV_T, std::vector<MyMatrix<T>> const &ListMat,
    std::vector<T> const &Vdiag, std::ostream &os) {
  using Tring = typename underlying_ring<T>::ring_type;
  if constexpr (!std::is_same_v<T, Tring>) {
    if (IsIntegralConfiguration(SHV_T, ListMat, Vdiag)) {
      return GetListGenAutomorphism_ListMat_Vdiag_GensOrder<Tring, Tfield,
                                                            Tgroup>(
          UniversalMatrixConversion<Tring, T>(SHV_T),
          ConvertListMatToRing_PES<Tring, T>(ListMat),
          ConvertVdiagToRing<Tring, T>(Vdiag), os);
    }
  }
  return GetListGenAutomorphism_ListMat_Vdiag_GensOrder<T, Tfield, Tgroup>(
      SHV_T, ListMat, Vdiag, os);
}

template <typename Tint, typename Tgroup>
std::optional<MyMatrix<Tint>>
LinPolytopeIntegral_Isomorphism(const MyMatrix<Tint> &EXT1,
                                const MyMatrix<Tint> &EXT2, std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
  using Tfield = typename overlying_field<Tint>::field_type;
  if (EXT1.rows() != EXT2.rows()) {
    return {};
  }
  auto f_eval = [&](size_t threshold)
      -> std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> {
    std::vector<Tidx> CanonicReord1 =
        LinPolytope_CanonicOrdering<Tint, Tidx>(EXT1, threshold, os);
    std::vector<Tidx> CanonicReord2 =
        LinPolytope_CanonicOrdering<Tint, Tidx>(EXT2, threshold, os);
    //
    return IsomorphismFromCanonicReord<Tint, Tfield, Tidx>(
        EXT1, EXT2, CanonicReord1, CanonicReord2, os);
  };
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> IsoInfo =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_CANONIC);
#ifdef SANITY_CHECK_THRESHOLD_SUBSET_SCHEME_INT_CANONIC
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> IsoInfo_B =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_TEST_CANONIC);
  check_iso_info_coherence(IsoInfo, IsoInfo_B,
                           "LinPolytopeIntegral_Isomorphism");
#endif
  if (!IsoInfo)
    return {};
  Telt ePerm(IsoInfo->first);

  MyMatrix<Tfield> EXT1_T = UniversalMatrixConversion<Tfield, Tint>(EXT1);
  MyMatrix<Tfield> EXT2_T = UniversalMatrixConversion<Tfield, Tint>(EXT2);
  Tgroup GRP1 = LinPolytope_Automorphism<Tfield, Tgroup>(EXT1_T, os);
  std::optional<MyMatrix<Tfield>> eRes =
      LinPolytopeIntegral_Isomorphism(EXT1_T, EXT2_T, GRP1, ePerm, os);
  if (eRes)
    return UniversalMatrixConversion<Tint, Tfield>(*eRes);
  return {};
}

template <typename T, typename Tint, typename Tgroup>
std::optional<MyMatrix<Tint>> LinPolytopeIntegral_Isomorphism_GramMat(
    const MyMatrix<Tint> &EXT1, const MyMatrix<T> &GramMat1,
    const MyMatrix<Tint> &EXT2, const MyMatrix<T> &GramMat2, std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
  if (EXT1.rows() != EXT2.rows()) {
    return {};
  }
  MyMatrix<T> EXT1_T = UniversalMatrixConversion<T, Tint>(EXT1);
  MyMatrix<T> EXT2_T = UniversalMatrixConversion<T, Tint>(EXT2);
  auto f_eval = [&](size_t threshold)
      -> std::optional<std::pair<std::vector<Tidx>, MyMatrix<T>>> {
    std::vector<Tidx> CanonicReord1 =
        LinPolytope_CanonicOrdering_GramMat<T, Tidx>(EXT1_T, GramMat1,
                                                     threshold, os);
    //    os << "= = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = =
    //    = = = = = = = = = = = = =\n";
    std::vector<Tidx> CanonicReord2 =
        LinPolytope_CanonicOrdering_GramMat<T, Tidx>(EXT2_T, GramMat2,
                                                     threshold, os);
    //    os << "= = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = =
    //    = = = = = = = = = = = = =\n";
    return IsomorphismFromCanonicReord_GramMat<T, T, Tidx>(
        EXT1_T, GramMat1, EXT2_T, GramMat2, CanonicReord1, CanonicReord2, os);
  };
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<T>>> IsoInfo =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_CANONIC);
#ifdef SANITY_CHECK_THRESHOLD_SUBSET_SCHEME_INT_CANONIC
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<T>>> IsoInfo_B =
      f_eval(THRESHOLD_USE_SUBSET_SCHEME_TEST_CANONIC);
  check_iso_info_coherence(IsoInfo, IsoInfo_B,
                           "LinPolytopeIntegral_Isomorphism_GramMat");
#endif
  if (!IsoInfo)
    return {};
  Telt ePerm(IsoInfo->first);

  Tgroup GRP1 = LinPolytope_Automorphism<T, Tgroup>(EXT1_T, os);
  std::optional<MyMatrix<T>> eRes =
      LinPolytopeIntegral_Isomorphism(EXT1_T, EXT2_T, GRP1, ePerm, os);
  if (eRes)
    return UniversalMatrixConversion<Tint, T>(*eRes);
  return {};
}

template <typename Tint, typename Tgroup>
Tgroup LinPolytopeIntegral_Automorphism(const MyMatrix<Tint> &EXT,
                                        std::ostream &os) {
  using Tfield = typename overlying_field<Tint>::field_type;
  using Telt = typename Tgroup::Telt;
  MyMatrix<Tfield> EXT_T = UniversalMatrixConversion<Tfield, Tint>(EXT);
  std::vector<Telt> LGenIsom = LinPolytope_Automorphism_LGen<Tfield, Tgroup>(EXT_T, os);
  return LinPolytopeIntegral_Stabilizer_LGen<Tfield,Tgroup>(EXT_T, LGenIsom, os);
}

template <typename Tint, typename Tgroup>
std::pair<Tgroup, std::vector<typename Tgroup::Telt>>
LinPolytopeIntegral_Automorphism_RightCoset(const MyMatrix<Tint> &EXT,
                                            std::ostream &os) {
  using Tfield = typename overlying_field<Tint>::field_type;
  using Telt = typename Tgroup::Telt;
  MyMatrix<Tfield> EXT_T = UniversalMatrixConversion<Tfield, Tint>(EXT);
  std::vector<Telt> LGenIsom = LinPolytope_Automorphism_LGen<Tfield, Tgroup>(EXT_T, os);
  return LinPolytopeIntegral_Stabilizer_RightCoset_LGen<Tfield,Tgroup>(EXT_T, LGenIsom, os);
}

template <typename Tint, typename Tgroup>
std::pair<Tgroup, std::vector<typename Tgroup::Telt>>
LinPolytopeIntegral_Automorphism_DoubleCoset(const MyMatrix<Tint> &EXT,
                                             Tgroup const &GrpV,
                                             std::ostream &os) {
  using Tfield = typename overlying_field<Tint>::field_type;
  MyMatrix<Tfield> EXT_T = UniversalMatrixConversion<Tfield, Tint>(EXT);
  Tgroup GRPisom = LinPolytope_Automorphism<Tfield, Tgroup>(EXT_T, os);
  return LinPolytopeIntegral_Stabilizer_DoubleCoset(EXT_T, GRPisom,
                                                            GrpV, os);
}

template <typename Tint, typename Tgroup>
std::pair<Tgroup, std::vector<PairCosetStabGens<typename Tgroup::Telt>>>
LinPolytopeIntegral_Automorphism_DoubleCosetStabilizer(
    const MyMatrix<Tint> &EXT, Tgroup const &GrpV, std::ostream &os) {
  using Tfield = typename overlying_field<Tint>::field_type;
  MyMatrix<Tfield> EXT_T = UniversalMatrixConversion<Tfield, Tint>(EXT);
  Tgroup GRPisom = LinPolytope_Automorphism<Tfield, Tgroup>(EXT_T, os);
  return LinPolytopeIntegral_Stabilizer_DoubleCosetStabilizer(
      EXT_T, GRPisom, GrpV, os);
}

template <typename Tint, typename Tidx_value>
MyMatrix<Tint>
LinPolytopeAntipodalIntegral_CanonicForm_Tidx_value(MyMatrix<Tint> const &EXT,
                                                    std::ostream &os) {
  size_t n_rows = EXT.rows();
  size_t n_cols = EXT.cols();
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  SecondTime time;
#endif
  MyMatrix<Tint> Qmat = GetQmatrix(EXT, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetQmatrix|=" << time << "\n";
#endif

  std::optional<MyMatrix<Tint>> eEquiv =
      LinPolytopeAntipodalIntegral_CanonicForm_AbsTrick(EXT, Qmat, os);
  if (eEquiv) {
    return *eEquiv;
  }
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: LinPolytopeAntipodalIntegral_CanonicForm_AbsTrick|=" << time
     << "\n";
#endif

  WeightMatrix<true, Tint, Tidx_value> WMat =
      GetWeightMatrixAntipodal<Tint, Tidx_value>(EXT, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetWeightMatrixAntipodal|=" << time << "\n";
#endif

  WMat.ReorderingSetWeight();
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: ReorderingSetWeight|=" << time << "\n";
#endif

  std::vector<int> CanonicOrd =
      GetCanonicalizationVector_Kernel<Tint, GraphBitset, int>(WMat, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetCanonicalizationVector_Kernel|=" << time << "\n";
#endif

  MyMatrix<Tint> EXTreord(n_rows, n_cols);
  size_t idx = 0;
  Face IsIncluded(n_rows);
  for (size_t i_row = 0; i_row < 2 * n_rows; i_row++) {
    int j_row = CanonicOrd[i_row];
    int res = j_row % 2;
    int pos = j_row / 2;
    if (res == 0) {
      if (IsIncluded[pos] == 0) {
        IsIncluded[pos] = 1;
        EXTreord.row(idx) = EXT.row(pos);
        idx++;
      }
    } else {
      if (IsIncluded[pos] == 0) {
        IsIncluded[pos] = 1;
        EXTreord.row(idx) = -EXT.row(pos);
        idx++;
      }
    }
  }
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: EXTreord 2|=" << time << "\n";
#endif

  MyMatrix<Tint> RedMat = ComputeColHermiteNormalForm_second(EXTreord);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: ComputeColHermiteNormalForm 2|=" << time << "\n";
#endif

  SignRenormalizationMatrix(RedMat);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: SignRenormalizationMatrix|=" << time << "\n";
#endif
  return RedMat;
}

template <typename Tint>
MyMatrix<Tint>
LinPolytopeAntipodalIntegral_CanonicForm(MyMatrix<Tint> const &EXT,
                                         std::ostream &os) {
  size_t nbRow = EXT.rows();
  size_t max_poss_val = nbRow * nbRow;
  auto f_dispatch = [&]<typename Tidx_value>() {
    return LinPolytopeAntipodalIntegral_CanonicForm_Tidx_value<Tint, Tidx_value>(
        EXT, os);
  };
  return call_with_smallest_unsigned(
      max_poss_val, "LinPolytopeAntipodalIntegral_CanonicForm", f_dispatch);
}

template <typename Tint, typename Tidx_value>
std::optional<std::vector<std::vector<unsigned int>>>
LinPolytopeAntipodalIntegral_Automorphism_AbsTrick_Tidx_value(
    MyMatrix<Tint> const &EXT, MyMatrix<Tint> const &Qmat, std::ostream &os) {
  using Tgr = GraphBitset;
  size_t nbRow = EXT.rows();
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  SecondTime time;
#endif
  WeightMatrixAbs<Tint, Tidx_value> WMatAbs =
      GetSimpleWeightMatrixAntipodal_AbsTrick<Tint, Tidx_value>(EXT, Qmat, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetSimpleWeightMatrixAntipodal_AbsTrick|=" << time << "\n";
#endif

  using Tidx = uint32_t;
  std::vector<std::vector<Tidx>> ListGen =
      GetStabilizerWeightMatrix_KernelGraph<Tint, Tgr, Tidx, Tidx_value>(
          WMatAbs.WMat, os)
          .ListGen;
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetStabilizerWeightMatrix_Kernel|=" << time << "\n";
#endif

  // Lift the generators of the absolute graph to signed permutations of the
  // whole family, declining when one of them does not lift. The map v -> -v
  // is added by the helper.
  std::optional<AbsTrickLift<Tidx>> opt_lift =
      AbsTrick_LiftGenerators<Tint, Tidx, Tidx_value>(WMatAbs, ListGen, nbRow);
  if (!opt_lift) {
    return {};
  }
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: Check Generators|=" << time << "\n";
#endif
  std::vector<std::vector<unsigned int>> ListGenRet;
  for (auto &eGen : opt_lift->ListGen) {
    ListGenRet.push_back(
        std::vector<unsigned int>(eGen.begin(), eGen.end()));
  }
  return ListGenRet;
}

template <typename Tint>
std::optional<std::vector<std::vector<unsigned int>>>
LinPolytopeAntipodalIntegral_Automorphism_AbsTrick(MyMatrix<Tint> const &EXT,
                                                   MyMatrix<Tint> const &Qmat,
                                                   std::ostream &os) {
  size_t nbRow = EXT.rows();
  size_t max_poss_val = nbRow * nbRow;
  auto f_dispatch = [&]<typename Tidx_value>() {
    return LinPolytopeAntipodalIntegral_Automorphism_AbsTrick_Tidx_value<
        Tint, Tidx_value>(EXT, Qmat, os);
  };
  return call_with_smallest_unsigned(
      max_poss_val, "LinPolytopeAntipodalIntegral_Automorphism_AbsTrick", f_dispatch);
}

template <typename Tint, typename Tidx_value>
std::vector<std::vector<unsigned int>>
LinPolytopeAntipodalIntegral_Automorphism_Tidx_value(MyMatrix<Tint> const &EXT,
                                                     std::ostream &os) {
  using Tidx = uint32_t;
  using Tgr = GraphBitset;
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  SecondTime time;
#endif
  MyMatrix<Tint> Qmat = GetQmatrix(EXT, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetQmatrix|=" << time << "\n";
#endif

  std::optional<std::vector<std::vector<unsigned int>>> eEquiv =
      LinPolytopeAntipodalIntegral_Automorphism_AbsTrick(EXT, Qmat, os);
  if (eEquiv) {
    return *eEquiv;
  }
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: LinPolytopeAntipodalIntegral_Automorphism|=" << time << "\n";
#endif

  WeightMatrix<true, Tint, Tidx_value> WMat =
      GetWeightMatrixAntipodal<Tint, Tidx_value>(EXT, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetWeightMatrixAntipodal|=" << time << "\n";
#endif

  std::vector<std::vector<Tidx>> ListGen =
      GetStabilizerWeightMatrix_KernelGraph<Tint, Tgr, Tidx, Tidx_value>(WMat,
                                                                         os)
          .ListGen;
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetStabilizerWeightMatrix_Kernel|=" << time << "\n";
#endif
  return ListGen;
}

template <typename Tint>
std::vector<std::vector<unsigned int>>
LinPolytopeAntipodalIntegral_Automorphism(MyMatrix<Tint> const &EXT,
                                          std::ostream &os) {
  size_t nbRow = EXT.rows();
  size_t max_poss_val = nbRow * nbRow;
  auto f_dispatch = [&]<typename Tidx_value>() {
    return LinPolytopeAntipodalIntegral_Automorphism_Tidx_value<Tint, Tidx_value>(
        EXT, os);
  };
  return call_with_smallest_unsigned(
      max_poss_val, "LinPolytopeAntipodalIntegral_Automorphism", f_dispatch);
}

template <typename T, typename Tgroup, typename Tval, typename Tidx_value>
std::vector<MyMatrix<T>> LinPolytopeIntegralWMat_Automorphism(
    std::pair<MyMatrix<T>, WeightMatrix<true, Tval, Tidx_value>> const &ep,
    std::ostream &os) {
  using Tgr = GraphBitset;
  Tgroup GRP1 =
      GetStabilizerWeightMatrix<Tval, Tgr, Tgroup, Tidx_value>(ep.second, os);
#ifdef DEBUG_POLYTOPE_EQUI_STAB_INT
  os << "PES: |GRP1|=" << GRP1.size()
     << " RankMat(ep.first)=" << RankMat(ep.first)
     << " |ep.first|=" << ep.first.rows() << " / " << ep.first.cols() << "\n";
  bool test = CheckStabilizerWeightMatrix(ep.second, GRP1);
  os << "PES: test=" << test << "\n";
#endif
  Tgroup GRPfull = LinPolytopeIntegral_Stabilizer(ep.first, GRP1, os);
#ifdef DEBUG_POLYTOPE_EQUI_STAB_INT
  os << "PES: We have GRPfull\n";
#endif
  std::vector<MyMatrix<T>> ListGenMat;
  for (auto &eGen : GRPfull.SmallGeneratingSet()) {
    MyMatrix<T> eMat_T = FindTransformation(ep.first, ep.first, eGen);
    ListGenMat.push_back(eMat_T);
  }
#ifdef DEBUG_POLYTOPE_EQUI_STAB_INT
  os << "PES: We have ListGenMat\n";
#endif
  return ListGenMat;
}

template <typename T, typename Tgroup, typename Tval, typename Tidx_value>
std::optional<MyMatrix<T>> LinPolytopeIntegralWMat_Isomorphism(
    std::pair<MyMatrix<T>, WeightMatrix<true, Tval, Tidx_value>> const &ep,
    std::pair<MyMatrix<T>, WeightMatrix<true, Tval, Tidx_value>> const &fp,
    std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
  using Tgr = GraphBitset;
  if (ep.first.rows() != fp.first.rows() || ep.first.cols() != fp.first.cols())
    return {};
  if (ep.second.GetWeight() != fp.second.GetWeight())
    return {};
#ifdef DEBUG_POLYTOPE_EQUI_STAB_INT
  os << "PES: |ep.first|=" << ep.first.rows() << " / " << ep.first.cols()
     << " rnk=" << RankMat(ep.first) << "\n";
  os << "PES: |fp.first|=" << fp.first.rows() << " / " << fp.first.cols()
     << " rnk=" << RankMat(fp.first) << "\n";
  os << "PES: ep.first=\n";
  WriteMatrix(os, ep.first);
  os << "PES: fp.first=\n";
  WriteMatrix(os, fp.first);
  os << "PES: ep.second=\n";
  PrintWeightedMatrix(os, ep.second);
  os << "PES: fp.second=\n";
  PrintWeightedMatrix(os, fp.second);
#endif
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  SecondTime time;
#endif

  std::vector<Tidx> eCanonicReord =
      GetGroupCanonicalizationVector_Kernel<Tval, Tgr, Tidx, Tidx_value>(
          ep.second, os)
          .first;
  std::vector<Tidx> fCanonicReord =
      GetGroupCanonicalizationVector_Kernel<Tval, Tgr, Tidx, Tidx_value>(
          fp.second, os)
          .first;
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetGroupCanonicalizationVector_Kernel|=" << time << "\n";
#endif
  using Tfield = typename overlying_field<T>::field_type;
  std::optional<std::pair<std::vector<Tidx>, MyMatrix<Tfield>>> IsoInfo =
      IsomorphismFromCanonicReord<T, Tfield, Tidx>(
          ep.first, fp.first, eCanonicReord, fCanonicReord, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: IsomorphismFromCanonicReord|=" << time << "\n";
#endif
  if (!IsoInfo) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB_INT
    os << "PES: We failed to find IsoInfo\n";
#endif
    return {};
  }
  Telt ePerm(IsoInfo->first);
#ifdef DEBUG_POLYTOPE_EQUI_STAB_INT
  os << "PES: ePerm=" << ePerm << "\n";
  os << "PES: det(eMat)=" << DeterminantMat(IsoInfo->second)
     << "  eMat=" << StringMatrixGAP(IsoInfo->second) << "\n";
#endif
  Tgroup GRP1 =
      GetStabilizerWeightMatrix<Tval, Tgr, Tgroup, Tidx_value>(ep.second, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetStabilizerWeightMatrix|=" << time << "\n";
#endif
#ifdef DEBUG_POLYTOPE_EQUI_STAB_INT
  os << "PES: |GRP1|=" << GRP1.size() << "\n";
  for (auto &eGen : GRP1.GeneratorsOfGroup()) {
    MyMatrix<T> eGen_T = FindTransformation(ep.first, ep.first, eGen);
    os << "PES: det(eGen_T)=" << DeterminantMat(eGen_T)
       << " eGen_T=" << StringMatrixGAP(eGen_T) << "\n";
  }
#endif
  std::optional<MyMatrix<T>> eRes = LinPolytopeIntegral_Isomorphism(
      ep.first, fp.first, GRP1, ePerm, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: LinPolytopeIntegral_Isomorphism|=" << time << "\n";
#endif
  if (eRes) {
#ifdef DEBUG_POLYTOPE_EQUI_STAB_INT
    os << "PES: Found one isomorphism\n";
#endif
    return *eRes;
  }
#ifdef DEBUG_POLYTOPE_EQUI_STAB_INT
  os << "PES: eRes is unassigned\n";
#endif
  return {};
}

/*
  The integral canonical form is needed for many application as it makes things
  faster. What can we do:
  ---We can find a canonical ordering of the vertices of the polytope.
  ---From the ordering we can get from GetZbasis (or a variant of it).
  ---That basis M is of determinant d, this gives us d classes.
  ---The group Lin(P) acts on the different embeddings.
  ---The group acts Lin(P) acts on all the embeddings.
  ---Therefore, we can find the canonical set from the set.
  ---From that, we can get the M + embedding. We can canonicalize it.
  ---This gets us an integral transformation.
  ---But this integral transformation does not belong to the group of isometries
  ---Can we handle that? Maybe.
 */
template <typename T, typename Tgroup, typename Tval, typename Tidx_value>
MyMatrix<T> LinPolytopeIntegralWMat_Canonic(
    std::pair<MyMatrix<T>, WeightMatrix<true, Tval, Tidx_value>> const &ep) {
  std::cerr << "The code is incomplete\n";
  throw TerminalException{1};
  return ep.first;
}

/*
  The matrices returned by the subspace machinery are integral by
  construction but live over the field: bring them back over the ring, a
  failure being a programming error rather than a data case.
 */
template <typename T, typename Tfield>
MyMatrix<T> RingRepresentationOfIntegralMatrix(MyMatrix<Tfield> const &M) {
  std::optional<MyMatrix<T>> opt = UniversalMatrixConversionCheck<T, Tfield>(M);
  if (!opt) {
    // A wrapped value of a try-type is reported as an overflow instead.
    terminate_in_arithmetic_error<T>();
    std::cerr << "PES: the matrix of the integral machinery should be "
                 "representable over the ring\n";
    throw TerminalException{1};
  }
  return *opt;
}

/*
  Whether the transformation is integral. Over a ring, representability is
  integrality, so the empty optional of the solve already decided; over a
  field the entries have to be tested.
 */
template <typename T>
bool IsIntegralTransformation(std::optional<MyMatrix<T>> const &opt) {
  if (!opt) {
    return false;
  }
  if constexpr (is_ring_field<T>::value) {
    return IsIntegralMatrix(*opt);
  } else {
    return true;
  }
}

/*
  The equivalence of two configurations as an integral matrix: the
  permutation-level TestEquivalence_ListMat_Vdiag followed by the
  integrality work. Three outcomes:
  * No permutation-level equivalence: no equivalence at all.
  * The transformation of the found permutation is integral: it is
    returned directly.
  * The transformation is rational: the coset (symmetries of the second
    configuration) * equivalence is searched for an integral element with
    the subspace machinery, a field computation, exactly as
    ArithmeticEquivalenceMultiple_inner does.
  The returned matrix P satisfies P * M1 * P^T = M2 for every pair of
  matrices of the two configurations.
 */
template <typename T, typename Tint, typename Tgroup>
std::optional<MyMatrix<Tint>> TestIntEquivalence_ListMat_Vdiag(
    MyMatrix<Tint> const &SHV1, std::vector<MyMatrix<T>> const &ListMat1,
    std::vector<T> const &Vdiag1, MyMatrix<Tint> const &SHV2,
    std::vector<MyMatrix<T>> const &ListMat2, std::vector<T> const &Vdiag2,
    std::ostream &os) {
  static_assert(is_implementation_of_Z<Tint>::value ||
                    is_implementation_of_Q<Tint>::value,
                "Tint is the type of the configuration, which is the "
                "coordinates of lattice vectors: Z, or Q for a caller whose "
                "configuration carries denominators. Never the type of the "
                "Gram matrices, which is T and may be an algebraic field.");
  // Two halves, two types, as in GetIntAutomorphism_ListMat_Vdiag: the
  // permutation comes from the scalar products and is found over T, the type
  // of the Gram matrices; the transformation realizing it solves a linear
  // system whose data is the configuration, so it is rational.
  // The lift runs in the fraction field of the rational integers of T:
  // mpq_class for mpq_class, and equally for Q(sqrt(d)) or a real algebraic
  // field, where the extension is left behind. Not the fraction field of
  // Tint. Tint only has to hold the integral result, and a caller is free to
  // pick a narrow type for it -- src_short uses int -- which would be far too
  // small to solve the linear system in, and carries no field at all worth
  // the name: overlying_field<int> is Rational<int>.
  using Tfield = typename overlying_field<
      typename underlying_z_ring<T>::ring_type>::field_type;
  using Tfield_mat = typename overlying_field<T>::field_type;
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  MicrosecondTime time;
#endif
  auto check_result = [&]([[maybe_unused]] MyMatrix<Tint> const &P) -> void {
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB_INT
    MyMatrix<T> P_T = UniversalMatrixConversion<T, Tint>(P);
    for (size_t i_mat = 0; i_mat < ListMat1.size(); i_mat++) {
      MyMatrix<T> eProd = P_T * ListMat1[i_mat] * P_T.transpose();
      if (eProd != ListMat2[i_mat]) {
        std::cerr << "PES: TestIntEquivalence, the returned matrix does not "
                     "map ListMat1[i_mat] to ListMat2[i_mat] for i_mat="
                  << i_mat << "\n";
        throw TerminalException{1};
      }
    }
#endif
  };
  MyMatrix<T> SHV1_T = UniversalMatrixConversion<T, Tint>(SHV1);
  MyMatrix<T> SHV2_T = UniversalMatrixConversion<T, Tint>(SHV2);
  std::optional<std::vector<Tidx>> opt1 =
      TestEquivalence_ListMat_Vdiag_ring<T, Tfield_mat, Tidx>(
          SHV1_T, ListMat1, Vdiag1, SHV2_T, ListMat2, Vdiag2, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: TestIntEquivalence, listmat_vdiag n_row=" << SHV1.rows()
     << " n_mat=" << ListMat1.size() << " dim=" << SHV1.cols()
     << " found=" << opt1.has_value() << "|=" << time << "\n";
#endif
  if (!opt1) {
    return {};
  }
  if (SHV1.cols() != SHV2.cols()) {
    // Families in different dimensions are never equivalent.
    return {};
  }
  MyMatrix<Tfield> SHV1_f = UniversalMatrixConversion<Tfield, Tint>(SHV1);
  MyMatrix<Tfield> SHV2_f = UniversalMatrixConversion<Tfield, Tint>(SHV2);
  Telt eltEquiv(*opt1);
  Telt eltInv = Inverse(eltEquiv);
  // One solver on SHV2 for both the direct test and, when the
  // transformation is rational, the generators of the symmetries of SHV2:
  // its row selection is the expensive part.
  FindTransformationSolver<Tfield> solver2(SHV2_f);
  std::optional<MyMatrix<Tfield>> opt2 = solver2.solve_general(SHV1_f, eltInv);
  if (IsIntegralTransformation(opt2)) {
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
    os << "|PES: TestIntEquivalence, direct|=" << time << "\n";
#endif
    MyMatrix<Tint> P = RingRepresentationOfIntegralMatrix<Tint, Tfield>(*opt2);
    check_result(P);
    return P;
  }
  // The transformation of the found permutation is rational, so the integral
  // equivalences form a strict subset of the coset and the subspace machinery
  // is what selects one.
  std::vector<std::vector<Tidx>> ListGen2 =
      GetListGenAutomorphism_ListMat_Vdiag_ring<T, Tfield_mat, Tgroup>(
          SHV2_T, ListMat2, Vdiag2, os)
          .ListGen;
  std::vector<MyMatrix<Tfield>> ListMatrGens2;
  // Automorphisms of the configuration, realized by construction: the
  // unchecked solve.
  for (auto &eList2 : ListGen2) {
    auto f = [&](int iRow) -> int { return eList2[iRow]; };
    std::optional<MyMatrix<Tfield>> opt_f = solver2.solve_field_f(SHV2_f, f);
    MyMatrix<Tfield> eMatrGen2 =
        unfold_opt(opt_f, "the field solve should succeed");
    ListMatrGens2.emplace_back(std::move(eMatrGen2));
  }
  std::optional<MyMatrix<Tfield>> opt3 =
      LinPolytopeIntegral_Isomorphism_Subspaces<Tfield, Tgroup>(
          SHV1_f, SHV2_f, ListMatrGens2, eltEquiv, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: TestIntEquivalence, subspaces found=" << opt3.has_value()
     << "|=" << time << "\n";
#endif
  if (!opt3) {
    return {};
  }
  MyMatrix<Tfield> EquivInt_f = Inverse(*opt3);
  MyMatrix<Tint> EquivInt =
      RingRepresentationOfIntegralMatrix<Tint, Tfield>(EquivInt_f);
  check_result(EquivInt);
  return EquivInt;
}

/*
  Generators of the integral automorphism group of a configuration: the
  permutation-level GetListGenAutomorphism_ListMat_Vdiag followed by the
  integrality work. If every generator is integral the whole group is (a
  product of integral matrices preserving a finite full-rank family is
  integral with integral inverse) and the generators are returned directly;
  otherwise the integral subgroup is extracted with the subspace machinery,
  a field computation.
 */
/*
  The generators of the integral automorphism group of a configuration and
  its order.
 */
template <typename Tint, typename Tgroup> struct IntAutomorphismGroup {
  std::vector<MyMatrix<Tint>> ListGen;
  typename Tgroup::Tint order;
};

/*
  The integral automorphisms, from permutation generators of the automorphism
  group of the configuration already computed. Separated so that a caller
  that obtained the permutations another way, for instance through the
  absolute trick on an antipodal family, does not have to compute them again.

  The order: the family being of full rank, the permutation group of
  gens_order, of order gens_order.order, is isomorphic to the rational group
  it lifts to. When every generator is integral that is the integral group;
  otherwise the subspace machinery returns the index of the integral
  subgroup in it.
 */
template <typename T, typename Tint, typename Tgroup>
IntAutomorphismGroup<Tint, Tgroup>
GetIntAutomorphism_FromPermGens(
    MyMatrix<Tint> const &SHV,
    [[maybe_unused]] std::vector<MyMatrix<T>> const &ListMat,
    StabGeneratorsOrder<typename Tgroup::Telt::Tidx,
                        typename Tgroup::Tint> const &gens_order,
    std::ostream &os) {
  static_assert(is_implementation_of_Z<Tint>::value ||
                    is_implementation_of_Q<Tint>::value,
                "Tint is the type of the configuration, which is the "
                "coordinates of lattice vectors: Z, or Q for a caller whose "
                "configuration carries denominators. Never the type of the "
                "Gram matrices, which is T and may be an algebraic field.");
  // The lift is rational whatever T is. It solves SHV * M = SHV permuted, a
  // linear system whose data is the configuration, so its solution does not
  // lie in T. The Gram matrices are what produced the permutations, in the
  // caller; here they are only read by the sanity check.
  // The lift runs in the fraction field of the rational integers of T:
  // mpq_class for mpq_class, and equally for Q(sqrt(d)) or a real algebraic
  // field, where the extension is left behind. Not the fraction field of
  // Tint. Tint only has to hold the integral result, and a caller is free to
  // pick a narrow type for it -- src_short uses int -- which would be far too
  // small to solve the linear system in, and carries no field at all worth
  // the name: overlying_field<int> is Rational<int>.
  using Tfield = typename overlying_field<
      typename underlying_z_ring<T>::ring_type>::field_type;
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
  (void)sizeof(Tidx);
  std::vector<std::vector<Tidx>> const &ListGen = gens_order.ListGen;
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  MicrosecondTime time;
#endif
  typename Tgroup::Tint const &order_perm = gens_order.order;
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB_INT
  {
    // The group built without the order, so that its size is computed
    // independently of the value checked.
    std::vector<Telt> LGen;
    for (auto &eList : ListGen)
      LGen.emplace_back(Telt(eList));
    Tgroup GRP_check(LGen, Telt(static_cast<Tidx>(SHV.rows())));
    if (GRP_check.size() != order_perm) {
      std::cerr << "PES: GetIntAutomorphism, the order " << order_perm
                << " is not the one of the group generated, "
                << GRP_check.size() << "\n";
      throw TerminalException{1};
    }
  }
#endif
  auto check_result =
      [&]([[maybe_unused]] std::vector<MyMatrix<Tint>> const &LGen) -> void {
#ifdef SANITY_CHECK_POLYTOPE_EQUI_STAB_INT
    for (auto &eGen : LGen) {
      MyMatrix<T> eGen_T = UniversalMatrixConversion<T, Tint>(eGen);
      for (auto &eMat : ListMat) {
        MyMatrix<T> eProd = eGen_T * eMat * eGen_T.transpose();
        if (eProd != eMat) {
          std::cerr << "PES: GetIntAutomorphism, a generator does not "
                       "preserve the configuration matrices\n";
          throw TerminalException{1};
        }
      }
    }
#endif
  };
  MyMatrix<Tfield> SHV_f = UniversalMatrixConversion<Tfield, Tint>(SHV);
  // The generators permute the family and preserve its scalar products,
  // so they are realized by construction and the unchecked solves apply.
  // The solver pays the row selection over the whole family once for
  // both loops instead of once per generator.
  FindTransformationSolver<Tfield> solver(SHV_f);
  bool all_gens_integral = true;
  std::vector<MyMatrix<Tint>> ListTransMat;
  for (auto &eGen : ListGen) {
    std::optional<MyMatrix<Tfield>> opt =
        solver.solve_notcheck_vect(SHV_f, eGen);
    if (IsIntegralTransformation(opt)) {
      ListTransMat.push_back(
          RingRepresentationOfIntegralMatrix<Tint, Tfield>(*opt));
    } else {
      all_gens_integral = false;
      break;
    }
  }
  if (all_gens_integral) {
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
    os << "|PES: GetIntAutomorphism, direct|=" << time << "\n";
#endif
    check_result(ListTransMat);
    return {std::move(ListTransMat), order_perm};
  }
  // A rational generator: the integral subgroup is a strict subgroup and the
  // subspace machinery extracts it.
  //
  // The subspace automorphism takes its generators in scaled form (numerator,
  // denominator). The field-solved matrix is the numerator with denominator
  // one; the ring arithmetic inside is then exact by construction.
  std::vector<std::pair<MyMatrix<Tfield>, Tfield>> ListMatrGens;
  for (auto &eGen : ListGen) {
    auto f = [&](int iRow) -> int { return eGen[iRow]; };
    std::optional<MyMatrix<Tfield>> opt_f = solver.solve_field_f(SHV_f, f);
    MyMatrix<Tfield> eMatrGen =
        unfold_opt(opt_f, "the field solve should succeed");
    ListMatrGens.push_back({std::move(eMatrGen), Tfield(1)});
  }
  RetMI_S<Tfield, Tgroup> ret =
      LinPolytopeIntegral_Automorphism_Subspaces<Tfield, Tgroup>(ListMatrGens,
                                                                 SHV_f, os);
  std::vector<MyMatrix<Tint>> ListGenInt;
  for (auto &eGen_f : ret.LGen) {
    ListGenInt.push_back(
        RingRepresentationOfIntegralMatrix<Tint, Tfield>(eGen_f));
  }
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetIntAutomorphism, subspaces|=" << time << "\n";
#endif
  check_result(ListGenInt);
  return {std::move(ListGenInt), order_perm / ret.index};
}

template <typename T, typename Tint, typename Tgroup>
IntAutomorphismGroup<Tint, Tgroup>
GetIntAutomorphism_ListMat_Vdiag(
    MyMatrix<Tint> const &SHV, std::vector<MyMatrix<T>> const &ListMat,
    std::vector<T> const &Vdiag, std::ostream &os) {
  static_assert(is_implementation_of_Z<Tint>::value ||
                    is_implementation_of_Q<Tint>::value,
                "Tint is the type of the configuration, which is the "
                "coordinates of lattice vectors: Z, or Q for a caller whose "
                "configuration carries denominators. Never the type of the "
                "Gram matrices, which is T and may be an algebraic field.");
  // The two halves of the computation and the two types they run over. The
  // permutations come from the scalar products, so that half is over T, the
  // type of the Gram matrices, and the family is read there as a family over
  // T. The lift of those permutations to matrices is rational and is done by
  // GetIntAutomorphism_FromPermGens over the field of fractions of Tint.
  using Tfield = typename overlying_field<T>::field_type;
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  MicrosecondTime time;
#endif
  MyMatrix<T> SHV_T = UniversalMatrixConversion<T, Tint>(SHV);
  StabGeneratorsOrder<Tidx, typename Tgroup::Tint> gens_order =
      GetListGenAutomorphism_ListMat_Vdiag_ring<T, Tfield, Tgroup>(
          SHV_T, ListMat, Vdiag, os);
#ifdef TIMINGS_POLYTOPE_EQUI_STAB_INT
  os << "|PES: GetIntAutomorphism, listmat_vdiag n_row=" << SHV.rows()
     << " n_mat=" << ListMat.size() << " dim=" << SHV.cols()
     << "|=" << time << "\n";
#endif
  return GetIntAutomorphism_FromPermGens<T, Tint, Tgroup>(SHV, ListMat,
                                                          gens_order, os);
}

// clang-format off
#endif  // SRC_GROUP_POLYTOPEEQUISTABINT_H_
// clang-format on
