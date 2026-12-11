// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_PERFECT_PERFECT_TSPACE_H_
#define SRC_PERFECT_PERFECT_TSPACE_H_

// clang-format off
#include "LatticeStabEquiCan.h"
#include "OnlineExhaustiveReduction.h"
#include "PerfectForm.h"
#include "POLY_DualDesc_reverse_search.h"
#include "Positivity.h"
#include "POLY_AdjacencyScheme.h"
#include "POLY_AdjacencyKnown.h"
#include "hash_functions.h"
#include "Tspace_Namelist.h"
#include "SystemNamelist.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

#ifdef DEBUG
#define DEBUG_PERFECT_TSPACE
#endif

#ifdef DISABLE_DEBUG_PERFECT_TSPACE
#undef DEBUG_PERFECT_TSPACE
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_PERFECT_TSPACE
#endif

#ifdef TIMINGS
#define TIMINGS_PERFECT_TSPACE
#endif

void WriteEntryGAP(std::ostream &os, Face const &eFace) {
  os << "[";
  size_t len = eFace.size();
  for (size_t i = 0; i < len; i++) {
    if (i > 0)
      os << ",";
    os << (eFace[i] ? 1 : 0);
  }
  os << "]";
}

void WriteEntryPYTHON(std::ostream &os, Face const &eFace) {
  os << "[";
  size_t len = eFace.size();
  for (size_t i = 0; i < len; i++) {
    if (i > 0)
      os << ",";
    os << (eFace[i] ? 1 : 0);
  }
  os << "]";
}

template <typename T, typename Tint, typename Tgroup> struct PerfectTspace_Obj {
  MyMatrix<T> Gram;
  TshortestPerfect<T, Tint> tsp;
  Tgroup GRP;
  std::vector<MyMatrix<Tint>> GRP_matr;
};

template <typename T, typename Tint, typename Tgroup>
void check_correctness(PerfectTspace_Obj<T, Tint, Tgroup> const &po) {
  int n_row = po.tsp.rec_shv.SHV.rows();
  T min = po.tsp.rec_shv.min;
  for (int i_row = 0; i_row < n_row; i_row++) {
    MyVector<Tint> V = GetMatrixRow(po.tsp.rec_shv.SHV, i_row);
    T norm = EvaluationQuadForm<T, Tint>(po.Gram, V);
    if (min != norm) {
      std::cerr << "PERF: inconsistency at i_row=" << i_row << "\n";
      std::cerr << "PERF: norm=" << norm << " min=" << min << "\n";
      throw TerminalException{1};
    }
  }
}

template <typename T, typename Tint> struct PerfectTspace_AdjI {
  Face eInc;
  MyMatrix<T> Gram;
  TshortestPerfect<T, Tint> tsp;
  // The shortest vectors of the facet eInc, shared with Gram: with them the
  // facet is known from the side of Gram (DataPerfectTspaceFunc::f_reverse).
  MyMatrix<Tint> FacetSHV;
};

template <typename Tint> struct PerfectTspace_AdjO {
  Face eInc;
  MyMatrix<Tint> eBigMat;
};

template <typename T, typename Tint, typename Tgroup> struct DataPerfectTspace {
  LinSpaceMatrix<T> LinSpa;
  OnlineHierarchicalMatrixReduction<Tint> onl_gens;
  bool keep_generators;
  bool reduce_gram_matrix;
  RecordDualDescOperation<T, Tgroup> rddo;
  std::ostream &get_os() { return rddo.os; }
};

template <typename T, typename Tint>
std::pair<MyMatrix<Tint>, MyMatrix<T>>
get_reduced_gram(OnlineHierarchicalMatrixReduction<Tint> const &onl_gens,
                 MyMatrix<T> const &g) {
  std::vector<MyMatrix<Tint>> l_gens = onl_gens.get_current_matrix_t();
  std::vector<MyMatrix<T>> l_gens_T =
      UniversalStdVectorMatrixConversion<T, Tint>(l_gens);
  size_t n_gen = l_gens.size();
  int n = g.rows();
  auto norm = [&](MyMatrix<T> const &M) -> T {
    T e_norm(0);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        e_norm += T_abs(M(i, j));
      }
    }
    return e_norm;
  };
  MyMatrix<Tint> P = IdentityMat<Tint>(n);
  MyMatrix<T> g_ret = g;
  T norm_ret = norm(g);
  auto atp_improve = [&]() -> bool {
    for (size_t i_gen = 0; i_gen < n_gen; i_gen++) {
      MyMatrix<T> const &egen = l_gens_T[i_gen];
      MyMatrix<T> prod = egen * g_ret * egen.transpose();
      T norm_atp = norm(prod);
      if (norm_atp < norm_ret) {
        norm_ret = norm_atp;
        g_ret = prod;
        P = l_gens[i_gen] * P;
        return true;
      }
    }
    return false;
  };
  while (1) {
    bool test = atp_improve();
    if (!test) {
      break;
    }
  }
  return {P, g_ret};
}

template <typename T, typename Tint> struct PerfectTspaceAdjacencies {
  std::vector<PerfectTspace_AdjI<T, Tint>> ListAdj;
  // The indices of the known facets that replace a flip.
  std::vector<size_t> l_known_used;
};

/*
  The adjacent perfect forms, one per orbit of facets of the perfect domain.
  The facets of l_known (on the duplicated shortest vectors, as eInc) are
  those whose adjacent perfect form is already known (AdjacencyKnown): the
  orbit of such a facet is not flipped.
 */
template <typename T, typename Tint, typename Tgroup>
PerfectTspaceAdjacencies<T, Tint>
TSPACE_GetAdjacencies(LinSpaceMatrix<T> const &LinSpa, MyMatrix<T> const &eGram,
                      TshortestPerfect<T, Tint> const &tsp, Tgroup const &GRP,
                      std::vector<Face> const &l_known, std::ostream &os) {
#ifdef TIMINGS_PERFECT_TSPACE
  HumanTime time;
#endif
#ifdef DEBUG_PERFECT_TSPACE
  os << "PERF_TSPACE: TSPACE_GetAdjacencies, begin\n";
#endif
  MyMatrix<T> SHV_T = conversion_and_duplication<T, Tint>(tsp.rec_shv.SHV);
#ifdef TIMINGS_PERFECT_TSPACE
  os << "|PERF_TSPACE: GetAdj_shv_t|=" << time << "\n";
#endif
#ifdef SANITY_CHECK_PERFECT_TSPACE
  if (!is_perfect_in_space(LinSpa, tsp.rec_shv)) {
    std::cerr << "Error in input of TSPACE_GetAdjacencies, the input matrix is "
                 "not perfect\n";
    throw TerminalException{1};
  }
#endif
#ifdef DEBUG_PERFECT_TSPACE
  MyMatrix<T> ScalMat = get_scal_mat<T, Tint>(LinSpa.ListMat, tsp.rec_shv.SHV);
  os << "PERF_TSPACE: The ScalMat is the following\n";
  WriteMatrix(os, ScalMat);
  bool test = is_perfect_in_space<T, Tint>(LinSpa, tsp.rec_shv);
  os << "PERF_TSPACE: RankMat(ScalMat)=" << RankMat(ScalMat) << " test=" << test
     << "\n";
#endif

  RyshkovGRP<T, Tgroup> ryshk =
      GetNakedPerfectCone_GRP<T, Tgroup>(LinSpa, SHV_T, GRP, os);
#ifdef TIMINGS_PERFECT_TSPACE
  os << "|PERF_TSPACE: GetNakedPerfectCone_GRP|=" << time << "\n";
#endif
  std::vector<PerfectTspace_AdjI<T, Tint>> ListAdj;
#ifdef DEBUG_PERFECT_TSPACE
  os << "PERF_TSPACE: |ryshk.PerfDomEXT|=" << ryshk.PerfDomEXT.cols() << " / "
     << ryshk.PerfDomEXT.rows() << "\n";
  os << "PERF_TSPACE: rk(ryshk.PerfDomEXT)=" << RankMat(ryshk.PerfDomEXT)
     << "\n";
  size_t pos = 0;
#endif

  // The known facets on the blocks of shortest vectors, as ListIncd.
  std::vector<Face> l_known_sma;
  for (auto &f_big : l_known) {
    size_t n_block = ryshk.ListBlockFirst.size();
    Face f_sma(n_block);
    for (size_t i_block = 0; i_block < n_block; i_block++) {
      f_sma[i_block] = f_big[ryshk.ListBlockFirst[i_block]];
    }
    l_known_sma.push_back(f_sma);
  }
  std::vector<std::optional<size_t>> l_match =
      MatchKnownFacets(ryshk.GRPsub, ryshk.ListIncd, l_known_sma);
  std::vector<size_t> l_known_used;
  MyMatrix<Tint> SHV_dup =
      conversion_and_duplication<Tint, Tint>(tsp.rec_shv.SHV);
  SubsetRankOneSolver<T> solver_perf(ryshk.PerfDomEXT);
  size_t i_orb = 0;
  for (auto &incd_sma : ryshk.ListIncd) {
#ifdef DEBUG_PERFECT_TSPACE
    os << "PERF_TSPACE: pos=" << pos << " incd_sma=" << incd_sma << "\n";
    pos += 1;
#endif
    std::optional<size_t> const &opt = l_match[i_orb];
    i_orb++;
    if (opt) {
      l_known_used.push_back(*opt);
      continue;
    }
    MyVector<T> eFacet = solver_perf.GetPositiveKernelVector(incd_sma);
    MyMatrix<T> eMatDir = LINSPA_GetMatrixInTspace(LinSpa, eFacet);
    // A facet whose direction is positive semidefinite lies in the
    // boundary of the positive cone: eGram + t eMatDir keeps every value
    // >= the minimum for all t >= 0, the edge of the Ryshkov polyhedron is
    // unbounded and there is no neighbour. This happens in the spaces of
    // invariant forms of reducible groups (diagonal forms for instance),
    // and is skipped as in Opgenorth's algorithm.
    if (IsPositiveSemiDefinite(eMatDir, os)) {
#ifdef DEBUG_PERFECT_TSPACE
      os << "PERF_TSPACE: unbounded edge, no adjacent perfect form\n";
#endif
      continue;
    }
    // That seems to slow down things
    //    MyMatrix<T> eMatDirScal = ScalarCanonicalizationMatrix(eMatDir);
#ifdef TIMINGS_PERFECT_TSPACE
    HumanTime time_flip;
#endif
    std::pair<MyMatrix<T>, Tshortest<T, Tint>> pair =
        Flipping_Perfect<T, Tint>(eGram, eMatDir, os);
#ifdef TIMINGS_PERFECT_TSPACE
    os << "|PERF_TSPACE: Flipping_Perfect|=" << time_flip << "\n";
#endif
#ifdef DEBUG_PERFECT_TSPACE
    os << "PERF_TSPACE: Result flipping pos=" << pos
       << " min=" << pair.second.min << " |SHV|=" << pair.second.SHV.rows()
       << " det=" << DeterminantMat(pair.first) << "\n";
#endif
#ifdef SANITY_CHECK_PERFECT_TSPACE
    if (!is_perfect_in_space(LinSpa, pair.second)) {
      std::cerr << "The matrix created by Flipping_Perfect is not perfect\n";
      throw TerminalException{1};
    }
#endif
    Face incd_big = get_big_incd(ryshk, incd_sma);
    TshortestPerfect<T, Tint> tsp_adj =
        build_tshortest_perfect<T, Tint>(pair.first, pair.second, os);
    MyMatrix<Tint> FacetSHV = SelectRow(SHV_dup, incd_big);
    PerfectTspace_AdjI<T, Tint> eAdj{incd_big, pair.first, std::move(tsp_adj),
                                     std::move(FacetSHV)};
    ListAdj.push_back(std::move(eAdj));
  }
#ifdef TIMINGS_PERFECT_TSPACE
  os << "|PERF_TSPACE: GetAdj_ListAdj|=" << time << "\n";
#endif
  return {std::move(ListAdj), std::move(l_known_used)};
}

template <typename T, typename Tint, typename Tgroup>
struct DataPerfectTspaceFunc {
  DataPerfectTspace<T, Tint, Tgroup> data;
  using Tobj = PerfectTspace_Obj<T, Tint, Tgroup>;
  using TadjI = PerfectTspace_AdjI<T, Tint>;
  using TadjO = PerfectTspace_AdjO<Tint>;
  std::ostream &get_os() { return data.rddo.os; }

  Tobj f_init() {
    std::ostream &os = get_os();
    std::pair<MyMatrix<T>, Tshortest<T, Tint>> pair =
        GetOnePerfectForm<T, Tint>(data.LinSpa, os);
    TshortestPerfect<T, Tint> tsp =
        build_tshortest_perfect<T, Tint>(pair.first, pair.second, os);
    Tobj x{pair.first, std::move(tsp), {}, {}};
    return x;
  }

  size_t f_hash(size_t const &seed, Tobj const &x) {
    std::ostream &os = get_os();
#ifdef DEBUG_PERFECT_TSPACE
    os << "PERF_TSPACE: Before f_hash\n";
#endif
    return SimplePerfect_Invariant<T, Tint>(seed, data.LinSpa, x.Gram, x.tsp,
                                            os);
  }

  std::optional<TadjO> f_repr(Tobj const &x, TadjI const &y) {
    std::ostream &os = get_os();
    std::optional<MyMatrix<Tint>> opt =
        SimplePerfect_TestEquivalence<T, Tint, Tgroup>(
            data.LinSpa, x.Gram, y.Gram, x.tsp, y.tsp, os);
    if (!opt) {
      return {};
    }
    MyMatrix<Tint> eBigMat = *opt;
    if (data.keep_generators) {
      data.onl_gens.insert_generator(eBigMat);
#ifdef DEBUG_PERFECT_TSPACE
      os << "PERF_TSPACE: A, |onl_gens|=" << data.onl_gens.size() << "\n";
#endif
    }
    TadjO ret{y.eInc, eBigMat};
    return ret;
  }

  std::pair<Tobj, TadjO> f_spann(TadjI const &y) {
    Tobj x_ret{y.Gram, y.tsp, {}, {}};
#ifdef DEBUG_PERFECT_TSPACE
    check_correctness(x_ret);
#endif
    if (data.reduce_gram_matrix) {
      std::pair<MyMatrix<Tint>, MyMatrix<T>> pair =
          get_reduced_gram(data.onl_gens, y.Gram);
      MyMatrix<Tint> Pinv = Inverse(pair.first);
      Tshortest<T, Tint> rec_shv = apply_transformation(y.tsp.rec_shv, Pinv);
      TshortestPerfect<T, Tint> tsp_reduced =
          build_tshortest_perfect<T, Tint>(pair.second, rec_shv, get_os());
      Tobj x_reduced{pair.second, std::move(tsp_reduced), {}, {}};
#ifdef DEBUG_PERFECT_TSPACE
      check_correctness(x_reduced);
#endif
      MyMatrix<Tint> eBigMat = Pinv;
      TadjO ret{y.eInc, eBigMat};
      return {x_reduced, ret};
    } else {
      MyMatrix<Tint> eBigMat = IdentityMat<Tint>(data.LinSpa.n);
      TadjO ret{y.eInc, eBigMat};
      return {x_ret, ret};
    }
  }

  std::optional<std::vector<TadjI>> f_adj(Tobj &x) {
    std::optional<AdjacencyKnown<TadjI>> opt = f_adj_known(x, {});
    return std::move(opt->l_adj);
  }
  /*
    The adjacency of x across the facet shared with the perfect form the flip
    y comes from (AdjacencyKnown). P = adj.eBigMat satisfies
    P x.Gram P^T = y.Gram (LINSPA_TestEquivalenceGramMatrix_SHV), so a
    shortest vector w of y gives the shortest vector w P of x: the facet of x
    is the one of the vectors y.FacetSHV P, and the perfect form across it is
    the origin one mapped by P^{-1}.
   */
  std::optional<TadjO> f_reverse(Tobj const &x, TadjI const &y,
                                 TadjO const &adj) {
    MyMatrix<Tint> SHV_dup =
        conversion_and_duplication<Tint, Tint>(x.tsp.rec_shv.SHV);
    MyMatrix<Tint> FacetSHV_x = y.FacetSHV * adj.eBigMat;
    std::optional<Face> opt = FaceOfRows(SHV_dup, FacetSHV_x);
    if (!opt) {
#ifdef SANITY_CHECK_PERFECT_TSPACE
      std::cerr << "PERF_TSPACE: f_reverse, the shared facet is not one of "
                   "x\n";
      throw TerminalException{1};
#endif
      return {};
    }
    return TadjO{std::move(*opt), Inverse(adj.eBigMat)};
  }
  std::optional<AdjacencyKnown<TadjI>>
  f_adj_known(Tobj &x, std::vector<TadjO> const &l_known) {
    std::ostream &os = get_os();
    std::pair<Tgroup, std::vector<MyMatrix<Tint>>> pair =
        SimplePerfect_Stabilizer<T, Tint, Tgroup>(data.LinSpa, x.Gram, x.tsp,
                                                  os);
    x.GRP = pair.first;
    x.GRP_matr = pair.second;
#ifdef DEBUG_PERFECT_TSPACE
    os << "PERF_TSPACE: After x.GRP set\n";
#endif
    if (data.keep_generators) {
      for (auto &eGenMat : pair.second) {
        data.onl_gens.insert_generator(eGenMat);
      }
    }
#ifdef DEBUG_PERFECT_TSPACE
    os << "PERF_TSPACE: B, |onl_gens|=" << data.onl_gens.size() << "\n";
#endif
    std::vector<Face> l_known_face;
    for (auto &eKnown : l_known) {
      l_known_face.push_back(eKnown.eInc);
    }
    PerfectTspaceAdjacencies<T, Tint> result = TSPACE_GetAdjacencies<T, Tint>(
        data.LinSpa, x.Gram, x.tsp, x.GRP, l_known_face, os);
    return AdjacencyKnown<TadjI>{std::move(result.ListAdj),
                                 std::move(result.l_known_used)};
  }

  Tobj f_adji_obj(TadjI const &x) {
    Tobj x_ret{x.Gram, x.tsp, {}, {}};
    return x_ret;
  }
};

template <typename T, typename Tint, typename Tgroup>
void WriteEntryGAP(std::ostream &os,
                   PerfectTspace_Obj<T, Tint, Tgroup> const &obj) {
  os << "rec(Gram:=";
  WriteMatrixGAP(os, obj.Gram);
  os << ")";
}

template <typename T, typename Tint, typename Tgroup>
void WriteEntryPYTHON(std::ostream &os,
                      PerfectTspace_Obj<T, Tint, Tgroup> const &obj) {
  os << "{\"Gram\":" << StringMatrixPYTHON(obj.Gram) << "}";
}

template <typename Tint>
void WriteEntryGAP(std::ostream &os, PerfectTspace_AdjO<Tint> const &adj) {
  os << "rec(eInc:=";
  WriteEntryGAP(os, adj.eInc);
  os << ", eBigMat:=";
  WriteMatrixGAP(os, adj.eBigMat);
  os << ")";
}

template <typename Tint>
void WriteEntryPYTHON(std::ostream &os, PerfectTspace_AdjO<Tint> const &adj) {
  os << "{\"eInc\":";
  WriteEntryPYTHON(os, adj.eInc);
  os << ", \"eBigMat\":" << StringMatrixPYTHON(adj.eBigMat) << "}";
}

template <typename T, typename Tint, typename Tgroup>
void WriteDetailedEntryGAP(std::ostream &os_out,
                           DataPerfectTspace<T, Tint, Tgroup> const &data,
                           PerfectTspace_Obj<T, Tint, Tgroup> const &obj,
                           [[maybe_unused]] std::ostream &os) {
  os_out << "rec(";
  WriteEntryGAP(os_out, obj);
  os_out << ", GRPsize:=" << obj.GRP.size();
  os_out << ", n:=" << data.LinSpa.n;
  os_out << ")";
}

namespace boost::serialization {
template <class Archive, typename T, typename Tint, typename Tgroup>
inline void serialize(Archive &ar, PerfectTspace_Obj<T, Tint, Tgroup> &eRec,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("Gram", eRec.Gram);
  ar &make_nvp("tsp", eRec.tsp);
  ar &make_nvp("GRP", eRec.GRP);
  ar &make_nvp("GRP_matr", eRec.GRP_matr);
}
template <class Archive, typename T, typename Tint>
inline void serialize(Archive &ar, PerfectTspace_AdjI<T, Tint> &eRec,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("eInc", eRec.eInc);
  ar &make_nvp("Gram", eRec.Gram);
  ar &make_nvp("FacetSHV", eRec.FacetSHV);
}
template <class Archive, typename Tint>
inline void serialize(Archive &ar, PerfectTspace_AdjO<Tint> &eRec,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("eInc", eRec.eInc);
  ar &make_nvp("eBigMat", eRec.eBigMat);
}
} // namespace boost::serialization

FullNamelist NAMELIST_GetStandard_ENUMERATE_PERFECT_TSPACE() {
  std::map<std::string, SingleBlock> ListBlock;
  // SYSTEM
  ListBlock["SYSTEM"] = SINGLEBLOCK_Get_System(doc_OutFormat_FamilyObjects());
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    ListStringValues_doc["arithmetic"] =
        doc_rational_integer_arithmetics_by_library();
    ListStringValues_doc["FileDualDescription"] = doc_FileDualDescription();
    ListBlock["DATA"].setListStringValues_doc(ListStringValues_doc);
  }
  // TSPACE
  ListBlock["TSPACE"] = SINGLEBLOCK_Get_Tspace_Description();
  // Merging all data
  return FullNamelist(ListBlock);
}

FullNamelist NAMELIST_GetStandard_ENUMERATE_PERFECT_COMPLEX_TSPACE() {
  std::map<std::string, SingleBlock> ListBlock;
  // TSPACE
  ListBlock["TSPACE"] = SINGLEBLOCK_Get_Tspace_Description();
  // DATA
  {
    std::map<std::string, std::string> ListStringValues;
    std::map<std::string, bool> ListBoolValues;
    ListStringValues["arithmetic"] =
        default_rational_integer_arithmetic_by_library();
    ListStringValues["FileDualDescription"] = "unset";
    ListStringValues["CacheFile"] = "none";
    ListBoolValues["ComputeComplex"] = true;
    ListBoolValues["OnlyWellRounded"] = true;
    ListBoolValues["ComputeBoundary"] = false;
    ListBoolValues["ComputePartialContractingHomotopy"] = false;
    ListBoolValues["ReducingStabilizerSize"] = false;
    SingleBlock BlockDATA;
    BlockDATA.setListStringValues(ListStringValues);
    BlockDATA.setListBoolValues(ListBoolValues);
    ListBlock["DATA"] = BlockDATA;
  }
  // QUERIES
  {
    std::map<std::string, std::string> ListStringValues;
    std::map<std::string, int> ListIntValues;
    std::map<std::string, bool> ListBoolValues;
    ListStringValues["FileStabilizerQueries"] = "null";
    ListStringValues["FileEquivalenceQueries"] = "null";
    ListStringValues["FileCells"] = "null";
    ListStringValues["FileGroupGenerators"] = "null";
    ListStringValues["FileGroupGeneratorRelation"] = "null";
    ListStringValues["FileListNumberOrbit"] = "null";
    ListStringValues["FileDimensions"] = "null";
    ListStringValues["FileIsFace"] = "null";
    ListStringValues["FileIsWellRounded"] = "null";
    ListStringValues["FileFaceSearch"] = "null";
    ListStringValues["FileCellLowerBoundary"] = "null";
    ListStringValues["FileCellUpperBoundary"] = "null";
    ListStringValues["FileListUpperBoundary"] = "null";
    ListStringValues["FileListLowerBoundary"] = "null";
    ListStringValues["FileChainPartialContractingHomotopy"] = "null";
    ListStringValues["FileChainBoundary"] = "null";
    ListStringValues["FileChainSimplification"] = "null";
    ListIntValues["IndexUpperBoundary"] = 0;
    ListIntValues["IndexLowerBoundary"] = 0;
    ListIntValues["IndexCell"] = 0;
    // The faces of small rank of the perfect domains, computed from the
    // bottom (perfect_low_dim.h). They only need the perfect forms, so they
    // can be used with ComputeComplex = F. The rank of a face is the rank of
    // its rays in the T-space: the faces of rank at most LowRankMax are
    // computed.
    ListIntValues["LowRankMax"] = 0;
    // For every perfect domain, the number of orbits and the number of faces
    // of every rank from 1 to LowRankMax.
    ListStringValues["FileLowRankConeFaceOrbits"] = "null";
    // The well rounded faces of rank LowRankMin to LowRankMax are reduced up
    // to the action of the group: the number of orbits of every rank, and
    // the representatives (their rank and their vectors, one per pair +-v).
    ListIntValues["LowRankMin"] = 1;
    ListStringValues["FileLowRankNumberCells"] = "null";
    ListStringValues["FileLowRankCells"] = "null";
    // The number of orbits of orientable well rounded cells of every rank
    // (the ones whose stabilizer preserves the orientation). With it, the
    // representatives of FileLowRankCells also have their orientability and
    // the generators of their stabilizer.
    ListStringValues["FileLowRankNumberOrientableCells"] = "null";
    // The boundary of the cells of rank LowRankMin + 1 to LowRankMax, in the
    // format of FileListLowerBoundary (the sign, the cell jOrb of the rank
    // below and the matrix M of every facet). d d = 0 is checked.
    ListStringValues["FileLowRankBoundary"] = "null";
    SingleBlock BlockQUERIES;
    BlockQUERIES.setListStringValues(ListStringValues);
    BlockQUERIES.setListIntValues(ListIntValues);
    ListBlock["QUERIES"] = BlockQUERIES;
  }
  // HECKE
  {
    std::map<std::string, std::string> ListStringValues;
    std::map<std::string, int> ListIntValues;
    std::map<std::string, bool> ListBoolValues;
    // The rational matrix x of the double coset Gamma x Gamma
    ListStringValues["FileHeckeMatrix"] = "null";
    // The action of x on the cell complex (step A), GAP readable
    ListStringValues["FileHeckeChainMap"] = "null";
    // The cache of step A: if the file holds the chain map of the same x
    // on the same complex, step A is not computed, otherwise it is
    // computed (by HeckeMethod) and written there. It does not depend on
    // the subgroup, so the runs for several subgroups share it.
    ListStringValues["FileHeckeChainMapCache"] = "none";
    // The Hecke matrices on the homology of the quotient by the finite
    // index subgroup (step B), GAP readable
    ListStringValues["FileHeckeHomology"] = "null";
    // The finite index subgroup: Full, Principal, Gamma0, Gamma1, and
    // their intersections with SL_n: SL, PrincipalSL, Gamma0SL, Gamma1SL
    ListStringValues["SubgroupType"] = "Full";
    // The construction of the chain map: "Dual" (induction from the
    // perfect cones in the well rounded complex), "Vertex" (induction
    // from the vertices in the full complex, needed for the homology of
    // the full complex) or "Sharbly" (reduction of the modular symbols,
    // the top two degrees only)
    ListStringValues["HeckeMethod"] = "Dual";
    // For the Sharbly method: the number of levels below the symbol level
    // that are computed (1: the top two degrees, 2: also the next one, by
    // filling the image of the boundary, ...)
    ListIntValues["HeckeSharblyDepth"] = 1;
    ListIntValues["SubgroupLevel"] = 1;
    // For a Hermitian T-space: the level ideal of O_K by generators
    // "a,b" or "a1,b1;a2,b2" (for a + b omega), replacing SubgroupLevel
    // (the ideal SubgroupLevel O_K); "none" if not used.
    ListStringValues["SubgroupLevelIdeal"] = "none";
    // If nonzero, a prime p < 2^31 and the homology and the Hecke matrices
    // are computed modulo p by sparse linear algebra (for the large
    // subgroups); the Hecke matrices are then given by their residues.
    ListIntValues["HeckeHomologyPrime"] = 0;
    // Whether the homology is that of the well rounded complex (the
    // cohomology of the subgroup) or of the full complex with the cells
    // at infinity
    ListBoolValues["OnlyWellRoundedHomology"] = true;
    // Whether the dimension of the homology is also given at the levels
    // where the chain map is not computed (the levels below the symbol
    // level minus one for the sharbly method), without the Hecke matrix
    ListBoolValues["HeckeHomologyAllLevels"] = false;
    // Whether the boundary map of the Satake compactification is computed
    // on the homology modulo p: the classes whose boundary on the cells at
    // infinity is a boundary there (it needs OnlyWellRounded = F in DATA).
    // Gives dim_ker_boundary and the Hecke matrix on that kernel.
    ListBoolValues["HeckeBoundaryMap"] = false;
    SingleBlock BlockHECKE;
    BlockHECKE.setListStringValues(ListStringValues);
    BlockHECKE.setListIntValues(ListIntValues);
    BlockHECKE.setListBoolValues(ListBoolValues);
    ListBlock["HECKE"] = BlockHECKE;
  }
  // Merging all data
  return FullNamelist(ListBlock);
}

// clang-format off
#endif  // SRC_PERFECT_PERFECT_TSPACE_H_
// clang-format on
