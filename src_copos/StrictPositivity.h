// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_COPOS_STRICTPOSITIVITY_H_
#define SRC_COPOS_STRICTPOSITIVITY_H_

// clang-format off
#include "Copositivity.h"
#include "shortest_flipping.h"
#include "Tspace_Canonical.h"
#include <set>
#include <string>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_STRICT_POSITIVITY
#endif

#ifdef DISABLE_DEBUG_STRICT_POSITIVITY
#undef DEBUG_STRICT_POSITIVITY
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_STRICT_POSITIVITY
#endif

template <typename T, typename Tint> struct NakedPerfect {
  MyMatrix<T> eGram;
  MyMatrix<Tint> SHV;
  MyMatrix<Tint> SHVred;
  MyMatrix<T> PerfDomEXT;
  std::vector<std::vector<int>> ListBlock;
  std::vector<int> ListPos;
};

template <typename T, typename Tint>
NakedPerfect<T, Tint> GetNakedPerfectCone(std::vector<MyMatrix<T>> const &ListMat,
                                          MyMatrix<T> const &eGram,
                                          Tshortest<T, Tint> const &rec_shv,
                                          [[maybe_unused]] std::ostream &os) {
  int nbSHV = rec_shv.SHV.rows();
  std::vector<int> ListPos(nbSHV);
  int nbMat = ListMat.size();
  int n = eGram.rows();
  MyMatrix<T> RyshkovLoc(nbSHV, nbMat);
  for (int iSHV = 0; iSHV < nbSHV; iSHV++) {
    MyVector<Tint> eVect = GetMatrixRow(rec_shv.SHV, iSHV);
    for (int iMat = 0; iMat < nbMat; iMat++) {
      T eSum = EvaluationQuadForm<T, Tint>(ListMat[iMat], eVect);
      RyshkovLoc(iSHV, iMat) = eSum;
    }
  }
  //  os << "RyshkovLoc=\n";
  //  WriteMatrix(os, RyshkovLoc);
  std::map<MyVector<T>, std::vector<int>> map;
  for (int iSHV = 0; iSHV < nbSHV; iSHV++) {
    MyVector<T> V = GetMatrixRow(RyshkovLoc, iSHV);
    map[V].push_back(iSHV);
  }
  std::vector<std::vector<int>> ListBlock;
  int i_block = 0;
  for (auto &kv : map) {
    ListBlock.push_back(kv.second);
    for (auto &iSHV : kv.second) {
      ListPos[iSHV] = i_block;
    }
    i_block += 1;
  }
  int nbBlock = i_block;
#ifdef DEBUG_PERFECT_FORM
  os << "m=" << n << " nbBlock=" << nbBlock << " nbSHV=" << nbSHV
     << " nbMat=" << nbMat << "\n";
#endif
  MyMatrix<T> PerfDomEXT(nbBlock, nbMat);
  MyMatrix<Tint> SHVred(nbBlock, n);
  for (int iBlock = 0; iBlock < nbBlock; iBlock++) {
    int iSHV = ListBlock[iBlock][0];
    MyVector<Tint> eVect = GetMatrixRow(rec_shv.SHV, iSHV);
    AssignMatrixRow(SHVred, iBlock, eVect);
    for (int iMat = 0; iMat < nbMat; iMat++) {
      PerfDomEXT(iBlock, iMat) = RyshkovLoc(iSHV, iMat);
    }
  }
  return {eGram, rec_shv.SHV, SHVred, PerfDomEXT, ListBlock, ListPos};
}

template <typename T, typename Tint> struct TestStrictPositivity {
  bool result;
  MyMatrix<Tint> RealizingFamily;
  MyVector<T> ListCoeff;
  MyMatrix<T> CertificateNonStrictlyPositive;
};

/*
  The flip of the CP walk. It returns the new matrix together with its
  copositive minimum and minimal vectors, which Kernel_Flipping_Perfect has
  computed anyway, so that the walk does not compute them a second time.
 */
template <typename T, typename Tint>
std::pair<MyMatrix<T>, Tshortest<T, Tint>>
copos_flipping(MyMatrix<Tint> const &InitialBasis,
                           MyMatrix<T> const& mat,
                           MyMatrix<T> const& mat_dir,
                           std::ostream &os) {
  auto f_admissible = [&](MyMatrix<T> const &eMatI) -> bool {
#ifdef DEBUG_STRICT_POSITIVITY
    os << "STR: IsAdmissible eMatI=\n";
    WriteMatrix(os, eMatI);
#endif
    CopositivityTestResult<Tint> result =
        TestStrictCopositivity<T, Tint>(eMatI, InitialBasis, os);
#ifdef DEBUG_STRICT_POSITIVITY
    os << "STR: IsAdmissible result=" << result.test << "\n";
#endif
    return result.test;
  };
  auto f_shortest = [&](MyMatrix<T> const &eMatI) -> Tshortest<T, Tint> {
#ifdef DEBUG_STRICT_POSITIVITY
    os << "STR: ShortestFunction eMatI=\n";
    WriteMatrix(os, eMatI);
#endif
    return CopositiveShortestVector<T, Tint>(eMatI, InitialBasis, os);
  };
  std::pair<MyMatrix<T>, Tshortest<T, Tint>> ePair =
    Kernel_Flipping_Perfect<T, Tint, decltype(f_admissible),
                            decltype(f_shortest)>(f_admissible, f_shortest, mat, mat_dir, os);
#ifdef DEBUG_STRICT_POSITIVITY
  os << "STR: NewMat=\n";
  WriteMatrix(os, ePair.first);
#endif
  return ePair;
}




template <typename T, typename Tint>
PosRelRes<T> SearchForExistenceStrictPositiveRelation(MyMatrix<Tint> const &SHV,
                                                      MyMatrix<T> const &eMat,
                                                      std::ostream &os) {
  MyVector<T> eMatVect = SymmetricMatrixToVector(eMat);
  int dimSymm = eMatVect.size();
  int nbBlock = SHV.rows();
  MyMatrix<T> ConeClassical = GetNakedPerfectConeClassical<T, Tint>(SHV);
  MyMatrix<T> TestMat(nbBlock + 1, dimSymm);
  for (int iBlock = 0; iBlock < nbBlock; iBlock++)
    TestMat.row(iBlock) = ConeClassical.row(iBlock);
  MyVector<T> V = -eMatVect;
  AssignMatrixRow(TestMat, nbBlock, V);
  return SearchPositiveRelationSimple_Direct(TestMat, os);
}

template <typename T, typename Tint>
TestStrictPositivity<T, Tint>
TestingAttemptStrictPositivity(MyMatrix<T> const &eMat,
                               MyMatrix<Tint> const &InitialBasis,
                               std::ostream &os) {
#ifdef SANITY_CHECK_STRICT_POSITIVITY
  if (!IsSymmetricMatrix(eMat)) {
    std::cerr << "STR: The matrix should be symmetric\n";
    throw TerminalException{1};
  }
#endif
  int n = eMat.rows();
  std::vector<MyMatrix<T>> ListMat = TSPACE_canonical_get_list_matrices<T>(n);
  MyVector<T> eMatExpr = TSPACE_canonical_get_expression(eMat);
#ifdef DEBUG_STRICT_POSITIVITY
  int dimLinSpa = ListMat.size();
  os << "STR: dimLinSpa=" << dimLinSpa << "\n";
  os << "STR: eMatExpr=";
  WriteVectorNoDim(os, eMatExpr);
#endif
  //
  MyMatrix<T> SearchMatrix = AnLattice<T>(n) / T(2);
  Tshortest<T, Tint> rec_shv =
      CopositiveShortestVector<T, Tint>(SearchMatrix, InitialBasis, os);
#ifdef DEBUG_STRICT_POSITIVITY
  int nbIter = 0;
#endif
  while (true) {
#ifdef DEBUG_STRICT_POSITIVITY
    nbIter++;
#endif
#ifdef SANITY_CHECK_STRICT_POSITIVITY
    {
      Tshortest<T, Tint> rec_shv_chk =
          CopositiveShortestVector<T, Tint>(SearchMatrix, InitialBasis, os);
      auto get_set = [](MyMatrix<Tint> const &SHV) -> std::set<MyVector<Tint>> {
        std::set<MyVector<Tint>> eSet;
        for (int i = 0; i < SHV.rows(); i++)
          eSet.insert(GetMatrixRow(SHV, i));
        return eSet;
      };
      if (rec_shv_chk.min != rec_shv.min ||
          get_set(rec_shv_chk.SHV) != get_set(rec_shv.SHV)) {
        std::cerr << "STR: the minimum returned by the flipping is not the "
                     "one of the new matrix\n";
        throw TerminalException{1};
      }
    }
#endif
    NakedPerfect<T, Tint> eNaked =
        GetNakedPerfectCone(ListMat, SearchMatrix, rec_shv, os);
    int nbBlock = eNaked.ListBlock.size();

    T ScalMat = MatrixScalarProduct(SearchMatrix, eMat);
    if (ScalMat <= 0) {
#ifdef DEBUG_STRICT_POSITIVITY
      os << "STR: We obtained proof of non strict CP property\n";
#endif
      return {false, {}, {}, SearchMatrix};
    }
    //
#ifdef DEBUG_STRICT_POSITIVITY
    os << "STR: Before computing ConeClassical\n";
#endif
    MyMatrix<T> ConeClassical =
        GetNakedPerfectConeClassical<T, Tint>(eNaked.SHVred);
#ifdef DEBUG_STRICT_POSITIVITY
    os << "STR: Before SearchPositiveRelationSimple RankMat(ConeClassical)="
       << RankMat(ConeClassical) << " nbIter=" << nbIter << "\n";
#endif
    PosRelRes<T> eRel =
        SearchForExistenceStrictPositiveRelation(eNaked.SHVred, eMat, os);
#ifdef DEBUG_STRICT_POSITIVITY
    os << "STR: We have PosRelRes eTestExist=" << eRel.eTestExist << "\n";
#endif
    if (eRel.eTestExist) {
      MyVector<T> const &V = *eRel.TheRelat;
#ifdef DEBUG_STRICT_POSITIVITY
      os << "STR: TheRelat=";
      WriteVectorNoDim(os, V);
#endif
#ifdef SANITY_CHECK_STRICT_POSITIVITY
      if (V(nbBlock) == 0) {
        std::cerr << "STR: We should have V(nbBlock) != 0\n";
        throw TerminalException{1};
      }
#endif
      std::vector<int> ListIdx;
      for (int iBlock = 0; iBlock < nbBlock; iBlock++) {
        if (V(iBlock) != 0)
          ListIdx.push_back(iBlock);
      }
      int nbIdx = ListIdx.size();
      MyMatrix<Tint> RealizingFamily(nbIdx, n);
      MyVector<T> eVectRet(nbIdx);
      MyMatrix<T> TotalSum = ZeroMatrix<T>(n, n);
      for (int iIdx = 0; iIdx < nbIdx; iIdx++) {
        int iBlock = ListIdx[iIdx];
        int iSHV = eNaked.ListBlock[iBlock][0];
        T eVal = V(iBlock) / V(nbBlock);
        RealizingFamily.row(iIdx) = eNaked.SHV.row(iSHV);
        eVectRet(iIdx) = eVal;
        for (int u = 0; u < n; u++) {
          for (int v = 0; v < n; v++) {
            TotalSum(u, v) +=
                eVal * RealizingFamily(iIdx, u) * RealizingFamily(iIdx, v);
          }
        }
      }
#ifdef DEBUG_STRICT_POSITIVITY
      os << "STR: nbIter=" << nbIter << "\n";
      os << "STR: TotalSum=\n";
      WriteMatrix(os, TotalSum);
#endif
      return {true, RealizingFamily, eVectRet, {}};
    }
    // Now trying to do the flipping
#ifdef DEBUG_STRICT_POSITIVITY
    os << "STR: Before FindViolatedFacetInequality nbIter=" << nbIter << "\n";
#endif
    MyVector<T> eMatVect = SymmetricMatrixToVector(eMat);
    // The matrix is not strictly positive at this point, so its vector
    // lies outside the cone and some facet is violated.
    std::optional<MyVector<T>> opt =
        FindViolatedFacetInequality(ConeClassical, eMatVect, os);
    if (!opt) {
      std::cerr << "STR: the vector violates no facet, contradicting the "
                   "flipping invariant\n";
      throw TerminalException{1};
    }
    MyVector<T> eFacet = *opt;
#ifdef DEBUG_STRICT_POSITIVITY
    os << "STR: After FindViolatedFacetInequality nbIter=" << nbIter << "\n";
    os << "STR: RankMat(ConeClassical)=" << RankMat(ConeClassical) << "\n";
#endif
    int dimSymm = ConeClassical.cols();
    for (int iBlock = 0; iBlock < nbBlock; iBlock++) {
      T eSum(0);
      for (int u = 0; u < dimSymm; u++)
        AddMul(eSum, eFacet(u), ConeClassical(iBlock, u));
    }
    //
    MyVector<T> Wvect = GetSymmetricMatrixWeightVector<T>(n);
    MyVector<T> Vexpand(dimSymm);
    for (int i = 0; i < dimSymm; i++)
      Vexpand(i) = eFacet(i) / Wvect(i);
    MyMatrix<T> eMatDir = VectorToSymmetricMatrix(Vexpand, n);
#ifdef DEBUG_STRICT_POSITIVITY
    os << "STR: Before KernelFlipping nbIter=" << nbIter << "\n";
#endif
    std::pair<MyMatrix<T>, Tshortest<T, Tint>> ePair =
        copos_flipping(InitialBasis, SearchMatrix, eMatDir, os);
    SearchMatrix = std::move(ePair.first);
    rec_shv = std::move(ePair.second);
  }
}

template <typename T, typename Tint>
void WriteStrictPositivityResult(
    std::ostream &os_out, std::string const &OutFormat,
    TestStrictPositivity<T, Tint> const &StrictPos) {
  if (OutFormat == "classic") {
    os_out << "result=" << StrictPos.result << "\n";
    if (StrictPos.result) {
      int n = StrictPos.RealizingFamily.cols();
      int nbBlock = StrictPos.RealizingFamily.rows();
      for (int iBlock = 0; iBlock < nbBlock; iBlock++) {
        T eVal = StrictPos.ListCoeff(iBlock);
        os_out << "iB=" << iBlock << " val=" << eVal << " V=";
        for (int i = 0; i < n; i++)
          os_out << StrictPos.RealizingFamily(iBlock, i) << " ";
        os_out << "\n";
      }
    } else {
      os_out << "Certificate of non strict completely positive matrix:\n";
      os_out << "Following matrix has negative scalar product with eMat and is "
                "copositive:\n";
      WriteMatrix(os_out, StrictPos.CertificateNonStrictlyPositive);
    }
    return;
  }
  if (OutFormat == "GAP") {
    os_out << "return rec(result:=" << GAP_logical(StrictPos.result);
    if (StrictPos.result) {
      int nbBlock = StrictPos.RealizingFamily.rows();
      os_out << ", RealizingFamily:=[";
      for (int iBlock = 0; iBlock < nbBlock; iBlock++) {
        if (iBlock > 0)
          os_out << ",\n";
        T eVal = StrictPos.ListCoeff(iBlock);
        MyVector<Tint> V = GetMatrixRow(StrictPos.RealizingFamily, iBlock);
        os_out << "rec(val:=" << eVal << ", V:=" << StringVectorGAP(V) << ")";
      }
      os_out << "]";
    } else {
      os_out << ", Certificate:="
             << StringMatrixGAP(StrictPos.CertificateNonStrictlyPositive);
    }
    os_out << ");\n";
    return;
  }
  if (OutFormat == "PYTHON") {
    os_out << "{\"result\":" << PYTHON_logical(StrictPos.result);
    if (StrictPos.result) {
      int nbBlock = StrictPos.RealizingFamily.rows();
      os_out << ", \"RealizingFamily\":[";
      for (int iBlock = 0; iBlock < nbBlock; iBlock++) {
        if (iBlock > 0)
          os_out << ",";
        T eVal = StrictPos.ListCoeff(iBlock);
        MyVector<Tint> V = GetMatrixRow(StrictPos.RealizingFamily, iBlock);
        os_out << "{\"val\":" << eVal << ", \"V\":" << StringVectorPYTHON(V)
               << "}";
      }
      os_out << "]";
    } else {
      os_out << ", \"Certificate\":"
             << StringMatrixPYTHON(StrictPos.CertificateNonStrictlyPositive);
    }
    os_out << "}\n";
    return;
  }
  std::cerr
      << "STR: WriteStrictPositivityResult: Failed to find a matching entry "
         "for output\n";
  throw TerminalException{1};
}

// clang-format off
#endif  // SRC_COPOS_STRICTPOSITIVITY_H_
// clang-format on
