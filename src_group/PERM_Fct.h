// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GROUP_PERM_FCT_H_
#define SRC_GROUP_PERM_FCT_H_

// clang-format off
#include "Timings.h"
#include "MAT_MatrixModReconstruction.h"
#include "MAT_MatrixInt.h"
#include <optional>
#include <algorithm>
#include <utility>
#include <vector>
// clang-format on

#ifdef TIMINGS
#define TIMINGS_PERM_FCT
#endif

#ifdef DEBUG
#define DEBUG_PERM_FCT
#endif

#ifdef DISABLE_DEBUG_PERM_FCT
#undef DEBUG_PERM_FCT
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_PERM_FCT
#endif

template <typename T, typename Tidx>
std::vector<Tidx> SortingPerm(std::vector<T> const &ListV) {
  struct PairData {
    Tidx i;
    T x;
  };
  Tidx len = ListV.size();
  std::vector<PairData> ListPair(len);
  for (Tidx i = 0; i < len; i++) {
    PairData ePair{i, ListV[i]};
    ListPair[i] = ePair;
  }
  sort(ListPair.begin(), ListPair.end(),
       [](PairData const &x1, PairData const &x2) -> bool {
         if (x1.x < x2.x)
           return true;
         if (x2.x < x1.x)
           return false;
         return x1.i < x2.i;
       });
  std::vector<Tidx> v(len);
  for (Tidx i = 0; i < len; i++)
    v[i] = ListPair[i].i;
  return v;
}

template <typename T, typename Telt>
MyMatrix<T> RepresentVertexPermutation_Kernel(MyMatrix<T> const &EXT1,
                                              MyMatrix<T> const &EXT2,
                                              Telt const &ePerm) {
  static_assert(is_ring_field<T>::value, "RepresentVertexPermutation");
#ifdef SANITY_CHECK_PERM_FCT
  if (EXT1.rows() != EXT2.rows() || EXT1.cols() != EXT2.cols()) {
    std::cerr << "PERM: EXT1 and EXT2 should be of the same size\n";
    throw TerminalException{1};
  }
  if (RankMat(EXT1) != EXT1.cols()) {
    std::cerr << "PERM: EXT1 should be of full rank\n";
    throw TerminalException{1};
  }
  if (RankMat(EXT2) != EXT2.cols()) {
    std::cerr << "PERM: EXT2 should be of full rank\n";
    throw TerminalException{1};
  }
#endif
  SelectionRowCol<T> eSelect = TMat_SelectRowCol(EXT1);
  std::vector<int> const &ListRowSelect = eSelect.ListRowSelect;
  MyMatrix<T> M1 = SelectRow(EXT1, ListRowSelect);
  MyMatrix<T> M1inv = Inverse(M1);
  size_t nbRow_s = ListRowSelect.size();
  std::vector<int> ListRowSelectImg(nbRow_s);
  for (size_t iRow = 0; iRow < nbRow_s; iRow++) {
    int iRowImg = ePerm.at(ListRowSelect[iRow]);
#ifdef SANITY_CHECK_PERM_FCT
    if (iRowImg >= EXT2.rows()) {
      std::cerr << "PERM: iRowImg is at a too high index\n";
      std::cerr << "PERM: iRowImg=" << iRowImg << " |EXT2|=" << EXT2.rows()
                << "\n";
      throw TerminalException{1};
    }
#endif
    ListRowSelectImg[iRow] = iRowImg;
  }
  MyMatrix<T> M2 = SelectRow(EXT2, ListRowSelectImg);
  MyMatrix<T> RetMat = M1inv * M2;
#ifdef SANITY_CHECK_PERM_FCT
  int nbRow = EXT2.rows();
  int nbCol = EXT2.cols();
  MyMatrix<T> EXT1_img = EXT1 * RetMat;
  MyMatrix<T> EXT2_perm(nbRow, nbCol);
  for (int iRow = 0; iRow < nbRow; iRow++) {
    int iRowImg = ePerm.at(iRow);
    for (int iCol = 0; iCol < nbCol; iCol++) {
      EXT2_perm(iRow, iCol) = EXT2(iRowImg, iCol);
    }
  }
  if (!TestEqualityMatrix(EXT1_img, EXT2_perm)) {
    std::cerr << "PERM: The matrices are not equal\n";
    std::cerr << "PERM: EXT1=\n";
    WriteMatrix(std::cerr, EXT1);
    std::cerr << "PERM: EXT2=\n";
    WriteMatrix(std::cerr, EXT2);
    std::cerr << "PERM: EXT1_img=\n";
    WriteMatrix(std::cerr, EXT1_img);
    std::cerr << "PERM: EXT2_perm=\n";
    WriteMatrix(std::cerr, EXT2_perm);
    throw TerminalException{1};
  }
  if (RankMat(RetMat) != nbCol) {
    std::cerr << "PERM: RetMat should be of full rank\n";
    std::cerr << "PERM: RetMat=\n";
    WriteMatrix(std::cerr, RetMat);
    throw TerminalException{1};
  }
#endif
  return RetMat;
}

template <typename T, typename Telt>
  requires(is_ring_field<T>::value)
inline MyMatrix<T> RepresentVertexPermutation(MyMatrix<T> const &EXT1,
                                              MyMatrix<T> const &EXT2,
                                              Telt const &ePerm) {
  return RepresentVertexPermutation_Kernel(EXT1, EXT2, ePerm);
}

template <typename T, typename Telt>
  requires(!is_ring_field<T>::value)
inline MyMatrix<T> RepresentVertexPermutation(MyMatrix<T> const &EXT1,
                                              MyMatrix<T> const &EXT2,
                                              Telt const &ePerm) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> EXT1_T = UniversalMatrixConversion<Tfield, T>(EXT1);
  MyMatrix<Tfield> EXT2_T = UniversalMatrixConversion<Tfield, T>(EXT2);
  MyMatrix<Tfield> RetMat_T =
      RepresentVertexPermutation_Kernel(EXT1_T, EXT2_T, ePerm);
  return UniversalMatrixConversion<T, Tfield>(RetMat_T);
}

/*
  When many vertex permutations of one and the same vertex matrix EXT have
  to be represented as matrices, the expensive part of
  RepresentVertexPermutation --- the row-basis selection and the inversion
  of the basis submatrix --- does not depend on the permutation. This
  precompute does that work once; each represent() then only extracts the
  image rows of the basis and does a single matrix product. The precompute
  owns its copy of EXT, so callers may hand in converted temporaries.
 */
template <typename T> struct RepresentVertexPermutationPreComput {
  MyMatrix<T> EXT;
  std::vector<int> ListRowSelect;
  // The basis submatrix M1 is inverted through its adjugate and
  // determinant, M1^{-1} = M1adj / M1det, so that the precompute also
  // works over a ring (where M1^{-1} itself is not representable):
  // represent() divides the product M1adj * M2 entrywise by M1det, which
  // is exact whenever the permutation is realized by a matrix over T.
  MyMatrix<T> M1adj;
  T M1det;
  RepresentVertexPermutationPreComput(MyMatrix<T> EXT_inp)
      : EXT(std::move(EXT_inp)) {
    SelectionRowCol<T> eSelect = TMat_SelectRowColRing(EXT);
    ListRowSelect = eSelect.ListRowSelect;
    MyMatrix<T> M1 = SelectRow(EXT, ListRowSelect);
    std::pair<MyMatrix<T>, T> pair = AdjugateDeterminant(M1);
    M1adj = std::move(pair.first);
    M1det = std::move(pair.second);
  }
  template <typename Telt> MyMatrix<T> represent(Telt const &ePerm) const {
    size_t nbRow_s = ListRowSelect.size();
    std::vector<int> ListRowSelectImg(nbRow_s);
    for (size_t iRow = 0; iRow < nbRow_s; iRow++) {
      ListRowSelectImg[iRow] = ePerm.at(ListRowSelect[iRow]);
    }
    MyMatrix<T> M2 = SelectRow(EXT, ListRowSelectImg);
    MyMatrix<T> RetMat = M1adj * M2;
    int n_ret_row = RetMat.rows();
    int n_ret_col = RetMat.cols();
    for (int iRow = 0; iRow < n_ret_row; iRow++) {
      for (int iCol = 0; iCol < n_ret_col; iCol++) {
        T quot = RetMat(iRow, iCol) / M1det;
#ifdef SANITY_CHECK_PERM_FCT
        if (quot * M1det != RetMat(iRow, iCol)) {
          std::cerr << "PERM: RepresentVertexPermutationPreComput: the "
                       "represented matrix is not defined over T (the "
                       "determinant does not divide the product)\n";
          throw TerminalException{1};
        }
#endif
        RetMat(iRow, iCol) = quot;
      }
    }
#ifdef SANITY_CHECK_PERM_FCT
    int nbRow = EXT.rows();
    int nbCol = EXT.cols();
    MyMatrix<T> EXT_img = EXT * RetMat;
    MyMatrix<T> EXT_perm(nbRow, nbCol);
    for (int iRow = 0; iRow < nbRow; iRow++) {
      int iRowImg = ePerm.at(iRow);
      for (int iCol = 0; iCol < nbCol; iCol++) {
        EXT_perm(iRow, iCol) = EXT(iRowImg, iCol);
      }
    }
    if (!TestEqualityMatrix(EXT_img, EXT_perm)) {
      std::cerr << "PERM: RepresentVertexPermutationPreComput: the "
                   "represented matrix does not realize the permutation\n";
      throw TerminalException{1};
    }
#endif
    return RetMat;
  }
  // The scaled, fraction-free form of represent(): returns the pair
  // (M1adj * M2, M1det) with represent(ePerm) == (M1adj * M2) / M1det. A ring
  // caller carries the rational transformation as an integer numerator and a
  // scalar denominator, so no field arithmetic is ever needed. The numerator
  // is not reduced against the denominator; that is the caller's concern and
  // does not affect the value of the quotient.
  template <typename Telt>
  std::pair<MyMatrix<T>, T> represent_scaled(Telt const &ePerm) const {
    size_t nbRow_s = ListRowSelect.size();
    std::vector<int> ListRowSelectImg(nbRow_s);
    for (size_t iRow = 0; iRow < nbRow_s; iRow++) {
      ListRowSelectImg[iRow] = ePerm.at(ListRowSelect[iRow]);
    }
    MyMatrix<T> M2 = SelectRow(EXT, ListRowSelectImg);
    return {M1adj * M2, M1det};
  }
};

template <typename T, typename Tfield, typename Tidx, typename F1, typename F2>
std::optional<MyMatrix<Tfield>>
FindMatrixTransformationTest_Generic(size_t nbRow, size_t nbCol, F1 f1, F2 f2,
                                     std::vector<Tidx> const &eList) {
  static_assert(is_ring_field<Tfield>::value,
                "Requires Tfield to be a field in DivideVector");
  auto f = [&](MyMatrix<Tfield> &M, size_t eRank, size_t iRow) -> void {
    const MyVector<T> &V = f1(iRow);
    for (size_t iCol = 0; iCol < nbCol; iCol++) {
      M(eRank, iCol) = UniversalScalarConversion<Tfield, T>(V(iCol));
    }
  };
  SelectionRowCol<Tfield> eSelect =
      TMat_SelectRowCol_Kernel<Tfield>(nbRow, nbCol, f);
  if (eSelect.TheRank != nbCol) {
#ifdef DEBUG_PERM_FCT
    std::cerr << "PERM: FindMatrixTransformationTest_Generic, exit false 1\n";
#endif
    return {};
  }
#ifdef DEBUG_PERM_FCT
  std::cerr << "PERM: ListRowSelect =";
  for (auto &eVal : eSelect.ListRowSelect)
    std::cerr << " " << eVal;
  std::cerr << "\n";
  std::cerr << "PERM: Img(ListRowSelect) =";
  for (auto &eVal : eSelect.ListRowSelect)
    std::cerr << " " << eList[eVal];
  std::cerr << "\n";
#endif
  MyMatrix<Tfield> M1_field(eSelect.TheRank, nbCol);
  for (size_t iRow = 0; iRow < eSelect.TheRank; iRow++) {
    size_t jRow = eSelect.ListRowSelect[iRow];
    const MyVector<T> &V = f1(jRow);
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      M1_field(iRow, iCol) = UniversalScalarConversion<Tfield, T>(V(iCol));
  }
  MyMatrix<Tfield> M1inv_field = Inverse(M1_field);
  MyMatrix<Tfield> M2_field(eSelect.TheRank, nbCol);
  for (size_t iRow = 0; iRow < eSelect.TheRank; iRow++) {
    size_t jRow = eList[eSelect.ListRowSelect[iRow]];
    const MyVector<T> &V = f2(jRow);
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      M2_field(iRow, iCol) = UniversalScalarConversion<Tfield, T>(V(iCol));
  }
  MyMatrix<Tfield> EqMat = M1inv_field * M2_field;
  // Now testing that we have EXT1 EqMat = EXT2
  MyVector<Tfield> V1_f(nbCol);
  for (size_t iRow = 0; iRow < nbRow; iRow++) {
    size_t iRowImg = eList[iRow];
    // The row is converted once, before f2 is called: f1 and f2 can share
    // their buffer, so the reference returned by f1 does not survive f2.
    const MyVector<T> &V1 = f1(iRow);
    for (size_t jRow = 0; jRow < nbCol; jRow++) {
      V1_f(jRow) = UniversalScalarConversion<Tfield, T>(V1(jRow));
    }
    const MyVector<T> &V2 = f2(iRowImg);
    for (size_t iCol = 0; iCol < nbCol; iCol++) {
      Tfield eSum = -UniversalScalarConversion<Tfield, T>(V2(iCol));
      for (size_t jRow = 0; jRow < nbCol; jRow++) {
        AddMul(eSum, EqMat(jRow, iCol), V1_f(jRow));
      }
      if (eSum != 0) {
#ifdef DEBUG_PERM_FCT
        std::cerr << "PERM: eSum=" << eSum << " iRow=" << iRow
                  << " iCol=" << iCol << "\n";
        std::cerr
            << "PERM: FindMatrixTransformationTest_Generic, exit false 2\n";
#endif
        return {};
      }
    }
  }
#ifdef DEBUG_PERM_FCT
  std::cerr << "PERM: FindMatrixTransformationTest_Generic, exit true\n";
#endif
  return EqMat;
}

template <typename T, typename Tidx>
std::optional<MyMatrix<T>>
FindMatrixTransformationTest(MyMatrix<T> const &EXT1, MyMatrix<T> const &EXT2,
                             std::vector<Tidx> const &eList) {
  size_t nbRow1 = EXT1.rows();
  size_t nbRow2 = EXT2.rows();
  if (nbRow1 != nbRow2)
    return {};
  int nbCol = EXT1.cols();
  MyVector<T> V1(nbCol);
  MyVector<T> V2(nbCol);
  auto f1 = [&](size_t iRow) -> const MyVector<T> & {
    for (int i = 0; i < nbCol; i++)
      V1(i) = EXT1(iRow, i);
    return V1;
  };
  auto f2 = [&](size_t iRow) -> const MyVector<T> & {
    for (int i = 0; i < nbCol; i++)
      V2(i) = EXT2(iRow, i);
    return V2;
  };
  return FindMatrixTransformationTest_Generic<T, T, Tidx>(nbRow1, nbCol, f1, f2,
                                                          eList);
}

template <typename T, typename Tfield, typename Tidx>
std::optional<MyMatrix<Tfield>>
FindMatrixTransformationTest_Subset(const MyMatrix<T> &EXT,
                                    const std::vector<Tidx> &Vsubset,
                                    const std::vector<Tidx> &Vin) {
#ifdef TIMINGS_PERM_FCT
  MicrosecondTime time;
#endif
  size_t nbCol = EXT.cols();
#ifdef DEBUG_PERM_FCT
  std::cerr << "PERM: Vsubset =";
  for (auto &eVal : Vsubset)
    std::cerr << " " << int(eVal);
  std::cerr << "\n";
  std::cerr << "PERM: Vin =";
  for (auto &eVal : Vin)
    std::cerr << " " << int(eVal);
  std::cerr << "\n";
#endif
  MyVector<T> V(nbCol);
  auto g1 = [&](size_t iRow) -> const MyVector<T> & {
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      V(iCol) = EXT(Vsubset[iRow], iCol);
    return V;
  };
  std::optional<MyMatrix<Tfield>> test1 =
      FindMatrixTransformationTest_Generic<T, Tfield, Tidx>(Vsubset.size(),
                                                            nbCol, g1, g1, Vin);
#ifdef TIMINGS_PERM_FCT
  std::cerr << "|PERM: FindMatrixTransformationTest_Subset|=" << time << "\n";
#endif
  return test1;
}

template <typename T, typename Tfield, typename Tidx>
bool IsSubsetFullRank(const MyMatrix<T> &EXT,
                      const std::vector<Tidx> &Vsubset) {
  size_t nbCol = EXT.cols();
  if (Vsubset.size() < nbCol)
    return false;
#ifdef TIMINGS_PERM_FCT
  MicrosecondTime time;
#endif
  auto f = [&](MyMatrix<Tfield> &M, size_t eRank, size_t iRow) -> void {
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      M(eRank, iCol) =
          UniversalScalarConversion<Tfield, T>(EXT(Vsubset[iRow], iCol));
  };
  SelectionRowCol<Tfield> TheSol =
      TMat_SelectRowCol_Kernel<Tfield>(Vsubset.size(), nbCol, f);
#ifdef TIMINGS_PERM_FCT
  std::cerr << "|PERM: IsSubsetFullRank|=" << time << "\n";
#endif
  return TheSol.TheRank == nbCol;
}

// The same with the container of the rows of EXT2 built by the caller, for
// the repeated tests against the same EXT2.
template <typename T, typename Tfield, typename Tidx>
std::optional<std::vector<Tidx>>
RepresentVertexPermutationTest_Cont(MyMatrix<T> const &EXT1,
                                    ContainerMatrix<T> &Cont,
                                    MyMatrix<Tfield> const &P) {
#ifdef TIMINGS_PERM_FCT
  MicrosecondTime time;
#endif
  size_t n_rows = EXT1.rows();
  size_t n_cols = EXT1.cols();
  MyVector<T> VectorContain(n_cols);
  //
  // We are testing if EXT1 P = perm(EXT2)
  std::vector<Tidx> V(n_rows);
  Face f(n_rows);
  // The row of EXT1 over the field, converted once per row rather than once
  // per entry of the product.
  MyVector<Tfield> Row_f(n_cols);
  for (size_t i_row = 0; i_row < n_rows; i_row++) {
    for (size_t j_row = 0; j_row < n_cols; j_row++) {
      Row_f(j_row) = UniversalScalarConversion<Tfield, T>(EXT1(i_row, j_row));
    }
    for (size_t i_col = 0; i_col < n_cols; i_col++) {
      Tfield eSum1(0);
      for (size_t j_row = 0; j_row < n_cols; j_row++) {
        AddMul(eSum1, Row_f(j_row), P(j_row, i_col));
      }
      std::optional<T> optA = UniversalScalarConversionCheck<T, Tfield>(eSum1);
      if (!optA) {
#ifdef TIMINGS_PERM_FCT
        std::cerr << "|PERM: RepresentVertexPermutationTest 1|=" << time
                  << "\n";
#endif
        // We fail because the image is not integral.
        return {};
      }
      VectorContain(i_col) = *optA;
    }
    std::optional<size_t> optB = Cont.GetIdx_v(VectorContain);
    if (!optB) {
#ifdef TIMINGS_PERM_FCT
      std::cerr << "|PERM: RepresentVertexPermutationTest 2|=" << time << "\n";
#endif
      // We fail because the image does not belong to EXT2
      return {};
    }
    size_t pos = *optB;
    V[i_row] = pos;
    f[pos] = 1;
  }
#ifdef SANITY_CHECK_PERM_FCT
  int n_error = 0;
  for (size_t i_row = 0; i_row < n_rows; i_row++)
    if (f[i_row] == 0)
      n_error++;
  if (n_error > 0) {
    std::cerr << "PERM: We found several errors. n_error=" << n_error << "\n";
    throw TerminalException{1};
  }
#endif
#ifdef TIMINGS_PERM_FCT
  std::cerr << "|PERM: RepresentVertexPermutationTest 3|=" << time << "\n";
#endif
  return V;
}

template <typename T, typename Tfield, typename Tidx>
std::optional<std::vector<Tidx>>
RepresentVertexPermutationTest(MyMatrix<T> const &EXT1, MyMatrix<T> const &EXT2,
                               MyMatrix<Tfield> const &P) {
#ifdef SANITY_CHECK_PERM_FCT
  size_t n_rows = EXT1.rows();
  size_t n_cols = EXT1.cols();
  size_t P_rows = P.rows();
  size_t P_cols = P.cols();
  if (P_rows != P_cols) {
    std::cerr << "PERM: P should be rectangular\n";
    throw TerminalException{1};
  }
  if (P_cols != n_cols) {
    std::cerr << "PERM: P size does not match EXT1 size\n";
    throw TerminalException{1};
  }
  size_t n_rows2 = EXT2.rows();
  size_t n_cols2 = EXT2.cols();
  if (n_rows != n_rows2 || n_cols != n_cols2) {
    std::cerr << "PERM: EXT1 and EXT2 do not have the same size\n";
    throw TerminalException{1};
  }
#endif
  ContainerMatrix<T> Cont(EXT2);
  return RepresentVertexPermutationTest_Cont<T, Tfield, Tidx>(EXT1, Cont, P);
}

template <typename Tidx> struct DataMapping {
  bool correct;
  Face block_status;
  std::vector<Tidx> eGen;
};

template <typename T, typename Tfield, typename Tidx>
DataMapping<Tidx> RepresentVertexPermutationTest_Blocks(
    const MyMatrix<T> &EXT, const MyMatrix<Tfield> &P,
    const std::vector<Tidx> &Vsubset, const std::vector<Tidx> &Vin,
    const std::vector<std::vector<Tidx>> &ListBlocks) {
  size_t n_rows = EXT.rows();
  size_t n_cols = EXT.cols();
  std::vector<Tidx> eGen(n_rows);
  bool correct = true;
  size_t n_block = ListBlocks.size();
  std::vector<Tidx> MapRev(n_rows);
  auto f_insert = [&](const std::vector<Tidx> &eSubset,
                      const std::vector<Tidx> &eMap) -> void {
    size_t len = eSubset.size();
    for (size_t i = 0; i < len; i++) {
      Tidx pos = eMap[i];
      Tidx i_m = eSubset[i];
      Tidx pos_m = eSubset[pos];
      eGen[i_m] = pos_m;
    }
  };
  f_insert(Vsubset, Vin);
  //
  Face block_status(n_block);
  for (size_t i_block = 0; i_block < n_block; i_block++) {
    size_t blk_size = ListBlocks[i_block].size();
    MyMatrix<T> EXTred(blk_size, n_cols);
    for (size_t i_row = 0; i_row < blk_size; i_row++) {
      size_t pos = ListBlocks[i_block][i_row];
      EXTred.row(i_row) = EXT.row(pos);
    }
    std::optional<std::vector<Tidx>> eEquiv =
        RepresentVertexPermutationTest<T, Tfield, Tidx>(EXTred, EXTred, P);
    if (!eEquiv) {
      correct = false;
    } else {
      f_insert(ListBlocks[i_block], *eEquiv);
    }
    block_status[i_block] = static_cast<bool>(eEquiv);
  }
  return {correct, std::move(block_status), std::move(eGen)};
}

template <typename T, typename Tidx>
std::vector<Tidx> GetSortingVector(MyMatrix<T> const &Mop) {
  size_t nbRow = Mop.rows();
  size_t nbCol = Mop.cols();
  std::vector<Tidx> ListIdx(nbRow);
  for (size_t iRow = 0; iRow < nbRow; iRow++)
    ListIdx[iRow] = iRow;
  std::sort(ListIdx.begin(), ListIdx.end(),
            [&](size_t iRow, size_t jRow) -> bool {
              for (size_t iCol = 0; iCol < nbCol; iCol++) {
                if (Mop(iRow, iCol) < Mop(jRow, iCol))
                  return true;
                if (Mop(iRow, iCol) > Mop(jRow, iCol))
                  return false;
              }
              return false;
            });
  return ListIdx;
}

template <typename T, typename Tfield, typename Tidx>
std::vector<Tidx>
ExtendPartialCanonicalization(const MyMatrix<T> &EXT,
                              const std::vector<Tidx> &Vsubset,
                              const std::vector<Tidx> &PartOrd) {
#ifdef TIMINGS_PERM_FCT
  MicrosecondTime time;
#endif
  size_t nbCol = EXT.cols();
  auto f = [&](MyMatrix<Tfield> &M, size_t eRank, size_t iRow) -> void {
    size_t pos = Vsubset[PartOrd[iRow]];
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      M(eRank, iCol) = UniversalScalarConversion<Tfield, T>(EXT(pos, iCol));
  };
  SelectionRowCol<Tfield> TheSol =
      TMat_SelectRowCol_Kernel<Tfield>(Vsubset.size(), nbCol, f);
  // Selecting the submatrix
  MyMatrix<Tfield> M(nbCol, nbCol);
  for (size_t iRow = 0; iRow < nbCol; iRow++) {
    size_t pos = Vsubset[PartOrd[TheSol.ListRowSelect[iRow]]];
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      M(iRow, iCol) = UniversalScalarConversion<Tfield, T>(EXT(pos, iCol));
  }
  MyMatrix<Tfield> Minv0 = Inverse(M);
  auto get_listidx = [&]() -> std::vector<Tidx> {
    if constexpr (is_implementation_of_Q<Tfield>::value) {
      MyMatrix<Tfield> Minv1 = RemoveFractionMatrix(Minv0);
      MyMatrix<T> Minv2 = UniversalMatrixConversion<T, Tfield>(Minv1);
      MyMatrix<T> Mop = EXT * Minv2;
      return GetSortingVector<T, Tidx>(Mop);
    } else {
      MyMatrix<Tfield> EXT_field = UniversalMatrixConversion<Tfield, T>(EXT);
      MyMatrix<Tfield> Mop = EXT_field * Minv0;
      return GetSortingVector<Tfield, Tidx>(Mop);
    }
  };
  std::vector<Tidx> ListIdx = get_listidx();
#ifdef TIMINGS_PERM_FCT
  std::cerr << "|PERM: ExtendPartialCanonicalization|=" << time << "\n";
#endif
  return ListIdx;
}

template <typename T, typename Tfield, typename Tidx>
bool CheckEquivalence(const MyMatrix<T> &EXT1, const MyMatrix<T> &EXT2,
                      const std::vector<Tidx> &ListIdx,
                      const MyMatrix<Tfield> &P,
                      [[maybe_unused]] std::ostream &os) {
  size_t n_rows = EXT1.rows();
  size_t n_cols = EXT1.cols();
  //
  // We are testing if EXT1 P = perm(EXT2)
  // The row of EXT1 over the field, converted once per row: the mixed
  // product T * Tfield would convert the entry again for every column.
  MyVector<Tfield> Row_f(n_cols);
  for (size_t i_row = 0; i_row < n_rows; i_row++) {
    size_t i_row_img = ListIdx[i_row];
    for (size_t j = 0; j < n_cols; j++) {
      Row_f(j) = UniversalScalarConversion<Tfield, T>(EXT1(i_row, j));
    }
    for (size_t i_col = 0; i_col < n_cols; i_col++) {
      Tfield eSum1(0);
      for (size_t j = 0; j < n_cols; j++) {
        AddMul(eSum1, Row_f(j), P(j, i_col));
      }
      std::optional<T> opt = UniversalScalarConversionCheck<T, Tfield>(eSum1);
      if (!opt) {
        // We fail because the image is not integral.
#ifdef DEBUG_PERM_FCT
        os << "PERM: CheckEquivalence, opt=fail at "
              "UniversalScalarConversionCheck i_row="
           << i_row << " i_col=" << i_col << "\n";
#endif
        return false;
      }
      T const &EXT1_img = *opt;
      T const &EXT2_map = EXT2(i_row_img, i_col);
      if (EXT1_img != EXT2_map) {
#ifdef DEBUG_PERM_FCT
        os << "PERM: CheckEquivalence, EXT1_img=" << EXT1_img
           << " EXT2_map=" << EXT2_map << " i_row=" << i_row
           << " i_col=" << i_col << "\n";
#endif
        return false;
      }
    }
  }
  return true;
}

template <typename T, typename Tfield, typename Tidx>
MyMatrix<Tfield> GetBasisFromOrdering(const MyMatrix<T> &EXT,
                                      const std::vector<Tidx> &Vsubset) {
  size_t nbCol = EXT.cols();
#ifdef SANITY_CHECK_PERM_FCT
  size_t rnk = RankMat(EXT);
  if (rnk != nbCol) {
    std::cerr << "PERM: GetBasisFromOrdering error, We have rnk=" << rnk << " nbCol=" << nbCol << " nbRow=" << EXT.rows() << "\n";
    std::cerr << "PERM: The matrix should be of full rank\n";
    throw TerminalException{1};
  }
#endif
  auto f = [&](MyMatrix<Tfield> &M, size_t eRank, size_t iRow) -> void {
    size_t pos = Vsubset[iRow];
    for (size_t iCol = 0; iCol < nbCol; iCol++) {
      M(eRank, iCol) = UniversalScalarConversion<Tfield, T>(EXT(pos, iCol));
    }
  };
  SelectionRowCol<Tfield> TheSol =
      TMat_SelectRowCol_Kernel<Tfield>(Vsubset.size(), nbCol, f);
  // Selecting the submatrix
  MyMatrix<Tfield> M(nbCol, nbCol);
  for (size_t iRow = 0; iRow < nbCol; iRow++) {
    size_t pos = Vsubset[TheSol.ListRowSelect[iRow]];
    for (size_t iCol = 0; iCol < nbCol; iCol++) {
      M(iRow, iCol) = UniversalScalarConversion<Tfield, T>(EXT(pos, iCol));
    }
  }
  return M;
}

template <typename T, typename Telt>
Telt GetPermutationOnVectors(MyMatrix<T> const &EXT1, MyMatrix<T> const &EXT2) {
  using Tidx = typename Telt::Tidx;
  size_t nbVect = EXT1.rows();
  std::vector<MyVector<T>> EXTrow1(nbVect), EXTrow2(nbVect);
  for (size_t iVect = 0; iVect < nbVect; iVect++) {
    EXTrow1[iVect] = GetMatrixRow(EXT1, iVect);
    EXTrow2[iVect] = GetMatrixRow(EXT2, iVect);
  }
  Telt ePerm1 = Telt(SortingPerm<MyVector<T>, Tidx>(EXTrow1));
  Telt ePerm2 = Telt(SortingPerm<MyVector<T>, Tidx>(EXTrow2));
  Telt ePermRet = (~ePerm1) * ePerm2;
#ifdef SANITY_CHECK_PERM_FCT
  for (size_t iVect = 0; iVect < nbVect; iVect++) {
    size_t jVect = ePermRet.at(iVect);
    if (EXTrow2[jVect] != EXTrow1[iVect]) {
      std::cerr << "PERM: iVect=" << iVect << " jVect=" << jVect << "\n";
      std::cerr << "PERM: Id:";
      for (size_t k = 0; k < nbVect; k++)
        std::cerr << " " << k;
      std::cerr << "\n";
      std::cerr << "PERM: p:";
      for (size_t k = 0; k < nbVect; k++)
        std::cerr << " " << ePermRet.at(k);
      std::cerr << "\n";

      std::cerr << "PERM: perm1:";
      for (size_t k = 0; k < nbVect; k++)
        std::cerr << " " << ePerm1.at(k);
      std::cerr << "\n";
      std::cerr << "PERM: perm2:";
      for (size_t k = 0; k < nbVect; k++)
        std::cerr << " " << ePerm2.at(k);
      std::cerr << "\n";

      std::cerr << "PERM: EXTrow1[iVect]=";
      WriteVectorNoDim(std::cerr, EXTrow1[iVect]);
      std::cerr << "PERM: EXTrow2[jVect]=";
      WriteVectorNoDim(std::cerr, EXTrow2[jVect]);
      std::cerr << "PERM: EXTrow1=\n";
      WriteMatrix(std::cerr, EXT1);
      std::cerr << "PERM: EXTrow2=\n";
      WriteMatrix(std::cerr, EXT2);
      std::cerr << "PERM: Error in GetPermutationOnVectors\n";
      throw TerminalException{1};
    }
  }
#endif
  return ePermRet;
}

template <typename Tgr>
bool CheckListGenerators(std::vector<std::vector<unsigned int>> const &ListGen,
                         Tgr const &eGR) {
  size_t nbVert = eGR.GetNbVert();
  for (auto &eGen : ListGen) {
    for (size_t iVert = 0; iVert < nbVert; iVert++) {
      int eColor = eGR.GetColor(iVert);
      int iVert_img = eGen[iVert];
      int fColor = eGR.GetColor(iVert_img);
      if (eColor != fColor) {
        return false;
      }
      //
      for (auto &jVert : eGR.Adjacency(iVert)) {
        int jVert_img = eGen[jVert];
        bool test = eGR.IsAdjacent(iVert_img, jVert_img);
        if (!test)
          return false;
      }
    }
  }
  return true;
}

/*
  Solver for the matrices realizing permutations of one fixed family.

  FindTransformationGeneral pays, on every call, a row selection over the
  whole family and the inversion of the selected submatrix. Both depend
  only on EXT1, so a loop calling it once per generator of a group redoes
  them identically each time; with the vector families of thousands of
  rows used by the lattice code that preparation dominates the actual
  n x n solve by orders of magnitude. This structure computes it once,
  and each solve is then the extraction of the n image rows and one
  n x n product.

  The realizing matrix of a permutation is unique once the family has
  full rank (it is pinned on the selected basis), so the answers do not
  depend on the selected rows and agree with FindTransformationGeneral.

  The row selection is incremental and stops as soon as the rank is
  full, which the full elimination of TMat_SelectRowCol does not: on a
  family sorted by norm the independent rows are among the first ones
  and the remaining thousands of rows need not be looked at. It is done
  over the overlying field even for a ring: row independence is a
  question over the fraction field.

  Three entry points, differing in what they verify:
  * solve_general: the exact semantics of FindTransformationGeneral,
    with the full check that the permutation is realized on every row.
    For callers that genuinely test realizability.
  * solve_notcheck: no realizability check. The empty optional means
    only that the matrix is not representable over the ring T. For the
    permutations that realize by construction: an automorphism of a
    weight matrix containing the scalar products with an invertible
    matrix is realized, a permutation preserving the scalar products
    with a full rank family being realized by exactly one linear map.
  * solve_field: as solve_notcheck but over the overlying field, for
    the callers that continue with the subspace machinery when a ring
    representation does not exist.

  EXT1 is held by reference. The solver is meant to be a loop-local
  object: it must not outlive the family it was built on.
 */
template <typename T> struct FindTransformationSolver {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<T> const &EXT1;
  std::vector<int> ListRowSelect;
  // The inverse of the selected submatrix, over the field: over a ring
  // it need not be representable even when every transformation is.
  MyMatrix<Tfield> eMat1inv;
  /*
    Over the rationals, the same inverse as K / m with K over the ring
    (FractionMatrixRing: K = m eMat1inv): a solve is then a product of
    integral matrices and n^2 divisions, rather than n^3 operations over
    the field, each normalizing its fraction. On the Weyl chamber families
    of the genus II_{14}(2^2), the solves over the field were a quarter of
    the automorphism groups.
   */
  using Tring = typename underlying_ring<Tfield>::ring_type;
  std::optional<FractionMatrixRing<Tfield>> eMat1inv_ring;
  bool full_rank;
  /*
    The rows selected modulo a prime, for an integral family over a rational
    type: rows independent modulo p are independent over Q, so a full rank
    selection modulo p is a valid one, and it costs machine arithmetic
    instead of an elimination over the field. A prefix of the family is
    tried first, the independent rows being usually among the first ones,
    then the whole family. Nothing when the family is not integral or does
    not reach full rank modulo p (which happens for a prime dividing a
    minor, or for a family of smaller rank): the exact selection decides.
   */
  std::optional<std::vector<int>> select_rows_mod_p() const {
    if constexpr (is_implementation_of_Q<T>::value) {
      using Tring = typename underlying_ring<T>::ring_type;
      int nbRow = EXT1.rows();
      int nbCol = EXT1.cols();
      Tring prime(2147483647);
      int prefix = std::min(nbRow, 4 * nbCol);
      for (int len : {prefix, nbRow}) {
        MyMatrix<T> Sub = EXT1.topRows(len);
        if (!IsIntegralMatrix(Sub)) {
          return {};
        }
        MyMatrix<Tring> Sub_mod = ModuloReductionMatrix<Tring, Tring>(
            UniversalMatrixConversion<Tring, T>(Sub), prime);
        SelectionRowColData data = SelectRowColDataMatMod(Sub_mod, prime);
        if (data.TheRank == static_cast<size_t>(nbCol)) {
          return data.ListRowSelect;
        }
        if (len == nbRow) {
          break;
        }
      }
    }
    return {};
  }
  FindTransformationSolver(MyMatrix<T> const &EXT1) : EXT1(EXT1) {
    int nbRow = EXT1.rows();
    int nbCol = EXT1.cols();
    std::optional<std::vector<int>> opt_select = select_rows_mod_p();
    if (opt_select) {
      ListRowSelect = std::move(*opt_select);
    }
    RankTool<Tfield> tool(nbCol);
    MyVector<Tfield> V(nbCol);
    for (int iRow = 0; iRow < nbRow && !opt_select && tool.get_rank() < nbCol;
         iRow++) {
      for (int iCol = 0; iCol < nbCol; iCol++) {
        V(iCol) = UniversalScalarConversion<Tfield, T>(EXT1(iRow, iCol));
      }
      int rank_prev = tool.get_rank();
      tool.insert_if_indep(V);
      if (tool.get_rank() != rank_prev) {
        ListRowSelect.push_back(iRow);
      }
    }
    full_rank = ListRowSelect.size() == static_cast<size_t>(nbCol);
    if (full_rank) {
      MyMatrix<Tfield> eMat1(nbCol, nbCol);
      for (int iRow = 0; iRow < nbCol; iRow++) {
        int iRow1 = ListRowSelect[iRow];
        for (int iCol = 0; iCol < nbCol; iCol++) {
          eMat1(iRow, iCol) =
              UniversalScalarConversion<Tfield, T>(EXT1(iRow1, iCol));
        }
      }
      eMat1inv = Inverse(eMat1);
      if constexpr (is_implementation_of_Q<Tfield>::value) {
        eMat1inv_ring = RemoveFractionMatrixPlusCoeffRing(eMat1inv);
      }
    }
  }
  // The solve itself, with no verification of any kind: used by the
  // checked and the trusted entry points alike, so it must not throw on
  // a permutation that is not realized.
  template <typename F>
  std::optional<MyMatrix<Tfield>> solve_field_raw_f(MyMatrix<T> const &EXT2,
                                                    F f) const {
    if (!full_rank) {
      return {};
    }
    int nbCol = EXT1.cols();
    if constexpr (is_implementation_of_Q<Tfield>::value) {
      // the images of the selected rows over the ring, when they are integral
      MyMatrix<Tring> eMat2_ring(nbCol, nbCol);
      bool integral = true;
      for (int iRow = 0; iRow < nbCol && integral; iRow++) {
        int iRow2 = f(ListRowSelect[iRow]);
        for (int iCol = 0; iCol < nbCol && integral; iCol++) {
          Tfield val = UniversalScalarConversion<Tfield, T>(EXT2(iRow2, iCol));
          if (IsInteger(val)) {
            eMat2_ring(iRow, iCol) = GetNumerator_z(val);
          } else {
            integral = false;
          }
        }
      }
      if (integral) {
        MyMatrix<Tring> prod = eMat1inv_ring->TheMat * eMat2_ring;
        MyMatrix<Tfield> res(nbCol, nbCol);
        for (int i = 0; i < nbCol; i++) {
          for (int j = 0; j < nbCol; j++) {
            res(i, j) = UniversalScalarConversion<Tfield, Tring>(prod(i, j)) /
                        eMat1inv_ring->TheMult;
          }
        }
        return res;
      }
    }
    MyMatrix<Tfield> eMat2(nbCol, nbCol);
    for (int iRow = 0; iRow < nbCol; iRow++) {
      int iRow2 = f(ListRowSelect[iRow]);
      for (int iCol = 0; iCol < nbCol; iCol++) {
        eMat2(iRow, iCol) =
            UniversalScalarConversion<Tfield, T>(EXT2(iRow2, iCol));
      }
    }
    return eMat1inv * eMat2;
  }
  // Whether RetMat maps every row iRow of EXT1 to the row f(iRow) of
  // EXT2. This is what FindTransformationGeneral tests on every call;
  // the trusted entries run it only under SANITY_CHECK since their
  // permutations realize by construction.
  template <typename F>
  bool is_realizing_f(MyMatrix<T> const &EXT2, F f,
                      MyMatrix<T> const &RetMat) const {
    MyMatrix<T> CheckMat = EXT1 * RetMat;
    int nbRow = EXT1.rows();
    int nbCol = EXT1.cols();
    for (int iRow1 = 0; iRow1 < nbRow; iRow1++) {
      int iRow2 = f(iRow1);
      for (int iCol = 0; iCol < nbCol; iCol++) {
        if (CheckMat(iRow1, iCol) != EXT2(iRow2, iCol)) {
          return false;
        }
      }
    }
    return true;
  }
#ifdef SANITY_CHECK_PERM_FCT
  template <typename F>
  void check_realizing_field_f(MyMatrix<T> const &EXT2, F f,
                               MyMatrix<Tfield> const &RetMat) const {
    MyMatrix<Tfield> EXT1_f = UniversalMatrixConversion<Tfield, T>(EXT1);
    MyMatrix<Tfield> EXT2_f = UniversalMatrixConversion<Tfield, T>(EXT2);
    MyMatrix<Tfield> CheckMat = EXT1_f * RetMat;
    int nbRow = EXT1.rows();
    int nbCol = EXT1.cols();
    for (int iRow1 = 0; iRow1 < nbRow; iRow1++) {
      int iRow2 = f(iRow1);
      for (int iCol = 0; iCol < nbCol; iCol++) {
        if (CheckMat(iRow1, iCol) != EXT2_f(iRow2, iCol)) {
          std::cerr << "PERM: FindTransformationSolver was trusted with a "
                       "permutation that is not realized on the family\n";
          throw TerminalException{1};
        }
      }
    }
  }
#endif
  template <typename F>
  std::optional<MyMatrix<Tfield>> solve_field_f(MyMatrix<T> const &EXT2,
                                                F f) const {
    std::optional<MyMatrix<Tfield>> opt = solve_field_raw_f(EXT2, f);
#ifdef SANITY_CHECK_PERM_FCT
    if (opt) {
      check_realizing_field_f(EXT2, f, *opt);
    }
#endif
    return opt;
  }
  template <typename F>
  std::optional<MyMatrix<T>> solve_notcheck_f(MyMatrix<T> const &EXT2,
                                              F f) const {
    std::optional<MyMatrix<Tfield>> opt_f = solve_field_f(EXT2, f);
    if (!opt_f) {
      return {};
    }
    if constexpr (std::is_same_v<T, Tfield>) {
      return *opt_f;
    } else {
      return UniversalMatrixConversionCheck<T, Tfield>(*opt_f);
    }
  }
  template <typename F>
  std::optional<MyMatrix<T>> solve_general_f(MyMatrix<T> const &EXT2,
                                             F f) const {
    std::optional<MyMatrix<Tfield>> opt_f = solve_field_raw_f(EXT2, f);
    if (!opt_f) {
      return {};
    }
    std::optional<MyMatrix<T>> opt = [&]() -> std::optional<MyMatrix<T>> {
      if constexpr (std::is_same_v<T, Tfield>) {
        return *opt_f;
      } else {
        return UniversalMatrixConversionCheck<T, Tfield>(*opt_f);
      }
    }();
    if (!opt) {
      return {};
    }
    if (!is_realizing_f(EXT2, f, *opt)) {
      return {};
    }
    return opt;
  }
  template <typename Telt>
  std::optional<MyMatrix<Tfield>> solve_field(MyMatrix<T> const &EXT2,
                                              Telt const &ePerm) const {
    auto f = [&](int iRow) -> int { return ePerm.at(iRow); };
    return solve_field_f(EXT2, f);
  }
  template <typename Telt>
  std::optional<MyMatrix<T>> solve_notcheck(MyMatrix<T> const &EXT2,
                                            Telt const &ePerm) const {
    auto f = [&](int iRow) -> int { return ePerm.at(iRow); };
    return solve_notcheck_f(EXT2, f);
  }
  template <typename Tidx>
  std::optional<MyMatrix<T>> solve_notcheck_vect(MyMatrix<T> const &EXT2,
                                                 std::vector<Tidx> const &v) const {
    auto f = [&](int iRow) -> int { return v[iRow]; };
    return solve_notcheck_f(EXT2, f);
  }
  template <typename Telt>
  std::optional<MyMatrix<T>> solve_general(MyMatrix<T> const &EXT2,
                                           Telt const &ePerm) const {
    auto f = [&](int iRow) -> int { return ePerm.at(iRow); };
    return solve_general_f(EXT2, f);
  }
  template <typename Telt>
  MyMatrix<T> find_transformation(MyMatrix<T> const &EXT2,
                                  Telt const &ePerm) const {
    std::optional<MyMatrix<T>> opt = solve_notcheck(EXT2, ePerm);
    return unfold_opt(opt, "the transformation should be representable");
  }
};

template <typename T, typename F>
std::optional<MyMatrix<T>> FindTransformationGeneral_f(MyMatrix<T> const &EXT1,
                                                       MyMatrix<T> const &EXT2,
                                                       F f) {
  if (EXT1.cols() != EXT2.cols())
    return {};
  if (EXT1.rows() != EXT2.rows())
    return {};
  FindTransformationSolver<T> solver(EXT1);
  return solver.solve_general_f(EXT2, f);
}

template <typename T, typename Telt>
std::optional<MyMatrix<T>> FindTransformationGeneral(MyMatrix<T> const &EXT1,
                                                     MyMatrix<T> const &EXT2,
                                                     Telt const &ePerm) {
  auto f = [&](int iRow1) -> int { return ePerm.at(iRow1); };
  return FindTransformationGeneral_f(EXT1, EXT2, f);
}

template <typename T, typename F>
MyMatrix<T> FindTransformation_f(MyMatrix<T> const &EXT1,
                                 MyMatrix<T> const &EXT2, F f) {
  std::optional<MyMatrix<T>> opt = FindTransformationGeneral_f(EXT1, EXT2, f);
  MyMatrix<T> eMatr = unfold_opt(opt, "FindTransformation_f fails");
  return eMatr;
}

template <typename T>
MyMatrix<T> FindTransformationId(MyMatrix<T> const &EXT1,
                                 MyMatrix<T> const &EXT2) {
  auto f = [&](int pos) -> int { return pos; };
  return FindTransformation_f(EXT1, EXT2, f);
}

template <typename T, typename Telt>
MyMatrix<T> FindTransformation_Kernel(MyMatrix<T> const &EXT1, MyMatrix<T> const &EXT2,
                               Telt const &ePerm) {
  static_assert(is_ring_field<T>::value,
                "FindTransformation requires the ring to be a field");
#ifdef SANITY_CHECK_PERM_FCT
  size_t sizPerm = ePerm.size();
  size_t sizEXT = EXT1.rows();
  if (sizPerm < sizEXT) {
    std::cerr << "PERM: sizPerm=" << sizPerm << " sizEXT=" << sizEXT << "\n";
    std::cerr << "PERM: ePerm should be of the same size as EXT1\n";
    throw TerminalException{1};
  }
#endif
  std::optional<MyMatrix<T>> opt = FindTransformationGeneral(EXT1, EXT2, ePerm);
  MyMatrix<T> eMatr = unfold_opt(opt, "PERM: FindTransformation_Kernel fails");
  return eMatr;
}


//
// If the finding of transformation over the field fails, then panic.
// If the conversion to integer fails, then panic.
//
template <typename T, typename Telt>
  requires(is_ring_field<T>::value)
inline MyMatrix<T> FindTransformation(MyMatrix<T> const &EXT1,
                                      MyMatrix<T> const &EXT2,
                                      Telt const &ePerm) {
  return FindTransformation_Kernel<T,Telt>(EXT1, EXT2, ePerm);
}

template <typename T, typename Telt>
  requires(!is_ring_field<T>::value)
inline MyMatrix<T> FindTransformation(MyMatrix<T> const &EXT1,
                                      MyMatrix<T> const &EXT2,
                                      Telt const &ePerm) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> EXT1_field = UniversalMatrixConversion<Tfield, T>(EXT1);
  MyMatrix<Tfield> EXT2_field = UniversalMatrixConversion<Tfield, T>(EXT2);
  MyMatrix<Tfield> M_field = FindTransformation(EXT1_field, EXT2_field, ePerm);
  std::optional<MyMatrix<T>> opt = UniversalMatrixConversionCheck<T, Tfield>(M_field);
  MyMatrix<T> eMatr = unfold_opt(opt, "PERM: UniversalMatrixConversionCheck fails");
  return eMatr;
}

//
// If the finding of transformation over the field fails, then panic.
// Returns None if the conversion to integer fails.
//
template <typename T, typename Telt>
  requires(is_ring_field<T>::value)
inline std::optional<MyMatrix<T>>
FindTransformationRing(MyMatrix<T> const &EXT1, MyMatrix<T> const &EXT2,
                       Telt const &ePerm) {
  MyMatrix<T> M = FindTransformation(EXT1, EXT2, ePerm);
  return M;
}

template <typename T, typename Telt>
  requires(!is_ring_field<T>::value)
inline std::optional<MyMatrix<T>>
FindTransformationRing(MyMatrix<T> const &EXT1, MyMatrix<T> const &EXT2,
                       Telt const &ePerm) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> EXT1_field = UniversalMatrixConversion<Tfield, T>(EXT1);
  MyMatrix<Tfield> EXT2_field = UniversalMatrixConversion<Tfield, T>(EXT2);
  MyMatrix<Tfield> M_field = FindTransformation(EXT1_field, EXT2_field, ePerm);
  return UniversalMatrixConversionCheck<T, Tfield>(M_field);
}

template <typename T, typename Tidx>
MyMatrix<T> FindTransformation_vect(MyMatrix<T> const &EXT1,
                                    MyMatrix<T> const &EXT2,
                                    std::vector<Tidx> const &v) {
  auto f = [&](int iRow1) -> int { return v[iRow1]; };
  return FindTransformation_f(EXT1, EXT2, f);
}

/*
  Whether every generator of the group is realized by a linear
  transformation of the polytope. That is a geometric question, so it is
  decided over the overlying field even when the vertices are stored over
  a ring: a projection (as when a column is dropped) makes the realizing
  matrix rational even for a transformation that is integral on the
  unprojected coordinates.
 */
template <typename T, typename Tgroup>
bool IsSymmetryGroupOfPolytope(MyMatrix<T> const &EXT, Tgroup const &GRP) {
  using Telt = typename Tgroup::Telt;
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> EXT_f = UniversalMatrixConversion<Tfield, T>(EXT);
  MyMatrix<Tfield> EXTred = ColumnReduction(EXT_f);
  std::vector<Telt> ListGen = GRP.GeneratorsOfGroup();
  // The realizability of each generator is the question here, so the
  // checked solve; the solver still pays the row selection only once.
  FindTransformationSolver<Tfield> solver(EXTred);
  for (auto const &eGen : ListGen) {
    std::optional<MyMatrix<Tfield>> opt = solver.solve_general(EXTred, eGen);
    if (!opt)
      return false;
  }
  return true;
}

// clang-format off
#endif  // SRC_GROUP_PERM_FCT_H_
// clang-format on
