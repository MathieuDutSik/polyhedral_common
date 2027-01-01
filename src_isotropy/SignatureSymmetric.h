// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_LATT_SIGN_SIGNATURE_H_
#define SRC_LATT_SIGN_SIGNATURE_H_

// clang-format off
#include "MAT_Matrix.h"
#include "COMB_Vectors.h"
// clang-format on

#ifdef DEBUG
#define DEBUG_SIGNATURE_SYMMETRIC
#endif

#ifdef DISABLE_DEBUG_SIGNATURE_SYMMETRIC
#undef DEBUG_SIGNATURE_SYMMETRIC
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_SIGNATURE_SYMMETRIC
#endif

template <typename T>
MyVector<T> FindNonIsotropeVector(MyMatrix<T> const &SymMat) {
  int n = SymMat.rows();
  MyVector<T> eVect = ZeroVector<T>(n);
  for (int i = 0; i < n; i++)
    if (SymMat(i, i) != 0) {
      eVect(i) = 1;
      return eVect;
    }
  for (int i = 0; i < n - 1; i++)
    for (int j = i + 1; j < n; j++)
      if (SymMat(i, j) != 0) {
        eVect(i) = 1;
        eVect(j) = 1;
        return eVect;
      }
  std::cerr << "SymMat=\n";
  WriteMatrix(std::cerr, SymMat);
  std::cerr << "Clear error in FindNonIsotropeVector\n";
  throw TerminalException{1};
}

template <typename T> struct DiagSymMat {
  MyMatrix<T> Transform;
  MyMatrix<T> RedMat;
  int nbZero;
  int nbPlus;
  int nbMinus;
};

struct DiagSymMatSymbolic {
  int nbZero;
  int nbPlus;
  int nbMinus;
};



template <typename T>
DiagSymMat<T>
DiagonalizeNonDegenerateSymmetricMatrix(MyMatrix<T> const &SymMat,
                                        [[maybe_unused]] std::ostream &os) {
  static_assert(is_ring_field<T>::value, "Requires T to be a field");
  int n = SymMat.rows();
#ifdef DEBUG_SIGNATURE_SYMMETRIC
  os << "SIGN: Beginning of DiagonalizeNonDegenerateSymmetricMatrix\n";
  WriteMatrix(os, SymMat);
#endif
#ifdef SANITY_CHECK_SIGNATURE_SYMMETRIC
  int rnk = RankMat(SymMat);
  if (rnk != n) {
    std::cerr << "SIGN: Error in DiagonalizeNonDegenerateSymmetricMatrix\n";
    std::cerr << "SIGN: rnk=" << rnk << " n=" << n << "\n";
    throw TerminalException{1};
  }
#endif
  if (n == 0) {
    return {{}, {}, 0, 0, 0};
  }
  std::vector<MyVector<T>> ListVect;
  for (int i = 0; i < n; i++) {
    MyMatrix<T> BasisOrthogonal;
    if (i == 0) {
      BasisOrthogonal = IdentityMat<T>(n);
    } else {
#ifdef DEBUG_SIGNATURE_SYMMETRIC
      os << "SIGN: |ListVect|=" << ListVect.size() << "\n";
#endif
      MyMatrix<T> TheBasis = MatrixFromVectorFamily(ListVect);
      MyMatrix<T> eProd = SymMat * TheBasis.transpose();
      BasisOrthogonal = NullspaceMat(eProd);
    }
    MyMatrix<T> RedInBasis =
        BasisOrthogonal * SymMat * BasisOrthogonal.transpose();
    MyVector<T> V = FindNonIsotropeVector(RedInBasis);
    MyVector<T> Vins = (BasisOrthogonal.transpose()) * V;
    ListVect.push_back(Vins);
  }
  MyMatrix<T> TheBasis = MatrixFromVectorFamily(ListVect);
  MyMatrix<T> RedMat = TheBasis * SymMat * TheBasis.transpose();
#ifdef DEBUG_SIGNATURE_SYMMETRIC
  os << "SIGN: RedMat=\n";
  WriteMatrix(os, RedMat);
#endif
  int nbPlus = 0;
  int nbMinus = 0;
  int nbZero = 0;
  for (int i = 0; i < n; i++) {
    if (RedMat(i, i) > 0)
      nbPlus++;
    if (RedMat(i, i) < 0)
      nbMinus++;
  }
#ifdef DEBUG_SIGNATURE_SYMMETRIC
  os << "SIGN: nbPlus=" << nbPlus << " nbMinus=" << nbMinus << "\n";
#endif
  return {TheBasis, RedMat, nbZero, nbPlus, nbMinus};
}

template <typename T> struct NSPreduction {
  MyMatrix<T> RedMat;
  MyMatrix<T> Transform;
  MyMatrix<T> NonDegenerate;
};

template <typename T>
MyMatrix<T> SymmetricExtractSubMatrix(MyMatrix<T> const &M,
                                      std::vector<int> const &S) {
  int siz = S.size();
  MyMatrix<T> Mret(siz, siz);
  for (int i = 0; i < siz; i++)
    for (int j = 0; j < siz; j++) {
      int i2 = S[i];
      int j2 = S[j];
      Mret(i, j) = M(i2, j2);
    }
  return Mret;
}

template <typename T>
NSPreduction<T> NullspaceReduction(MyMatrix<T> const &SymMat) {
  int n = SymMat.rows();
  MyMatrix<T> PreTransfMat = NullspaceMat(SymMat);
  int DimKern = PreTransfMat.rows();
  MyMatrix<T> TransfMat = ZeroMatrix<T>(n, n);
  for (int iRow = 0; iRow < DimKern; iRow++)
    for (int i = 0; i < n; i++)
      TransfMat(iRow, i) = PreTransfMat(iRow, i);
  std::vector<int> eSet = ColumnReductionSet(PreTransfMat);
  std::vector<int> totSet(n);
  for (int i = 0; i < n; i++)
    totSet[i] = i;
  std::vector<int> diffSet = DifferenceVect(totSet, eSet);
  int idx = DimKern;
  for (auto &eCol : diffSet) {
    TransfMat(idx, eCol) = 1;
    idx++;
  }
  MyMatrix<T> SymMat2 = TransfMat * SymMat * TransfMat.transpose();
  std::vector<int> gSet;
  for (int i = DimKern; i < n; i++)
    gSet.push_back(i);
  MyMatrix<T> MatExt = SymmetricExtractSubMatrix(SymMat2, gSet);
  return {SymMat2, TransfMat, MatExt};
}

template <typename T>
DiagSymMat<T> DiagonalizeSymmetricMatrix(MyMatrix<T> const &SymMat,
                                         std::ostream &os) {
  static_assert(is_ring_field<T>::value, "Requires T to be a field");
  int n1 = SymMat.rows();
  NSPreduction<T> NSP1 = NullspaceReduction(SymMat);
  MyMatrix<T> RMat1 = NSP1.Transform;
  MyMatrix<T> SymMat2 = NSP1.NonDegenerate;
  DiagSymMat<T> NSP2 = DiagonalizeNonDegenerateSymmetricMatrix(SymMat2, os);
  int n2 = SymMat2.rows();
  MyMatrix<T> RMat2 = ZeroMatrix<T>(n1, n1);
  for (int i = 0; i < n2; i++)
    for (int j = 0; j < n2; j++)
      RMat2(i + n1 - n2, j + n1 - n2) = NSP2.Transform(i, j);
  for (int i = 0; i < n1 - n2; i++)
    RMat2(i, i) = 1;
  MyMatrix<T> RMat = RMat2 * RMat1;
  MyMatrix<T> RedMat = RMat * SymMat * RMat.transpose();
  int nbPlus = 0;
  int nbMinus = 0;
  int nbZero = 0;
  for (int i = 0; i < n1; i++) {
    if (RedMat(i, i) > 0) {
      nbPlus++;
    }
    if (RedMat(i, i) < 0) {
      nbMinus++;
    }
    if (RedMat(i, i) == 0) {
      nbZero++;
    }
  }
  return {RMat, RedMat, nbZero, nbPlus, nbMinus};
}

template <typename T>
DiagSymMatSymbolic DiagonalizeSymmetricMatrixSymbolicKernel(MyMatrix<T> const &SymMat,
                                                            std::ostream &os) {
  static_assert(is_ring_field<T>::value, "Requires T to be a field");
  int n1 = SymMat.rows();
  NSPreduction<T> NSP1 = NullspaceReduction(SymMat);
  MyMatrix<T> SymMat2 = NSP1.NonDegenerate;
  DiagSymMat<T> Diag = DiagonalizeNonDegenerateSymmetricMatrix(SymMat2, os);
  int n2 = SymMat2.rows();
  int nbZero = n1 - n2;
  int nbPlus = 0;
  int nbMinus = 0;
  for (int i = 0; i < n2; i++) {
    if (Diag.RedMat(i, i) > 0) {
      nbPlus++;
    }
    if (Diag.RedMat(i, i) < 0) {
      nbMinus++;
    }
  }
  return {nbZero, nbPlus, nbMinus};
}

template <typename T>
  requires(is_ring_field<T>::value)
inline DiagSymMatSymbolic DiagonalizeSymmetricMatrixSymbolic(
    MyMatrix<T> const &SymMat, std::ostream &os) {
  return DiagonalizeSymmetricMatrixSymbolicKernel(SymMat, os);
}

template <typename T>
  requires(!is_ring_field<T>::value)
inline DiagSymMatSymbolic DiagonalizeSymmetricMatrixSymbolic(
    MyMatrix<T> const &SymMat, std::ostream &os) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> SymMat_f = UniversalMatrixConversion<Tfield, T>(SymMat);
  return DiagonalizeSymmetricMatrixSymbolicKernel(SymMat_f, os);
}

template <typename T> bool IsPositiveDefinite_V1(MyMatrix<T> const &eMat) {
  int n = eMat.rows();
  for (int siz = 1; siz <= n; siz++) {
    MyMatrix<T> eMatRed(siz, siz);
    for (int i = 0; i < siz; i++)
      for (int j = 0; j < siz; j++)
        eMatRed(i, j) = eMat(i, j);
    T eDet = DeterminantMat(eMatRed);
    if (eDet <= 0)
      return false;
  }
  return true;
}

template <typename T>
bool IsPositiveDefinite_V2(MyMatrix<T> const &SymMat, std::ostream &os) {
  NSPreduction<T> NSP1 = NullspaceReduction(SymMat);
  MyMatrix<T> const &SymMat2 = NSP1.NonDegenerate;
  if (SymMat2.rows() < SymMat.rows()) {
    return false;
  }
  DiagSymMat<T> NSP2 = DiagonalizeNonDegenerateSymmetricMatrix(SymMat2, os);
  if (NSP2.nbMinus > 0) {
    return false;
  }
  return true;
}

/*
  The test by the symmetric Gaussian elimination, in O(n^3) operations,
  against O(n^4) for the diagonalization of V2. The pivots are the
  successive Schur complements: the matrix is positive semidefinite if and
  only if every pivot is non-negative and the row of every zero pivot is
  zero (a zero diagonal entry with a non-zero entry b in its row gives a
  2 x 2 principal minor -b^2 < 0). It is positive definite if and only if
  every pivot is positive.
 */
template <typename T>
bool IsPositiveSemiDefiniteGaussElimination(MyMatrix<T> const &SymMat,
                                            bool const &definite) {
  static_assert(is_ring_field<T>::value, "Requires T to be a field");
  int n = SymMat.rows();
  MyMatrix<T> M = SymMat;
  for (int k = 0; k < n; k++) {
    T const &pivot = M(k, k);
    if (pivot < 0 || (definite && pivot == 0))
      return false;
    if (pivot == 0) {
      for (int j = k + 1; j < n; j++)
        if (M(k, j) != 0)
          return false;
      continue;
    }
    for (int i = k + 1; i < n; i++) {
      if (M(i, k) == 0)
        continue;
      T alpha = M(i, k) / pivot;
      for (int j = i; j < n; j++) {
        M(i, j) -= alpha * M(k, j);
        M(j, i) = M(i, j);
      }
    }
  }
  return true;
}

template <typename T>
bool IsPositiveDefinite_V3(MyMatrix<T> const &SymMat) {
  return IsPositiveSemiDefiniteGaussElimination(SymMat, true);
}

template <typename T>
bool IsPositiveDefiniteKernel(MyMatrix<T> const &SymMat,
                              [[maybe_unused]] std::ostream &os) {
#ifdef DEBUG_SIGNATURE_SYMMETRIC
  MicrosecondTime time;
  bool test1 = IsPositiveDefinite_V1(SymMat);
  os << "|SIGN: IsPositiveDefinite (V1)|=" << time << "\n";
  bool test2 = IsPositiveDefinite_V2(SymMat, os);
  os << "|SIGN: IsPositiveDefinite (V2)|=" << time << "\n";
  bool test3 = IsPositiveDefinite_V3(SymMat);
  os << "|SIGN: IsPositiveDefinite (V3)|=" << time << "\n";
  if (test1 != test2 || test1 != test3) {
    std::cerr << "The test of positive definiteness gave different result for "
                 "different method\n";
    throw TerminalException{1};
  }
  return test1;
#else
  return IsPositiveDefinite_V3(SymMat);
#endif
}

template <typename T>
  requires(is_ring_field<T>::value)
inline bool IsPositiveDefinite(MyMatrix<T> const &SymMat, std::ostream &os) {
  return IsPositiveDefiniteKernel(SymMat, os);
}

template <typename T>
  requires(!is_ring_field<T>::value)
inline bool IsPositiveDefinite(MyMatrix<T> const &SymMat, std::ostream &os) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> SymMat_f = UniversalMatrixConversion<Tfield, T>(SymMat);
  return IsPositiveDefiniteKernel(SymMat_f, os);
}

template <typename T>
bool IsPositiveSemiDefinite_V1(MyMatrix<T> const &SymMat, std::ostream &os) {
  NSPreduction<T> NSP1 = NullspaceReduction(SymMat);
  MyMatrix<T> const &SymMat2 = NSP1.NonDegenerate;
  DiagSymMat<T> NSP2 = DiagonalizeNonDegenerateSymmetricMatrix(SymMat2, os);
  if (NSP2.nbMinus > 0) {
    return false;
  }
  return true;
}

template <typename T>
bool IsPositiveSemiDefinite(MyMatrix<T> const &SymMat,
                            [[maybe_unused]] std::ostream &os) {
  bool test = IsPositiveSemiDefiniteGaussElimination(SymMat, false);
#ifdef SANITY_CHECK_SIGNATURE_SYMMETRIC_EXTENSIVE
  std::cerr << "SIGN: SANITY_CHECK_SIGNATURE_SYMMETRIC_EXTENSIVE, comparing "
               "the two tests of IsPositiveSemiDefinite\n";
  if (IsPositiveSemiDefinite_V1(SymMat, os) != test) {
    std::cerr << "SIGN: the tests of positive semidefiniteness differ\n";
    throw TerminalException{1};
  }
  std::cerr << "SIGN: SANITY_CHECK_SIGNATURE_SYMMETRIC_EXTENSIVE, done\n";
#endif
  return test;
}

// The overloads on an Eigen expression (see EvalMatrix in MatrixTypes.h).
template <EigenDenseExpression Derived>
bool IsPositiveDefinite(Derived const &M, std::ostream &os) {
  return IsPositiveDefinite(EvalMatrix(M), os);
}
template <EigenDenseExpression Derived>
bool IsPositiveSemiDefinite(Derived const &M,
                            std::ostream &os) {
  return IsPositiveSemiDefinite(EvalMatrix(M), os);
}

// clang-format off
#endif  //  SRC_LATT_SIGN_SIGNATURE_H_
// clang-format on
