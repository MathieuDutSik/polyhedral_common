// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_COPOS_COPOSITIVITY_H_
#define SRC_COPOS_COPOSITIVITY_H_

// clang-format off
#include "CopositivityLocalSearch.h"
#include "GRAPH_GraphicalBasic.h"
#include "GRAPH_Stability.h"
#include "LatticeDefinitions.h"
#include "MAT_Matrix.h"
#include "MAT_MatrixInt.h"
#include "POLY_LinearProgramming.h"
#include "Positivity.h"
#include "SPN_Decomposition.h"
#include "SignatureSymmetric.h"
#include <algorithm>
#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_COPOSITIVITY
#endif

#ifdef DISABLE_DEBUG_COPOSITIVITY
#undef DEBUG_COPOSITIVITY
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_COPOSITIVITY
#endif

template <typename T>
bool TestCopositivityByPositivityCoeff(MyMatrix<T> const &eSymmMatB) {
  int n = eSymmMatB.rows();
  for (int i = 0; i < n; i++) {
    T eNorm = eSymmMatB(i, i);
    if (eNorm <= 0)
      return false;
  }
  for (int i = 0; i < n - 1; i++)
    for (int j = i + 1; j < n; j++) {
      T eScal = eSymmMatB(i, j);
      if (eScal < 0)
        return false;
    }
  return true;
}

// #define DEBUG_UNDER_POS_COND

// Given c > 0, a >= 0 and b > 0 find the maximum
// value of x>=0 such that a x + b x^2 <= c
// reduced form is a2 x + x^2 <= c2
// polynomial is   x^2 + a2 x - c2 = 0
//               a x^2 +  b x + c  = 0
template <typename T, typename Tint>
Tint FindLargest(T const &a, T const &b, T const &c) {
  double a_d = UniversalScalarConversion<double, T>(a);
  double b_d = UniversalScalarConversion<double, T>(b);
  double c_d = UniversalScalarConversion<double, T>(c);
  double a2_d = a_d / b_d;
  double c2_d = c_d / b_d;
#ifdef SANITY_CHECK_COPOSITIVITY
  if (b <= 0 || c <= 0) {
    std::cerr << "COP: b should be strictly positive. b=" << b << "\n";
    std::cerr << "COP: c should be strictly positive. c=" << c << "\n";
    throw TerminalException{1};
  }
#endif
  double delta = a2_d * a2_d + 4 * c2_d;
  double x1 = 0.5 * (-a2_d + sqrt(delta));
  Tint eReturn = UniversalScalarConversion<Tint, double>(x1);
  auto f = [&](Tint const &x) -> bool {
    T eDiff = c - a * x - b * x * x;
    return eDiff >= 0;
  };
  bool test1 = f(eReturn);
  bool test2 = f(eReturn + 1);
  while (true) {
    if (test1 && !test2) {
      break;
    }
    if (!test1) {
      eReturn--;
      test2 = test1;
      test1 = f(eReturn);
    }
    if (test2) {
      eReturn++;
      test1 = test2;
      test2 = f(eReturn + 1);
    }
  }
  return eReturn;
}

// This function is the kernel of our methodology
// We have a symmetric matrix eSymmMat and
// a family of vectors in TheBasis.
//
// Assumptions
// ---TheBasis is a set of vectors (v1, ..., vn)
// ---(v1, ...., vn) spans a simplicial cone. We have no constraint on det(v1,
// ..., vn). Just be non-zero
// ---For all 1<= i,j <= n  we have vi eSymmMat * vj >= 0
template <typename T, typename Tint, typename F>
void EnumerateShortVectorInCone_UnderPositivityCond_F(
    MyMatrix<T> const &eSymmMat, MyMatrix<Tint> const &TheBasis,
    T const &MaxNorm, F f, [[maybe_unused]] std::ostream &os) {
#ifdef SANITY_CHECK_COPOSITIVITY
  MyMatrix<T> TheBasis_T = UniversalMatrixConversion<T, Tint>(TheBasis);
  MyMatrix<T> TheBasisInv_T = Inverse(TheBasis_T);
  MyMatrix<T> tstSymmMatB = TheBasis_T * eSymmMat * TheBasis_T.transpose();
  bool test1 = TestCopositivityByPositivityCoeff(tstSymmMatB);
  if (!test1) {
    std::cerr << "COP: Inconsistency in the positivity of coefficients\n";
    throw TerminalException{1};
  }
#endif
  BasisReduction<Tint> eRedBas = ComputeBasisReduction(TheBasis);
  MyMatrix<Tint> TheBasisReord = eRedBas.TheBasisReord;
  MyMatrix<T> Pmat_T = UniversalMatrixConversion<T, Tint>(eRedBas.Pmat);
  MyMatrix<T> Pinv = Pmat_T.inverse().eval();
  MyMatrix<Tint> Pinv_int = UniversalMatrixConversion<Tint, T>(Pinv);
  MyMatrix<Tint> Pinv_cgr = Pinv_int.transpose();
  MyMatrix<T> eSymmMatB = Pinv * eSymmMat * Pinv.transpose();
#ifdef DEBUG_COPOSITIVITY
  os << "COP: eRedBas.Pmat=\n";
  WriteMatrix(os, eRedBas.Pmat);
  os << "COP: eSymmMat=\n";
  WriteMatrix(os, eSymmMat);
  os << "COP: TheBasis=\n";
  WriteMatrix(os, TheBasis);
  //
  os << "COP: eSymmMatB=\n";
  WriteMatrix(os, eSymmMatB);
  os << "COP: TheBasisReord=\n";
  WriteMatrix(os, TheBasisReord);
#endif
  MyMatrix<T> TheBasisReord_T =
      UniversalMatrixConversion<T, Tint>(TheBasisReord);
  MyMatrix<T> eSymmMatC =
      TheBasisReord_T * eSymmMatB * TheBasisReord_T.transpose();
#ifdef SANITY_CHECK_COPOSITIVITY
  bool test2 = TestCopositivityByPositivityCoeff(eSymmMatC);
  if (!test2) {
    std::cerr << "COP: Inconsistency in the positivity of coefficients\n";
    std::cerr
        << "COP: and a matrix error as well (We should have test1=test2)\n";
    throw TerminalException{1};
  }
#endif
  int n = eSymmMat.cols();
  std::vector<T> AII(n);
  for (int i = 0; i < n; i++)
    AII[i] = TheBasisReord(i, i);
#ifdef DEBUG_COPOSITIVITY
  os << "COP: AII=";
  for (int i = 0; i < n; i++)
    os << " " << AII[i];
  os << "\n";
#endif
  //
  // Now the variables whose value will change over the iteration
  //
  // x = sum_i lambda_i v_i
  // with lambda_i = h_i + z_i/a_ii  with 0 <= z_i <= z_max(i)
  //
  // We define the partial quadratic forms
  // q_i = q[sum_{j=i}^{n-1} lambda_j v_j].
  // this expression depends only on the X[j] for j>=i.
  // q_0 is the full quadratic form.
  // q_i(Z_i, Z_{i+1}, Z_{n-1}) = q_ii Z_i^2 + q_{i+1}(Z_{i+1}, Z_{i+2}, ...,
  // Z_{n-1})
  //        + W_{i} Z_i
  //

  // Partial norms of vectors
  std::vector<T> ListNorm(n);
  // The sought after vector
  MyVector<Tint> X(n);
  // Xmax values
  std::vector<Tint> Zmax(n);
  // X values over which we iterate
  std::vector<Tint> Z(n, 0);
  // List of H: smallest values of lambda
  std::vector<T> ListH(n);
  // values of the Lambda_i:
  std::vector<T> Lambda(n);
  auto ComputeHXZmaxNorm = [&](int const &nupdt) -> void {
  // First we can compute the ListH just from the X
#ifdef DEBUG_COPOSITIVITY
    os << "COP: ComputeHXZmaxNorm : Before computing ListH, Lambda and X\n";
#endif
    for (int i = nupdt - 1; i >= 0; i--) {
      T eNumber(0);
      for (int j = i + 1; j < n; j++)
        eNumber += TheBasisReord(j, i) * Lambda[j];
      T eFr = FractionalPart(-eNumber) / AII[i];
      ListH[i] = eFr;
      Lambda[i] = Z[i] / AII[i] + ListH[i];
      T eX_q = eNumber + Lambda[i] * AII[i];
      X(i) = UniversalScalarConversion<Tint, T>(eX_q);
    }
#ifdef DEBUG_COPOSITIVITY
    os << "COP: X=";
    for (int i = 0; i < n; i++)
      os << " " << X(i);
    os << "\n";
    os << "COP: Z=";
    for (int i = 0; i < n; i++)
      os << " " << Z[i];
    os << "\n";
    os << "COP: Lambda=";
    for (int i = 0; i < n; i++)
      os << " " << Lambda[i];
    os << "\n";
    os << "COP: ListH=";
    for (int i = 0; i < n; i++)
      os << " " << ListH[i];
    os << "\n";
    os << "COP: Computing norms and Zmax\n";
    os << "COP: n=" << n << "\n";
#endif
    for (int i = nupdt - 1; i >= 0; i--) {
#ifdef DEBUG_COPOSITIVITY
      os << "COP: i=" << i << " / " << nupdt << "\n";
#endif
      T Qii = eSymmMatC(i, i);
      T eNorm = Qii * Lambda[i] * Lambda[i];
      T eW(0);
#ifdef DEBUG_COPOSITIVITY
      os << "COP: Norm compute step 1\n";
#endif
      for (int j = i + 1; j < n; j++) {
        eW += 2 * eSymmMatC(i, j) * Lambda[j];
      }
#ifdef DEBUG_COPOSITIVITY
      os << "COP: Norm compute step 2\n";
#endif
      T NextNorm;
      if (i < n - 1) {
        NextNorm = ListNorm[i + 1];
      } else {
        NextNorm = 0;
      }
      eNorm += eW * Lambda[i] + NextNorm;
      ListNorm[i] = eNorm;
      T eH = ListH[i];
      T eVal0 = NextNorm + eW * eH + Qii * eH * eH;
      if (eVal0 >= MaxNorm) {
        Zmax[i] = 0;
      } else {
        T a = (eW + 2 * eH * Qii) / AII[i];
        T b = Qii / (AII[i] * AII[i]);
        T c = MaxNorm - eVal0;
        Zmax[i] = FindLargest<T, Tint>(a, b, c);
      }
    }
#ifdef DEBUG_COPOSITIVITY
    os << "COP: Zmax=";
    for (int i = 0; i < n; i++)
      os << " " << Zmax[i];
    os << "\n";
    os << "COP: ListNorm=";
    for (int i = 0; i < n; i++)
      os << " " << ListNorm[i];
    os << "\n";
#endif
  };
  //
  // The initialization
  //
  ComputeHXZmaxNorm(n);
#ifdef DEBUG_COPOSITIVITY
  os << "COP: After ComputeHXZmaxNorm\n";
#endif
  //
  // The tree search function
  //
  auto NextInTree = [&]() -> bool {
#ifdef DEBUG_COPOSITIVITY
    for (int i = 0; i < n; i++)
      os << "COP: i=" << i << " Zmax=" << Zmax[i] << "\n";
#endif
    for (int i = 0; i < n; i++) {
      if (Z[i] < Zmax[i]) {
#ifdef DEBUG_COPOSITIVITY
        os << "COP: Clear update here Z[i]=" << Z[i] << "\n";
#endif
        Z[i]++;
#ifdef DEBUG_COPOSITIVITY
        os << "COP: i=" << i << " Z[i]=" << Z[i] << "\n";
#endif
        for (int j = 0; j < i; j++) {
          Z[j] = 0;
        }
        ComputeHXZmaxNorm(i + 1);
        return true;
      }
    }
    return false;
  };
  while (true) {
    if (ListNorm[0] <= MaxNorm) {
#ifdef DEBUG_COPOSITIVITY
      os << "COP: Before computing NewX\n";
      os << "COP: Pinv_int=\n";
      WriteMatrix(os, Pinv_int);
#endif
      MyVector<Tint> NewX = Pinv_cgr * X;
#ifdef SANITY_CHECK_COPOSITIVITY
      T eVal = EvaluationQuadForm(eSymmMat, NewX);
      if (eVal != ListNorm[0]) {
        std::cerr << "COP: Norm inconsistency in the code\n";
        std::cerr << "COP: eVal=" << eVal << " ListNorm[0]=" << ListNorm[0]
                  << "\n";
        std::cerr << "COP: NewX=";
        WriteVectorNoDim(std::cerr, NewX);
        std::cerr << "COP: X=";
        WriteVectorNoDim(std::cerr, X);
        std::cerr << "\n";
        for (int i = 0; i < n; i++) {
          std::cerr << "COP: i=" << i << " norm=" << ListNorm[i] << "\n";
        }
        throw TerminalException{1};
      }
      // The coordinates of NewX in the basis have to be non-negative.
      MyVector<T> NewX_coord = TheBasisInv_T.transpose() *
                               UniversalVectorConversion<T, Tint>(NewX);
      if (NewX_coord.minCoeff() < 0) {
        std::cerr << "COP: X=";
        WriteVectorNoDim(std::cerr, X);
        std::cerr << "COP: Error. We found a vector outside of the cone\n";
        std::cerr << "COP: eSymmMat=\n";
        WriteMatrix(std::cerr, eSymmMat);
        std::cerr << "COP: TheBasis=\n";
        WriteMatrix(std::cerr, TheBasis);
        std::cerr << "COP: MaxNorm=" << MaxNorm << "\n";
        throw TerminalException{1};
      }
#endif
      f(NewX, ListNorm[0]);
    }
#ifdef DEBUG_COPOSITIVITY
    os << "COP: X=[";
    for (int i = 0; i < n; i++)
      os << " " << X(i);
    os << "]\n";
    os << "COP: Z=[";
    for (int i = 0; i < n; i++)
      os << " " << Z[i];
    os << "]\n";
    os << "COP: Lambda=[";
    for (int i = 0; i < n; i++)
      os << " " << Lambda[i];
    os << "]\n";
#endif
    bool test = NextInTree();
    if (!test)
      break;
  }
}

template <typename T, typename Tint>
std::vector<MyVector<Tint>> EnumerateShortVectorInCone_UnderPositivityCond(
    MyMatrix<T> const &eSymmMat, MyMatrix<Tint> const &TheBasis,
    T const &MaxNorm, std::ostream &os) {
  std::vector<MyVector<Tint>> ListVectRet;
  auto f = [&](MyVector<Tint> const &V,
               [[maybe_unused]] T const &norm) -> void {
    ListVectRet.push_back(V);
  };
  EnumerateShortVectorInCone_UnderPositivityCond_F(eSymmMat, TheBasis, MaxNorm,
                                                   f, os);
  return ListVectRet;
}

/*
  The enumeration of the vectors of norm at most MaxNorm in a cone whose
  basis TheBasis spans the same lattice Z^n as the identity, that is with
  |det(TheBasis)| = 1. This is the case of every cone of the tree with the
  unimodular split started from a unimodular basis.

  The integral points of the cone are then exactly the x = sum_i lambda_i v_i
  with lambda in Z_{>=0}^n, and no change of basis is needed, unlike in
  EnumerateShortVectorInCone_UnderPositivityCond_F. With G = eSymmMatB =
  TheBasis * eSymmMat * TheBasis^T entrywise non-negative, the norm
    G[lambda] = sum_{i,j} G_ij lambda_i lambda_j
  is non-decreasing in each lambda_i, so a coordinate is increased until the
  partial norm exceeds MaxNorm, and the search goes back up. The diagonal of
  G has to be positive for this to end, which the strict copositivity test
  run on each cone before its enumeration guarantees.

  The vectors are the same as the ones of the general function, including
  the zero vector, but not necessarily in the same order.
 */
template <typename T, typename Tint, typename F>
void EnumerateShortVectorInUnimodularCone_F(MyMatrix<T> const &eSymmMatB,
                                            MyMatrix<Tint> const &TheBasis,
                                            T const &MaxNorm, F f) {
  int n = eSymmMatB.rows();
#ifdef SANITY_CHECK_COPOSITIVITY
  if (!TestCopositivityByPositivityCoeff(eSymmMatB)) {
    std::cerr << "COP: EnumerateShortVectorInUnimodularCone_F needs a "
                 "positive diagonal and non-negative entries\n";
    throw TerminalException{1};
  }
  T eDet = T_abs(DeterminantMat(UniversalMatrixConversion<T, Tint>(TheBasis)));
  if (eDet != 1) {
    std::cerr << "COP: EnumerateShortVectorInUnimodularCone_F needs a "
                 "unimodular basis, |det|=" << eDet << "\n";
    throw TerminalException{1};
  }
#endif
  // lambda[i] the coefficient of v_i, PartNorm[i] the norm of
  // sum_{j>=i} lambda_j v_j, PartNorm[n] = 0, and
  // LinTerm[i] = sum_{j>i} G_ij lambda_j.
  std::vector<Tint> lambda(n, 0);
  std::vector<T> PartNorm(n + 1, T(0));
  std::vector<T> LinTerm(n, T(0));
  MyVector<Tint> X(n);
  auto set_level = [&](int const &i) -> void {
    T eSum(0);
    for (int j = i + 1; j < n; j++) {
      if (lambda[j] != 0) {
        eSum += eSymmMatB(i, j) * UniversalScalarConversion<T, Tint>(lambda[j]);
      }
    }
    LinTerm[i] = eSum;
    lambda[i] = 0;
    PartNorm[i] = PartNorm[i + 1];
  };
  auto increment = [&](int const &i) -> void {
    lambda[i] += 1;
    T l = UniversalScalarConversion<T, Tint>(lambda[i]);
    PartNorm[i] = PartNorm[i + 1] + l * (eSymmMatB(i, i) * l + 2 * LinTerm[i]);
  };
  int i = n - 1;
  set_level(i);
  while (true) {
    if (PartNorm[i] <= MaxNorm) {
      if (i == 0) {
        for (int k = 0; k < n; k++) {
          Tint eSum(0);
          for (int u = 0; u < n; u++) {
            if (lambda[u] != 0) {
              eSum += lambda[u] * TheBasis(u, k);
            }
          }
          X(k) = eSum;
        }
        f(X, PartNorm[0]);
        increment(0);
      } else {
        i--;
        set_level(i);
      }
    } else {
      // Every larger lambda[i] gives a larger norm: go up one level.
      i++;
      if (i == n) {
        break;
      }
      increment(i);
    }
  }
}

/*
  The enumeration in a cone of the tree of the unimodular split. When the root
  basis is unimodular, so is every cone of the tree, and the direct
  enumeration EnumerateShortVectorInUnimodularCone_F is used: it does not need
  the reduction of the basis, the inverse and the change of the Gram matrix
  that EnumerateShortVectorInCone_UnderPositivityCond_F does on each cone, and
  which are most of the time of CopositiveShortestVector.
 */
template <typename T, typename Tint, typename F>
void EnumerateShortVectorInTreeCone_F(MyMatrix<T> const &eSymmMat,
                                      MyMatrix<T> const &eSymmMatB,
                                      MyMatrix<Tint> const &TheBasis,
                                      T const &MaxNorm,
                                      bool const &unimodular_tree, F f,
                                      std::ostream &os) {
  if (unimodular_tree) {
    EnumerateShortVectorInUnimodularCone_F(eSymmMatB, TheBasis, MaxNorm, f);
  } else {
    EnumerateShortVectorInCone_UnderPositivityCond_F(eSymmMat, TheBasis,
                                                     MaxNorm, f, os);
  }
}

// Whether the lattice spanned by the basis is Z^n.
template <typename T, typename Tint>
bool IsUnimodularBasis(MyMatrix<Tint> const &TheBasis) {
  T eDet = DeterminantMat(UniversalMatrixConversion<T, Tint>(TheBasis));
  return T_abs(eDet) == 1;
}

template <typename Tint> struct CopositivityTestResult {
  bool test;
  std::string strNature;
  MyVector<Tint> eVectResult1;
};

template <typename Tint>
void WriteCopositivityTestResult(std::ostream &os_out,
                                 std::string const &OutFormat,
                                 CopositivityTestResult<Tint> const &eResult) {
  if (OutFormat == "classic") {
    if (eResult.test) {
      os_out << "The matrix is indeed copositive\n";
    } else {
      os_out << "The matrix is not copositive\n";
      os_out << "Nature of violation=" << eResult.strNature << "\n";
      os_out << "V=";
      WriteVectorNoDim(os_out, eResult.eVectResult1);
    }
    return;
  }
  if (OutFormat == "GAP") {
    os_out << "return rec(isCopositive:=" << GAP_logical(eResult.test);
    if (eResult.test) {
      // Which of the criteria concluded.
      os_out << ", nature:=\"" << eResult.strNature << "\"";
    } else {
      os_out << ", violation_nature:=\"" << eResult.strNature << "\"";
      os_out << ", V:=" << StringVectorGAP(eResult.eVectResult1);
    }
    os_out << ");\n";
    return;
  }
  if (OutFormat == "PYTHON") {
    os_out << "{\"isCopositive\":" << PYTHON_logical(eResult.test);
    if (!eResult.test) {
      os_out << ", \"violation_nature\":\"" << eResult.strNature << "\"";
      os_out << ", \"V\":" << StringVectorPYTHON(eResult.eVectResult1);
    }
    os_out << "}\n";
    return;
  }
  std::cerr << "COP: WriteCopositivityTestResult: Failed to find a matching "
               "entry for OutFormat="
            << OutFormat << "\n";
  throw TerminalException{1};
}

template <typename Tint> struct CopositivityEnumResult {
  bool test;
  std::vector<MyVector<Tint>> TotalListVect;
  CopositivityTestResult<Tint> eResult;
};

template <typename T, typename Tint>
void WriteCopositivityEnumResult(std::ostream &os_out,
                                 std::string const &OutFormat,
                                 MyMatrix<T> const &eSymmMat,
                                 CopositivityEnumResult<Tint> const &CopoRes) {
  if (OutFormat == "classic") {
    if (!CopoRes.test) {
      os_out << "Matrix is not Copositive\n";
      os_out << "Nature=" << CopoRes.eResult.strNature << "\n";
      os_out << "eVect1=";
      WriteVectorNoDim(os_out, CopoRes.eResult.eVectResult1);
    } else {
      int n = eSymmMat.rows();
      os_out << "Matrix is Copositive\n";
      int nbVect = CopoRes.TotalListVect.size();
      os_out << "nbVect=" << nbVect << "\n";
      for (int iVect = 0; iVect < nbVect; iVect++) {
        MyVector<Tint> eVect = CopoRes.TotalListVect[iVect];
        T eNorm = EvaluationQuadForm(eSymmMat, eVect);
        os_out << "iVect=" << iVect << " eVect=[";
        for (int i = 0; i < n; i++) {
          if (i > 0)
            os_out << ",";
          os_out << eVect[i];
        }
        os_out << "] norm=" << eNorm << "\n";
      }
    }
    return;
  }
  if (OutFormat == "GAP") {
    os_out << "return rec(isCopositive:=" << GAP_logical(CopoRes.test);
    if (!CopoRes.test) {
      os_out << ", nature:=\"" << CopoRes.eResult.strNature << "\"";
      os_out << ", eVect:=" << StringVectorGAP(CopoRes.eResult.eVectResult1);
    } else {
      int nbVect = CopoRes.TotalListVect.size();
      os_out << ", ListVect:=[";
      for (int iVect = 0; iVect < nbVect; iVect++) {
        if (iVect > 0)
          os_out << ",\n";
        MyVector<Tint> eVect = CopoRes.TotalListVect[iVect];
        T eNorm = EvaluationQuadForm(eSymmMat, eVect);
        os_out << "rec(vect:=" << StringVectorGAP(eVect) << ", norm:=" << eNorm
               << ")";
      }
      os_out << "]";
    }
    os_out << ");\n";
    return;
  }
  std::cerr << "COP: WriteCopositivityEnumResult: Failed to find a matching "
               "entry for OutFormat="
            << OutFormat << "\n";
  throw TerminalException{1};
}

/*
  A node of the subdivision tree: the simplicial cone spanned by the rows of
  TheBasis, together with its Gram matrix
    eSymmMatB = TheBasis * eSymmMat * TheBasis^T.
  The Gram matrix is carried along the tree rather than recomputed: a split
  replaces a single row of the basis, so the Gram matrices of the two children
  are obtained from the one of the parent by changing one row and one column,
  which costs O(n) arithmetic operations instead of the O(n^3) of the product.
  index is the index in the lattice of the root of the tree of the lattice
  spanned by TheBasis, that is the ratio of the absolute values of the
  determinants. It is 1 for every node of a unimodular subdivision.
 */
template <typename T, typename Tint> struct CopositivityConeNode {
  MyMatrix<Tint> TheBasis;
  MyMatrix<T> eSymmMatB;
  Tint index{1};
};

template <typename T, typename Tint>
CopositivityConeNode<T, Tint>
GetCopositivityConeNode(MyMatrix<T> const &eSymmMat,
                        MyMatrix<Tint> const &TheBasis) {
  MyMatrix<T> TheBasis_T = UniversalMatrixConversion<T, Tint>(TheBasis);
  MyMatrix<T> eSymmMatB = TheBasis_T * eSymmMat * TheBasis_T.transpose();
  return {TheBasis, std::move(eSymmMatB)};
}

/*
  The simplest positive rational p/q, in the sense of the Stern-Brocot tree,
  for which neither f_below(p, q) nor f_above(p, q) holds. The rationals for
  which neither holds have to form a non-empty interval J of (0, infinity),
  with f_below true exactly on the left of J and f_above exactly on the right.
  The descent is accelerated: a run of moves in the same direction is done by
  an exponential then a binary search, so the number of rounds is the number
  of terms of a continued fraction and not the size of p and q.
 */
template <typename Tint, typename Fbelow, typename Fabove>
std::pair<Tint, Tint> SimplestRationalInInterval(Fbelow f_below,
                                                 Fabove f_above) {
  Tint pl(0), ql(1), pr(1), qr(0);
  // The largest k >= 1 with f(p0 + k p1, q0 + k q1), knowing that k = 1
  // satisfies it and that a large enough k does not.
  auto largest_k = [](auto f, Tint const &p0, Tint const &q0, Tint const &p1,
                      Tint const &q1) -> Tint {
    Tint lo(1), hi(2);
    while (f(p0 + hi * p1, q0 + hi * q1)) {
      lo = hi;
      hi *= 2;
    }
    while (hi - lo > 1) {
      Tint mid = (lo + hi) / 2;
      if (f(p0 + mid * p1, q0 + mid * q1)) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    return lo;
  };
  while (true) {
    Tint pm = pl + pr;
    Tint qm = ql + qr;
    if (f_below(pm, qm)) {
      Tint k = largest_k(f_below, pl, ql, pr, qr);
      pl += k * pr;
      ql += k * qr;
    } else if (f_above(pm, qm)) {
      Tint k = largest_k(f_above, pr, qr, pl, ql);
      pr += k * pl;
      qr += k * ql;
    } else {
      return {pm, qm};
    }
  }
}

/*
  The split point w = x v_i + y v_j of an edge with Gram matrix
    | a b |
    | b c |
  with a > 0, c > 0, b < 0 and b^2 <= a c. With t = x / y:
  --- a x + b y >= 0 and b x + c y >= 0, that is w A v_i >= 0 and
      w A v_j >= 0, hold for t in [-b/a, -c/b]. The entry (i,j) is then
      non-negative in both children, so the edge is resolved by the split.
  --- the ratio stays within a factor kappa of the balanced point
      sqrt(c/a), the middle of the edge once its two ends are normalized to
      norm 1 for A: c <= kappa^2 a t^2 <= kappa^4 c. This is what keeps both
      children a definite fraction of the parent. A split point close to an
      end of the edge leaves one child nearly equal to the parent, and the
      subdivision then need not terminate.
  The balanced point lies in both intervals, so their intersection is not
  empty, and the simplest rational of it is taken. When 1 is in it the split
  is the classical w = v_i + v_j. Everything is exact: kappa^2 is an integer
  and the conditions are compared without square roots.

  kappa_sqr = 0 means no bound on the ratio, which is unsafe for the reason
  above and is kept for experiments only. kappa_sqr = 1 is not allowed: the
  second interval is then the single point sqrt(c/a), irrational in general,
  and the search would not end.
 */
template <typename T, typename Tint>
std::pair<Tint, Tint> BalancedEdgeSplit(T const &a, T const &b, T const &c,
                                        int const &kappa_sqr) {
#ifdef SANITY_CHECK_COPOSITIVITY
  if (kappa_sqr == 1 || kappa_sqr < 0) {
    std::cerr << "COP: kappa_sqr=" << kappa_sqr << " is not allowed\n";
    throw TerminalException{1};
  }
  if (!(a > 0 && c > 0 && b < 0 && b * b <= a * c)) {
    std::cerr << "COP: BalancedEdgeSplit called with a=" << a << " b=" << b
              << " c=" << c << "\n";
    throw TerminalException{1};
  }
#endif
  T K2(kappa_sqr);
  auto f_below = [&](Tint const &p, Tint const &q) -> bool {
    T P = UniversalScalarConversion<T, Tint>(p);
    T Q = UniversalScalarConversion<T, Tint>(q);
    if (a * P + b * Q < 0)
      return true;
    return kappa_sqr > 0 && K2 * a * P * P < c * Q * Q;
  };
  auto f_above = [&](Tint const &p, Tint const &q) -> bool {
    T P = UniversalScalarConversion<T, Tint>(p);
    T Q = UniversalScalarConversion<T, Tint>(q);
    if (b * P + c * Q < 0)
      return true;
    return kappa_sqr > 0 && a * P * P > K2 * c * Q * Q;
  };
  return SimplestRationalInInterval<Tint>(f_below, f_above);
}

/*
  The two ways of choosing the split point w = x v_i + y v_j of an edge.
  --- unimodular: w = v_i + v_j. The determinant of the basis is kept, so the
      lattice Z^n is the same for every cone of the tree. This is what the
      enumeration of the vectors of a cone needs: its cost grows with the
      index of the lattice spanned by the basis in Z^n, and a split with
      (x,y) != (1,1) multiplies that index by x in one child and by y in the
      other.
  --- balanced: w is given by BalancedEdgeSplit, so that the split resolves
      the edge. It gives much smaller trees, and is used where only the
      cones and not their vectors matter: the tests of copositivity.
 */
enum class CopositivitySplit { unimodular, balanced };

// The value of kappa^2 of BalancedEdgeSplit used by the copositivity tests.
// kappa^2 = 2 gave the smallest trees on the CI cases of dimension at most 6.
static const int copositivity_balanced_split_kappa_sqr = 2;

/*
  The largest index of a node that a balanced split may create. Beyond it the
  split w = v_i + v_j is used. The cap does not make the balanced split
  terminate: see EnumerateCopositiveShortVector_Race for that. What it does is
  to bound the sizes of the integers of the bases. Without it, a matrix with a
  zero z (z A z = 0) in the interior of a face of a cone makes the balanced
  splits close in on z with indices and entries that grow without bound, and
  the memory is exhausted within seconds. Small caps (4 or 16) make some cases
  far slower, so the cap is large.
 */
static const int copositivity_balanced_split_max_index = 1073741824;

// eSymmMatB is TheBasis * eSymmMat * TheBasis^T. Every caller has it already,
// so it is passed in rather than recomputed: that product is the dominant cost
// of a node of the tree. The two children are returned with their Gram
// matrices, obtained by the rank one update described above.
template <typename T, typename Tint>
std::vector<CopositivityConeNode<T, Tint>>
PairDecomposition([[maybe_unused]] MyMatrix<T> const &eSymmMat,
                  MyMatrix<T> const &eSymmMatB,
                  MyMatrix<Tint> const &TheBasis,
                  CopositivitySplit const &split =
                      CopositivitySplit::unimodular,
                  Tint const &index = Tint(1)) {
  int n = eSymmMatB.rows();
  std::pair<Tint, Tint> PairXY_found{-1, -1};
  std::pair<int, int> PairIJ_found{-1, -1};
  // We form a matrix
  // | a b |
  // | b c |
  // and we look for an integer vector (x,y) with x >= 0 and y >= 0 such that
  // a x + b y >= 0 and a b + c y >= 0
  // In practice it means that when we have a negative value
  auto GetSplit = [](T const &a, T const &b,
                     T const &c) -> std::pair<Tint, Tint> {
    int eSum = 2;
    while (true) {
      for (int x = 1; x < eSum; x++) {
        int y = eSum - x;
        T val1 = a * x + b * y;
        T val2 = b * x + c * y;
        if (val1 >= 0 && val2 >= 0)
          return {Tint(x), Tint(y)};
      }
      eSum++;
    }
  };
  int OptMinimum = 1;
  bool IsFirst = true;
  Tint MinSumXY(0);
  // The selection criterion of OptMinimum == 1 is the largest value of
  // b^2 / (a c). The quotient is kept as a numerator and a denominator so that
  // the comparison is a pair of products instead of a division. The callers
  // have already established a >= 0 and c >= 0 and, for b < 0, b^2 <= a c, so
  // a c is positive here and the denominators are positive.
  T MaxQuotNum(0), MaxQuotDen(1);
  for (int i = 0; i < n - 1; i++)
    for (int j = i + 1; j < n; j++) {
      T a = eSymmMatB(i, i);
      T b = eSymmMatB(i, j);
      T c = eSymmMatB(j, j);
      if (b < 0) {
        std::pair<Tint, Tint> CandXY;
        Tint sumCoef(0);
        T QuotNum(0), QuotDen(1);
        if (OptMinimum == 1) {
          CandXY = {1, 1};
          QuotNum = b * b;
          QuotDen = a * c;
        }
        if (OptMinimum == 2) {
          CandXY = GetSplit(a, b, c);
          sumCoef = CandXY.first + CandXY.second;
        }
        auto InsertValue = [&]() -> bool {
          if (IsFirst) {
            IsFirst = false;
            MaxQuotNum = QuotNum;
            MaxQuotDen = QuotDen;
            MinSumXY = sumCoef;
            return true;
          }
          if (OptMinimum == 1 && QuotNum * MaxQuotDen > MaxQuotNum * QuotDen) {
            MaxQuotNum = QuotNum;
            MaxQuotDen = QuotDen;
            return true;
          }
          if (OptMinimum == 2 && sumCoef < MinSumXY) {
            MinSumXY = sumCoef;
            return true;
          }
          return false;
        };
        bool test = InsertValue();
        if (test) {
          PairXY_found = CandXY;
          PairIJ_found = {i, j};
        }
      }
    }
  int iFound = PairIJ_found.first;
  int jFound = PairIJ_found.second;
  // Whether the split point was chosen so that the entry (i,j) is
  // non-negative in both children.
  [[maybe_unused]] bool EdgeResolved = OptMinimum == 2;
  if (split == CopositivitySplit::balanced && iFound != -1) {
    // The callers have tested the cone before splitting it, so that the
    // conditions of BalancedEdgeSplit hold. They are checked anyway: outside
    // of them the interval of the split points may be empty, and the
    // classical split is kept.
    T a = eSymmMatB(iFound, iFound);
    T b = eSymmMatB(iFound, jFound);
    T c = eSymmMatB(jFound, jFound);
    if (a > 0 && c > 0 && b < 0 && b * b <= a * c) {
      std::pair<Tint, Tint> PairXY = BalancedEdgeSplit<T, Tint>(
          a, b, c, copositivity_balanced_split_kappa_sqr);
      // The first child has index index * x, the second one index * y.
      Tint MaxXY = PairXY.first > PairXY.second ? PairXY.first : PairXY.second;
      if (index * MaxXY <= Tint(copositivity_balanced_split_max_index)) {
        PairXY_found = PairXY;
        EdgeResolved = true;
      }
    }
  }
#ifdef SANITY_CHECK_COPOSITIVITY
  if (iFound == -1) {
    std::cerr << "COP: iFound=" << iFound << " jFound=" << jFound
              << " x=" << PairXY_found.first << " y=" << PairXY_found.second
              << "\n";
    std::cerr << "COP: eSymmMatB=\n";
    WriteMatrix(std::cerr, eSymmMatB);
    std::cerr << "COP: TheBasis=\n";
    WriteMatrix(std::cerr, TheBasis);
    std::cerr << "COP: Looks like the matrix is all non-negative. No need for "
                 "splitting. Most likely a bug\n";
    throw TerminalException{1};
  }
#endif
#ifdef DEBUG_COPOSITIVITY_SPLIT_CONE
  std::cerr << "COP: iFound=" << iFound << " jFound=" << jFound
            << " PairXY_found=" << PairXY_found.first << " / "
            << PairXY_found.second << "\n";
#endif

  MyVector<Tint> eVectMid(n);
  for (int i = 0; i < n; i++)
    eVectMid(i) = PairXY_found.first * TheBasis(iFound, i) +
                  PairXY_found.second * TheBasis(jFound, i);
  MyMatrix<Tint> TheBasis1(n, n);
  MyMatrix<Tint> TheBasis2(n, n);
  for (int i = 0; i < n; i++) {
    MyVector<Tint> eVect1;
    MyVector<Tint> eVect2;
    if (i == iFound) {
      eVect1 = eVectMid;
    } else {
      eVect1 = TheBasis.row(i);
    }
    //
    if (i == jFound) {
      eVect2 = eVectMid;
    } else {
      eVect2 = TheBasis.row(i);
    }
    TheBasis1.row(i) = eVect1;
    TheBasis2.row(i) = eVect2;
  }
  //
  // The Gram matrices of the children. With w = x v_i + y v_j we have
  //   w A v_k = x (v_i A v_k) + y (v_j A v_k)
  //   w A w   = x^2 a + 2 x y b + y^2 c
  // The first child has w in place of v_i, the second one in place of v_j.
  //
  T x = UniversalScalarConversion<T, Tint>(PairXY_found.first);
  T y = UniversalScalarConversion<T, Tint>(PairXY_found.second);
  T a = eSymmMatB(iFound, iFound);
  T b = eSymmMatB(iFound, jFound);
  T c = eSymmMatB(jFound, jFound);
  T wNorm = x * x * a + 2 * x * y * b + y * y * c;
  MyMatrix<T> eSymmMatB1 = eSymmMatB;
  MyMatrix<T> eSymmMatB2 = eSymmMatB;
  for (int k = 0; k < n; k++) {
    T eScal = x * eSymmMatB(iFound, k) + y * eSymmMatB(jFound, k);
    if (k != iFound) {
      eSymmMatB1(iFound, k) = eScal;
      eSymmMatB1(k, iFound) = eScal;
    }
    if (k != jFound) {
      eSymmMatB2(jFound, k) = eScal;
      eSymmMatB2(k, jFound) = eScal;
    }
  }
  eSymmMatB1(iFound, iFound) = wNorm;
  eSymmMatB2(jFound, jFound) = wNorm;
#ifdef SANITY_CHECK_COPOSITIVITY
  // The updated Gram matrices have to agree with the full products.
  MyMatrix<T> TheBasis1_T = UniversalMatrixConversion<T, Tint>(TheBasis1);
  MyMatrix<T> TheBasis2_T = UniversalMatrixConversion<T, Tint>(TheBasis2);
  MyMatrix<T> eProdB1 = TheBasis1_T * eSymmMat * TheBasis1_T.transpose();
  MyMatrix<T> eProdB2 = TheBasis2_T * eSymmMat * TheBasis2_T.transpose();
  if (eProdB1 != eSymmMatB1 || eProdB2 != eSymmMatB2) {
    std::cerr << "COP: The updated Gram matrices differ from the products\n";
    throw TerminalException{1};
  }
  // The index is multiplied by x in the first child and by y in the second.
  T eDet = T_abs(DeterminantMat(UniversalMatrixConversion<T, Tint>(TheBasis)));
  if (T_abs(DeterminantMat(TheBasis1_T)) != x * eDet ||
      T_abs(DeterminantMat(TheBasis2_T)) != y * eDet) {
    std::cerr << "COP: The determinants of the children are not the expected "
                 "multiples\n";
    throw TerminalException{1};
  }
  if (EdgeResolved) {
    if (eSymmMatB1(iFound, jFound) < 0 || eSymmMatB2(iFound, jFound) < 0) {
      std::cerr << "COP: We clearly have a bug in our computation\n";
      throw TerminalException{1};
    }
  }
#endif
  std::vector<CopositivityConeNode<T, Tint>> ListNode;
  ListNode.push_back({std::move(TheBasis1), std::move(eSymmMatB1),
                      index * PairXY_found.first});
  ListNode.push_back({std::move(TheBasis2), std::move(eSymmMatB2),
                      index * PairXY_found.second});
  return ListNode;
}

template <typename T, typename Tint>
CopositivityTestResult<Tint>
SingleTestStrictCopositivity(MyMatrix<T> const &eSymmMat,
                             MyMatrix<Tint> const &TheBasis,
                             MyMatrix<T> const &eSymmMatB) {
  int n = eSymmMat.rows();
  MyVector<Tint> eVectZero;
  for (int i = 0; i < n; i++)
    if (eSymmMatB(i, i) <= 0)
      return {false, "Not Positive diag", TheBasis.row(i)};
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) {
      T a = eSymmMatB(i, i);
      T b = eSymmMatB(i, j);
      T c = eSymmMatB(j, j);
      if (b < 0) {
        if (b * b == a * c) {
          MyVector<T> V(2);
          V(0) = -b;
          V(1) = a;
          MyVector<T> Vred = RemoveFractionVector(V);
          MyVector<Tint> Vint = UniversalVectorConversion<Tint, T>(Vred);
          MyVector<Tint> eVect =
              Vint(0) * TheBasis.row(i) + Vint(1) * TheBasis.row(j);
#ifdef DEBUG_COPOSITIVITY
          std::cerr << "COP: TheBasis=\n";
          WriteMatrix(std::cerr, TheBasis);
          std::cerr << "COP: eSymmMat=\n";
          WriteMatrix(std::cerr, eSymmMat);
          std::cerr << "COP: eSymmMatB=\n";
          WriteMatrix(std::cerr, eSymmMatB);
          std::cerr << "COP: i=" << i << " j=" << j << " a=" << a << " b=" << b
                    << " c=" << c << "\n";
          std::cerr << "COP: Terminate the tree enumeration\n";
#endif
          return {false, "zero vector detected", std::move(eVect)};
        }
        if (b * b > a * c) {
          int eSum = 2;
          while (true) {
            for (int x = 1; x < eSum; x++) {
              int y = eSum - x;
              T qVal = a * x * x + 2 * b * x * y + c * y * y;
              if (qVal < 0) {
                MyVector<Tint> eVect =
                    x * TheBasis.row(i) + y * TheBasis.row(j);
                return {false, "Off diagonal violation", std::move(eVect)};
              }
            }
            eSum++;
          }
        }
      }
    }
  return {true, "on the surface ok", std::move(eVectZero)};
}

template <typename T, typename Tint>
CopositivityTestResult<Tint>
SingleTestCopositivity(MyMatrix<T> const &eSymmMat,
                       MyMatrix<Tint> const &TheBasis,
                       MyMatrix<T> const &eSymmMatB) {
  int n = eSymmMat.rows();
  MyVector<Tint> eVectZero;
  for (int i = 0; i < n; i++)
    if (eSymmMatB(i, i) < 0)
      return {false, "Not Positive diag", TheBasis.row(i)};
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) {
      T a = eSymmMatB(i, i);
      T b = eSymmMatB(i, j);
      T c = eSymmMatB(j, j);
      if (b < 0 && b * b > a * c) {
        int eSum = 2;
        while (true) {
          for (int x = 1; x < eSum; x++) {
            int y = eSum - x;
            T qVal = a * x * x + 2 * b * x * y + c * y * y;
            if (qVal < 0) {
              MyVector<Tint> eVect = x * TheBasis.row(i) + y * TheBasis.row(j);
              return {false, "Off diagonal violation", std::move(eVect)};
            }
          }
          eSum++;
        }
      }
    }
  return {true, "on the surface ok", std::move(eVectZero)};
}

template <typename T, typename Tint>
CopositivityTestResult<Tint> SearchByZeroInKernel(MyMatrix<T> const &eSymmMat,
                                                  std::ostream &os) {
  MyVector<Tint> eVectZero;
  MyMatrix<T> NSP = NullspaceMat(eSymmMat);
  int nbCol = NSP.cols();
  int nbNSP = NSP.rows();
  if (nbNSP == 0) {
    return {true, "on the surface ok", eVectZero};
  }
  // The cone x . NSP >= 0, with the normalization sum(x . NSP) >= 1, and
  // sum(x . NSP) minimized.
  MyVector<T> RowSum(nbNSP);
  for (int iNSP = 0; iNSP < nbNSP; iNSP++) {
    T eSum(0);
    for (int iCol = 0; iCol < nbCol; iCol++) {
      eSum += NSP(iNSP, iCol);
    }
    RowSum(iNSP) = eSum;
  }
  MyVector<T> ToBeMinimized = AddFirstZeroCoordinate(RowSum);
  MyMatrix<T> NormRow = ToBeMinimized.transpose();
  NormRow(0, 0) = -1;
  MyMatrix<T> FAC =
      Concatenate(AddFirstZeroColumn(MyMatrix<T>(NSP.transpose())), NormRow);
  LpSolution<T> eSol = SIMPLEX_LinearProgramming(FAC, ToBeMinimized, os);
  if (!eSol.DirectSolution)
    return {true, "on the surface ok", eVectZero};
  MyVector<T> const &DirectSolution = *eSol.DirectSolution;
  MyVector<T> eVect1(nbCol);
  for (int iCol = 0; iCol < nbCol; iCol++) {
    T eSum(0);
    for (int iNSP = 0; iNSP < nbNSP; iNSP++) {
      AddMul(eSum, DirectSolution(iNSP), NSP(iNSP, iCol));
    }
    eVect1(iCol) = eSum;
  }
  MyVector<T> eVect2 = RemoveFractionVector(eVect1);
  MyVector<Tint> eVect3 = UniversalVectorConversion<Tint, T>(eVect2);
  return {false, "Zero vector from kernel", std::move(eVect3)};
}

/*
  The zeros in the kernel for the cone spanned by the rows of InitialBasis:
  the vectors lambda >= 0 of the kernel of B A B^T are the coordinates of the
  vectors x = lambda B of the cone in the kernel of A, B being invertible.
 */
template <typename T, typename Tint>
CopositivityTestResult<Tint>
SearchByZeroInKernelCone(MyMatrix<T> const &eSymmMat,
                         MyMatrix<Tint> const &InitialBasis,
                         std::ostream &os) {
  CopositivityTestResult<Tint> res = SearchByZeroInKernel<T, Tint>(
      GetCopositivityConeNode(eSymmMat, InitialBasis).eSymmMatB, os);
  if (res.test)
    return res;
  MyVector<Tint> V = InitialBasis.transpose() * res.eVectResult1;
  return {false, res.strNature, std::move(V)};
}

template <typename T, typename Tint>
CopositivityEnumResult<Tint>
KernelEnumerateShortVectorInCone_Node(MyMatrix<T> const &eSymmMat,
                                      CopositivityConeNode<T, Tint> const &eNode,
                                      T const &MaxNorm, std::ostream &os) {
  std::vector<MyVector<Tint>> TotalList;
  MyMatrix<Tint> const &TheBasis = eNode.TheBasis;
  MyMatrix<T> const &eSymmMatB = eNode.eSymmMatB;
  //
  // First clear up with all signs being positive case
  //
  bool test = TestCopositivityByPositivityCoeff(eSymmMatB);
  if (test) {
    TotalList = EnumerateShortVectorInCone_UnderPositivityCond<T, Tint>(
        eSymmMat, TheBasis, MaxNorm, os);
    return {true, std::move(TotalList), {}};
  }
  //
  // Second see if the vectors allow to conclude directly.
  //
  CopositivityTestResult<Tint> eResult =
      SingleTestStrictCopositivity(eSymmMat, TheBasis, eSymmMatB);
  if (!eResult.test)
    return {false, {}, eResult};
  //
  // Third, split the domain.
  //
  std::vector<CopositivityConeNode<T, Tint>> ListNode =
      PairDecomposition(eSymmMat, eSymmMatB, TheBasis);
  for (auto &fNode : ListNode) {
    CopositivityEnumResult<Tint> fEnumResult =
        KernelEnumerateShortVectorInCone_Node(eSymmMat, fNode, MaxNorm, os);
    if (!fEnumResult.test)
      return {false, {}, fEnumResult.eResult};
    TotalList.insert(TotalList.end(), fEnumResult.TotalListVect.begin(),
                     fEnumResult.TotalListVect.end());
  }
  return {true, std::move(TotalList), {}};
}

template <typename T, typename Tint>
CopositivityEnumResult<Tint>
KernelEnumerateShortVectorInCone(MyMatrix<T> const &eSymmMat,
                                 MyMatrix<Tint> const &TheBasis,
                                 T const &MaxNorm, std::ostream &os) {
  CopositivityConeNode<T, Tint> eNode =
      GetCopositivityConeNode(eSymmMat, TheBasis);
  return KernelEnumerateShortVectorInCone_Node(eSymmMat, eNode, MaxNorm, os);
}

// This is supposed to be a tree version and so faster than
// KernelEnumerateShortVectorInCone The other program is recursive and so has a
// problem with too large level.
//
// ---fSingleTest checks if the cone is adequate for conclusion.
//    If yes, then the conclusion is returned.
// ---fInsert checks if the cone is adequate and do the business (insert vector,
//       increase nbCone, etc.)
//    if it is not a boolean is returned and the cone is further subdivided.
// ---max_nodes is a bound on the number of nodes of the tree that are
//    visited, 0 meaning no bound. When it is reached, std::nullopt is
//    returned.
template <typename T, typename Tint, typename Finsert, typename Ftest>
std::optional<CopositivityTestResult<Tint>>
EnumerateCopositiveShortVector_KernelBudget(
    MyMatrix<T> const &eSymmMat, MyMatrix<Tint> const &InitialBasis,
    Finsert f_insert, Ftest f_test, [[maybe_unused]] std::ostream &os,
    CopositivitySplit const &split, size_t const &max_nodes) {
  using Tnode = CopositivityConeNode<T, Tint>;
  struct DataPair {
    int idx;
    Tnode Node0;
    Tnode Node1;
  };
  std::vector<DataPair> ListPair;
  auto SetValue = [&](int const &pos, DataPair &&ePair) -> void {
    int siz = ListPair.size();
    if (pos == siz) {
      ListPair.push_back(std::move(ePair));
    } else {
      ListPair[pos] = std::move(ePair);
    }
  };
  //
  CopositivityTestResult<Tint> eResult{true, "all ok", {}};
  //
  // The Gram matrix of the root is the only full product of the whole tree.
  Tnode RootNode = GetCopositivityConeNode(eSymmMat, InitialBasis);
  int position = -1;
  auto GetNode = [&]() -> Tnode const & {
    if (position == -1)
      return RootNode;
    int idx = ListPair[position].idx;
    if (idx == 0)
      return ListPair[position].Node0;
    return ListPair[position].Node1;
  };
  auto GoUpNextInTree = [&]() -> bool {
    while (true) {
      if (position == -1)
        return false;
      int idx = ListPair[position].idx;
      if (idx == 0) {
        ListPair[position].idx = 1;
        return true;
      }
      position--;
    }
  };
  auto NextInTree = [&]() -> bool {
    // A reference into ListPair: it stays valid until SetValue below, which
    // is the last use.
    Tnode const &eNode = GetNode();
    MyMatrix<Tint> const &TheBasis = eNode.TheBasis;
    MyMatrix<T> const &eSymmMatB = eNode.eSymmMatB;
    //
    // If we can conclude the computation then we do so.
    //
    CopositivityTestResult<Tint> fResult = f_test(TheBasis, eSymmMatB);
    if (!fResult.test) {
      eResult = fResult;
#ifdef DEBUG_COPOSITIVITY
      os << "COP: TheBasis=\n";
      WriteMatrix(os, TheBasis);
      os << "COP: strNature=" << fResult.strNature << "\n";
      os << "COP: Terminate the tree enumeration\n";
#endif
      return false;
    }
    //
    // If we have vi A vj >= 0 then direct approach works.
    //
    bool testB = f_insert(TheBasis, eSymmMatB);
    if (testB) {
      return GoUpNextInTree();
    }
    //
    // Now doing the split
    //
    std::vector<Tnode> ListNode =
        PairDecomposition(eSymmMat, eSymmMatB, TheBasis, split, eNode.index);
    position++;
    SetValue(position,
             DataPair{0, std::move(ListNode[0]), std::move(ListNode[1])});
    return true;
  };
  size_t n_nodes = 0;
  while (true) {
    if (max_nodes > 0 && n_nodes == max_nodes)
      return std::nullopt;
    n_nodes++;
    bool res = NextInTree();
    if (!res)
      break;
  }
  return eResult;
}

template <typename T, typename Tint, typename Finsert, typename Ftest>
CopositivityTestResult<Tint> EnumerateCopositiveShortVector_Kernel(
    MyMatrix<T> const &eSymmMat, MyMatrix<Tint> const &InitialBasis,
    Finsert f_insert, Ftest f_test, std::ostream &os) {
  std::optional<CopositivityTestResult<Tint>> opt =
      EnumerateCopositiveShortVector_KernelBudget(
          eSymmMat, InitialBasis, f_insert, f_test, os,
          CopositivitySplit::unimodular, 0);
  return *opt;
}

/*
  The test of copositivity by the subdivision tree, run as a race between the
  two kinds of split. The balanced split gives much smaller trees in general,
  but nothing guarantees that it terminates: when the matrix has a zero in the
  interior of a face of a cone, its cones can keep getting closer to the zero
  without ever having it as a ray. The unimodular split is the classical
  algorithm. So the two are run in turn with a doubling budget of nodes:
    balanced(B), unimodular(B), balanced(2B), unimodular(2B), ...
  Both are exact, so the first one that concludes gives the answer. The time
  is at most about 4 times the one of the faster of the two, and the race
  terminates whenever the classical algorithm does.
 */
static const size_t copositivity_race_initial_budget = 1024;

template <typename T, typename Tint, typename Finsert, typename Ftest>
CopositivityTestResult<Tint> EnumerateCopositiveShortVector_Race(
    MyMatrix<T> const &eSymmMat, MyMatrix<Tint> const &InitialBasis,
    Finsert f_insert, Ftest f_test, std::ostream &os) {
  size_t budget = copositivity_race_initial_budget;
  while (true) {
    for (auto const &split :
         {CopositivitySplit::balanced, CopositivitySplit::unimodular}) {
      std::optional<CopositivityTestResult<Tint>> opt =
          EnumerateCopositiveShortVector_KernelBudget(
              eSymmMat, InitialBasis, f_insert, f_test, os, split, budget);
      if (opt) {
#ifdef DEBUG_COPOSITIVITY
        os << "COP: race concluded with split="
           << (split == CopositivitySplit::balanced ? "balanced"
                                                    : "unimodular")
           << " budget=" << budget << "\n";
#endif
        return *opt;
      }
    }
    budget *= 2;
  }
}

// unimodular_tree is whether the direct enumeration of
// EnumerateShortVectorInTreeCone_F may be used, which needs a unimodular
// InitialBasis.
template <typename T, typename Tint>
Tshortest<T, Tint>
CopositiveShortestVector_Kernel(MyMatrix<T> const &eSymmMat,
                                MyMatrix<Tint> const &InitialBasis,
                                bool const &unimodular_tree, std::ostream &os) {
  int n = eSymmMat.rows();
  T MinNorm = MinimumDiagonal(eSymmMat);
#ifdef DEBUG_COPOSITIVITY
  size_t nbCone = 0;
#endif
  std::unordered_set<MyVector<Tint>> TotalListVect_set;
  auto f_insert = [&](MyMatrix<Tint> const &TheBasis,
                      MyMatrix<T> const &eSymmMatB) -> bool {
    bool test = TestCopositivityByPositivityCoeff(eSymmMatB);
    if (!test) {
      return false;
    }
    auto f = [&](MyVector<Tint> const &V, T const &norm) -> void {
      if (norm > 0) {
        if (norm < MinNorm) {
          MinNorm = norm;
          TotalListVect_set.clear();
          TotalListVect_set.insert(V);
        } else {
          if (norm == MinNorm) {
            TotalListVect_set.insert(V);
          }
        }
      }
    };
    EnumerateShortVectorInTreeCone_F(eSymmMat, eSymmMatB, TheBasis, MinNorm,
                                     unimodular_tree, f, os);
#ifdef DEBUG_COPOSITIVITY
    nbCone += 1;
#endif
    return true;
  };
  auto f_test =
      [&](MyMatrix<Tint> const &TheBasis,
          MyMatrix<T> const &eSymmMatB) -> CopositivityTestResult<Tint> {
    return SingleTestStrictCopositivity(eSymmMat, TheBasis, eSymmMatB);
  };
  CopositivityTestResult<Tint> eResult = EnumerateCopositiveShortVector_Kernel(
      eSymmMat, InitialBasis, f_insert, f_test, os);
#ifdef DEBUG_COPOSITIVITY
  os << "COP: nbCone=" << nbCone << "\n";
#endif
#ifdef SANITY_CHECK_COPOSITIVITY
  if (!eResult.test) {
    std::cerr << "COP: We should not have non-copositivity in "
                 "CopositiveShortestVector\n";
    throw TerminalException{1};
  }
#endif
  int nbVect = TotalListVect_set.size();
  int iVect = 0;
  MyMatrix<Tint> SHV(nbVect, n);
  for (auto &eVect : TotalListVect_set) {
    AssignMatrixRow(SHV, iVect, eVect);
    iVect++;
  }
  return {MinNorm, std::move(SHV)};
}

/*
  The maximal stable sets of a graph H on n vertices, as the maximal cliques
  of its complement, by the algorithm of Bron and Kerbosch with the pivot of
  Tomita, Tanaka and Takahashi; there are at most 3^(n/3) of them (Moon and
  Moser). compat[i][j] = 1 if i != j and {i, j} is not an edge of H.
  f_stable is called on each maximal stable set and returns false to stop the
  enumeration; the function returns false if it was stopped.
 */
template <typename Fstable>
bool EnumerateMaximalStableSets(
    std::vector<std::vector<uint8_t>> const &compat, Fstable f_stable) {
  int n = compat.size();
  // R is the current stable set, P the vertices that can extend it, X those
  // that can extend it but were already treated.
  auto bron_kerbosch = [&](auto &self_bk, std::vector<int> &R,
                           std::vector<int> P,
                           std::vector<int> X) -> bool {
    if (P.empty()) {
      if (X.empty())
        return f_stable(R);
      return true;
    }
    // The pivot u maximizes the number of its neighbors in P: those are not
    // branched on.
    int u = -1;
    size_t best = 0;
    auto consider = [&](int w) -> void {
      size_t cnt = 0;
      for (auto &v : P)
        cnt += compat[w][v];
      if (u == -1 || cnt > best) {
        u = w;
        best = cnt;
      }
    };
    for (auto &w : P)
      consider(w);
    for (auto &w : X)
      consider(w);
    std::vector<int> l_branch;
    for (auto &v : P)
      if (compat[u][v] == 0)
        l_branch.push_back(v);
    for (auto &v : l_branch) {
      std::vector<int> Pn, Xn;
      for (auto &w : P)
        if (compat[v][w] == 1)
          Pn.push_back(w);
      for (auto &w : X)
        if (compat[v][w] == 1)
          Xn.push_back(w);
      R.push_back(v);
      if (!self_bk(self_bk, R, std::move(Pn), std::move(Xn)))
        return false;
      R.pop_back();
      P.erase(std::find(P.begin(), P.end(), v));
      X.push_back(v);
    }
    return true;
  };
  std::vector<int> R, P;
  for (int i = 0; i < n; i++)
    P.push_back(i);
  return bron_kerbosch(bron_kerbosch, R, std::move(P), {});
}

/*
  The matrices G = c B with c > 0 and B symmetric with entries in {-1, 0, 1}
  and unit diagonal: returns c, or nothing if G is not of that form.
  Hoffman and Pereira (1973) characterized their copositivity: G is
  copositive if and only if B(i,k) = 1 for every path i - j - k of entries
  B(i,j) = B(j,k) = -1 with i != k. The condition is necessary since
  B[e_i + e_j + e_k] = 2 B(i,k) - 1. It is sufficient by the flat pairs of
  CopositivityReduction: every entry 1 is a flat pair, and on a stable set S
  of the graph of the entries 1 the condition leaves no path of entries -1,
  so those form a matching and G[S] is the direct sum of blocks
  c [[1, -1], [-1, 1]] and c (1), positive semidefinite. The same argument
  gives the minimal zeros of a copositive G: the e_i + e_j with B(i,j) = -1.
 */
template <typename T>
std::optional<T> HoffmanPereiraScale(MyMatrix<T> const &G) {
  int n = G.rows();
  if (n == 0)
    return {};
  T c = G(0, 0);
  if (c <= 0)
    return {};
  for (int i = 0; i < n; i++) {
    if (G(i, i) != c)
      return {};
    for (int j = 0; j < n; j++)
      if (j != i && G(i, j) != 0 && G(i, j) != c && G(i, j) != -c)
        return {};
  }
  return c;
}

/*
  The flat pairs with a rank one rest. Let H be the graph of the flat pairs
  of G (see CopositivityReduction, rule (e)) and suppose that there is a
  vector u > 0 with G(i,j) = -u_i u_j for every pair {i, j}, i != j, that is
  not flat. Then on a stable set S of H

    G[S] = D_S - u_S u_S^T,  D = diag(G(i,i) + u_i^2) > 0,

  which is copositive if and only if it is positive semidefinite (the vector
  D^{-1} u that minimizes it is positive), that is if and only if
  w(S) = sum_{i in S} w_i <= 1 with w_i = u_i^2 / (G(i,i) + u_i^2). So G is
  copositive if and only if the weighted stability number alpha_w(H) is at
  most 1, and strictly copositive if and only if it is below 1: a single
  branch and bound (GRAPH_Stability.h) in place of the enumeration of all
  the maximal stable sets. A stable set S of weight > 1 (>= 1) gives the
  violating vector D_S^{-1} u_S, with G[x] = w(S) (1 - w(S)) for the scaling
  x = D_S^{-1} u_S. For a copositive G the minimal zeros are the D_S^{-1} u_S
  for the stable sets S of weight 1, which are of maximum weight.

  The weights are rational even when u is not: only s_i = u_i^2 is needed.
  On a connected component of the graph N of the non flat pairs, write
  u_v = r_v rho^(e_v) from a root (r = 1, e = 1) with r_j = -G(i,j) / r_i,
  e_j = -e_i along a spanning tree. An edge {i, j} of N with e_i = e_j
  (an odd cycle) forces rho^(2 e) = -G(i,j) / (r_i r_j), a rational; if N is
  bipartite on the component, rho is free and rho = 1 is chosen (the
  decompositions differ by u_v -> rho^(e_v) u_v, which does not change G[S]).
  Then s_v = r_v^2 rho^(2 e_v), and the form is accepted if every edge of N
  has G(i,j) < 0 and G(i,j)^2 = s_i s_j. The ratios u_i / u_k are rational
  on a stable set of H, all its pairs being in N, so the violating vectors
  and the zeros are rational too.

  The matrices t (I + A_Gamma) - J are the case u = 1, w_i = 1 / t: the test
  is alpha(Gamma) <= t. The weighted Motzkin-Straus matrices of Gibbons,
  Hearn, Pardalos and Ramana (1997) are covered as well.
 */
template <typename T> struct FlatRankOneForm {
  // s_i = u_i^2.
  std::vector<T> s;
  // w_i = s_i / (G(i,i) + s_i).
  std::vector<T> weight;
  // The graph H of the flat pairs.
  GraphListAdj H;
};

// compat[i][j] = 1 if i != j and {i, j} is not a flat pair. The diagonal is
// assumed positive.
template <typename T>
std::optional<FlatRankOneForm<T>>
GetFlatRankOneForm(MyMatrix<T> const &G,
                   std::vector<std::vector<uint8_t>> const &compat) {
  int n = G.rows();
  std::vector<T> r(n, T(0));
  std::vector<int> e(n, 0);
  std::vector<T> s(n, T(0));
  for (int root = 0; root < n; root++) {
    if (e[root] != 0)
      continue;
    std::vector<int> l_comp{root};
    r[root] = 1;
    e[root] = 1;
    for (size_t pos = 0; pos < l_comp.size(); pos++) {
      int i = l_comp[pos];
      for (int j = 0; j < n; j++) {
        if (compat[i][j] == 0 || e[j] != 0)
          continue;
        if (G(i, j) >= 0)
          return {};
        r[j] = -G(i, j) / r[i];
        e[j] = -e[i];
        l_comp.push_back(j);
      }
    }
    // rho^2, from an edge of N between two vertices of the same parity.
    T rho2(1);
    bool found = false;
    for (auto &i : l_comp) {
      for (auto &j : l_comp) {
        if (found || compat[i][j] == 0 || e[i] != e[j])
          continue;
        T q = -G(i, j) / (r[i] * r[j]);
        if (q <= 0)
          return {};
        if (e[i] == 1) {
          rho2 = q;
        } else {
          rho2 = 1 / q;
        }
        found = true;
      }
    }
    for (auto &v : l_comp)
      if (e[v] == 1) {
        s[v] = r[v] * r[v] * rho2;
      } else {
        s[v] = r[v] * r[v] / rho2;
      }
  }
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      if (compat[i][j] == 1 && (G(i, j) >= 0 || G(i, j) * G(i, j) != s[i] * s[j]))
        return {};
  std::vector<T> weight(n);
  for (int i = 0; i < n; i++)
    weight[i] = s[i] / (G(i, i) + s[i]);
  GraphListAdj H(n);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      if (j != i && compat[i][j] == 0)
        H.AddAdjacent(i, j);
  return FlatRankOneForm<T>{s, weight, H};
}

// The vector D_S^{-1} u_S, scaled to be rational, for a stable set S of H:
// with k the first element of S, u_i / u_k = -G(i,k) / s_k.
template <typename T>
MyVector<T> FlatRankOneVector(MyMatrix<T> const &G,
                              FlatRankOneForm<T> const &form,
                              std::vector<size_t> const &S) {
  int n = G.rows();
  MyVector<T> x = ZeroVector<T>(n);
  size_t k = S[0];
  for (auto &i : S) {
    T ratio(1);
    if (i != k)
      ratio = -G(i, k) / form.s[k];
    x(i) = ratio / (G(i, i) + form.s[i]);
  }
  return x;
}

/*
  The reductions of the copositive minimum.

  For a strictly copositive G, mu(G) = min { G[v] : v in N^n - {0} } and its
  minimal vectors. Only the reductions of CopositivityReduction that keep the
  lattice carry over (the Schur complement of the pendant vertices does not:
  the minimizing x_i is not an integer, and no diagonal scaling is allowed).

  (b) A non-negative row i: G[v] >= G[v'] with v' the vector v with v_i set
      to zero, and the inequality is strict when v_i > 0 and v' != 0. So
      mu(G) = min(G(i,i), mu(G[-i])), the minimal vectors being those of
      G[-i] and e_i if G(i,i) = mu(G).
  (d) The components of the graph of the negative entries: a vector using
      several components has a value at least the sum of their positive
      minima. So mu(G) is the minimum over the components, with their
      minimal vectors.
  (e) The integral flat pairs, G(i,i) + G(j,j) <= 2 G(i,j). The function
      G[v + s (e_i - e_j)] is concave in s, so on the integer points of the
      segment where v + s (e_i - e_j) >= 0 its minimum is at an end point,
      where v_i = 0 or v_j = 0. With H the graph of those pairs, mu(G) is the
      minimum of mu(G[S]) over the maximal stable sets S of H. If the
      inequality is strict, the function is strictly concave and no minimal
      vector uses both i and j. If it is an equality, the function is affine,
      and a minimal vector v using i and j lies on a segment of minimal
      vectors whose end point has a smaller support. So the minimal vectors
      are obtained from those of the G[S] by the closure: for a minimal
      vector w, an equality pair {i, j} with w_j > 0 and
      G[w + e_i - e_j] = mu(G), all the w + s (e_i - e_j), 1 <= s <= w_j,
      are minimal.

  The matrices t (I + A_Gamma) - J of a graph Gamma with alpha(Gamma) < t
  are the equality case of (e) on the edges of Gamma. On a stable set S of
  size k, Cauchy-Schwarz gives G[v] >= (t - k) ||v||^2 >= k (t - k), with
  equality only for v = 1_S, so mu = min(t - 1, alpha (t - alpha)): for
  alpha < t < alpha + 1 and alpha >= 2, the minimal vectors are the
  indicators of the maximum stable sets of Gamma.

  The reductions work in the coordinates lambda of v = lambda B, so B has to
  be unimodular for the integral points to correspond. f_leaf computes the
  minimum of a matrix with the identity as basis.
 */
template <typename T, typename Tint> struct CopositiveMinimumOutcome {
  T min;
  // The minimal vectors, in the coordinates of the current matrix.
  std::vector<MyVector<Tint>> vectors;
};

template <typename T, typename Tint, typename Fleaf>
CopositiveMinimumOutcome<T, Tint>
CopositiveMinimumReduction(MyMatrix<T> const &G, Fleaf f_leaf) {
  using Toutcome = CopositiveMinimumOutcome<T, Tint>;
  auto principal = [](MyMatrix<T> const &M,
                      std::vector<int> const &S) -> MyMatrix<T> {
    return SelectColumn(SelectRow(M, S), S);
  };
  auto lift_zero = [](MyVector<Tint> const &y, std::vector<int> const &S,
                      int n) -> MyVector<Tint> {
    MyVector<Tint> x = ZeroVector<Tint>(n);
    for (size_t a = 0; a < S.size(); a++)
      x(S[a]) = y(a);
    return x;
  };
  // Merges the outcome of the principal submatrix on S into the current one.
  auto merge = [&](std::optional<Toutcome> &cur, Toutcome const &part,
                   std::vector<int> const &S, int n) -> void {
    if (!cur || part.min < cur->min) {
      Toutcome res{part.min, {}};
      for (auto &y : part.vectors)
        res.vectors.push_back(lift_zero(y, S, n));
      cur = std::move(res);
      return;
    }
    if (part.min == cur->min) {
      for (auto &y : part.vectors)
        cur->vectors.push_back(lift_zero(y, S, n));
    }
  };
  auto unit = [](int n, int i) -> MyVector<Tint> {
    MyVector<Tint> x = ZeroVector<Tint>(n);
    x(i) = 1;
    return x;
  };
  auto solve = [&](auto &self, MyMatrix<T> const &M) -> Toutcome {
    int n = M.rows();
    // (b) The non-negative rows, removed until none is left.
    std::vector<uint8_t> removed(n, 0);
    bool has_removed = false;
    while (true) {
      bool changed = false;
      for (int i = 0; i < n; i++) {
        if (removed[i] == 1)
          continue;
        bool is_nonneg = true;
        for (int j = 0; j < n; j++)
          if (j != i && removed[j] == 0 && M(i, j) < 0)
            is_nonneg = false;
        if (is_nonneg) {
          removed[i] = 1;
          changed = true;
          has_removed = true;
        }
      }
      if (!changed)
        break;
    }
    if (has_removed) {
      std::optional<Toutcome> cur;
      std::vector<int> S;
      for (int i = 0; i < n; i++) {
        if (removed[i] == 0) {
          S.push_back(i);
        } else {
          Toutcome part{M(i, i), {unit(1, 0)}};
          merge(cur, part, {i}, n);
        }
      }
      if (!S.empty())
        merge(cur, self(self, principal(M, S)), S, n);
      return *cur;
    }
    // (d) The components of the graph of the negative entries.
    std::vector<int> comp(n, -1);
    int n_comp = 0;
    for (int i = 0; i < n; i++) {
      if (comp[i] != -1)
        continue;
      std::vector<int> stack{i};
      comp[i] = n_comp;
      while (!stack.empty()) {
        int u = stack.back();
        stack.pop_back();
        for (int v = 0; v < n; v++) {
          if (comp[v] == -1 && M(u, v) < 0) {
            comp[v] = n_comp;
            stack.push_back(v);
          }
        }
      }
      n_comp++;
    }
    if (n_comp > 1) {
      std::optional<Toutcome> cur;
      for (int c = 0; c < n_comp; c++) {
        std::vector<int> S;
        for (int i = 0; i < n; i++)
          if (comp[i] == c)
            S.push_back(i);
        merge(cur, self(self, principal(M, S)), S, n);
      }
      return *cur;
    }
    // (e) The integral flat pairs. compat[i][j] = 1 if i != j and {i, j} is
    // not such a pair: the adjacency of the complement of H.
    std::vector<std::vector<uint8_t>> compat(n, std::vector<uint8_t>(n, 0));
    std::vector<std::pair<int, int>> l_equality;
    size_t n_flat = 0;
    for (int i = 0; i < n; i++) {
      for (int j = i + 1; j < n; j++) {
        T diff = 2 * M(i, j) - M(i, i) - M(j, j);
        if (diff >= 0) {
          n_flat++;
          if (diff == 0)
            l_equality.push_back({i, j});
        } else {
          compat[i][j] = 1;
          compat[j][i] = 1;
        }
      }
    }
    if (n_flat == 0) {
      Tshortest<T, Tint> rec = f_leaf(M);
      Toutcome res{rec.min, {}};
      for (int i = 0; i < rec.SHV.rows(); i++)
        res.vectors.push_back(GetMatrixRow(rec.SHV, i));
      return res;
    }
    std::optional<Toutcome> cur;
    auto f_stable = [&](std::vector<int> const &R) -> bool {
      merge(cur, self(self, principal(M, R)), R, n);
      return true;
    };
    EnumerateMaximalStableSets(compat, f_stable);
    // The closure along the equality pairs.
    std::unordered_set<MyVector<Tint>> set_vect(cur->vectors.begin(),
                                                cur->vectors.end());
    std::vector<MyVector<Tint>> stack(set_vect.begin(), set_vect.end());
    while (!stack.empty()) {
      MyVector<Tint> w = stack.back();
      stack.pop_back();
      for (auto &e_pair : l_equality) {
        for (int dir = 0; dir < 2; dir++) {
          int i = dir == 0 ? e_pair.first : e_pair.second;
          int j = dir == 0 ? e_pair.second : e_pair.first;
          if (w(j) <= 0)
            continue;
          MyVector<Tint> w1 = w;
          w1(i) += 1;
          w1(j) -= 1;
          if (EvaluationQuadForm<T, Tint>(M, w1) != cur->min)
            continue;
          MyVector<Tint> ws = w;
          Tint w_j = w(j);
          for (Tint s = 1; s <= w_j; s++) {
            ws(i) += 1;
            ws(j) -= 1;
            if (set_vect.count(ws) == 0) {
              set_vect.insert(ws);
              stack.push_back(ws);
            }
          }
        }
      }
    }
    return {cur->min, std::vector<MyVector<Tint>>(set_vect.begin(),
                                                  set_vect.end())};
  };
  Toutcome outcome = solve(solve, G);
  // The pieces may give the same vector, for example a unit vector of a
  // vertex in several maximal stable sets.
  std::unordered_set<MyVector<Tint>> set_vect(outcome.vectors.begin(),
                                              outcome.vectors.end());
  outcome.vectors =
      std::vector<MyVector<Tint>>(set_vect.begin(), set_vect.end());
  return outcome;
}

template <typename T, typename Tint>
Tshortest<T, Tint> CopositiveShortestVector(MyMatrix<T> const &eSymmMat,
                                            MyMatrix<Tint> const &InitialBasis,
                                            std::ostream &os) {
#ifdef SANITY_CHECK_COPOSITIVITY
  CopositivityTestResult<Tint> kerResult =
      SearchByZeroInKernelCone<T, Tint>(eSymmMat, InitialBasis, os);
  if (!kerResult.test) {
    std::cerr << "COP: The matrix should not have any non-trivial kernel. "
                 "Inconsistency in the run. A bug to be solved\n";
    throw TerminalException{1};
  }
#endif
  bool unimodular_tree = IsUnimodularBasis<T, Tint>(InitialBasis);
  auto get_result = [&]() -> Tshortest<T, Tint> {
    if (!unimodular_tree)
      return CopositiveShortestVector_Kernel(eSymmMat, InitialBasis, false,
                                             os);
    MyMatrix<T> B = UniversalMatrixConversion<T, Tint>(InitialBasis);
    MyMatrix<T> G = B * eSymmMat * B.transpose();
    auto f_leaf = [&](MyMatrix<T> const &M) -> Tshortest<T, Tint> {
      return CopositiveShortestVector_Kernel(
          M, IdentityMat<Tint>(M.rows()), true, os);
    };
    CopositiveMinimumOutcome<T, Tint> outcome =
        CopositiveMinimumReduction<T, Tint>(G, f_leaf);
    int n = eSymmMat.rows();
    MyMatrix<Tint> SHV(outcome.vectors.size(), n);
    for (size_t iVect = 0; iVect < outcome.vectors.size(); iVect++) {
      MyVector<Tint> V = InitialBasis.transpose() * outcome.vectors[iVect];
      AssignMatrixRow(SHV, iVect, V);
    }
    return {outcome.min, std::move(SHV)};
  };
#ifdef METHOD_COMPARISON_COPOSITIVITY
  MicrosecondTime time;
  Tshortest<T, Tint> result_kernel = CopositiveShortestVector_Kernel(
      eSymmMat, InitialBasis, unimodular_tree, os);
  os << "|COP: CopositiveShortestVector_Kernel|=" << time
     << " min=" << result_kernel.min << " |SHV|=" << result_kernel.SHV.rows()
     << "\n";
#endif
  Tshortest<T, Tint> result = get_result();
#ifdef METHOD_COMPARISON_COPOSITIVITY
  os << "|COP: CopositiveMinimumReduction|=" << time << " min=" << result.min
     << " |SHV|=" << result.SHV.rows() << "\n";
#endif
#ifdef SANITY_CHECK_COPOSITIVITY_EXTENSIVE
  std::cerr << "COP: SANITY_CHECK_COPOSITIVITY_EXTENSIVE, comparing the "
               "reductions and the general enumeration in the cones\n";
  Tshortest<T, Tint> result_gen =
      CopositiveShortestVector_Kernel(eSymmMat, InitialBasis, false, os);
  auto get_set = [](MyMatrix<Tint> const &SHV) -> std::set<MyVector<Tint>> {
    std::set<MyVector<Tint>> eSet;
    for (int i = 0; i < SHV.rows(); i++)
      eSet.insert(GetMatrixRow(SHV, i));
    return eSet;
  };
  if (result.min != result_gen.min ||
      get_set(result.SHV) != get_set(result_gen.SHV)) {
    std::cerr << "COP: the two enumerations disagree, min=" << result.min
              << " / " << result_gen.min << " |SHV|=" << result.SHV.rows()
              << " / " << result_gen.SHV.rows() << "\n";
    throw TerminalException{1};
  }
  std::cerr << "COP: SANITY_CHECK_COPOSITIVITY_EXTENSIVE, done\n";
#endif
  return result;
}

template <typename T, typename Tint>
CopositivityEnumResult<Tint>
EnumerateCopositiveShortVector_V2(MyMatrix<T> const &eSymmMat,
                                  MyMatrix<Tint> const &InitialBasis,
                                  T const &MaxNorm, std::ostream &os) {
  CopositivityTestResult<Tint> kerResult =
      SearchByZeroInKernelCone<T, Tint>(eSymmMat, InitialBasis, os);
  if (!kerResult.test) {
    return {false, {}, kerResult};
  }
  bool unimodular_tree = IsUnimodularBasis<T, Tint>(InitialBasis);
  std::unordered_set<MyVector<Tint>> TotalListVect_set;
  auto f_insert = [&](MyMatrix<Tint> const &TheBasis,
                      MyMatrix<T> const &eSymmMatB) -> bool {
    bool test = TestCopositivityByPositivityCoeff(eSymmMatB);
    if (!test)
      return false;
    auto f = [&](MyVector<Tint> const &V,
                 [[maybe_unused]] T const &norm) -> void {
      TotalListVect_set.insert(V);
    };
    EnumerateShortVectorInTreeCone_F(eSymmMat, eSymmMatB, TheBasis, MaxNorm,
                                     unimodular_tree, f, os);
    return true;
  };
  auto f_test =
      [&](MyMatrix<Tint> const &TheBasis,
          MyMatrix<T> const &eSymmMatB) -> CopositivityTestResult<Tint> {
    return SingleTestStrictCopositivity(eSymmMat, TheBasis, eSymmMatB);
  };
  CopositivityTestResult<Tint> eResult = EnumerateCopositiveShortVector_Kernel(
      eSymmMat, InitialBasis, f_insert, f_test, os);
  if (!eResult.test) {
    return {false, {}, eResult};
  }
  std::vector<MyVector<Tint>> TotalListVect;
  for (auto &eVect : TotalListVect_set)
    TotalListVect.push_back(eVect);
  return {true, std::move(TotalListVect), eResult};
}

template <typename Tint> struct ResultListCone {
  bool test;
  std::vector<MyMatrix<Tint>> ListCone;
};

template <typename T, typename Tint>
ResultListCone<Tint>
EnumerateListConeCopositive(MyMatrix<T> const &eSymmMat,
                            MyMatrix<Tint> const &InitialBasis,
                            std::ostream &os) {
  CopositivityTestResult<Tint> kerResult =
      SearchByZeroInKernelCone<T, Tint>(eSymmMat, InitialBasis, os);
  if (!kerResult.test) {
    return {false, {}};
  }
  std::vector<MyMatrix<Tint>> ListCone;
  auto f_insert = [&](MyMatrix<Tint> const &TheBasis,
                      MyMatrix<T> const &eSymmMatB) -> bool {
    bool test = TestCopositivityByPositivityCoeff(eSymmMatB);
    if (!test)
      return false;
    ListCone.push_back(TheBasis);
    return true;
  };
  auto f_test =
      [&](MyMatrix<Tint> const &TheBasis,
          MyMatrix<T> const &eSymmMatB) -> CopositivityTestResult<Tint> {
    return SingleTestStrictCopositivity(eSymmMat, TheBasis, eSymmMatB);
  };
  CopositivityTestResult<Tint> eResult = EnumerateCopositiveShortVector_Kernel(
      eSymmMat, InitialBasis, f_insert, f_test, os);
  if (!eResult.test) {
    return {false, {}};
  }
  return {true, std::move(ListCone)};
}

/*
  The subdivision tree of the copositivity tests.

  Every decision taken along the tree is the sign of an entry of
  TheBasis * eSymmMat * TheBasis^T, or a comparison between two products of
  such entries. All of them are unchanged when eSymmMat is multiplied by a
  positive scalar, so the tree does not have to run over the field: the matrix
  is scaled once to an integral one and every node then works over the
  underlying ring. The certificate vector that comes out is integral and does
  not depend on the scaling either.
 */
template <typename Tmat, typename Tint, typename Fsingle>
CopositivityTestResult<Tint>
KernelTestCopositivity(MyMatrix<Tmat> const &eSymmMat,
                       MyMatrix<Tint> const &InitialBasis, Fsingle f_single,
                       std::ostream &os) {
  int n = eSymmMat.rows();
#ifdef DEBUG_COPOSITIVITY
  size_t nbCone = 0;
#endif
  auto f_insert = [&]([[maybe_unused]] MyMatrix<Tint> const &TheBasis,
                      MyMatrix<Tmat> const &eSymmMatB) -> bool {
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++)
        if (eSymmMatB(i, j) < 0)
          return false;
#ifdef DEBUG_COPOSITIVITY
    nbCone++;
#endif
    return true;
  };
  auto f_test =
      [&](MyMatrix<Tint> const &TheBasis,
          MyMatrix<Tmat> const &eSymmMatB) -> CopositivityTestResult<Tint> {
    return f_single(eSymmMat, TheBasis, eSymmMatB);
  };
  CopositivityTestResult<Tint> eResult = EnumerateCopositiveShortVector_Race(
      eSymmMat, InitialBasis, f_insert, f_test, os);
#ifdef DEBUG_COPOSITIVITY
  os << "COP: nbCone=" << nbCone << "\n";
#endif
  return eResult;
}

// Runs the tree over the underlying ring when the type allows it.
template <typename T, typename Tint, typename Fsingle>
CopositivityTestResult<Tint>
RunCopositivityTree(MyMatrix<T> const &eSymmMat,
                    MyMatrix<Tint> const &InitialBasis, Fsingle f_single,
                    std::ostream &os) {
  if constexpr (is_implementation_of_Q<T>::value) {
    using Tring = typename underlying_ring<T>::ring_type;
    MyMatrix<Tring> eSymmMat_ring =
        RemoveFractionMatrixPlusCoeffRing(eSymmMat).TheMat;
    return KernelTestCopositivity(eSymmMat_ring, InitialBasis, f_single, os);
  } else {
    return KernelTestCopositivity(eSymmMat, InitialBasis, f_single, os);
  }
}

/*
  The number of cutting plane rounds granted to the SPN criterion. Only used
  by the callers that opt into it, see TestCopositivity_SPN below.
 */
static const size_t spn_max_iter_copositivity = 50;

/*
  A splitting Q = P + N with P positive semidefinite and N entrywise
  non-negative makes Q copositive, since P[x] >= 0 always and N[x] >= 0 for
  x >= 0. It is a sufficient criterion only, failing from n = 5 on, so only a
  success concludes: neither a proof that no splitting exists nor an
  inconclusive search says anything about copositivity.

  This is deliberately not called by TestCopositivity. The separation of the
  cutting plane loop goes through GetShortIntegralVector, whose cost is not
  bounded by the dimension, and on badly scaled rational input it can exceed
  by orders of magnitude the subdivision the criterion is meant to shortcut.
  A 5x5 matrix of Strekelj and Zalar, whose last entry is
  1373628701/353935575, needs more than 200 seconds for a single separation
  while its whole copositivity test takes a fraction of a second.
  Until the separation has a cost bounded by the dimension, the criterion is
  offered to the callers that want it rather than imposed on all of them.
 */
template <typename T, typename Tint>
std::optional<CopositivityTestResult<Tint>>
TestCopositivity_SPN(MyMatrix<T> const &eSymmMat, size_t const &max_iter,
                     std::ostream &os) {
  ResultSPN<T> spn = SearchSPNdecomposition<T, Tint>(eSymmMat, max_iter, os);
  if (spn.status != SPNstatus::decomposition_found) {
    return {};
  }
#ifdef SANITY_CHECK_COPOSITIVITY
  if (!CheckSPNdecomposition(eSymmMat, spn, os)) {
    std::cerr << "COP: the SPN decomposition returned is not valid\n";
    throw TerminalException{1};
  }
#endif
  CopositivityTestResult<Tint> result{true, "SPN decomposition", {}};
  return result;
}

// The sufficient criteria that are cheap compared to the tree, for the
// copositivity on the cone spanned by the rows of InitialBasis. The
// non-negativity of the coefficients is the one of the Gram matrix of the
// basis; the positive semidefiniteness does not depend on the cone.
template <typename T, typename Tint>
std::optional<CopositivityTestResult<Tint>>
QuickCopositivityCertificate(MyMatrix<T> const &eSymmMat,
                             MyMatrix<Tint> const &InitialBasis,
                             std::ostream &os) {
  if (TestCopositivityByPositivityCoeff(
          GetCopositivityConeNode(eSymmMat, InitialBasis).eSymmMatB)) {
    CopositivityTestResult<Tint> result{true, "positive coeff", {}};
    return result;
  }
  if (IsPositiveSemiDefinite(eSymmMat, os)) {
    CopositivityTestResult<Tint> result{true, "positive semidefinite", {}};
    return result;
  }
  return {};
}

template <typename T, typename Tint>
std::optional<CopositivityTestResult<Tint>>
QuickStrictCopositivityCertificate(MyMatrix<T> const &eSymmMat,
                                   std::ostream &os) {
  // A positive definite matrix is strictly positive on every non-zero
  // vector, so in particular on the cone spanned by InitialBasis. This is the
  // case of the starting matrix A_n/2 of the CP walk and of the matrices near
  // it.
  if (IsPositiveDefinite(eSymmMat, os)) {
    CopositivityTestResult<Tint> result{true, "positive definite", {}};
    return result;
  }
  return {};
}

template <typename T, typename Tint>
CopositivityTestResult<Tint>
TestCopositivity_Tree(MyMatrix<T> const &eSymmMat,
                      MyMatrix<Tint> const &InitialBasis, std::ostream &os) {
  std::optional<CopositivityTestResult<Tint>> opt =
      QuickCopositivityCertificate<T, Tint>(eSymmMat, InitialBasis, os);
  if (opt)
    return *opt;
  auto f_single = [](auto const &M, MyMatrix<Tint> const &TheBasis,
                     auto const &eSymmMatB) -> CopositivityTestResult<Tint> {
    return SingleTestCopositivity<typename std::decay_t<decltype(M)>::Scalar,
                                  Tint>(M, TheBasis, eSymmMatB);
  };
  return RunCopositivityTree(eSymmMat, InitialBasis, f_single, os);
}

template <typename T, typename Tint>
CopositivityTestResult<Tint>
TestStrictCopositivity_Tree(MyMatrix<T> const &eSymmMat,
                            MyMatrix<Tint> const &InitialBasis,
                            std::ostream &os) {
  std::optional<CopositivityTestResult<Tint>> opt =
      QuickStrictCopositivityCertificate<T, Tint>(eSymmMat, os);
  if (opt)
    return *opt;
  auto f_single = [](auto const &M, MyMatrix<Tint> const &TheBasis,
                     auto const &eSymmMatB) -> CopositivityTestResult<Tint> {
    return SingleTestStrictCopositivity<
        typename std::decay_t<decltype(M)>::Scalar, Tint>(M, TheBasis,
                                                          eSymmMatB);
  };
  return RunCopositivityTree(eSymmMat, InitialBasis, f_single, os);
}

/*
  The reductions of the copositivity tests.

  Let G = B A B^T, with B the basis whose rows span the cone, so that the
  copositivity of A on that cone is the copositivity of G on the non-negative
  orthant. The following rules reduce the (strict) copositivity of G to the
  one of smaller matrices, and are applied recursively to those, the tree
  running only on the matrices that none of them reduces. Every rule keeps
  the strict copositivity as well, and carries a violating vector of the
  smaller matrix back to G.

  (a) The diagonal. A negative diagonal entry (or a zero one for the strict
      copositivity) is a violation e_i. A zero diagonal entry G(i,i) with a
      negative G(i,j) is one as well: x_i = G(j,j) + 1, x_j = -2 G(i,j) gives
      G[x] = -4 G(i,j)^2.
  (b) The non-negative rows. If G(i,j) >= 0 for all j != i, then
      G[x] >= G[x'] with x' the vector x with x_i set to zero, and
      G[x] = G(i,i) x_i^2 > 0 when x' = 0 (strict case, G(i,i) > 0). So i can
      be removed.
  (c) The pendant vertices. If the only non-zero off-diagonal entry of row i
      is G(i,j) < 0, the minimum over x_i >= 0 is reached at
      x_i = -G(i,j) x_j / G(i,i) and G[x] >= G'[x'] with G' the matrix G
      without i and with G(j,j) replaced by G(j,j) - G(i,j)^2 / G(i,i): the
      Schur complement. This is the linear-time test of the matrices whose
      graph of non-zero entries is a forest (Ikramov), and of the
      tridiagonal ones (Bomze).
  (d) The connected components of the graph of the negative entries. The
      terms G(i,j) x_i x_j between two components are non-negative, so G is
      copositive if and only if its principal submatrix on each component is.
  (e) The flat pairs. A pair {i, j} is flat if G(i,j) > 0 and
      G(i,j)^2 >= G(i,i) G(j,j). For x >= 0 and a flat pair, there are
      a, b > 0 with a^2 G(i,i) + b^2 G(j,j) <= 2 a b G(i,j) (the inequality of
      the arithmetic and geometric means), so the function
      s -> G[x + s (a e_i - b e_j)] is concave. On the segment where
      x + s (a e_i - b e_j) >= 0 it takes its minimum at an end point, where
      x_i = 0 or x_j = 0, and that end point is non-zero when x is.
      Repeating, every x >= 0, x != 0 can be replaced by a non-zero vector
      y >= 0 with G[y] <= G[x] whose support contains no flat pair. Hence,
      with H the graph of the flat pairs, G is copositive if and only if G[S]
      is copositive for every maximal stable set S of H. Those are the
      maximal cliques of the complement of H, enumerated by the algorithm of
      Bron and Kerbosch with the pivot of Tomita, Tanaka and Takahashi;
      there are at most 3^(n/3) of them (Moon and Moser). The enumeration
      stops at the first S for which G[S] is not copositive.
  (f) The matrices c B with B of entries in {-1, 0, 1} and unit diagonal,
      decided in time O(n^3) by the criterion of Hoffman and Pereira (see
      HoffmanPereiraScale), instead of the enumeration of the stable sets of
      (e). It is tried after (b), before (c).
  (g) The flat pairs with a rank one rest, G(i,j) = -u_i u_j for the pairs
      that are not flat: by (e), a weighted stable set problem on the graph
      of the flat pairs (see GetFlatRankOneForm), decided by one branch and
      bound instead of the enumeration of the maximal stable sets. It is
      tried just before that enumeration, and also applies when there is no
      flat pair.

  The matrices of the stability number, t (I + A_Gamma) - J for a graph Gamma
  with alpha(Gamma) <= t, are the extreme case of (e): the flat pairs are the
  edges of Gamma, and on a stable set S of Gamma the matrix is t I - J, which
  is copositive if and only if t >= |S|. The tree alone needs 4 seconds for
  the Paley graph on 13 vertices and more than 10 minutes for the cycle C13.

  On a matrix that none of the rules reduces, a continuous local search
  (ContinuousViolationSearch, in CopositivityLocalSearch.h) looks for a
  violation before the tree is run; a violation found is checked exactly.

  The violating vectors are carried as rational vectors in the coordinates of
  the current matrix, and made integral at the end. f_leaf runs the test on a
  matrix with the identity as basis.
 */
template <typename T, typename Tint> struct CopositivityReductionOutcome {
  // The violating vector, empty if the matrix is (strictly) copositive.
  std::optional<MyVector<T>> violation;
  // The criterion that concluded.
  std::string nature;
};

template <typename T, typename Tint, typename Fleaf>
CopositivityTestResult<Tint>
CopositivityReduction(MyMatrix<T> const &eSymmMat,
                      MyMatrix<Tint> const &InitialBasis, bool const &strict,
                      Fleaf f_leaf, [[maybe_unused]] std::ostream &os) {
  static_assert(is_ring_field<T>::value,
                "CopositivityReduction: the Schur complement of the pendant "
                "vertices needs a field");
  using Toutcome = CopositivityReductionOutcome<T, Tint>;
  std::string const nature_reduction = "copositivity reductions";
  auto principal = [](MyMatrix<T> const &G,
                      std::vector<int> const &S) -> MyMatrix<T> {
    return SelectColumn(SelectRow(G, S), S);
  };
  // The vector of the principal submatrix on S, padded with zeros.
  auto lift_zero = [](MyVector<T> const &y, std::vector<int> const &S,
                      int n) -> MyVector<T> {
    MyVector<T> x = ZeroVector<T>(n);
    for (size_t a = 0; a < S.size(); a++)
      x(S[a]) = y(a);
    return x;
  };
  auto solve = [&](auto &self, MyMatrix<T> const &G) -> Toutcome {
    int n = G.rows();
    // (a) The diagonal.
    for (int i = 0; i < n; i++) {
      if (G(i, i) < 0 || (strict && G(i, i) == 0)) {
        MyVector<T> x = ZeroVector<T>(n);
        x(i) = 1;
        return {x, "Not Positive diag"};
      }
    }
    for (int i = 0; i < n; i++) {
      if (G(i, i) == 0) {
        for (int j = 0; j < n; j++) {
          if (G(i, j) < 0) {
            MyVector<T> x = ZeroVector<T>(n);
            x(i) = G(j, j) + 1;
            x(j) = -2 * G(i, j);
            return {x, "zero diagonal with a negative entry"};
          }
        }
      }
    }
    // (b) The non-negative rows, removed until none is left.
    std::vector<uint8_t> removed(n, 0);
    bool has_removed = false;
    while (true) {
      bool changed = false;
      for (int i = 0; i < n; i++) {
        if (removed[i] == 1)
          continue;
        bool is_nonneg = true;
        for (int j = 0; j < n; j++)
          if (j != i && removed[j] == 0 && G(i, j) < 0)
            is_nonneg = false;
        if (is_nonneg) {
          removed[i] = 1;
          changed = true;
          has_removed = true;
        }
      }
      if (!changed)
        break;
    }
    if (has_removed) {
      std::vector<int> S;
      for (int i = 0; i < n; i++)
        if (removed[i] == 0)
          S.push_back(i);
      if (S.empty())
        return {{}, nature_reduction};
      Toutcome res = self(self, principal(G, S));
      if (res.violation)
        return {lift_zero(*res.violation, S, n), res.nature};
      return {{}, nature_reduction};
    }
    // Every row has a negative entry from now on, so n >= 2 and the
    // diagonal is positive by (a).
    // (f) The {-1, 0, 1} matrices, by the criterion of Hoffman and Pereira.
    if (std::optional<T> opt_c = HoffmanPereiraScale(G)) {
      T const &c = *opt_c;
      auto sum_units = [&](std::vector<int> const &l_idx) -> MyVector<T> {
        MyVector<T> x = ZeroVector<T>(n);
        for (auto &i : l_idx)
          x(i) = 1;
        return x;
      };
      for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
          if (i == j || G(i, j) != -c)
            continue;
          // A zero e_i + e_j: not strictly copositive.
          if (strict)
            return {sum_units({i, j}), "Hoffman-Pereira zero"};
          for (int k = i + 1; k < n; k++)
            if (k != j && G(j, k) == -c && G(i, k) != c)
              return {sum_units({i, j, k}), "Hoffman-Pereira path"};
        }
      }
      return {{}, "Hoffman-Pereira criterion"};
    }
    // (c) A pendant vertex.
    for (int i = 0; i < n; i++) {
      int j_found = -1;
      int n_nonzero = 0;
      for (int j = 0; j < n; j++) {
        if (j != i && G(i, j) != 0) {
          n_nonzero++;
          j_found = j;
        }
      }
      if (n_nonzero == 1) {
        int j = j_found;
        std::vector<int> S;
        for (int k = 0; k < n; k++)
          if (k != i)
            S.push_back(k);
        int j_red = j < i ? j : j - 1;
        MyMatrix<T> Gred = principal(G, S);
        Gred(j_red, j_red) -= G(i, j) * G(i, j) / G(i, i);
        Toutcome res = self(self, Gred);
        if (res.violation) {
          MyVector<T> x = lift_zero(*res.violation, S, n);
          x(i) = -G(i, j) * x(j) / G(i, i);
          return {x, res.nature};
        }
        return {{}, nature_reduction};
      }
    }
    // (d) The components of the graph of the negative entries.
    std::vector<int> comp(n, -1);
    int n_comp = 0;
    for (int i = 0; i < n; i++) {
      if (comp[i] != -1)
        continue;
      std::vector<int> stack{i};
      comp[i] = n_comp;
      while (!stack.empty()) {
        int u = stack.back();
        stack.pop_back();
        for (int v = 0; v < n; v++) {
          if (comp[v] == -1 && G(u, v) < 0) {
            comp[v] = n_comp;
            stack.push_back(v);
          }
        }
      }
      n_comp++;
    }
    if (n_comp > 1) {
      for (int c = 0; c < n_comp; c++) {
        std::vector<int> S;
        for (int i = 0; i < n; i++)
          if (comp[i] == c)
            S.push_back(i);
        Toutcome res = self(self, principal(G, S));
        if (res.violation)
          return {lift_zero(*res.violation, S, n), res.nature};
      }
      return {{}, nature_reduction};
    }
    // (e) The flat pairs. compat[i][j] = 1 if i != j and {i, j} is not a
    // flat pair: the adjacency of the complement of H.
    std::vector<std::vector<uint8_t>> compat(n, std::vector<uint8_t>(n, 0));
    size_t n_flat = 0;
    for (int i = 0; i < n; i++) {
      for (int j = i + 1; j < n; j++) {
        T const &b = G(i, j);
        if (b > 0 && b * b >= G(i, i) * G(j, j)) {
          n_flat++;
        } else {
          compat[i][j] = 1;
          compat[j][i] = 1;
        }
      }
    }
    // (g) The flat pairs with a rank one rest: a weighted stable set.
    if (std::optional<FlatRankOneForm<T>> opt_form =
            GetFlatRankOneForm(G, compat)) {
      FlatRankOneForm<T> const &form = *opt_form;
      std::string const nature_rank_one = "flat pairs with a rank one rest";
      T one(1);
      if (strict) {
        WeightedStableSet<T> res =
            GRAPH_MaximumWeightStableSet(form.H, form.weight, os);
        if (res.weight >= one)
          return {FlatRankOneVector(G, form, res.set), nature_rank_one};
        return {{}, nature_rank_one};
      }
      std::optional<WeightedStableSet<T>> opt_set =
          GRAPH_StableSetOfWeightAbove(form.H, form.weight, one, os);
      if (opt_set)
        return {FlatRankOneVector(G, form, opt_set->set), nature_rank_one};
      return {{}, nature_rank_one};
    }
    if (n_flat > 0) {
      std::optional<Toutcome> failure;
      auto test_stable_set = [&](std::vector<int> const &S) -> bool {
        Toutcome res = self(self, principal(G, S));
        if (!res.violation)
          return true;
        failure = Toutcome{lift_zero(*res.violation, S, n), res.nature};
        return false;
      };
      if (!EnumerateMaximalStableSets(compat, test_stable_set))
        return *failure;
      return {{}, nature_reduction};
    }
    // No rule applies: a continuous search for a violation, then the tree.
    if (std::optional<MyVector<T>> opt = ContinuousViolationSearch(G, strict, os))
      return {*opt, "continuous local search"};
    CopositivityTestResult<Tint> res = f_leaf(G, IdentityMat<Tint>(n));
    if (res.test)
      return {{}, res.strNature};
    return {UniversalVectorConversion<T, Tint>(res.eVectResult1),
            res.strNature};
  };
  MyMatrix<T> B = UniversalMatrixConversion<T, Tint>(InitialBasis);
  MyMatrix<T> G = B * eSymmMat * B.transpose();
  // The continuous search on the whole matrix first: on the matrices that
  // are not copositive, it may conclude before the reductions, whose
  // enumeration of the stable sets can be long.
  std::optional<MyVector<T>> opt_ls = ContinuousViolationSearch(G, strict, os);
  Toutcome outcome = opt_ls ? Toutcome{*opt_ls, "continuous local search"}
                            : solve(solve, G);
  if (!outcome.violation) {
    CopositivityTestResult<Tint> result{true, outcome.nature, {}};
    return result;
  }
  MyVector<Tint> lambda =
      UniversalVectorConversion<Tint, T>(RemoveFractionVector(*outcome.violation));
  int n = eSymmMat.rows();
  MyVector<Tint> V = ZeroVector<Tint>(n);
  for (int a = 0; a < n; a++)
    for (int c = 0; c < n; c++)
      V(c) += lambda(a) * InitialBasis(a, c);
#ifdef SANITY_CHECK_COPOSITIVITY
  for (int a = 0; a < n; a++) {
    if (lambda(a) < 0) {
      std::cerr << "COP: CopositivityReduction, the violating vector is not "
                   "in the cone\n";
      throw TerminalException{1};
    }
  }
  T val = EvaluationQuadForm<T, Tint>(eSymmMat, V);
  if (val > 0 || (!strict && val == 0) || IsZeroVector(V)) {
    std::cerr << "COP: CopositivityReduction, the violating vector has value "
              << val << " strict=" << strict << "\n";
    throw TerminalException{1};
  }
#endif
  CopositivityTestResult<Tint> result{false, outcome.nature, V};
  return result;
}

template <typename T, typename Tint>
CopositivityTestResult<Tint>
TestCopositivity(MyMatrix<T> const &eSymmMat,
                 MyMatrix<Tint> const &InitialBasis, std::ostream &os) {
  std::optional<CopositivityTestResult<Tint>> opt =
      QuickCopositivityCertificate<T, Tint>(eSymmMat, InitialBasis, os);
  if (opt)
    return *opt;
  auto f_leaf = [&](MyMatrix<T> const &M,
                    MyMatrix<Tint> const &Basis) -> CopositivityTestResult<Tint> {
    return TestCopositivity_Tree(M, Basis, os);
  };
#ifdef METHOD_COMPARISON_COPOSITIVITY
  MicrosecondTime time;
  CopositivityTestResult<Tint> res_tree =
      TestCopositivity_Tree(eSymmMat, InitialBasis, os);
  os << "|COP: TestCopositivity_Tree|=" << time << " test=" << res_tree.test
     << "\n";
#endif
  CopositivityTestResult<Tint> res =
      CopositivityReduction(eSymmMat, InitialBasis, false, f_leaf, os);
#ifdef METHOD_COMPARISON_COPOSITIVITY
  os << "|COP: CopositivityReduction|=" << time << " test=" << res.test << "\n";
#endif
  return res;
}

template <typename T, typename Tint>
CopositivityTestResult<Tint>
TestStrictCopositivity(MyMatrix<T> const &eSymmMat,
                       MyMatrix<Tint> const &InitialBasis, std::ostream &os) {
  std::optional<CopositivityTestResult<Tint>> opt =
      QuickStrictCopositivityCertificate<T, Tint>(eSymmMat, os);
  if (opt)
    return *opt;
  auto f_leaf = [&](MyMatrix<T> const &M,
                    MyMatrix<Tint> const &Basis) -> CopositivityTestResult<Tint> {
    return TestStrictCopositivity_Tree(M, Basis, os);
  };
#ifdef METHOD_COMPARISON_COPOSITIVITY
  MicrosecondTime time;
  CopositivityTestResult<Tint> res_tree =
      TestStrictCopositivity_Tree(eSymmMat, InitialBasis, os);
  os << "|COP: TestStrictCopositivity_Tree|=" << time
     << " test=" << res_tree.test << "\n";
#endif
  CopositivityTestResult<Tint> res =
      CopositivityReduction(eSymmMat, InitialBasis, true, f_leaf, os);
#ifdef METHOD_COMPARISON_COPOSITIVITY
  os << "|COP: CopositivityReduction strict|=" << time << " test=" << res.test
     << "\n";
#endif
  return res;
}

/*
  The minimal zeros of a copositive matrix.

  A zero of a copositive A is a vector x >= 0, x != 0 with A[x] = 0. It is
  minimal if no zero has a support strictly contained in its own. For a zero
  x of support I, x_I is a minimum of A_I in the interior of the orthant of
  I, so A_I x_I = 0 and A_I is positive semidefinite; conversely every
  x_I > 0 in the kernel of a positive semidefinite A_I is a zero. Hence I is
  the support of a minimal zero if and only if A_I is positive semidefinite
  with a kernel of dimension one spanned by a positive vector (a kernel of
  larger dimension contains a zero of smaller support), and that zero is
  unique up to scaling (Hildebrand). They are finitely many.

  The leaf. For the support J of a minimal zero and k its largest index,
  A_{J - k} is positive definite: a kernel vector of it, extended by 0, would
  be a zero of A_J vanishing at k. So the depth first search over the sets I
  of increasing indices with A_I positive definite, which keeps the inverse
  of A_I, finds every minimal zero once, as I + {k} with k > max(I), the
  Schur complement s = A(k,k) - b^T A_I^{-1} b of b = A_{I,k} being zero and
  w = A_I^{-1} b being negative: the zero is (-w, 1). Its cost is the number
  of positive definite principal submatrices.

  The reductions, for a copositive G. They are those of CopositivityReduction:
  (b) A non-negative row i: if G(i,i) > 0, then G[x] >= G(i,i) x_i^2 shows
      that i is in the support of no zero; if G(i,i) = 0, e_i is a minimal
      zero and the other minimal zeros are those of G[-i].
  (c) A pendant vertex i, the only non-zero off-diagonal entry of its row
      being G(i,j) < 0: G[x] = G(i,i) (x_i + G(i,j) x_j / G(i,i))^2 + G'[x']
      with G' the Schur complement, so the zeros of G are the lifts of those
      of G' with x_i = -G(i,j) x_j / G(i,i), a bijection that keeps the
      inclusions of the supports. This rule carries over to the zeros,
      unlike to the copositive minimum.
  (d) The components of the graph of the negative entries: a zero is a sum
      of zeros of the components, so a minimal zero lies in one of them.
  (e) The flat pairs, G(i,j) > 0 and G(i,j)^2 >= G(i,i) G(j,j). The diagonal
      is positive after (b). If a zero x has x_i, x_j > 0, take
      d = a e_i - b e_j with a = sqrt(G(j,j)) and b = sqrt(G(i,i)): the
      function s -> G[x + s d] is non-negative near 0 where it vanishes, so
      G[d] >= 0, while G[d] = 2 b a (b a - G(i,j)) <= 0. For a strict
      inequality this is a contradiction. For an equality the function is
      zero on the segment where x + s d >= 0, whose end point is a zero
      (non-zero as the diagonal is positive) of smaller support. So the
      supports of the minimal zeros are stable sets of the graph H of the
      flat pairs, and the minimal zeros of G are those of the G[S] for the
      maximal stable sets S of H.
  (f) The matrices c B with B of entries in {-1, 0, 1} and unit diagonal: the
      minimal zeros are the e_i + e_j with B(i,j) = -1 (see
      HoffmanPereiraScale).
  (g) The flat pairs with a rank one rest: on a maximal stable set S of H,
      G[S] = D_S - u_S u_S^T is singular exactly when w(S) = 1, with the
      kernel spanned by D_S^{-1} u_S > 0. So the minimal zeros are the
      D_S^{-1} u_S for the stable sets of weight 1 (see GetFlatRankOneForm).

  The matrices t (I + A_Gamma) - J at t = alpha(Gamma) are the case of (e):
  on a maximal stable set S, the matrix alpha I - J is positive semidefinite
  if |S| = alpha, singular with the kernel spanned by 1_S, and positive
  definite if |S| < alpha. So the minimal zeros are the indicators of the
  maximum stable sets (de Klerk and Pasechnik).
 */
template <typename Tint> struct CopositiveZerosResult {
  bool is_copositive;
  // If the matrix is not copositive, a vector v >= 0 with A[v] < 0.
  MyVector<Tint> violation;
  // The minimal zeros as primitive integral vectors, sorted.
  std::vector<MyVector<Tint>> zeros;
};

template <typename T>
std::vector<MyVector<T>> CopositiveMinimalZerosLeaf(MyMatrix<T> const &G) {
  int n = G.rows();
  std::vector<MyVector<T>> l_zero;
  std::vector<int> I;
  auto dfs = [&](auto &self, MyMatrix<T> const &Ainv) -> void {
    int m = I.size();
    int k_start = m == 0 ? 0 : I.back() + 1;
    MyVector<T> b(m), w(m);
    for (int k = k_start; k < n; k++) {
      for (int a = 0; a < m; a++)
        b(a) = G(I[a], k);
      T s = G(k, k);
      for (int a = 0; a < m; a++) {
        T val(0);
        for (int c = 0; c < m; c++)
          val += Ainv(a, c) * b(c);
        w(a) = val;
        s -= b(a) * val;
      }
      if (s > 0) {
        MyMatrix<T> AinvN(m + 1, m + 1);
        for (int a = 0; a < m; a++) {
          for (int c = 0; c < m; c++)
            AinvN(a, c) = Ainv(a, c) + w(a) * w(c) / s;
          AinvN(a, m) = -w(a) / s;
          AinvN(m, a) = -w(a) / s;
        }
        AinvN(m, m) = 1 / s;
        I.push_back(k);
        self(self, AinvN);
        I.pop_back();
      } else if (s == 0) {
        bool is_negative = true;
        for (int a = 0; a < m; a++)
          if (w(a) >= 0)
            is_negative = false;
        if (is_negative) {
          MyVector<T> x = ZeroVector<T>(n);
          for (int a = 0; a < m; a++)
            x(I[a]) = -w(a);
          x(k) = 1;
          l_zero.push_back(x);
        }
      }
    }
  };
  dfs(dfs, MyMatrix<T>(0, 0));
  return l_zero;
}

template <typename T, typename Fleaf>
std::vector<MyVector<T>>
CopositiveMinimalZerosReduction(MyMatrix<T> const &G, Fleaf f_leaf,
                                [[maybe_unused]] std::ostream &os) {
  static_assert(is_ring_field<T>::value,
                "CopositiveMinimalZerosReduction: the Schur complement of "
                "the pendant vertices needs a field");
  using Tlist = std::vector<MyVector<T>>;
  auto principal = [](MyMatrix<T> const &M,
                      std::vector<int> const &S) -> MyMatrix<T> {
    return SelectColumn(SelectRow(M, S), S);
  };
  auto lift_zero = [](MyVector<T> const &y, std::vector<int> const &S,
                      int n) -> MyVector<T> {
    MyVector<T> x = ZeroVector<T>(n);
    for (size_t a = 0; a < S.size(); a++)
      x(S[a]) = y(a);
    return x;
  };
  auto solve = [&](auto &self, MyMatrix<T> const &M) -> Tlist {
    int n = M.rows();
    Tlist l_zero;
    auto append = [&](Tlist const &part, std::vector<int> const &S) -> void {
      for (auto &y : part)
        l_zero.push_back(lift_zero(y, S, n));
    };
    // (b) The non-negative rows, removed until none is left.
    std::vector<uint8_t> removed(n, 0);
    bool has_removed = false;
    while (true) {
      bool changed = false;
      for (int i = 0; i < n; i++) {
        if (removed[i] == 1)
          continue;
        bool is_nonneg = true;
        for (int j = 0; j < n; j++)
          if (j != i && removed[j] == 0 && M(i, j) < 0)
            is_nonneg = false;
        if (is_nonneg) {
          removed[i] = 1;
          changed = true;
          has_removed = true;
        }
      }
      if (!changed)
        break;
    }
    if (has_removed) {
      std::vector<int> S;
      for (int i = 0; i < n; i++) {
        if (removed[i] == 0) {
          S.push_back(i);
        } else if (M(i, i) == 0) {
          MyVector<T> x = ZeroVector<T>(n);
          x(i) = 1;
          l_zero.push_back(x);
        }
      }
      if (!S.empty())
        append(self(self, principal(M, S)), S);
      return l_zero;
    }
    // (f) The {-1, 0, 1} matrices.
    if (std::optional<T> opt_c = HoffmanPereiraScale(M)) {
      for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
          if (M(i, j) == -*opt_c) {
            MyVector<T> x = ZeroVector<T>(n);
            x(i) = 1;
            x(j) = 1;
            l_zero.push_back(x);
          }
        }
      }
      return l_zero;
    }
    // (c) A pendant vertex. After (b) its entry is negative.
    for (int i = 0; i < n; i++) {
      int j_found = -1;
      int n_nonzero = 0;
      for (int j = 0; j < n; j++) {
        if (j != i && M(i, j) != 0) {
          n_nonzero++;
          j_found = j;
        }
      }
      if (n_nonzero == 1) {
        int j = j_found;
        std::vector<int> S;
        for (int k = 0; k < n; k++)
          if (k != i)
            S.push_back(k);
        int j_red = j < i ? j : j - 1;
        MyMatrix<T> Mred = principal(M, S);
        Mred(j_red, j_red) -= M(i, j) * M(i, j) / M(i, i);
        for (auto &y : self(self, Mred)) {
          MyVector<T> x = lift_zero(y, S, n);
          x(i) = -M(i, j) * x(j) / M(i, i);
          l_zero.push_back(x);
        }
        return l_zero;
      }
    }
    // (d) The components of the graph of the negative entries.
    std::vector<int> comp(n, -1);
    int n_comp = 0;
    for (int i = 0; i < n; i++) {
      if (comp[i] != -1)
        continue;
      std::vector<int> stack{i};
      comp[i] = n_comp;
      while (!stack.empty()) {
        int u = stack.back();
        stack.pop_back();
        for (int v = 0; v < n; v++) {
          if (comp[v] == -1 && M(u, v) < 0) {
            comp[v] = n_comp;
            stack.push_back(v);
          }
        }
      }
      n_comp++;
    }
    if (n_comp > 1) {
      for (int c = 0; c < n_comp; c++) {
        std::vector<int> S;
        for (int i = 0; i < n; i++)
          if (comp[i] == c)
            S.push_back(i);
        append(self(self, principal(M, S)), S);
      }
      return l_zero;
    }
    // (e) The flat pairs.
    std::vector<std::vector<uint8_t>> compat(n, std::vector<uint8_t>(n, 0));
    size_t n_flat = 0;
    for (int i = 0; i < n; i++) {
      for (int j = i + 1; j < n; j++) {
        T const &b = M(i, j);
        if (b > 0 && b * b >= M(i, i) * M(j, j)) {
          n_flat++;
        } else {
          compat[i][j] = 1;
          compat[j][i] = 1;
        }
      }
    }
    // (g) The flat pairs with a rank one rest: the zeros are given by the
    // stable sets of H of weight 1.
    if (std::optional<FlatRankOneForm<T>> opt_form =
            GetFlatRankOneForm(M, compat)) {
      AllMaximumWeightStableSets<T> res =
          GRAPH_AllMaximumWeightStableSets(opt_form->H, opt_form->weight, os);
#ifdef SANITY_CHECK_COPOSITIVITY
      if (res.weight > 1) {
        std::cerr << "COP: CopositiveMinimalZerosReduction, a stable set of "
                     "weight "
                  << res.weight << " > 1 for a copositive matrix\n";
        throw TerminalException{1};
      }
#endif
      if (res.weight == 1)
        for (auto &S : res.sets)
          l_zero.push_back(FlatRankOneVector(M, *opt_form, S));
      return l_zero;
    }
    if (n_flat > 0) {
      auto f_stable = [&](std::vector<int> const &S) -> bool {
        append(self(self, principal(M, S)), S);
        return true;
      };
      EnumerateMaximalStableSets(compat, f_stable);
      return l_zero;
    }
    return f_leaf(M);
  };
  return solve(solve, G);
}

template <typename T, typename Tint>
CopositiveZerosResult<Tint> CopositiveMinimalZeros(MyMatrix<T> const &eSymmMat,
                                                   std::ostream &os) {
  int n = eSymmMat.rows();
  CopositivityTestResult<Tint> res_test =
      TestCopositivity<T, Tint>(eSymmMat, IdentityMat<Tint>(n), os);
  if (!res_test.test)
    return {false, res_test.eVectResult1, {}};
  // The primitive integral vectors, without repetition (the maximal stable
  // sets of (e) overlap), in lexicographic order.
  auto normalize = [](std::vector<MyVector<T>> const &l_zero)
      -> std::vector<MyVector<Tint>> {
    std::unordered_set<MyVector<Tint>> set_vect;
    for (auto &x : l_zero)
      set_vect.insert(UniversalVectorConversion<Tint, T>(RemoveFractionVector(x)));
    std::vector<MyVector<Tint>> l_vect(set_vect.begin(), set_vect.end());
    auto f_less = [](MyVector<Tint> const &x, MyVector<Tint> const &y) -> bool {
      for (int i = 0; i < x.size(); i++) {
        if (x(i) != y(i))
          return x(i) < y(i);
      }
      return false;
    };
    std::sort(l_vect.begin(), l_vect.end(), f_less);
    return l_vect;
  };
  auto f_leaf = [](MyMatrix<T> const &M) -> std::vector<MyVector<T>> {
    return CopositiveMinimalZerosLeaf(M);
  };
#ifdef METHOD_COMPARISON_COPOSITIVITY
  MicrosecondTime time;
  size_t n_leaf = normalize(CopositiveMinimalZerosLeaf(eSymmMat)).size();
  os << "|COP: CopositiveMinimalZerosLeaf|=" << time << " |zeros|=" << n_leaf
     << "\n";
#endif
  std::vector<MyVector<Tint>> l_zero =
      normalize(CopositiveMinimalZerosReduction(eSymmMat, f_leaf, os));
#ifdef METHOD_COMPARISON_COPOSITIVITY
  os << "|COP: CopositiveMinimalZerosReduction|=" << time
     << " |zeros|=" << l_zero.size() << "\n";
#endif
#ifdef SANITY_CHECK_COPOSITIVITY
  for (auto &x : l_zero) {
    std::vector<int> S;
    for (int i = 0; i < n; i++) {
      if (x(i) < 0) {
        std::cerr << "COP: CopositiveMinimalZeros, a negative coordinate\n";
        throw TerminalException{1};
      }
      if (x(i) > 0)
        S.push_back(i);
    }
    MyMatrix<T> A_S = SelectColumn(SelectRow(eSymmMat, S), S);
    if (S.empty() || EvaluationQuadForm<T, Tint>(eSymmMat, x) != 0 ||
        NullspaceMat(A_S).rows() != 1 || !IsPositiveSemiDefinite(A_S, os)) {
      std::cerr << "COP: CopositiveMinimalZeros, not a minimal zero\n";
      throw TerminalException{1};
    }
  }
#endif
#ifdef SANITY_CHECK_COPOSITIVITY_EXTENSIVE
  std::cerr << "COP: SANITY_CHECK_COPOSITIVITY_EXTENSIVE, comparing the "
               "reductions and the search over the whole matrix for the "
               "minimal zeros\n";
  if (normalize(CopositiveMinimalZerosLeaf(eSymmMat)) != l_zero) {
    std::cerr << "COP: the two computations of the minimal zeros disagree\n";
    throw TerminalException{1};
  }
  std::cerr << "COP: SANITY_CHECK_COPOSITIVITY_EXTENSIVE, done\n";
#endif
  return {true, {}, std::move(l_zero)};
}

template <typename T, typename Tint>
CopositivityEnumResult<Tint>
EnumerateCopositiveShortVector_V1(MyMatrix<T> const &eSymmMat,
                                  MyMatrix<Tint> const &InitialBasis,
                                  T const &MaxNorm, std::ostream &os) {
  CopositivityEnumResult<Tint> CopoRes =
      KernelEnumerateShortVectorInCone(eSymmMat, InitialBasis, MaxNorm, os);
  std::unordered_set<MyVector<Tint>> TheSet;
  // We have to do something non-clever to remove duplicates
  for (auto &eVect : CopoRes.TotalListVect) {
    TheSet.insert(eVect);
  }
  std::vector<MyVector<Tint>> TotalListRed;
  for (auto &eVect : TheSet) {
    TotalListRed.push_back(eVect);
  }
  return {CopoRes.test, std::move(TotalListRed), CopoRes.eResult};
}

template <typename T, typename Tint>
CopositivityEnumResult<Tint>
EnumerateCopositiveShortVector(MyMatrix<T> const &eSymmMat,
                               MyMatrix<Tint> const &InitialBasis,
                               T const &MaxNorm, std::ostream &os) {
#ifdef SANITY_CHECK_COPOSITIVITY
  CopositivityEnumResult<Tint> res1 =
      EnumerateCopositiveShortVector_V1(eSymmMat, InitialBasis, MaxNorm, os);
  CopositivityEnumResult<Tint> res2 =
      EnumerateCopositiveShortVector_V2(eSymmMat, InitialBasis, MaxNorm, os);
  if (res1.test != res2.test) {
    std::cerr << "COP: Inconsistency in computing res1.test and res2.test\n";
    throw TerminalException{1};
  }
  if (!res1.test)
    return res1;
  if (res1.TotalListVect != res2.TotalListVect) {
    std::cerr << "COP: res1.TotalListVect, |res1.TotalListVect|="
              << res1.TotalListVect.size() << "\n";
    for (auto &eVect : res1.TotalListVect)
      WriteVectorNoDim(std::cerr, eVect);
    //
    std::cerr << "COP: res2.TotalListVect, |res2.TotalListVect|="
              << res2.TotalListVect.size() << "\n";
    for (auto &eVect : res2.TotalListVect)
      WriteVectorNoDim(std::cerr, eVect);
    //
    throw TerminalException{1};
  }
  return res1;
#else
  return EnumerateCopositiveShortVector_V2<T, Tint>(eSymmMat, InitialBasis,
                                                    MaxNorm, os);
#endif
}

template <typename T, typename Tint>
Tshortest<T, Tint>
CopositiveShortestVector_V1(MyMatrix<T> const &eSymmMat,
                            MyMatrix<Tint> const &InitialBasis,
                            std::ostream &os) {
  int n = eSymmMat.rows();
  T MaxNorm = MinimumDiagonal(eSymmMat);
  CopositivityEnumResult<Tint> CopoRes =
      EnumerateCopositiveShortVector(eSymmMat, InitialBasis, MaxNorm, os);
#ifdef SANITY_CHECK_COPOSITIVITY
  if (!CopoRes.test) {
    std::cerr << "COP: Inconsistency in result\n";
    throw TerminalException{1};
  }
#endif
  int nbVect = CopoRes.TotalListVect.size();
  MyMatrix<int> SHV(nbVect, n);
  for (int iVect = 0; iVect < nbVect; iVect++) {
    MyVector<Tint> V = CopoRes.TotalListVect[iVect];
    AssignMatrixRow(SHV, iVect, V);
  }
  return SelectShortestVector<T, Tint>(eSymmMat, SHV);
}

// clang-format off
#endif  // SRC_COPOS_COPOSITIVITY_H_
// clang-format on
