// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_LATT_CLASSICLLL_H_
#define SRC_LATT_CLASSICLLL_H_
// clang-format off
#include "MAT_Matrix.h"
#include "MAT_MatrixInt.h"
#include "SignatureSymmetric.h"
#include "TypeConversionFinal.h"
// clang-format on

#ifdef DEBUG
#define DEBUG_CLASSIC_LLL
#endif

#ifdef DISABLE_DEBUG_CLASSIC_LLL
#undef DEBUG_CLASSIC_LLL
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_CLASSIC_LLL
#endif

template <typename T, typename Tint> struct LLLreduction {
  MyMatrix<T> GramMatRed;
  MyMatrix<Tint> Pmat;
};

template <typename T, typename Tint>
void CheckLLLreduction(LLLreduction<T, Tint> const &res,
                       MyMatrix<T> const &GramMat) {
  MyMatrix<T> Pmat_T = UniversalMatrixConversion<T, Tint>(res.Pmat);
  MyMatrix<T> prod = Pmat_T * GramMat * Pmat_T.transpose();
  if constexpr (is_exact_arithmetic<T>::value) {
    if (prod != res.GramMatRed) {
      std::cerr << "LLL: The GramMatRed is not the reduced expression\n";
      throw TerminalException{1};
    }
  } else {
    // In floating point (the Diophantine approximation runs in double) the
    // reduced matrix, updated step by step, and P G P^T differ by rounding,
    // which grows with the entries of P and G: the bound is relative to
    // n max|P|^2 max|G|.
    int n = prod.rows();
    T max_P(0);
    T max_G(0);
    T max_diff(0);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        max_P = T_max(max_P, T_abs(Pmat_T(i, j)));
        max_G = T_max(max_G, T_abs(GramMat(i, j)));
        max_diff = T_max(max_diff, T_abs(prod(i, j) - res.GramMatRed(i, j)));
      }
    }
    T scale = T(n) * max_P * max_P * max_G;
    if (max_diff > T(1) / T(1000000000) * scale) {
      std::cerr << "LLL: The GramMatRed is not the reduced expression, max_diff="
                << max_diff << "\n";
      throw TerminalException{1};
    }
  }
}

//
// Adapted from LLLReducedGramMat   in zlattice.gi GAP code
//
template <typename Tmat, typename Tint>
LLLreduction<Tmat, Tint> LLLreducedBasis(MyMatrix<Tmat> const &GramMat,
                                         [[maybe_unused]] std::ostream &os) {
  using Tfield = typename overlying_field<Tmat>::field_type;
  MyMatrix<Tmat> gram = GramMat;
  int nbRow = gram.rows();
#ifdef DEBUG_CLASSIC_LLL
  os << "LLL: nbRow=" << nbRow << " nbCol=" << gram.cols() << "\n";
  os << "LLL: GramMat=\n";
  WriteMatrix(os, GramMat);
#endif
#ifdef SANITY_CHECK_CLASSIC_LLL
  if (nbRow != gram.cols()) {
    std::cerr << "LLL: The matrix should be square\n";
    throw TerminalException{1};
  }
#endif
  int n = nbRow;
#ifdef SANITY_CHECK_CLASSIC_LLL
  int rnk = RankMat(GramMat);
  if (rnk != n) {
    std::cerr << "LLL: rnk=" << rnk << " n=" << n << "\n";
    std::cerr << "LLL: The matrix is not of full rank\n";
    throw TerminalException{1};
  }
#endif
  if (nbRow == 1 || nbRow == 0) {
    MyMatrix<Tmat> GramMatRet = GramMat;
    MyMatrix<Tint> H = IdentityMat<Tint>(nbRow);
    LLLreduction<Tmat, Tint> res{GramMatRet, H};
    return res;
  }
#ifdef SANITY_CHECK_CLASSIC_LLL
  if (!IsPositiveDefinite(GramMat, os)) {
    std::cerr << "LLL: For the LLL reduction, the matrix needs to be positive "
                 "definite\n";
    throw TerminalException{1};
  }
#endif
  int k = 1;
  int kmax = 0;
  MyMatrix<Tfield> mue = ZeroMatrix<Tfield>(n, n);
  int r = -1;
  MyVector<Tfield> ak(n);
  MyMatrix<Tint> H = IdentityMat<Tint>(n);
  auto RED = [&](int const &l) -> void {
#ifdef DEBUG_CLASSIC_LLL
    os << "LLL: k=" << k << " l=" << l << " mue(k,l)=" << mue(k, l) << "\n";
#endif
    if (Tfield(1) < mue(k, l) * 2 || mue(k, l) * 2 < Tfield(-1)) {
      Tint q = UniversalNearestScalarInteger<Tint, Tfield>(mue(k, l));
      Tmat q_T = UniversalScalarConversion<Tmat, Tint>(q);
      Tfield q_F = UniversalScalarConversion<Tfield, Tint>(q);
#ifdef DEBUG_CLASSIC_LLL
      os << "LLL: RED, before oper q=" << q << "\n";
      WriteMatrix(os, gram);
#endif
      SubMul(gram(k, k), q_T, gram(k, l));
      for (int i = r + 1; i <= l; i++) {
        SubMul(gram(k, i), q_T, gram(l, i));
      }
      for (int i = l + 1; i <= k; i++) {
        SubMul(gram(k, i), q_T, gram(i, l));
      }
      for (int i = k + 1; i < n; i++) {
        SubMul(gram(i, k), q_T, gram(i, l));
      }
#ifdef DEBUG_CLASSIC_LLL
      os << "LLL: After gram Oper\n";
      WriteMatrix(os, gram);
#endif
      mue(k, l) = mue(k, l) - q_F;
      for (int i = r + 1; i <= l - 1; i++)
        SubMul(mue(k, i), q_F, mue(l, i));
      RowSubMul(H, k, q, l);
    }
  };
  Tfield y = Tfield(99) / Tfield(100);
#ifdef DEBUG_CLASSIC_LLL
  os << "LLL: y=" << y << "\n";
#endif
  int i = 0;
  while (true) {
    Tmat eVal = gram(i, i);
    if (eVal > 0) {
      break;
    }
    i++;
    if (i == n) {
      break;
    }
  }
#ifdef DEBUG_CLASSIC_LLL
  os << "LLL: After the while loop i=" << i << "\n";
#endif
  if (i >= n) {
    r = n - 1;
    k = n;
  } else {
    if (i > 0) {
      for (int j = i + 1; j < n; j++) {
        gram(j, 0) = gram(j, i);
        gram(j, i) = 0;
      }
      gram(0, 0) = gram(i, i);
      gram(i, i) = 0;
      H.row(0).swap(H.row(i));
    }
  }
#ifdef DEBUG_CLASSIC_LLL
  os << "LLL: After the if test r=" << r << " k=" << k << " kmax=" << kmax
     << "\n";
#endif
  MyVector<Tfield> B(n);
  B(0) = UniversalScalarConversion<Tfield, Tmat>(gram(0, 0));
  while (k < n) {
#ifdef DEBUG_CLASSIC_LLL
    os << "LLL: While loop, step 1 k=" << k << " kmax=" << kmax << "\n";
#endif
    if (k > kmax) {
      kmax = k;
      B(k) = UniversalScalarConversion<Tfield, Tmat>(gram(k, k));
      for (int u = 0; u < n; u++) {
        mue(k, u) = 0;
      }
      for (int j = r + 1; j <= k - 1; j++) {
        ak(j) = UniversalScalarConversion<Tfield, Tmat>(gram(k, j));
        for (int i = r + 1; i <= j - 1; i++)
          SubMul(ak(j), mue(j, i), ak(i));
        mue(k, j) = ak(j) / B(j);
        SubMul(B(k), mue(k, j), ak(j));
      }
    }
    RED(k - 1);
#ifdef DEBUG_CLASSIC_LLL
    bool test = B(k) < (y - mue(k, k - 1) * mue(k, k - 1)) * B(k - 1);
    os << "LLL: While loop, step 3 y=" << y << " mue(k,k-1)=" << mue(k, k - 1)
       << " B(k)=" << B(k) << " B(k-1)=" << B(k - 1) << " test=" << test
       << "\n";
#endif
    while (B(k) < (y - mue(k, k - 1) * mue(k, k - 1)) * B(k - 1)) {
      H.row(k).swap(H.row(k - 1));
      for (int j = r + 1; j <= k - 2; j++) {
        std::swap(gram(k, j), gram(k - 1, j));
      }
      for (int j = k + 1; j < n; j++) {
        std::swap(gram(j, k), gram(j, k - 1));
      }
      std::swap(gram(k - 1, k - 1), gram(k, k));
      for (int j = r + 1; j <= k - 2; j++) {
        std::swap(mue(k, j), mue(k - 1, j));
      }
      Tfield mmue = mue(k, k - 1);
      Tfield BB = B(k) + mmue * mmue * B(k - 1);
      if (BB == 0) {
        B(k) = B(k - 1);
        B(k - 1) = 0;
        for (int i = k + 1; i <= kmax; i++) {
          std::swap(mue(i, k), mue(i, k - 1));
        }
      } else {
        if (B(k) == 0 && mmue != 0) {
          B(k - 1) = BB;
          mue(k, k - 1) = 1 / mmue;
          for (int i = k + 1; i <= kmax; i++) {
            mue(i, k - 1) /= mmue;
          }
        } else {
          Tfield q = B(k - 1) / BB;
          mue(k, k - 1) = mmue * q;
          B(k) *= q;
          B(k - 1) = BB;
          for (int i = k + 1; i <= kmax; i++) {
            Tfield q = mue(i, k);
            mue(i, k) = mue(i, k - 1) - mmue * q;
            mue(i, k - 1) = q + mue(k, k - 1) * mue(i, k);
          }
        }
      }
      if (k > 1) {
        k--;
      }
      RED(k - 1);
    }
    if (B(r + 1) == 0)
      r++;
#ifdef DEBUG_CLASSIC_LLL
    os << "LLL: While loop, step 5 k=" << k << " r=" << r << "\n";
#endif
    for (int l = k - 2; l >= r + 1; l--) {
      RED(l);
    }
    k++;
  }
  for (int i = 1; i < n; i++) {
    for (int j = 0; j < i; j++) {
      gram(j, i) = gram(i, j);
    }
  }
  LLLreduction<Tmat, Tint> res = {std::move(gram), std::move(H)};
#ifdef SANITY_CHECK_CLASSIC_LLL
  CheckLLLreduction(res, GramMat);
#endif
  return res;
}

/*
  We reduced the inverse of GramMat using LLL so
  P GramMat^{-1} P^T = Gred
  Inverting we get
  (P^T)^{-1} GramMat P^-1 = Gred^{-1}
  Thus the result is the pair (Gred^{-1} , Q) with Q = (P^T)^{-1}
  This means that in any code, we can substritute LLLreducedBasis with
  LLLreducedBasisDual and it should work just as well.
 */
template <typename Tmat, typename Tint>
LLLreduction<Tmat, Tint> LLLreducedBasisDual(MyMatrix<Tmat> const &GramMat,
                                             std::ostream &os) {
  // The dual form is reduced through the adjugate rather than the inverse:
  // adj(G) = det(G) G^{-1} with det(G) > 0 for a positive definite G, so the
  // adjugate is a positive multiple of G^{-1} and LLL, being invariant under
  // a positive scaling of the form, returns the same transformation P. This
  // keeps the whole computation over the ring.
  //
  // For an integral form over the rationals, the adjugate and the product
  // below are computed over the integer ring of Tmat: the values are the
  // same, without the normalization of a fraction at every operation.
  bool integral = false;
  if constexpr (use_integer_ring_detour<Tmat>::value) {
    integral = IsIntegralMatrix(GramMat);
  }
  auto adjugate = [&]() -> std::pair<MyMatrix<Tmat>, Tmat> {
    if constexpr (use_integer_ring_detour<Tmat>::value) {
      if (integral) {
        using Tring = typename underlying_ring<Tmat>::ring_type;
        std::pair<MyMatrix<Tring>, Tring> pair_ring =
            AdjugateDeterminant(UniversalMatrixConversion<Tring, Tmat>(GramMat));
        return {UniversalMatrixConversion<Tmat, Tring>(pair_ring.first),
                UniversalScalarConversion<Tmat, Tring>(pair_ring.second)};
      }
    }
    return AdjugateDeterminant(GramMat);
  };
  std::pair<MyMatrix<Tmat>, Tmat> pair = adjugate();
#ifdef SANITY_CHECK_CLASSIC_LLL
  if (pair.second <= 0) {
    std::cerr << "LLL: LLLreducedBasisDual expects a positive definite form, "
                 "but the determinant is "
              << pair.second << "\n";
    throw TerminalException{1};
  }
#endif
  LLLreduction<Tmat, Tint> LLLrec =
      LLLreducedBasis<Tmat, Tint>(pair.first, os);
  MyMatrix<Tint> const &P = LLLrec.Pmat;
  // P is unimodular, so its inverse is integral, and the reduced form is
  // obtained from it directly: (P^-1)^T G P^-1, with no inversion of a Gram
  // matrix anywhere.
  MyMatrix<Tint> Pinv = Inverse(P);
  auto reduced_form = [&]() -> MyMatrix<Tmat> {
    if constexpr (use_integer_ring_detour<Tmat>::value) {
      if (integral) {
        using Tring = typename underlying_ring<Tmat>::ring_type;
        MyMatrix<Tring> Pinv_ring = UniversalMatrixConversion<Tring, Tint>(Pinv);
        MyMatrix<Tring> G_ring = UniversalMatrixConversion<Tring, Tmat>(GramMat);
        MyMatrix<Tring> Gred_ring =
            Pinv_ring.transpose() * G_ring * Pinv_ring;
        return UniversalMatrixConversion<Tmat, Tring>(Gred_ring);
      }
    }
    MyMatrix<Tmat> Pinv_T = UniversalMatrixConversion<Tmat, Tint>(Pinv);
    return Pinv_T.transpose() * GramMat * Pinv_T;
  };
  MyMatrix<Tmat> GredInv = reduced_form();
  MyMatrix<Tint> Q = TransposedMat(Pinv);
  LLLreduction<Tmat, Tint> res = {std::move(GredInv), std::move(Q)};
#ifdef SANITY_CHECK_CLASSIC_LLL
  CheckLLLreduction(res, GramMat);
#endif
  return res;
}

template <typename Tmat, typename Tint>
LLLreduction<Tmat, Tint> LLLreducedGeneral(MyMatrix<Tmat> const &GramMat,
                                           std::string const &method,
                                           std::ostream &os) {
  if (method == "direct")
    return LLLreducedBasis<Tmat, Tint>(GramMat, os);
  if (method == "dual")
    return LLLreducedBasisDual<Tmat, Tint>(GramMat, os);
  std::cerr << "LLL: No matching method\n";
  throw TerminalException{1};
}

// The trivial reduction, for a matrix that is already reduced (see the
// CVPSolver constructor taking a reduction) or for debugging.
template <typename Tmat, typename Tint>
LLLreduction<Tmat, Tint> LLLnoreduction(MyMatrix<Tmat> const &GramMat) {
  return {GramMat, IdentityMat<Tint>(GramMat.rows())};
}

/*
  For a family of vectors of an N-dimensional space (possibly in a higher
  dimensional one), returns a smaller basis.
  LattRed is the reduced matrix and Pmat is the reducing matrix
 */
template <typename T, typename Tint> struct LLLbasis {
  MyMatrix<T> LattRed;
  MyMatrix<Tint> Pmat;
};

template <typename T, typename Tint>
LLLbasis<T, Tint> LLLbasisReduction(MyMatrix<T> const &Latt, std::ostream &os) {
  MyMatrix<T> GramMat = Latt * Latt.transpose();
  LLLreduction<T, Tint> pair = LLLreducedBasis<T, Tint>(GramMat, os);
  MyMatrix<T> LattRed = UniversalMatrixConversion<T, Tint>(pair.Pmat) * Latt;
  return {LattRed, pair.Pmat};
}

template <typename T, typename Tint>
LLLbasis<T, Tint> LLLbasisReductionGeneral(MyMatrix<T> const &Latt,
                                           std::string const &method,
                                           std::ostream &os) {
  MyMatrix<T> GramMat = Latt * Latt.transpose();
  LLLreduction<T, Tint> pair = LLLreducedGeneral<T, Tint>(GramMat, method, os);
  MyMatrix<T> LattRed = UniversalMatrixConversion<T, Tint>(pair.Pmat) * Latt;
  return {LattRed, pair.Pmat};
}

/*
  The Gram matrix of the COLUMNS of a family of vectors, that is M^T M. The
  reduction of a vector family is a change of coordinates in the ambient
  space, so it is this Gram matrix and not M M^T that is reduced.
 */
template <typename T> MyMatrix<T> GetVectFamilyGram(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  MyMatrix<T> TheGram = ZeroMatrix<T>(nbCol, nbCol);
  for (int iRow = 0; iRow < nbRow; iRow++) {
    for (int iCol = 0; iCol < nbCol; iCol++) {
      for (int jCol = 0; jCol < nbCol; jCol++) {
        TheGram(iCol, jCol) += M(iRow, iCol) * M(iRow, jCol);
      }
    }
  }
  return TheGram;
}

/*
  The reduction of a vector family, given any reduction of its column Gram
  matrix. f_reduce takes that Gram matrix and an output stream and returns an
  LLLreduction; taking it as an argument rather than a method name keeps this
  function free of any dependency on the reducers themselves, so that a header
  including this one can supply its own without a circular include.
 */
template <typename T, typename Freduce>
std::pair<MyMatrix<T>, MyMatrix<T>>
ReduceVectorFamilyKernel(MyMatrix<T> const &M, Freduce f_reduce,
                         [[maybe_unused]] std::ostream &os) {
  using Tint = typename underlying_ring<T>::ring_type;
  MyMatrix<T> TheGram = GetVectFamilyGram(M);
  LLLreduction<T, Tint> res = f_reduce(TheGram, os);
  MyMatrix<Tint> Pmat = TransposedMat(res.Pmat);
  MyMatrix<T> Pmat_T = UniversalMatrixConversion<T, Tint>(Pmat);
  MyMatrix<T> Mred = M * Pmat_T;
#ifdef SANITY_CHECK_CLASSIC_LLL
  if (GetVectFamilyGram(Mred) != res.GramMatRed) {
    std::cerr << "LLL: Matrix error somewhere\n";
    throw TerminalException{1};
  }
  // The change of coordinates must be invertible over the integers, or the
  // output describes a different object from the input and every consumer of
  // it is silently wrong. The reducers guarantee it individually; it is
  // checked here because this is where their result is transposed and applied.
  T det_P = DeterminantMat(Pmat_T);
  if (det_P != 1 && det_P != -1) {
    std::cerr << "LLL: the change of coordinates of the vector family is not "
                 "unimodular, det="
              << det_P << "\n";
    throw TerminalException{1};
  }
#endif
  return {std::move(Mred), std::move(Pmat_T)};
}

template <typename T>
std::pair<MyMatrix<T>, MyMatrix<T>>
ReduceVectorFamily(MyMatrix<T> const &M, std::string const &method,
                   std::ostream &os) {
  using Tint = typename underlying_ring<T>::ring_type;
  auto f_reduce = [&](MyMatrix<T> const &G,
                      std::ostream &os_i) -> LLLreduction<T, Tint> {
    return LLLreducedGeneral<T, Tint>(G, method, os_i);
  };
  return ReduceVectorFamilyKernel(M, f_reduce, os);
}

/*
  The code for finding a nice basis of a lattice.
  ----
  We use LLL, but there are other alternatives to consider:
  * Exhaustive search as done for indefinite matrices.
 */
template <typename T>
MyMatrix<T> SublatticeBasisReductionKernel(MyMatrix<T> const &Latt,
                                           std::ostream &os) {
  using Tint = typename underlying_ring<T>::ring_type;
  int n_row = Latt.rows();
  int n_col = Latt.cols();
  auto f_norm = [&](MyMatrix<T> const &H) -> T {
    T norm(0);
    for (int i_row = 0; i_row < n_row; i_row++) {
      for (int i_col = 0; i_col < n_col; i_col++) {
        norm += T_abs(H(i_row, i_col));
      }
    }
    return norm;
  };
  MyMatrix<T> Latt_work = Latt;
  T norm_work = f_norm(Latt);
  std::vector<std::string> l_method{"direct", "dual"};
  while (true) {
    int n_success = 0;
    for (auto &method : l_method) {
      LLLbasis<T, Tint> rec =
          LLLbasisReductionGeneral<T, Tint>(Latt_work, method, os);
      MyMatrix<T> const &Latt_cand = rec.LattRed;
      T norm_cand = f_norm(Latt_cand);
      if (norm_cand < norm_work) {
        n_success += 1;
        Latt_work = Latt_cand;
        norm_work = norm_cand;
      }
    }
    if (n_success == 0) {
      return Latt_work;
    }
  }
}

template <typename T>
  requires(is_ring_field<T>::value)
inline MyMatrix<T> SublatticeBasisReduction(MyMatrix<T> const &Latt,
                                            std::ostream &os) {
  return SublatticeBasisReductionKernel(Latt, os);
}

template <typename T>
  requires(!is_ring_field<T>::value)
inline MyMatrix<T> SublatticeBasisReduction(MyMatrix<T> const &Latt,
                                            std::ostream &os) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> Latt_F = UniversalMatrixConversion<Tfield, T>(Latt);
  MyMatrix<Tfield> LattRed_F = SublatticeBasisReductionKernel(Latt_F, os);
  MyMatrix<T> LattRed = UniversalMatrixConversion<T, Tfield>(LattRed_F);
  return LattRed;
}

// clang-format off
#endif  // SRC_LATT_CLASSICLLL_H_
// clang-format on
