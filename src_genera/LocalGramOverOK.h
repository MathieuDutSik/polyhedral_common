// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALGRAMOVEROK_H_
#define SRC_GENERA_LOCALGRAMOVEROK_H_

// clang-format off
#include "PolynomialUtilities.h"
#include "Basic_random.h"
#include "PrimeDecomposition.h"
#include "FieldGram.h"
#include <random>
#include <utility>
#include <vector>
// clang-format on

/*
  A lattice X with an action of O_E written at q as a lattice over O_E (x)
  Z_q: the Gram matrix over E of the form whose trace is the form of X, on
  vectors spanning X (x) Z_q over O_E (x) Z_q (LocalOKGram), for the local
  factors of the masses (quadratic over a totally real field, Hermitian
  over a CM field).
 */

/*
  The Gram matrix over K of phi on the vectors v_i of X: phi(v_i, v_j) on
  the powers of theta, from the traces Tr(theta^t phi(v_i, v_j)) = b(theta^t
  v_i, v_j), theta being any generator of K.
 */
template <typename T>
inline FieldGram<T>
LocalOKGramFromVectors(MyMatrix<T> const &B, LocalGenerator<T> const &lg,
                       std::vector<MyVector<T>> const &chosen) {
  int r = B.rows();
  int deg = UniversalScalarConversion<int, size_t>(lg.f.size()) - 1;
  int m = UniversalScalarConversion<int, size_t>(chosen.size());
  std::vector<MyMatrix<T>> Spow = LocalGeneratorPowers(lg, r, deg);
  using Tint = typename underlying_z_ring<T>::ring_type;
  MyMatrix<T> Tm = UniversalMatrixConversion<T, Tint>(PowerTraceMatrix(lg.f));
  MyMatrix<T> Tinv = Inverse(Tm);
  // the theta^t v_i and the B v_j
  std::vector<std::vector<MyVector<T>>> Sv(m);
  std::vector<MyVector<T>> Bv;
  for (int i = 0; i < m; i++) {
    for (int t = 0; t < deg; t++) {
      Sv[i].push_back(Spow[t].transpose() * chosen[i]);
    }
    Bv.push_back(B * chosen[i]);
  }
  FieldGram<T> H;
  H.n = UniversalScalarConversion<size_t, int>(m);
  H.entries.resize(H.n * H.n);
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < m; j++) {
      ElemE<T> val(deg, T(0));
      for (int t = 0; t < deg; t++) {
        T bt = Sv[i][t].dot(Bv[j]);
        for (int s2 = 0; s2 < deg; s2++) {
          val[s2] += bt * Tinv(t, s2);
        }
      }
      H(i, j) = val;
    }
  }
  return H;
}

// The bound on the random draws of the local basis search, a safety net far
// beyond what a correct run needs, the same with and without SANITY_CHECK.
inline constexpr int LOCAL_GRAM_MAX_DRAWS = 100000;

/*
  m vectors of Z^r whose orbits under the d = r / m operators v -> A^T v (A
  in ListA, a Z-basis of an order O acting on Z^r, or the powers of a
  generator) span Z^r (x) Z_q: the d m vectors of the orbits are independent
  modulo q. The standard vectors are taken first, in order, then small
  combinations drawn from an engine of fixed seed, so that the result
  depends only on the input. When Z^r (x) Z_q is free over O (x) Z_q and O
  (x) Z_q is a Frobenius ring (O maximal at q), the free submodule spanned
  so far is a direct summand and extends to a basis: the search ends.
 */
template <typename T>
inline std::vector<MyVector<T>>
LocalModuleBasis(std::vector<MyMatrix<T>> const &ListA, int m,
                 T_small_prime q_u) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int d = UniversalScalarConversion<int, size_t>(ListA.size());
  int r = d * m;
  auto red = [&](T const &x) -> T_residue {
    return ResModOfRational<T, Tint>(x, q_u);
  };
  auto orbit_rows = [&](MyVector<T> const &v) -> ModMatrix {
    ModMatrix rows(d, r);
    for (int t = 0; t < d; t++) {
      MyVector<T> w = ListA[t].transpose() * v;
      for (int j = 0; j < r; j++) {
        rows(t, j) = red(w(j));
      }
    }
    return rows;
  };
  std::vector<MyVector<T>> chosen;
  ModMatrix acc(0, r);
  auto try_add = [&](MyVector<T> const &v) -> void {
    ModMatrix rows = orbit_rows(v);
    ModMatrix test(acc.rows() + rows.rows(), r);
    test.topRows(acc.rows()) = acc;
    test.bottomRows(rows.rows()) = rows;
    if (RankModPrime(test, q_u) ==
        UniversalScalarConversion<size_t, Eigen::Index>(test.rows())) {
      chosen.push_back(v);
      acc = test;
    }
  };
  for (int k = 0; k < r && UniversalScalarConversion<int, size_t>(chosen.size()) < m; k++) {
    MyVector<T> v = ZeroVector<T>(r);
    v(k) = 1;
    try_add(v);
  }
  std::mt19937_64 engine(1);
  for (int iter = 0; UniversalScalarConversion<int, size_t>(chosen.size()) < m; iter++) {
    // a safety net, the same with and without SANITY_CHECK
    if (iter == LOCAL_GRAM_MAX_DRAWS) {
      std::cerr << "LOCALGRAM: no local basis found at " << q_u << " in "
                << LOCAL_GRAM_MAX_DRAWS << " draws\n";
      throw TerminalException{1};
    }
    int range = 2 + iter / 1000;
    MyVector<T> v(r);
    for (int j = 0; j < r; j++) {
      v(j) = UniversalScalarConversion<T, int>(random_int(engine, -range, range));
    }
    try_add(v);
  }
  return chosen;
}

/*
  The Gram matrix over K of phi on m vectors of X spanning X (x) Z_q over
  O_K (x) Z_q (LocalModuleBasis on the powers of theta).
 */
template <typename T> struct LocalOKBasisGram {
  std::vector<MyVector<T>> basis;
  FieldGram<T> H;
};

template <typename T>
inline LocalOKBasisGram<T>
LocalOKGramBasis(MyMatrix<T> const &B, LocalGenerator<T> const &lg,
                 typename underlying_z_ring<T>::ring_type const &q) {
  int r = B.rows();
  int deg = UniversalScalarConversion<int, size_t>(lg.f.size()) - 1;
  using Tint = typename underlying_z_ring<T>::ring_type;
  std::vector<MyVector<T>> chosen =
      LocalModuleBasis(LocalGeneratorPowers(lg, r, deg), r / deg, UniversalScalarConversion<T_small_prime, Tint>(q));
  FieldGram<T> H = LocalOKGramFromVectors(B, lg, chosen);
  return {std::move(chosen), std::move(H)};
}

template <typename T>
inline FieldGram<T>
LocalOKGram(MyMatrix<T> const &B, LocalGenerator<T> const &lg,
            typename underlying_z_ring<T>::ring_type const &q) {
  return LocalOKGramBasis(B, lg, q).H;
}

// clang-format off
#endif  // SRC_GENERA_LOCALGRAMOVEROK_H_
// clang-format on
