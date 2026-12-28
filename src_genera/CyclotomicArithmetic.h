// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_CYCLOTOMICARITHMETIC_H_
#define SRC_GENERA_CYCLOTOMICARITHMETIC_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "CyclotomicCharacters.h"
#include "SiegelSpecialValues.h"
#include "MAT_Matrix.h"
#include <cstdint>
#include <numeric>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_CYCLOTOMIC_ARITHMETIC
#endif

#ifdef DEBUG
# define DEBUG_CYCLOTOMIC_ARITHMETIC
#endif

/*
  The elements of Q(zeta_e) and their norms, the generalized Bernoulli
  numbers and the products of Dirichlet L-values at negative integers. The
  cyclotomic polynomials and the Dirichlet characters are in
  CyclotomicCharacters.h (basic_common_cpp/src_number_param).

  References:
  - L. C. Washington, Introduction to Cyclotomic Fields, 2nd ed., GTM 83,
    Springer, 1997. (Chapter 3: the Dirichlet characters and their
    conductors; Proposition 4.1 and Theorem 4.2: B_{n,chi} and L(1 - n, chi)
    = -B_{n,chi} / n)

  The moduli d of the characters and the indices e of the cyclotomic
  fields are machine integers: the group of the characters modulo d keeps a
  table of d entries (the discrete logarithms), and Q(zeta_e) is of degree
  phi(e), so they are bounded by the size of objects in memory.
 */


/*
  An element of Q(zeta_e) is given by its coefficients on 1, zeta, ...,
  zeta^{e-1} (not reduced), and reduced to the power basis of degree
  phi(e) by PolyReduceMonic with Phi_e, of coefficients in T here.
 */
template <typename T> std::vector<T> CyclotomicPolynomialT(int64_t e) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  return UniversalStdVectorScalarConversion<T, Tint>(
      CyclotomicPolynomial<Tint>(UniversalScalarConversion<int, int64_t>(e)));
}

// N_{Q(zeta_e)/Q}(x), x in the power basis, as the determinant of the
// multiplication by x.
template <typename T>
T NormCyclotomic(std::vector<T> const &x, std::vector<T> const &PhiT) {
  int deg = UniversalScalarConversion<int, size_t>(x.size());
  MyMatrix<T> M(deg, deg);
  std::vector<T> cur = x;
  for (int j = 0; j < deg; j++) {
    for (int i = 0; i < deg; i++) {
      M(j, i) = cur[i];
    }
    // multiply by zeta
    std::vector<T> next(deg + 1, T(0));
    for (int i = 0; i < deg; i++) {
      next[i + 1] = cur[i];
    }
    cur = PolyReduceMonic(next, PhiT);
  }
  return DeterminantMat(M);
}

/*
  B_{k, chi} for the primitive character of conductor f with the exponents
  val, as an element of Q(zeta_e) (not reduced):
      B_{k,chi} = sum_{j=0}^{k} C(k,j) B_j f^{j-1} S_{k-j},
      S_t = sum_{a=1}^{f} chi(a) a^t,
  with the convention B_{1, 1} = 1/2 of the trivial character.
 */
template <typename T>
std::vector<T> GeneralizedBernoulliCyclotomic(int k, int64_t f,
                                              std::vector<int64_t> const &val,
                                              int64_t e) {
  std::vector<T> res(e, T(0));
  std::vector<T> B = BernoulliNumbers<T>(k);
  if (f == 1) {
    res[0] = (k == 1) ? T(1) / T(2) : B[k];
    return res;
  }
  std::vector<std::vector<T>> S(k + 1, std::vector<T>(e, T(0)));
  for (int64_t a = 1; a <= f; a++) {
    int64_t ex = val[a % f];
    if (ex < 0) {
      continue;
    }
    T a_T = UniversalScalarConversion<T, int64_t>(a);
    T pw(1);
    for (int t = 0; t <= k; t++) {
      S[t][ex] += pw;
      pw *= a_T;
    }
  }
  T f_T = UniversalScalarConversion<T, int64_t>(f);
  T fpow = T(1) / f_T;
  for (int j = 0; j <= k; j++) {
    T c = BinomialCoefficient<T>(k, j) * B[j] * fpow;
    for (int64_t u = 0; u < e; u++) {
      res[u] += c * S[k - j][u];
    }
    fpow *= f_T;
  }
  return res;
}

// The exact r-th root of a positive rational which is an r-th power.
template <typename T>
inline T RationalRoot(T const &x, int r) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  Tint num = GetNumerator_z(x);
  Tint den = GetDenominator_z(x);
  std::optional<Tint> rn = exact_integer_root(num, UniversalScalarConversion<size_t, int>(r));
  std::optional<Tint> rd = exact_integer_root(den, UniversalScalarConversion<size_t, int>(r));
#ifdef SANITY_CHECK_CYCLOTOMIC_ARITHMETIC
  if (!rn || !rd) {
    std::cerr << "CYCLO: the product of the norms is not a power\n";
    throw TerminalException{1};
  }
#endif
  T res = UniversalScalarConversion<T, Tint>(*rn);
  res /= UniversalScalarConversion<T, Tint>(*rd);
  return res;
}

/*
  prod L(1 - k, chi) over the characters chi modulo d with chi(-1) =
  (-1)^parity, taken primitive.
 */
template <typename T>
inline T ProductDirichletLValues(int64_t d, int k, int parity,
                                         std::vector<int64_t> const &H = {},
                                         std::vector<int64_t> const &Hsub = {}) {
  DirichletGroup G = ComputeDirichletGroup(d);
  int64_t e = G.e;
  int64_t phi_e = EulerPhi(e);
  T real_prod(1);
  T norm_prod(1);
  std::vector<T> PhiT = CyclotomicPolynomialT<T>(e);
  // N(-B / k) = N(B) / k^{phi(e)}, phi(e) even
  T k_T = UniversalScalarConversion<T, int>(k);
  T kpow = MyPow<T>(k_T, UniversalScalarConversion<int, int64_t>(phi_e));
#ifdef DEBUG_CYCLOTOMIC_ARITHMETIC
  size_t n_char = 0;
#endif
  size_t n_complex = 0;
  for (auto &t : ListCharacters(G)) {
    // the characters of the subfield fixed by H: trivial on H
    if (!CharacterTrivialOn(G, t, H)) {
      continue;
    }
    // with Hsub (a supergroup of H): only the characters not trivial on
    // it, those of the field fixed by H that are not of the field fixed by
    // Hsub
    if (!Hsub.empty() && CharacterTrivialOn(G, t, Hsub)) {
      continue;
    }
    int64_t ex_m1 = (d <= 2) ? 0 : CharacterExponent(G, t, d - 1);
    int par = (ex_m1 == 0) ? 0 : 1;
    if (par != parity) {
      continue;
    }
#ifdef DEBUG_CYCLOTOMIC_ARITHMETIC
    n_char++;
#endif
    PrimitiveDirichletCharacter prim = PrimitiveCharacter(G, t);
    std::vector<T> Bk =
        GeneralizedBernoulliCyclotomic<T>(k, prim.conductor, prim.exponents, e);
    // real when chi^2 is trivial, the values being then +-1
    bool is_real = true;
    for (size_t j = 0; j < t.size(); j++) {
      if ((2 * t[j]) % G.ord[j] != 0) {
        is_real = false;
      }
    }
    if (is_real) {
      T val = Bk[0];
      if (e % 2 == 0) {
        val -= Bk[e / 2];
      }
      real_prod *= -val / k_T;
    } else {
      n_complex++;
      std::vector<T> Bred = PolyReduceMonic(Bk, PhiT);
      norm_prod *= NormCyclotomic(Bred, PhiT) / kpow;
    }
  }
#ifdef DEBUG_CYCLOTOMIC_ARITHMETIC
  std::cerr << "CYCLO: d=" << d << " k=" << k << " parity=" << parity
            << " characters=" << n_char << " complex=" << n_complex << "\n";
#endif
  if (n_complex == 0) {
    return real_prod;
  }
  // the non-real values come in conjugate pairs: their product is positive
  return real_prod * RationalRoot(norm_prod, UniversalScalarConversion<int, int64_t>(phi_e));
}

// clang-format off
#endif  // SRC_GENERA_CYCLOTOMICARITHMETIC_H_
// clang-format on
