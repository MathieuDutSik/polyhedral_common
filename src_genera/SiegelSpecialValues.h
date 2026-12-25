// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_SIEGELSPECIALVALUES_H_
#define SRC_GENERA_SIEGELSPECIALVALUES_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "NumberTheory.h"
#include "factorizations.h"
#include <cstdint>
#include <map>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_SIEGEL_SPECIAL_VALUES
#endif

/*
  The special values that Siegel's mass and representation formulas are
  made of, computed exactly.

  The values zeta(2k), L(k, chi_D) and Gamma(j/2) are transcendental, but
  in every formula they enter, the transcendental parts cancel and the
  result is rational. Rather than evaluating them numerically, or handing
  them to a symbolic algebra system to simplify, each is carried as a triple

      q * pi^a * sqrt(r),        q, a, r rational, r > 0,

  which is closed under products and inverses. A computation multiplies
  such triples and asserts at the end that a = 0 and that r is the square
  of a rational, which makes the cancellation a checked property rather
  than an assumption.

  Conventions: B_k are the Bernoulli numbers with B_1 = -1/2; chi_D is the
  Kronecker symbol (D / .) of a fundamental discriminant D, a primitive
  quadratic character of conductor |D|; D = 1 stands for the trivial
  character, whose L-function is zeta.

  References:
  - C. L. Siegel, Über die analytische Theorie der quadratischen Formen, Ann. of
    Math. (2) 36 (1935), 527-606. (the mass formula)
  - L. C. Washington, Introduction to Cyclotomic Fields, 2nd ed., GTM 83,
    Springer, 1997. (Chapter 4, p. 30: the functional equation of L(s, chi);
    Proposition 4.1 and Theorem 4.2: the generalized Bernoulli numbers and
    the L-values)
 */

//
// The quadratic characters
//

// chi_D(a) for a fundamental discriminant D (D = 1: the trivial character),
// a > 0.
template <typename Tint>
int QuadraticCharacter(Tint const &D, Tint const &a) {
  if (D == 1) {
    return 1;
  }
  return kronecker_symbol<Tint>(D, a);
}

//
// Factorials and Bernoulli numbers
//

// k! for k >= 0.
template <typename T> T Factorial(int k) {
  T fact(1);
  for (int i = 2; i <= k; i++) {
    fact *= UniversalScalarConversion<T, int>(i);
  }
  return fact;
}

// B_0, ..., B_kmax with B_1 = -1/2, from sum_{j=0}^{m} C(m+1, j) B_j = 0.
template <typename T> std::vector<T> BernoulliNumbers(int kmax) {
  std::vector<T> B(kmax + 1, T(0));
  B[0] = T(1);
  for (int m = 1; m <= kmax; m++) {
    T sum(0);
    for (int j = 0; j < m; j++) {
      sum += BinomialCoefficient<T>(m + 1, j) * B[j];
    }
    B[m] = -sum / UniversalScalarConversion<T, int>(m + 1);
  }
  return B;
}

/*
  The generalized Bernoulli number B_{k, chi_D} of the quadratic character of
  conductor f = |D|:

      B_{k,chi} = f^{k-1} sum_{a=1}^{f} chi(a) B_k(a/f)
                = sum_{j=0}^{k} C(k,j) B_j f^{j-1} S_{k-j},
      S_t = sum_{a=1}^{f} chi(a) a^t .

  For D = 1 this is B_k with the convention B_1 = +1/2 of the trivial
  character. The cost is O(f k), so the conductor is what bounds its use.
 */
template <typename T, typename Tint>
T GeneralizedBernoulli(int k, Tint const &D) {
  std::vector<T> B = BernoulliNumbers<T>(k);
  if (D == 1) {
    if (k == 1) {
      return T(1) / T(2);
    }
    return B[k];
  }
  // the conductor and the sum over 1 <= a <= f in Tint: D is unbounded
  Tint f = T_abs(D);
  std::vector<T> S(k + 1, T(0));
  for (Tint a(1); a <= f; a += 1) {
    int c = kronecker_symbol<Tint>(D, a);
    if (c == 0) {
      continue;
    }
    T a_T = UniversalScalarConversion<T, Tint>(a);
    T pw(1);
    for (int t = 0; t <= k; t++) {
      if (c == 1) {
        S[t] += pw;
      } else {
        S[t] -= pw;
      }
      pw *= a_T;
    }
  }
  T f_T = UniversalScalarConversion<T, Tint>(f);
  T res(0);
  // f^{j-1} for j = 0 is 1/f
  T fpow = T(1) / f_T;
  for (int j = 0; j <= k; j++) {
    res += BinomialCoefficient<T>(k, j) * B[j] * fpow * S[k - j];
    fpow *= f_T;
  }
  return res;
}

//
// The q * pi^a * sqrt(r) representation
//

template <typename T> struct PiRadical {
  T q;
  T pi_exp;
  T rad;
};

template <typename T> PiRadical<T> PiRadicalRational(T const &q) {
  return {q, T(0), T(1)};
}

template <typename T>
PiRadical<T> operator*(PiRadical<T> const &x, PiRadical<T> const &y) {
  return {x.q * y.q, x.pi_exp + y.pi_exp, x.rad * y.rad};
}

template <typename T> PiRadical<T> PiRadicalInverse(PiRadical<T> const &x) {
#ifdef SANITY_CHECK_SIEGEL_SPECIAL_VALUES
  if (x.q == 0) {
    std::cerr << "SSV: inverse of a zero special value\n";
    throw TerminalException{1};
  }
#endif
  return {T(1) / x.q, -x.pi_exp, T(1) / x.rad};
}

template <typename T>
PiRadical<T> PiRadicalPower(PiRadical<T> const &x, int e) {
  PiRadical<T> res = PiRadicalRational<T>(T(1));
  PiRadical<T> base = (e >= 0) ? x : PiRadicalInverse(x);
  int abs_e = (e >= 0) ? e : -e;
  for (int i = 0; i < abs_e; i++) {
    res = res * base;
  }
  return res;
}

// x^(num/2) for a positive rational x, as q * sqrt(r).
template <typename T> PiRadical<T> RationalHalfPower(T const &x, int num) {
  int abs_num = (num >= 0) ? num : -num;
  T q = MyPow<T>(x, abs_num / 2);
  T rad = (abs_num % 2 == 1) ? x : T(1);
  PiRadical<T> res = {q, T(0), rad};
  return (num >= 0) ? res : PiRadicalInverse(res);
}

// The rational value of x, which must have pi exponent 0 and a radical that
// is the square of a rational.
template <typename T> T PiRadicalToRational(PiRadical<T> const &x) {
#ifdef SANITY_CHECK_SIEGEL_SPECIAL_VALUES
  if (x.pi_exp != 0) {
    std::cerr << "SSV: the value is not rational, pi exponent " << x.pi_exp
              << "\n";
    throw TerminalException{1};
  }
#endif
  std::optional<T> opt = UniversalSquareRoot(x.rad);
#ifdef SANITY_CHECK_SIEGEL_SPECIAL_VALUES
  if (!opt) {
    std::cerr << "SSV: the value is not rational, radical " << x.rad
              << " is not a square\n";
    throw TerminalException{1};
  }
#endif
  return x.q * *opt;
}

//
// Gamma, zeta, L
//

// Gamma(j/2) for j >= 1.
template <typename T> PiRadical<T> GammaHalfInteger(int j) {
#ifdef SANITY_CHECK_SIEGEL_SPECIAL_VALUES
  if (j < 1) {
    std::cerr << "SSV: GammaHalfInteger needs j >= 1, got j=" << j << "\n";
    throw TerminalException{1};
  }
#endif
  if (j % 2 == 0) {
    // Gamma(j/2) = (j/2 - 1)!
    return PiRadicalRational<T>(Factorial<T>(j / 2 - 1));
  }
  // Gamma(j/2) = (j-2)!! / 2^{(j-1)/2} * sqrt(pi)
  T dfact(1);
  for (int i = j - 2; i >= 1; i -= 2) {
    dfact *= UniversalScalarConversion<T, int>(i);
  }
  T pow2 = MyPow<T>(T(2), (j - 1) / 2);
  return {dfact / pow2, T(1) / T(2), T(1)};
}

// zeta(k) for k >= 2 even: (-1)^{k/2+1} B_k (2 pi)^k / (2 k!).
template <typename T> PiRadical<T> ZetaEvenValue(int k) {
#ifdef SANITY_CHECK_SIEGEL_SPECIAL_VALUES
  if (k < 2 || k % 2 != 0) {
    std::cerr << "SSV: ZetaEvenValue needs an even k >= 2, got k=" << k
              << "\n";
    throw TerminalException{1};
  }
#endif
  std::vector<T> B = BernoulliNumbers<T>(k);
  T q = B[k];
  q *= MyPow<T>(T(2), k);
  q /= T(2) * Factorial<T>(k);
  if ((k / 2 + 1) % 2 == 1) {
    q = -q;
  }
  return {q, UniversalScalarConversion<T, int>(k), T(1)};
}

/*
  L(k, chi_D) for D = 1 (then k must be even, and this is zeta(k)) or D a
  fundamental discriminant with chi_D(-1) = (-1)^k, the parity at which the
  value is a rational multiple of pi^k sqrt(|D|):

      L(k, chi) = (-1)^{1 + (k - delta)/2} * sqrt(f)/2 * (2 pi / f)^k
                  * B_{k,chi} / k!,      delta = 0 if D > 0, 1 if D < 0.
 */
template <typename T, typename Tint>
PiRadical<T> LQuadraticValue(int k, Tint const &D) {
  if (D == 1) {
    return ZetaEvenValue<T>(k);
  }
  int delta = (D > 0) ? 0 : 1;
#ifdef SANITY_CHECK_SIEGEL_SPECIAL_VALUES
  if ((k - delta) % 2 != 0 || k < 1) {
    std::cerr << "SSV: L(k, chi_D) at k=" << k << " D=" << D
              << " is not at a critical point of the right parity\n";
    throw TerminalException{1};
  }
#endif
  T f_T = UniversalScalarConversion<T, Tint>(T_abs(D));
  T q = GeneralizedBernoulli<T, Tint>(k, D) / T(2);
  q /= Factorial<T>(k);
  q *= MyPow<T>(T(2) / f_T, k);
  if ((1 + (k - delta) / 2) % 2 == 1) {
    q = -q;
  }
  return {q, UniversalScalarConversion<T, int>(k), f_T};
}

// clang-format off
#endif  // SRC_GENERA_SIEGELSPECIALVALUES_H_
// clang-format on
