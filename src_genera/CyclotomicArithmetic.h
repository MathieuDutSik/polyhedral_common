// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_CYCLOTOMICARITHMETIC_H_
#define SRC_GENERA_CYCLOTOMICARITHMETIC_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "ScalarPolynomialModQ.h"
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
  Cyclotomic fields and Dirichlet characters: the cyclotomic polynomials,
  the group of the characters modulo d and their conductors, elements of
  Q(zeta_e) and their norms, the generalized Bernoulli numbers and the
  products of Dirichlet L-values at negative integers.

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

// The polynomials have integer coefficients, by increasing degree.
template <typename Tint>
inline PolyZ<Tint> ExactMonicPolynomialDivision(PolyZ<Tint> num,
                                                PolyZ<Tint> const &den) {
  int dn = UniversalScalarConversion<int, size_t>(num.size()) - 1;
  int dd = UniversalScalarConversion<int, size_t>(den.size()) - 1;
  PolyZ<Tint> quo(dn - dd + 1, Tint(0));
  for (int k = dn - dd; k >= 0; k--) {
    Tint c = num[k + dd];
    quo[k] = c;
    for (int j = 0; j <= dd; j++) {
      num[k + j] -= c * den[j];
    }
  }
#ifdef SANITY_CHECK_CYCLOTOMIC_ARITHMETIC
  for (int j = 0; j < dd; j++) {
    if (num[j] != 0) {
      std::cerr << "CYCLO: the division of polynomials is not exact\n";
      throw TerminalException{1};
    }
  }
#endif
  return quo;
}

// Phi_d, by dividing x^d - 1 by the Phi_e for the proper divisors e of d;
// the coefficients are in Tint since they grow (beyond any machine integer
// for large d)
template <typename Tint> inline PolyZ<Tint> CyclotomicPolynomial(int d) {
  PolyZ<Tint> num(d + 1, Tint(0));
  num[0] = -1;
  num[d] = 1;
  for (int64_t e : DivisorsOf<int64_t>(d)) {
    if (e < d) {
      num = ExactMonicPolynomialDivision(
          num, CyclotomicPolynomial<Tint>(UniversalScalarConversion<int, int64_t>(e)));
    }
  }
  return num;
}

// Q(zeta_d) = Q(zeta_{d/2}) for d = 2 mod 4.
inline int64_t NormalizeCyclotomicIndex(int64_t d) {
  return (d % 4 == 2) ? d / 2 : d;
}

/*
  The Dirichlet characters modulo d: the units, a decomposition of (Z/d)^*
  as a product of cyclic groups of orders ord[j] with the discrete
  logarithms of every unit, and the exponent e. A character is a vector t
  with 0 <= t[j] < ord[j]; chi(a) = zeta_e^{sum_j t[j] log_j(a) e / ord[j]}.
 */
struct DirichletGroup {
  int64_t d;
  int64_t e;
  std::vector<int64_t> units;
  std::vector<int64_t> ord;
  // logs[a]: the discrete logarithms of the unit a (empty for a non-unit)
  std::vector<std::vector<int64_t>> logs;
};

inline DirichletGroup ComputeDirichletGroup(int64_t d) {
  DirichletGroup G;
  G.d = d;
  G.logs.assign(d, {});
  // the cyclic factors, one or two per prime power q^a dividing d, each by
  // a generator modulo q^a lifted to Z/d by the CRT (1 at the other primes)
  struct PrimePower {
    int64_t q;
    int64_t qa; // the power of q in d
  };
  std::vector<PrimePower> factors;
  for (int64_t q : PrimeDivisors<int64_t>(d)) {
    factors.push_back({q, PrimePowerPart<int64_t>(d, q)});
  }
  // generators modulo q^a with their orders
  struct Cyc {
    int64_t qa;
    int64_t gen;
    int64_t order;
  };
  std::vector<Cyc> cycs;
  for (auto &[q, qa] : factors) {
    if (q != 2) {
      int64_t phi = qa / q * (q - 1);
      for (int64_t g = 2; g < qa; g++) {
        if (std::gcd(g, qa) != 1) {
          continue;
        }
        int64_t x = 1, o = 0;
        do {
          x = (x * g) % qa;
          o++;
        } while (x != 1);
        if (o == phi) {
          cycs.push_back({qa, g, phi});
          break;
        }
      }
    } else if (qa == 4) {
      cycs.push_back({4, 3, 2});
    } else if (qa >= 8) {
      cycs.push_back({qa, qa - 1, 2});
      cycs.push_back({qa, 5, qa / 4});
    }
  }
  int64_t e = 1;
  for (auto &c : cycs) {
    G.ord.push_back(c.order);
    e = std::lcm(e, c.order);
  }
  G.e = e;
  for (int64_t a = 1; a < d || (d == 1 && a == 1); a++) {
    if (std::gcd(a, d) != 1) {
      continue;
    }
    G.units.push_back(a);
  }
  // discrete logarithms, factor by factor
  for (int64_t a : G.units) {
    std::vector<int64_t> lg;
    size_t j = 0;
    while (j < cycs.size()) {
      int64_t qa = cycs[j].qa;
      int64_t r = a % qa;
      if (j + 1 < cycs.size() && cycs[j + 1].qa == qa) {
        // 2^a with a >= 3: r = (-1)^s 5^t
        int64_t s = 0;
        int64_t rr = r;
        if (rr % 4 == 3) {
          s = 1;
          rr = qa - rr;
        }
        int64_t x = 1, t = 0;
        while (x != rr) {
          x = (x * 5) % qa;
          t++;
        }
        lg.push_back(s);
        lg.push_back(t);
        j += 2;
      } else {
        int64_t x = 1, t = 0;
        while (x != r) {
          x = (x * cycs[j].gen) % qa;
          t++;
        }
        lg.push_back(t);
        j += 1;
      }
    }
    G.logs[a] = lg;
  }
  return G;
}

// The exponent of zeta_e of chi(a), a unit modulo d.
inline int64_t CharacterExponent(DirichletGroup const &G,
                                 std::vector<int64_t> const &t, int64_t a) {
  std::vector<int64_t> const &lg = G.logs[a];
  int64_t s = 0;
  for (size_t j = 0; j < t.size(); j++) {
    s += t[j] * lg[j] * (G.e / G.ord[j]);
  }
  return s % G.e;
}

// Whether chi is trivial on the units of l_a.
inline bool CharacterTrivialOn(DirichletGroup const &G,
                               std::vector<int64_t> const &t,
                               std::vector<int64_t> const &l_a) {
  for (int64_t a : l_a) {
    if (CharacterExponent(G, t, a) != 0) {
      return false;
    }
  }
  return true;
}

inline std::vector<std::vector<int64_t>>
ListCharacters(DirichletGroup const &G) {
  std::vector<std::vector<int64_t>> res{{}};
  for (int64_t o : G.ord) {
    std::vector<std::vector<int64_t>> next;
    for (auto &t : res) {
      for (int64_t x = 0; x < o; x++) {
        std::vector<int64_t> t2 = t;
        t2.push_back(x);
        next.push_back(t2);
      }
    }
    res = std::move(next);
  }
  return res;
}

// The primitive character attached to a Dirichlet character chi.
struct PrimitiveDirichletCharacter {
  // the conductor f of chi
  int64_t conductor;
  // the exponents of the primitive character on the residues modulo f (-1
  // for the non-units)
  std::vector<int64_t> exponents;
};

inline PrimitiveDirichletCharacter
PrimitiveCharacter(DirichletGroup const &G, std::vector<int64_t> const &t) {
  int64_t d = G.d;
  for (int64_t f : DivisorsOf<int64_t>(d)) {
    bool trivial = true;
    for (int64_t a : G.units) {
      if ((a - 1) % f == 0 && CharacterExponent(G, t, a) != 0) {
        trivial = false;
        break;
      }
    }
    if (!trivial) {
      continue;
    }
    std::vector<int64_t> val(f, -1);
    for (int64_t a = 0; a < f; a++) {
      if (std::gcd(a, f) != 1 && f > 1) {
        continue;
      }
      // a lift of a modulo f to a unit modulo d
      for (int64_t b = a; b < d + f; b += f) {
        int64_t bb = b % d;
        if (std::gcd(bb, d) == 1 || d == 1) {
          val[a] = (d == 1) ? 0 : CharacterExponent(G, t, bb);
          break;
        }
      }
    }
    if (f == 1) {
      val[0] = 0;
    }
    return {f, std::move(val)};
  }
#ifdef SANITY_CHECK_CYCLOTOMIC_ARITHMETIC
  std::cerr << "CYCLO: no conductor found\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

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
