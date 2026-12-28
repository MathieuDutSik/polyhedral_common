// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_SCALARPOLYNOMIALMODQ_H_
#define SRC_GENERA_SCALARPOLYNOMIALMODQ_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "RingDescription.h"
#include "RingPolynomial.h"
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_POLYQ
#endif

/*
  Polynomials with coefficients modulo a prime q (PolyQ, the ring F_q[x] of
  the description PolyRingQ, RingPolynomial.h, where the ring operations,
  the division, the gcd, the inverses and the powers modulo a polynomial
  are) and with integer coefficients (PolyZ): the factorization by
  distinct and equal degrees, the irreducibility test and the reductions. The elements of the residue fields
  F_q[x] / (mu) are another type (FqElt, ScalarFiniteField.h).

  References:
  - M. O. Rabin, Probabilistic algorithms in finite fields, SIAM J. Comput. 9
    (1980), 273-280. (irreducibility test)
  - D. G. Cantor and H. Zassenhaus, A new algorithm for factoring polynomials
    over finite fields, Math. Comp. 36 (1981), 587-592. (equal degree splitting)
 */

/*
  A polynomial modulo the prime q, and the ring F_q[x] of which it is an
  element (RingPolynomial.h): the coefficients in [0, q) by increasing
  degree, trimmed. The ring is the argument of every operation.
 */
using PolyQ = Polynomial<T_residue>;
using PolyRingQ = PolynomialRing<PrimeField>;

inline PolyRingQ MakePolyRingQ(T_small_prime q) { return {PrimeField{q}}; }

/*
  Polynomials over Z: the coefficients by increasing degree, in the integer
  type Tint (mpz_class, or a machine integer only where it cannot wrap).
 */
template <typename Tint> using PolyZ = std::vector<Tint>;

// a polynomial with integer coefficients modulo q (ResModOf gives the
// residues in [0, q) for any sign of the coefficients and cannot fail)
template <typename Tint>
inline PolyQ PolyReduceSigned(PolyZ<Tint> const &a, PolyRingQ const &R) {
  std::vector<T_residue> r(a.size());
  for (size_t i = 0; i < a.size(); i++) {
    r[i] = EFromInteger(a[i], R.base);
  }
  return PolyFromCoeffs(std::move(r), R);
}

/*
  The irreducible factors (monic) of the squarefree g modulo q, all of
  degree f, by the equal degree splitting of Cantor and Zassenhaus (q odd)
  or by the trace map (q = 2). The random polynomials are replaced by a
  deterministic sequence, which splits as well.
 */
inline std::vector<PolyQ> EqualDegreeFactorization(PolyQ const &g, int f,
                                                   PolyRingQ const &R) {
  T_small_prime q = R.base.p;
  int deg = g.degree();
  if (deg == f) {
    return {PolyMonic(g, R)};
  }
  PolyQ one = EOne(R);
  for (uint64_t c = 1;; c++) {
    // r = x^{1 + c mod deg} + c, a varied family of polynomials
    std::vector<T_residue> rc(2 + UniversalScalarConversion<size_t, uint64_t>(c % deg), 0);
    rc.back() = 1;
    rc[0] = c % q;
    PolyQ r = PolyFromCoeffs(std::move(rc), R);
    PolyQ h;
    if (q == 2) {
      PolyQ t = PolyRem(r, g, R);
      h = t;
      for (int i = 1; i < f; i++) {
        t = PolyRem(EMul(t, t, R), g, R);
        h = EAdd(h, t, R);
      }
    } else {
      // r^{(q^f - 1)/2} = prod_{i < f} (r^{(q-1)/2})^{q^i}, which keeps the
      // exponents within 64 bits
      PolyQ t = PolyPowMod(r, (q - 1) / 2, g, R);
      h = one;
      for (int i = 0; i < f; i++) {
        h = PolyRem(EMul(h, t, R), g, R);
        t = PolyPowMod(t, q, g, R);
      }
      h = ESub(h, one, R);
    }
    PolyQ dgc = PolyGcd(g, h, R);
    int dd = dgc.degree();
    if (dd > 0 && dd < deg) {
      std::vector<PolyQ> res = EqualDegreeFactorization(dgc, f, R);
      std::vector<PolyQ> res2 =
          EqualDegreeFactorization(PolyDivRem(g, dgc, R).quo, f, R);
      res.insert(res.end(), res2.begin(), res2.end());
      return res;
    }
#ifdef SANITY_CHECK_POLYQ
    if (c > 100000) {
      std::cerr << "POLYQ: the equal degree splitting failed\n";
      throw TerminalException{1};
    }
#endif
  }
}

// x^{deg g} g(1/x), made monic
inline PolyQ ReciprocalPolyQ(PolyQ const &g, PolyRingQ const &R) {
  std::vector<T_residue> r(g.c.rbegin(), g.c.rend());
  return PolyMonic(PolyFromCoeffs(std::move(r), R), R);
}

// a polynomial modulo q lifted to its residues in [0, q)
template <typename Tint> PolyZ<Tint> PolyZOfPolyQ(PolyQ const &a) {
  PolyZ<Tint> r(a.size());
  for (size_t i = 0; i < a.size(); i++) {
    r[i] = UniversalScalarConversion<Tint, int64_t>(ResToSigned(a[i]));
  }
  return r;
}

/*
  The remainder of a modulo the monic Phi (both by increasing degree, over
  any ring Tring), with deg Phi coefficients: the reduction of the
  polynomials over Z (PolyZReduce), of the elements of Q(zeta_e)
  (CyclotomicArithmetic.h) and of the number fields (EReduce).
 */
template <typename Tring>
inline std::vector<Tring> PolyReduceMonic(std::vector<Tring> a,
                                          std::vector<Tring> const &Phi) {
  int deg = UniversalScalarConversion<int, size_t>(Phi.size()) - 1;
  for (int k = UniversalScalarConversion<int, size_t>(a.size()) - 1; k >= deg; k--) {
    Tring c = a[k];
    if (c != 0) {
      for (int j = 0; j <= deg; j++) {
        a[k - deg + j] -= c * Phi[j];
      }
    }
  }
  a.resize(deg, Tring(0));
  return a;
}

// the coefficients of a reduced to [0, Q), Q > 0
template <typename Tint>
inline void PolyZReduceCoefficients(PolyZ<Tint> &a, Tint const &Q) {
  for (auto &x : a) {
    x = ResInt(x, Q);
    if (x < 0) {
      x += Q;
    }
  }
}

// a polynomial over Z reduced modulo the monic Phi (Phi_d, or the minimal
// polynomial of a generator), with the coefficients modulo Q = q^N in [0, Q)
template <typename Tint>
inline PolyZ<Tint> PolyZReduce(PolyZ<Tint> const &a, PolyZ<Tint> const &Phi,
                               Tint const &Q) {
  PolyZ<Tint> r = PolyReduceMonic(a, Phi);
  PolyZReduceCoefficients(r, Q);
  return r;
}

template <typename Tint>
inline PolyZ<Tint> PolyZMul(PolyZ<Tint> const &a, PolyZ<Tint> const &b) {
  PolyZ<Tint> c(a.size() + b.size() - 1, Tint(0));
  for (size_t i = 0; i < a.size(); i++) {
    for (size_t j = 0; j < b.size(); j++) {
      c[i + j] += a[i] * b[j];
    }
  }
  return c;
}

// An irreducible factor of a polynomial modulo q and its multiplicity.
struct PolyQFactor {
  PolyQ factor;
  int mult;
};

// The distinct irreducible factors of f modulo q with their multiplicities.
inline std::vector<PolyQFactor>
FactorModQWithMultiplicity(PolyQ const &f_in, PolyRingQ const &R) {
  T_small_prime q = R.base.p;
  PolyQ f = PolyMonic(f_in, R);
  std::vector<PolyQFactor> res;
  PolyQ rem = f;
  int deg = f.degree();
  PolyQ xpol = PolyMonomial(1, R);
  // y = x^{q^k} modulo rem, kept from one k to the next: rem only loses
  // factors, so x^{q^{k-1}} modulo the old rem is also one modulo the new
  PolyQ y = xpol;
  for (int k = 1; k <= deg && rem.degree() > 0; k++) {
    // x^{q^k} - x modulo rem: the product of the irreducible factors of
    // degree dividing k, the smaller ones being already removed
    y = PolyPowMod(y, q, rem, R);
    PolyQ g = PolyGcd(ESub(y, xpol, R), rem, R);
    if (g.degree() <= 0) {
      continue;
    }
    for (auto const &fac : EqualDegreeFactorization(g, k, R)) {
      int mult = 0;
      while (true) {
        PolyDivision<T_residue> qr = PolyDivRem(rem, fac, R);
        if (!EIsZero(qr.rem, R)) {
          break;
        }
        rem = qr.quo;
        mult++;
      }
      res.push_back({fac, mult});
    }
  }
  return res;
}

// Rabin's test of irreducibility over F_p (M. O. Rabin, Probabilistic
// algorithms in finite fields, SIAM J. Comput. 9 (1980), 273-280).
inline bool IsIrreducibleModP(PolyQ const &f, PolyRingQ const &R) {
  T_small_prime p = R.base.p;
  int d = f.degree();
  if (d <= 0) {
    return false;
  }
  if (d == 1) {
    return true;
  }
  PolyQ x = PolyMonomial(1, R);
  auto frob_power = [&](int e) -> PolyQ {
    PolyQ y = x;
    for (int i = 0; i < e; i++) {
      y = PolyPowMod(y, p, f, R);
    }
    return y;
  };
  // f divides x^{p^d} - x
  if (!EIsZero(PolyRem(ESub(frob_power(d), x, R), f, R), R)) {
    return false;
  }
  // gcd(x^{p^{d/r}} - x, f) = 1 for the primes r dividing d
  for (int64_t r : PrimeDivisors<int64_t>(d)) {
    if (PolyGcd(ESub(frob_power(d / UniversalScalarConversion<int, int64_t>(r)), x, R), f, R).degree() > 0) {
      return false;
    }
  }
  return true;
}

// clang-format off
#endif  // SRC_GENERA_SCALARPOLYNOMIALMODQ_H_
// clang-format on
