// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_PRIMEIDEALLARGE_H_
#define SRC_GENERA_PRIMEIDEALLARGE_H_

// clang-format off
#include "MatrixUtilities.h"
#include "NumberFieldOrder.h"
#include "NumberTheoryModular.h"
#include "RingDescription.h"
#include "RingPolynomial.h"
#include "ScalarPolynomialModQ.h"
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_PRIME_IDEAL_LARGE
#endif

/*
  The primes of O_K above a rational prime ell of any size (a Tint), with
  the arithmetic of F_ell in Tint (PrimeFieldInt), for the primes beyond
  the machine residues of PrimeIdeal.h (QuadGeneraPrimeLimit), which the
  existence test of QuadraticIsotropy.h cannot avoid: the primes of the
  norms of the diagonal entries of the given form.

  Only the case ell prime to disc(Phi) is done, Phi the minimal polynomial
  of the generator theta of the order: then ell is prime to the index of
  Z[theta] in O_K, unramified, and the primes above it are the P_i = (ell,
  g_i(theta)) for the irreducible factors g_i of Phi modulo ell (Kummer-
  Dedekind), of residue field F_ell[x] / (g_i) of degree f_i = deg g_i.
  At such a P = P_i:
  * beta = prod_{j != i} g_j(theta) is in every P_j, j != i, and not in
    P, so that for y in O_K nonzero, y beta^k is in ell^k O_K if and only
    if v_P(y) >= k (ell O_K = prod P_j): v_P(y) is the largest such k
    and u = y beta^v / ell^v is in O_K with v_P(u) = 0. This is y = pi^v
    u for the element pi = ell / beta, of valuation 1 at P, the same for
    every y: the square classes of the u are those of the pairs (v, u) of
    the Hilbert symbols (QuadGeneraOddHilbert).
  * u is a square modulo P if and only if its norm N(u mod P) in F_ell is
    one, the norm of F_q, q = ell^f, onto F_ell mapping the squares onto
    the squares and the nonsquares onto the nonsquares (it is onto and
    N(x)^((ell - 1) / 2) = x^((q - 1) / 2)); and N(u mod P) = Res(g_i,
    u(x)), u(x) the reduction modulo ell of the coordinates of u on the
    powers of theta, whose denominators are prime to ell.

  The primes dividing disc(Phi) (ramified, or dividing the index) are not
  done: std::nullopt.

  References:
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Theorem 4.8.13, the decomposition of the primes not
    dividing the index; Section 3.3.1, the resultant)
 */

/*
  A prime P = (ell, g(theta)) above an unramified ell prime to the index:
  the factor g of Phi modulo ell (monic, residues in [0, ell)), f = deg g,
  beta (on the basis e, coordinates in [0, ell)) and the name.
 */
template <typename Tint> struct PrimeIdealLarge {
  Tint ell;
  int f;
  Polynomial<Tint> g;
  MyVector<Tint> beta;
  std::string name;
};

// v_P(y) and the unit part u = y beta^v / ell^v of y, nonzero in O_K.
template <typename Tint> struct PrimeIdealLargeValuation {
  int val;
  MyVector<Tint> unit;
};

template <typename T, typename Tint>
std::optional<std::vector<PrimeIdealLarge<Tint>>>
PrimeIdealsAboveLarge(NumberFieldOrder<T, Tint> const &ord, Tint const &ell) {
  int d = ord.deg;
  PrimeFieldInt<Tint> F{ell};
  PolynomialRing<PrimeFieldInt<Tint>> R{F};
  std::vector<Tint> c_phi;
  for (auto const &x : ord.field.Phi) {
    c_phi.push_back(EFromInteger(x, F));
  }
  Polynomial<Tint> phi = PolyFromCoeffs(std::move(c_phi), R);
  std::vector<PolyFactorMult<Tint>> fac = FactorModQWithMultiplicity(phi, R);
  for (auto const &fm : fac) {
    if (fm.mult > 1) {
      // ell divides disc(Phi)
      return std::nullopt;
    }
  }
  MyVector<Tint> one = EOne(ord);
  // g(theta) on the basis e, the coordinates reduced modulo ell
  auto eval_theta = [&](Polynomial<Tint> const &h) -> MyVector<Tint> {
    MyVector<Tint> res = ZeroVector<Tint>(d);
    for (size_t k = h.size(); k-- > 0;) {
      res = EMul(res, ord.theta, ord);
      res += h[k] * one;
    }
    for (int a = 0; a < d; a++) {
      res(a) = EFromInteger(res(a), F);
    }
    return res;
  };
  std::ostringstream os_ell;
  os_ell << ell;
  std::vector<PrimeIdealLarge<Tint>> res;
  for (size_t i = 0; i < fac.size(); i++) {
    Polynomial<Tint> h = EOne(R);
    for (size_t j = 0; j < fac.size(); j++) {
      if (j != i) {
        h = EMul(h, fac[j].factor, R);
      }
    }
    Polynomial<Tint> const &g = fac[i].factor;
    std::string name = os_ell.str();
    if (fac.size() > 1) {
      std::ostringstream os;
      os << "(" << ell << ",[";
      for (size_t k = 0; k < g.size(); k++) {
        os << (k > 0 ? "," : "") << g[k];
      }
      os << "])";
      name = os.str();
    }
    res.push_back({ell, g.degree(), g, eval_theta(h), name});
  }
  return res;
}

template <typename T, typename Tint>
PrimeIdealLargeValuation<Tint>
PrimeIdealLargeVal(NumberFieldOrder<T, Tint> const &ord,
                   PrimeIdealLarge<Tint> const &P, MyVector<Tint> const &y) {
  int d = ord.deg;
  int val = 0;
  MyVector<Tint> u = y;
  while (true) {
    MyVector<Tint> z = EMul(u, P.beta, ord);
    for (int a = 0; a < d; a++) {
      if (ResInt(z(a), P.ell) != 0) {
        return {val, u};
      }
    }
    for (int a = 0; a < d; a++) {
      z(a) /= P.ell;
    }
    u = z;
    val++;
  }
}

/*
  Whether the u of O_K with v_P(u) = 0 is a square modulo P: the Legendre
  symbol of Res(g, u(x)) modulo ell.
 */
template <typename T, typename Tint>
bool PrimeIdealLargeIsSquare(NumberFieldOrder<T, Tint> const &ord,
                             PrimeIdealLarge<Tint> const &P,
                             MyVector<Tint> const &u) {
  PrimeFieldInt<Tint> F{P.ell};
  PolynomialRing<PrimeFieldInt<Tint>> R{F};
  ElemE<T> th = ord.to_theta(UniversalVectorConversion<T, Tint>(u));
  std::vector<Tint> c;
  for (int k = 0; k < ord.deg; k++) {
    Tint num = EFromInteger(UniversalScalarConversion<Tint, T>(GetNumerator_z(th[k])), F);
    Tint den = EFromInteger(UniversalScalarConversion<Tint, T>(GetDenominator_z(th[k])), F);
    c.push_back(EMul(num, EInv(den, F), F));
  }
  Tint norm = PolyResultant(P.g, PolyFromCoeffs(std::move(c), R), R);
  int chi = jacobi_symbol(norm, P.ell);
#ifdef SANITY_CHECK_PRIME_IDEAL_LARGE
  if (chi == 0) {
    std::cerr << "PLARGE: the element is not a unit at " << P.name << "\n";
    throw TerminalException{1};
  }
#endif
  return chi == 1;
}

// clang-format off
#endif  // SRC_GENERA_PRIMEIDEALLARGE_H_
// clang-format on
