// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANISOTROPY_H_
#define SRC_GENERA_HERMITIANISOTROPY_H_

// clang-format off
#include "QuadraticIsotropy.h"
#include "HermitianGenusSymbol.h"
#include "QuadraticGenera.h"
#include "QuadraticDyadicSymbol.h"
#include "FieldGram.h"
#include "PrimeIdeal.h"
#include "NumberFieldOrder.h"
#include "MAT_MatrixPolynomial.h"
#include "MAT_MatrixSolutionMat.h"
#include "ArithmeticFunctions.h"
#include "ExceptionsFunc.h"
#include <cstddef>
#include <iostream>
#include <optional>
#include <set>
#include <string>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_HERMITIAN_ISOTROPY
#endif

/*
  Whether a Hermitian space over E / K_0 has an isotropic vector, E a
  number field with an involution of fixed field K_0, [E : K_0] = 2 (E need
  not be CM: K_0 may have complex places, and real places that split in
  E). The form h, of dimension n, is diagonalized as <a_1, ..., a_n> with
  the a_i in K_0 (DiagonalizeKInfo, hermitian), and h(x, x) = sum_i a_i
  N(x_i), N the norm of E / K_0: h is isotropic iff the quadratic form
  q = <a_1, ..., a_n> (x) N of dimension 2n over K_0 is, so by the theorem
  of Hasse-Minkowski for q (O. T. O'Meara, Introduction to quadratic forms,
  66:1) iff h is isotropic at every place v of K_0:
  - at a real place that ramifies in E (E_v = C, N positive definite) iff
    h is indefinite there;
  - at a real place that splits (N(x, y) = x y) or a complex place, always;
  - at a finite prime always for n >= 3 (q has dimension >= 5);
  - for n = 2, <a_1, a_2> is isotropic iff -a_2 / a_1 = N(x_1 / x_2), that
    is iff -a_1 a_2 is a norm from E_v. By the theorem of Hasse on the norms
    of a cyclic extension this holds at every v iff -a_1 a_2 is in
    N(E^*). It holds at a split place, and at a prime unramified in E where
    -a_1 a_2 has an even valuation (a unit is a norm there); so only the
    ramified primes and those of the odd valuations (HermLocalNormClass)
    are checked, with the ramified real places (the indefiniteness above).
  A rank one form is anisotropic, a degenerate form isotropic.

  The real places of K_0 are those of the field K_0 = Q(b) of a generator b
  of O_E cap K_0, by increasing real root of its minimal polynomial; the
  place v ramifies in E iff delta = (theta - conj(theta))^2 < 0 at v, E
  being K_0(theta - conj(theta)).
 */

// The fixed field K_0 of the involution of E, as a field Q(b) of its own.
template <typename T> struct HermK0Field {
  // b on the basis e of O_E
  MyVector<T> b;
  // the rows b^k, k < [K_0 : Q], on the basis e
  MyMatrix<T> pow_e;
  NumberField<T> K0;
  // (theta - conj(theta))^2 in K_0
  ElemE<T> delta;
  // The element x of K_0 (an element of E, on the powers of theta) on the
  // powers of b.
  template <typename Tint>
  ElemE<T> to_K0(NumberFieldOrder<T, Tint> const &ord,
                 ElemE<T> const &x) const {
    std::optional<MyVector<T>> opt = SolutionMat(pow_e, ord.to_e(x));
#ifdef SANITY_CHECK_HERMITIAN_ISOTROPY
    if (!opt) {
      std::cerr << "HERMISO: an element is not in K_0\n";
      throw TerminalException{1};
    }
#endif
    ElemE<T> res(K0.deg, T(0));
    for (int k = 0; k < K0.deg; k++) {
      res[k] = (*opt)(k);
    }
    return res;
  }
};

/*
  The field K_0: a generator b among the small combinations of a Z-basis of
  O_E cap K_0 (the elements of K_0 generating a proper subfield are in
  finitely many proper subspaces), its minimal polynomial, monic integral.
 */
template <typename T, typename Tint>
HermK0Field<T> HermK0FieldOf(NumberFieldOrder<T, Tint> const &ord) {
  using TintF = typename NumberField<T>::Tint;
  int d = ord.deg;
  int n = d / 2;
  MyMatrix<Tint> basis = OrderLatticeFixedPart(ord, IdentityMat<Tint>(d));
  auto min_poly = [&](MyVector<Tint> const &a) -> std::vector<T> {
    return MinimalPolynomialCoeffs(
        UniversalMatrixConversion<T, Tint>(ord.mult_matrix(a)));
  };
  auto is_generator = [&](MyVector<Tint> const &a) -> bool {
    return UniversalScalarConversion<int, size_t>(min_poly(a).size()) == n + 1;
  };
  std::optional<MyVector<Tint>> opt =
      FirstSmallRowCombination(basis, is_generator,
                               PRIME_IDEAL_MAX_COMBINATION_SUM);
#ifdef SANITY_CHECK_HERMITIAN_ISOTROPY
  if (!opt) {
    std::cerr << "HERMISO: no generator of K_0 found\n";
    throw TerminalException{1};
  }
#endif
  HermK0Field<T> res;
  res.b = UniversalVectorConversion<T, Tint>(*opt);
  PolyZ<TintF> Phi;
  for (T const &c : min_poly(*opt)) {
#ifdef SANITY_CHECK_HERMITIAN_ISOTROPY
    if (!IsInteger(c)) {
      std::cerr << "HERMISO: the minimal polynomial of b is not integral\n";
      throw TerminalException{1};
    }
#endif
    Phi.push_back(UniversalScalarConversion<TintF, T>(c));
  }
  res.K0 = NumberFieldOfPolynomial<T>(Phi);
  res.pow_e = MyMatrix<T>(n, d);
  MyVector<Tint> pw = EOne(ord);
  for (int k = 0; k < n; k++) {
    res.pow_e.row(k) = UniversalVectorConversion<T, Tint>(pw).transpose();
    pw = EMul(pw, *opt, ord);
  }
  MyVector<Tint> w = ESub(ord.theta, EApply(ord.conj, ord.theta, ord), ord);
  MyVector<T> w2 = UniversalVectorConversion<T, Tint>(EMul(w, w, ord));
  res.delta = res.to_K0(ord, ord.to_theta(w2));
  return res;
}

/*
  The rational primes ell at which -a_1 a_2 (y, integral) may fail to be a
  local norm: 2, those of the discriminant of O_E (the ramified primes are
  above them) and those of the norm of y.
 */
template <typename T, typename Tint>
std::set<Tint> HermIsotropyPrimes(NumberFieldOrder<T, Tint> const &ord,
                                  MyVector<Tint> const &y) {
  std::set<Tint> l_ell{Tint(2)};
  for (Tint const &p :
       PrimeDivisors(T_abs(DeterminantMat(ord.trace_norm_form())))) {
    l_ell.insert(p);
  }
  for (Tint const &p : QuadGeneraNormPrimes(ord, y)) {
    l_ell.insert(p);
  }
  return l_ell;
}

/*
  The answer for the Hermitian form G (G(j, i) = conj(G(i, j))) over E,
  the reason being the place of anisotropy (real_place:i, i by increasing
  real root of the polynomial of b; prime:NAME, the name of
  HermK0PrimesAbove) or how the isotropy was found.
 */
template <typename T, typename Tint>
QuadIsotropyResult HermIsotropyOverE(NumberFieldOrder<T, Tint> const &ord,
                                     FieldGram<T> const &G) {
  NumberField<T> const &E = ord.field;
  size_t n = G.n;
  if (n == 0) {
    return {false, "dimension_zero"};
  }
  KDiagonalization<T> kd = DiagonalizeKInfo(G, E, true);
  if (kd.degenerate) {
    return {true, "degenerate"};
  }
  if (kd.isotropic_vector) {
    return {true, "zero_vector"};
  }
  if (n == 1) {
    return {false, "rank_one"};
  }
  HermK0Field<T> k0 = HermK0FieldOf(ord);
  RealPlaceSigns<T> signs(k0.K0);
  std::vector<bool> ramified = signs.negative(k0.delta);
  std::vector<size_t> n_neg(signs.n_real(), 0);
  for (auto const &x : kd.diag) {
    std::vector<bool> neg = signs.negative(k0.to_K0(ord, x));
    for (size_t v = 0; v < neg.size(); v++) {
      if (neg[v]) {
        n_neg[v]++;
      }
    }
  }
  for (size_t v = 0; v < n_neg.size(); v++) {
    if (ramified[v] && (n_neg[v] == 0 || n_neg[v] == n)) {
      return {false, "real_place:" + std::to_string(v + 1)};
    }
  }
  if (n >= 3) {
    return {true, "indefinite"};
  }
  // -a_1 a_2 times the square of an integer, which is a norm
  MyVector<Tint> y = QuadIsotropyIntegralRepresentative(
      ord, ENeg(EMul(kd.diag[0], kd.diag[1], E), E));
  MyVector<T> y_T = UniversalVectorConversion<T, Tint>(y);
  Tint limit = QuadGeneraPrimeLimit<Tint>();
  for (Tint const &ell : HermIsotropyPrimes(ord, y)) {
    if (ell > limit) {
      std::cerr << "HERMISO: a prime " << ell << " above 2^"
                << QUAD_GENERA_MAX_PRIME_BITS << " is not done\n";
      throw TerminalException{1};
    }
    std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, ell);
    for (auto const &p : HermK0PrimesAbove(ord, l_prime)) {
      if (p.type == PrimeIdealType::Split) {
        continue;
      }
      if (HermLocalNormClass(ord, l_prime, p.i_P, y_T) == -1) {
        return {false, "prime:" + p.name};
      }
    }
  }
  return {true, "norm"};
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANISOTROPY_H_
// clang-format on
