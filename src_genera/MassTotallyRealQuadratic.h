// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSTOTALLYREALQUADRATIC_H_
#define SRC_GENERA_MASSTOTALLYREALQUADRATIC_H_

// clang-format off
#include "HermitianGenusMass.h"
#include "MassAbelianQuadratic.h"
#include <optional>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_TOTALLY_REAL_QUADRATIC_MASS
#endif

/*
  The mass of a positive definite quadratic lattice over a totally real
  field K, not necessarily abelian, given by its maximal order with the
  identity involution (QuadraticMassTotallyRealLattice): the standard mass

      2^{-[K:Q] r} prod_{i odd, i <= m - 2} zeta_K(-i)                (m odd)
      2^{-[K:Q] r} prod_{i odd, i <= m - 3} zeta_K(-i) zeta_K(1 - r)  (m even)

  (r = floor(m / 2)) of MassAbelianQuadraticLocal.h, the zeta values exact
  by Siegel's formula (DedekindZetaTotallyRealExact), times the local
  factors of QuadraticLocalFactorsField. For m even the last factor is
  zeta_K(1 - r) when the discriminant disc = (-1)^r det is a square in K,
  L(1 - r, chi_{E/K}) for E = K(sqrt disc) otherwise. The discriminant of
  a positive definite space has the sign (-1)^r at every real place: a
  square needs r even, and then zeta_K(1 - r) is a value at a negative odd
  integer as the others; for r odd, E is a CM field, and the L-value is
  computed numerically from the prime ideals of its maximal order
  (CMQuadHeckeLData of HermitianGenusMass.h), the mass being made exact
  as for the Hermitian masses (ExactMassFromLValues); for r even, E is
  totally real and L(1 - r, chi_{E/K}) = zeta_E(1 - r) / zeta_K(1 - r),
  both exact by Siegel's formula.

  References:
  - G. Shimura, An exact mass formula for orthogonal groups, Duke Math. J. 97
    (1999), 1-66. (the mass over a totally real field)
  - W. T. Gan, J. P. Hanke and J.-K. Yu, On an exact mass formula of Shimura,
    Duke Math. J. 107 (2001), 103-133. (the local factors)
 */

/*
  The decomposition (e, f, g) of q in K when the same at every prime over
  q, nothing otherwise.
 */
template <typename T, typename Tint>
std::optional<PrimeDecompositionData>
UniformPrimeDecomposition(NumberFieldOrder<T, Tint> const &ord, Tint const &q) {
  std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, q);
  for (auto const &P : l_prime) {
    if (P.e != l_prime[0].e || P.f != l_prime[0].f) {
      return {};
    }
  }
  return PrimeDecompositionData{l_prime[0].e, l_prime[0].f,
                                UniversalScalarConversion<int, size_t>(l_prime.size())};
}

/*
  The maximal order of the quadratic extension E = K(sqrt d) of K, d in K
  not a square (coordinates on the powers of theta): E = Q(alpha), alpha =
  theta + c sqrt d for the first c >= 1 of degree 2 [K : Q], alpha
  integral as d is made integral (times a square). The Q-basis of E is
  theta^i, theta^i sqrt d (i < n), on which alpha acts by S. For cm, d is
  totally negative, E is a CM field and the involution is the complex
  conjugation sqrt d -> -sqrt d, conj(alpha) = 2 theta - alpha; otherwise
  d is totally positive, E is totally real and the involution is the
  identity.
 */
template <typename T, typename Tint>
NumberFieldOrder<T, Tint>
OrderOfQuadraticExtension(NumberFieldOrder<T, Tint> const &ordK,
                          ElemE<T> const &d_in, bool cm, std::ostream &os) {
  NumberField<T> const &K = ordK.field;
  int n = K.deg;
  auto [y, den] = ClearDenominators(d_in);
  ElemE<T> d(n, T(0));
  for (int k = 0; k < n; k++) {
    d[k] = UniversalScalarConversion<T, Tint>(y[k] * den);
  }
  ElemE<T> theta = EZetaPower(1, K);
  std::vector<ElemE<T>> pw{EOne(K)};
  for (int i = 1; i < n; i++) {
    pw.push_back(EMul(pw.back(), theta, K));
  }
  // The search ends: a proper subfield of E holds at most one theta + c
  // sqrt d (two would hold sqrt d and theta, which generate E), and E has
  // finitely many subfields.
  for (int c = 1;; c++) {
    T cT = UniversalScalarConversion<T, int>(c);
    MyMatrix<T> S = ZeroMatrix<T>(2 * n, 2 * n);
    for (int i = 0; i < n; i++) {
      // theta^i alpha = theta^{i+1} + c theta^i sqrt d
      ElemE<T> a = EMul(pw[i], theta, K);
      // theta^i sqrt d alpha = c d theta^i + theta^{i+1} sqrt d
      ElemE<T> b = EMul(pw[i], d, K);
      for (int j = 0; j < n; j++) {
        S(i, j) = a[j];
        S(i, n + j) = cT * pw[i][j];
        S(n + i, j) = cT * b[j];
        S(n + i, n + j) = a[j];
      }
    }
    KrylovData<T> kd = KrylovMinimalPolynomial(S);
    if (UniversalScalarConversion<int, size_t>(kd.minpoly.size()) != 2 * n + 1) {
      continue;
    }
    PolyZ<Tint> Phi;
    for (auto const &x : kd.minpoly) {
#ifdef SANITY_CHECK_TOTALLY_REAL_QUADRATIC_MASS
      if (!IsInteger(x)) {
        std::cerr << "TRQUAD: the minimal polynomial of alpha is not "
                     "integral\n";
        throw TerminalException{1};
      }
#endif
      Phi.push_back(UniversalScalarConversion<Tint, T>(x));
    }
    // theta on the powers of alpha
    MyVector<T> w = ZeroVector<T>(2 * n);
    for (int j = 0; j < n; j++) {
      w(j) = theta[j];
    }
    std::optional<MyVector<T>> sol = SolutionMat(kd.basis, w);
#ifdef SANITY_CHECK_TOTALLY_REAL_QUADRATIC_MASS
    if (!sol) {
      std::cerr << "TRQUAD: theta is not in Q(alpha)\n";
      throw TerminalException{1};
    }
#endif
    ElemE<T> conj(2 * n, T(0));
    if (cm) {
      for (int k = 0; k < 2 * n; k++) {
        conj[k] = T(2) * (*sol)(k);
      }
      conj[1] -= T(1);
    } else {
      conj[1] = T(1);
    }
    NumberField<T> E = NumberFieldOfPolynomial<T>(Phi, conj);
    return NumberFieldOrderOfField<T, Tint>(E, true, os);
  }
}

/*
  The mass, with B the Gram matrix of the trace form Tr_{K/Q} phi on the
  Z-lattice, Omega the actions of the Z-basis of O_K of ord and disc the
  discriminant (-1)^{m (m - 1) / 2} det of the form on a K-basis (on the
  powers of theta). Nothing when a local factor is not computed.
 */
template <typename T, typename Tint>
std::optional<T>
QuadraticMassTotallyRealLattice(MyMatrix<T> const &B,
                                std::vector<MyMatrix<T>> const &Omega,
                                NumberFieldOrder<T, Tint> const &ord,
                                ElemE<T> const &disc, std::ostream &os) {
  int deg = UniversalScalarConversion<int, size_t>(Omega.size());
  int m = B.rows() / deg;
  if (m == 1) {
    return T(1) / T(2);
  }
  Tint dK = T_abs(DeterminantMat(ord.trace_norm_form()));
  auto decomp = [&](Tint const &q) -> std::optional<PrimeDecompositionData> {
    return UniformPrimeDecomposition(ord, q);
  };
  T local(1);
  for (auto const &kv : QuadraticLocalFactorsField(B, Omega, dK, decomp)) {
    if (!kv.second) {
      return {};
    }
    local *= *kv.second;
  }
  int r = m / 2;
  bool square = m % 2 == 0 && SqrtInK(disc, ord.field).has_value();
#ifdef SANITY_CHECK_TOTALLY_REAL_QUADRATIC_MASS
  if (square && r % 2 != 0) {
    std::cerr << "TRQUAD: a square discriminant with r = m / 2 odd\n";
    throw TerminalException{1};
  }
#endif
  T res = T(1) / MyPow<T>(T(2), deg * r);
  int top = (m % 2 == 1) ? m - 2 : m - 3;
  for (int i = 1; i <= top; i += 2) {
    // zeta_K(-i) = zeta_K(1 - 2k), k = (i + 1) / 2
    res *= DedekindZetaTotallyRealExact<T, Tint>(ord, (i + 1) / 2, os);
  }
  if (square) {
    res *= DedekindZetaTotallyRealExact<T, Tint>(ord, r / 2, os);
  }
  if (m % 2 == 1 || square) {
    return T_abs(res) * local;
  }
  if (r % 2 == 0) {
    // L(1 - r, chi_{E/K}) = zeta_E(1 - r) / zeta_K(1 - r), E = K(sqrt disc)
    // totally real
    NumberFieldOrder<T, Tint> ordE =
        OrderOfQuadraticExtension(ord, disc, false, os);
    res *= DedekindZetaTotallyRealExact<T, Tint>(ordE, r / 2, os) /
           DedekindZetaTotallyRealExact<T, Tint>(ord, r / 2, os);
    return T_abs(res) * local;
  }
  // r odd: L(1 - r, chi_{E/K}), E = K(sqrt disc) a CM field
  NumberFieldOrder<T, Tint> ordE =
      OrderOfQuadraticExtension(ord, disc, true, os);
  Tint M = MinkowskiBoundGL<Tint>(deg * m);
  T factor = res * local * UniversalScalarConversion<T, Tint>(M);
  std::vector<QuadHeckeLData<T>> l_data =
      CMQuadHeckeLData<T, Tint>(ordE, ord.field.Phi, {r});
  return ExactMassFromLValues<T, Tint>(factor, l_data, M, os);
}

// clang-format off
#endif  // SRC_GENERA_MASSTOTALLYREALQUADRATIC_H_
// clang-format on
