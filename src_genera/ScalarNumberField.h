// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_SCALARNUMBERFIELD_H_
#define SRC_GENERA_SCALARNUMBERFIELD_H_

// clang-format off
#include "ScalarPolynomialModQ.h"
#include "ValuationOfZero.h"
#include "CyclotomicArithmetic.h"
#include "ArithmeticFunctions.h"
#include "RingDescription.h"
#include "MAT_Matrix.h"
#include "MAT_MatrixSolutionMat.h"
#include <algorithm>
#include <initializer_list>
#include <optional>
#include <type_traits>
#include <cstdint>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_NUMBER_FIELD
#endif


/*
  The scalar type of the number fields: the elements of E = Q(theta) on
  the basis of the powers of theta (Q(zeta_d) on the powers of zeta, or a
  field given by the minimal polynomial of theta and the complex conjugate
  of theta): products, inverses, conjugation, the norm valuation, the
  power traces. The primes of E, their valuations and residues are in
  PrimeDecomposition.h, the abelian fields as subfields of Q(zeta_n) in
  ScalarAbelianField.h.

  References:
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Sections 4.2.2-4.2.3: the standard and matrix
    representations; Section 4.3, Proposition 4.3.3: the power traces)
 */

/*
  An element of E: its deg coordinates on the basis of the powers of theta
  (zeta). It has no arithmetic of its own: the field is the description
  (RingDescription.h) that every operation takes, last (EAdd, EMul, EInv,
  EConj, the product EScale by a rational, ...).
 */
template <typename T> struct ElemE {
  std::vector<T> c;

  ElemE() = default;
  ElemE(size_t n, T const &x) : c(n, x) {}
  explicit ElemE(size_t n) : c(n, T(0)) {}
  ElemE(std::initializer_list<T> l) : c(l) {}
  explicit ElemE(std::vector<T> v) : c(std::move(v)) {}

  size_t size() const { return c.size(); }
  T &operator[](size_t i) { return c[i]; }
  T const &operator[](size_t i) const { return c[i]; }
  auto begin() { return c.begin(); }
  auto end() { return c.end(); }
  auto begin() const { return c.begin(); }
  auto end() const { return c.end(); }
};

/*
  A number field E with an involution: d > 0 is Q(zeta_d) on the powers of
  zeta, with the complex conjugation; d = 0 is a field Q(theta) on the
  powers of theta, Phi the minimal polynomial of theta (monic, integral)
  and conj the image of theta by the involution on the same basis. The
  involution is the complex conjugation for a CM field (Hermitian forms)
  and the identity, conj = theta, for the quadratic forms. It is built by
  NumberFieldCyclotomic or NumberFieldOfPolynomial, not filled by hand.
  The index d is a machine integer: the elements of Q(zeta_d) are reduced
  from vectors of d coordinates, so d is bounded by the memory.
 */
template <typename T> struct NumberField {
  using Tint = typename underlying_z_ring<T>::ring_type;
  using Elt = ElemE<T>;
  static constexpr bool is_field = true;
  int64_t d;
  int deg;
  PolyZ<Tint> Phi;
  ElemE<T> conj;
};

template <typename T>
inline ElemE<T> EReduce(std::vector<T> a, NumberField<T> const &K) {
  using Tint = typename NumberField<T>::Tint;
  return ElemE<T>(PolyReduceMonic(
      std::move(a), UniversalStdVectorScalarConversion<T, Tint>(K.Phi)));
}

template <typename T> ElemE<T> EZero(NumberField<T> const &K) {
  return ElemE<T>(UniversalScalarConversion<size_t, int>(K.deg), T(0));
}

template <typename T>
ElemE<T> EAdd(ElemE<T> a, ElemE<T> const &b, NumberField<T> const &) {
  for (size_t i = 0; i < a.size(); i++) {
    a[i] += b[i];
  }
  return a;
}

template <typename T>
ElemE<T> ESub(ElemE<T> a, ElemE<T> const &b, NumberField<T> const &) {
  for (size_t i = 0; i < a.size(); i++) {
    a[i] -= b[i];
  }
  return a;
}

template <typename T> ElemE<T> ENeg(ElemE<T> a, NumberField<T> const &) {
  for (auto &x : a.c) {
    x = -x;
  }
  return a;
}

// s a, s a rational (T is read off the field, so that s may be an
// expression of the number type, as GMP's a / b)
template <typename T>
ElemE<T> EScale(std::type_identity_t<T> const &s, ElemE<T> a,
                NumberField<T> const &) {
  for (auto &x : a.c) {
    x *= s;
  }
  return a;
}

// the rational x as an element of E
template <typename T>
ElemE<T> EOfRational(std::type_identity_t<T> const &x, NumberField<T> const &K) {
  ElemE<T> res = EZero(K);
  res[0] = x;
  return res;
}

template <typename T>
bool EIsZero(ElemE<T> const &a, NumberField<T> const &) {
  for (auto const &x : a.c) {
    if (x != 0) {
      return false;
    }
  }
  return true;
}

template <typename T>
bool EEqual(ElemE<T> const &a, ElemE<T> const &b, NumberField<T> const &) {
  return a.c == b.c;
}

template <typename T>
inline ElemE<T> EMul(ElemE<T> const &a, ElemE<T> const &b, NumberField<T> const &K) {
  std::vector<T> c(a.size() + b.size(), T(0));
  for (size_t i = 0; i < a.size(); i++) {
    if (a[i] != 0) {
      for (size_t j = 0; j < b.size(); j++) {
        c[i + j] += a[i] * b[j];
      }
    }
  }
  return EReduce(c, K);
}

template <typename T>
inline ElemE<T> EZetaPower(int64_t t, NumberField<T> const &K) {
  if (K.d == 0) {
    // theta^t, t >= 0
#ifdef SANITY_CHECK_NUMBER_FIELD
    if (t < 0) {
      std::cerr << "NUMBERFIELD: a negative power of theta\n";
      throw TerminalException{1};
    }
#endif
    std::vector<T> c(std::max<int64_t>(t + 1, K.deg), T(0));
    c[t] = 1;
    return EReduce(c, K);
  }
  std::vector<T> c(K.d, T(0));
  c[((t % K.d) + K.d) % K.d] = 1;
  return EReduce(c, K);
}

// sum_i c_i x^i, by Horner
template <typename T>
inline ElemE<T> EEvalPolynomial(std::vector<T> const &c, ElemE<T> const &x,
                                NumberField<T> const &K) {
  ElemE<T> res(K.deg, T(0));
  for (size_t i = c.size(); i-- > 0;) {
    res = EMul(res, x, K);
    res[0] += c[i];
  }
  return res;
}

template <typename T>
inline ElemE<T> EConj(ElemE<T> const &a, NumberField<T> const &K) {
  if (K.d == 0) {
    // a(conj(theta))
    return EEvalPolynomial(a.c, K.conj, K);
  }
  std::vector<T> c(K.d, T(0));
  for (int t = 0; t < K.deg; t++) {
    c[(K.d - t) % K.d] += a[t];
  }
  return EReduce(c, K);
}

template <typename T>
inline MyMatrix<T> EMulMatrix(ElemE<T> const &a, NumberField<T> const &K) {
  MyMatrix<T> M(K.deg, K.deg);
  for (int j = 0; j < K.deg; j++) {
    ElemE<T> c = EMul(a, EZetaPower(j, K), K);
    for (int i = 0; i < K.deg; i++) {
      M(j, i) = c[i];
    }
  }
  return M;
}

template <typename T>
inline ElemE<T> EInv(ElemE<T> const &a, NumberField<T> const &K) {
  // x a = 1: x M_a = e_0 with the rows of M_a the a zeta^j
  MyVector<T> e0 = ZeroVector<T>(K.deg);
  e0(0) = 1;
  std::optional<MyVector<T>> sol = SolutionMat(EMulMatrix(a, K), e0);
#ifdef SANITY_CHECK_NUMBER_FIELD
  if (!sol) {
    std::cerr << "NUMBERFIELD: the inverse of zero\n";
    throw TerminalException{1};
  }
#endif
  ElemE<T> x(K.deg);
  for (int i = 0; i < K.deg; i++) {
    x[i] = (*sol)(i);
  }
  return x;
}

// v_q(N(a)), large for zero (the valuations at the primes of E are in
// PrimeDecomposition.h)
template <typename T>
inline int ENormValuation(ElemE<T> const &a, NumberField<T> const &K,
                          typename underlying_z_ring<T>::ring_type const &q) {
  if (EIsZero(a, K)) {
    return VALUATION_OF_ZERO;
  }
  return RationalValuation(DeterminantMat(EMulMatrix(a, K)), q);
}

// the residue at zeta = 1 modulo q of a P-integral element
template <typename T>
inline typename underlying_z_ring<T>::ring_type
EResidue(ElemE<T> const &a, typename underlying_z_ring<T>::ring_type const &q) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  Tint res(0);
  for (auto &x : a) {
    Tint num = ResInt(GetNumerator_z(x), q);
    Tint den = ResInt(GetDenominator_z(x), q);
    Tint prod = num * mod_inv(den, q);
    res += prod;
    res = ResInt(res, q);
  }
  return res;
}

template <typename T>
inline ElemE<T> EOne(NumberField<T> const &K) { return EZetaPower(0, K); }

static_assert(FieldDescription<NumberField<mpq_class>>);

// Whether theta -> K.conj defines an involution of K = Q(theta), K.d = 0:
// Phi(conj) = 0 and conj(conj(theta)) = theta.
template <typename T> bool EIsInvolutionOfField(NumberField<T> const &K) {
  using Tint = typename NumberField<T>::Tint;
  ElemE<T> val = EEvalPolynomial(
      UniversalStdVectorScalarConversion<T, Tint>(K.Phi), K.conj, K);
  return EIsZero(val, K) && EEqual(EConj(K.conj, K), EZetaPower(1, K), K);
}

// Q(zeta_d) with the complex conjugation, zeta -> zeta^{-1}.
template <typename T> NumberField<T> NumberFieldCyclotomic(int64_t d) {
  using Tint = typename NumberField<T>::Tint;
  NumberField<T> K;
  K.d = d;
  K.Phi = CyclotomicPolynomial<Tint>(UniversalScalarConversion<int, int64_t>(d));
  K.deg = UniversalScalarConversion<int, size_t>(K.Phi.size()) - 1;
  K.conj = EZetaPower(d - 1, K);
  return K;
}

/*
  Q(theta), theta a root of the monic integral Phi (by increasing degree),
  with the involution sending theta to conj (on the powers of theta).
 */
template <typename T>
NumberField<T> NumberFieldOfPolynomial(PolyZ<typename NumberField<T>::Tint> const &Phi,
                                       ElemE<T> const &conj) {
  NumberField<T> K;
  K.d = 0;
  K.Phi = Phi;
  K.deg = UniversalScalarConversion<int, size_t>(Phi.size()) - 1;
  K.conj = conj;
#ifdef SANITY_CHECK_NUMBER_FIELD
  if (K.deg < 1 || Phi[K.deg] != 1) {
    std::cerr << "NUMBERFIELD: the polynomial of theta is not monic of "
                 "degree at least 1\n";
    throw TerminalException{1};
  }
  if (UniversalScalarConversion<int, size_t>(conj.size()) != K.deg) {
    std::cerr << "NUMBERFIELD: the image of theta has " << conj.size()
              << " coordinates for a field of degree " << K.deg << "\n";
    throw TerminalException{1};
  }
  // the involution: Phi(conj) = 0 and conj(conj(theta)) = theta
  if (!EIsInvolutionOfField(K)) {
    std::cerr << "NUMBERFIELD: the image of theta does not define an "
                 "involution of the field\n";
    throw TerminalException{1};
  }
#endif
  return K;
}

// Q(theta) with the identity involution, for the quadratic forms.
template <typename T>
NumberField<T> NumberFieldOfPolynomial(PolyZ<typename NumberField<T>::Tint> const &Phi) {
  NumberField<T> K;
  K.d = 0;
  K.Phi = Phi;
  K.deg = UniversalScalarConversion<int, size_t>(Phi.size()) - 1;
  return NumberFieldOfPolynomial<T>(Phi, EZetaPower(1, K));
}

// g(theta) in E = Q(theta), g modulo q lifted to its residues in [0, q).
template <typename T>
inline ElemE<T> EPolyOfTheta(PolyQ const &g, NumberField<T> const &K) {
  std::vector<T> c;
  for (T_residue x : g) {
    c.push_back(UniversalScalarConversion<T, int64_t>(ResToSigned(x)));
  }
  return EEvalPolynomial(c, EZetaPower(1, K), K);
}

// clang-format off
#endif  // SRC_GENERA_SCALARNUMBERFIELD_H_
// clang-format on
