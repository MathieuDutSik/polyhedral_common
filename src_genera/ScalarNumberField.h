// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_SCALARNUMBERFIELD_H_
#define SRC_GENERA_SCALARNUMBERFIELD_H_

// clang-format off
#include "ScalarPolynomialModQ.h"
#include "CyclotomicArithmetic.h"
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "MAT_Matrix.h"
#include "MAT_MatrixSolutionMat.h"
#include <initializer_list>
#include <optional>
#include <string>
#include <type_traits>
#include <cstdint>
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
 */

/*
  An element of E: its deg coordinates on the basis of the powers of theta
  (zeta). The ring operations needing E (EMul, EInv, EConj, ...) take the
  field; the sum, the difference and the product by a rational are
  operators.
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
  bool is_zero() const {
    for (auto const &x : c) {
      if (x != 0) {
        return false;
      }
    }
    return true;
  }
  ElemE &operator+=(ElemE const &b) {
    for (size_t i = 0; i < c.size(); i++) {
      c[i] += b.c[i];
    }
    return *this;
  }
  ElemE &operator-=(ElemE const &b) {
    for (size_t i = 0; i < c.size(); i++) {
      c[i] -= b.c[i];
    }
    return *this;
  }
  ElemE &operator*=(T const &x) {
    for (auto &y : c) {
      y *= x;
    }
    return *this;
  }
  bool operator==(ElemE const &b) const { return c == b.c; }
};

template <typename T> ElemE<T> operator+(ElemE<T> a, ElemE<T> const &b) {
  return a += b;
}
template <typename T> ElemE<T> operator-(ElemE<T> a, ElemE<T> const &b) {
  return a -= b;
}
template <typename T> ElemE<T> operator-(ElemE<T> a) {
  for (auto &x : a) {
    x = -x;
  }
  return a;
}
// T is read off the element, so that the scalar may be an expression of
// the number type (as GMP's a / b) converted to T
template <typename T>
ElemE<T> operator*(ElemE<T> a, std::type_identity_t<T> const &x) {
  return a *= x;
}
template <typename T>
ElemE<T> operator*(std::type_identity_t<T> const &x, ElemE<T> a) {
  return a *= x;
}

/*
  A number field E with an involution: d > 0 is Q(zeta_d) on the powers of
  zeta, with the complex conjugation; d = 0 is a field Q(theta) on the
  powers of theta, Phi the minimal polynomial of theta (monic, integral)
  and conj the image of theta by the involution on the same basis. The
  involution is the complex conjugation for a CM field (Hermitian forms)
  and the identity, conj = theta, for the quadratic forms. It is built by
  NumberFieldCyclotomic or NumberFieldOfPolynomial, not filled by hand.
 */
template <typename T> struct NumberField {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int64_t d;
  int deg;
  PolyZ<Tint> Phi;
  ElemE<T> conj;
};

template <typename T>
inline ElemE<T> EReduce(std::vector<T> a, NumberField<T> const &K) {
  using Tint = typename NumberField<T>::Tint;
  int deg = K.deg;
  for (int k = static_cast<int>(a.size()) - 1; k >= deg; k--) {
    T c = a[k];
    if (c != 0) {
      for (int j = 0; j <= deg; j++) {
        a[k - deg + j] -= c * UniversalScalarConversion<T, Tint>(K.Phi[j]);
      }
    }
  }
  a.resize(deg, T(0));
  return ElemE<T>(std::move(a));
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
      std::cerr << "CYCLO: a negative power of theta\n";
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

template <typename T>
inline ElemE<T> EConj(ElemE<T> const &a, NumberField<T> const &K) {
  if (K.d == 0) {
    // a(conj(theta)) by Horner
    ElemE<T> res(K.deg, T(0));
    for (int i = K.deg - 1; i >= 0; i--) {
      res = EMul(res, K.conj, K);
      res[0] += a[i];
    }
    return res;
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
                          int64_t q) {
  if (a.is_zero()) {
    return 1 << 28;
  }
  return RationalValuation(DeterminantMat(EMulMatrix(a, K)), q);
}

// the residue at zeta = 1 modulo q of a P-integral element
template <typename T>
inline typename underlying_z_ring<T>::ring_type EResidue(ElemE<T> const &a,
                                                        int64_t q) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  Tint qz = UniversalScalarConversion<Tint, int64_t>(q);
  Tint res(0);
  for (auto &x : a) {
    Tint num = ResInt(GetNumerator_z(x), qz);
    Tint den = ResInt(GetDenominator_z(x), qz);
    Tint prod = num * mod_inv(den, qz);
    res += prod;
    res = ResInt(res, qz);
  }
  return res;
}

template <typename T>
inline bool EIsOne(ElemE<T> const &a) {
  ElemE<T> b = a;
  b[0] -= 1;
  return b.is_zero();
}

template <typename T>
inline ElemE<T> EOne(NumberField<T> const &K) { return EZetaPower(0, K); }

// Q(zeta_d) with the complex conjugation, zeta -> zeta^{-1}.
template <typename T> NumberField<T> NumberFieldCyclotomic(int64_t d) {
  using Tint = typename NumberField<T>::Tint;
  NumberField<T> K;
  K.d = d;
  K.Phi = CyclotomicPolynomial<Tint>(static_cast<int>(d));
  K.deg = static_cast<int>(K.Phi.size()) - 1;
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
  K.deg = static_cast<int>(Phi.size()) - 1;
  K.conj = conj;
#ifdef SANITY_CHECK_NUMBER_FIELD
  if (K.deg < 1 || Phi[K.deg] != 1) {
    std::cerr << "NUMBERFIELD: the polynomial of theta is not monic of "
                 "degree at least 1\n";
    throw TerminalException{1};
  }
  if (static_cast<int>(conj.size()) != K.deg) {
    std::cerr << "NUMBERFIELD: the image of theta has " << conj.size()
              << " coordinates for a field of degree " << K.deg << "\n";
    throw TerminalException{1};
  }
  // the involution: Phi(conj) = 0 and conj(conj(theta)) = theta
  ElemE<T> val(K.deg, T(0));
  for (int i = K.deg; i >= 0; i--) {
    val = EMul(val, conj, K);
    val[0] += UniversalScalarConversion<T, typename NumberField<T>::Tint>(Phi[i]);
  }
  if (!val.is_zero()) {
    std::cerr << "NUMBERFIELD: the image of theta is not a root of Phi\n";
    throw TerminalException{1};
  }
  if (!(EConj(conj, K) == EZetaPower(1, K))) {
    std::cerr << "NUMBERFIELD: the map of theta is not an involution\n";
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
  K.deg = static_cast<int>(Phi.size()) - 1;
  return NumberFieldOfPolynomial<T>(Phi, EZetaPower(1, K));
}

/*
  The field read from the strings of the coefficients of Phi (deg + 1 of
  them, by increasing degree) and of the image of theta (deg of them), as
  written in the input files. A parsing function: it checks its input
  completely and throws with a message naming the input.
 */
template <typename T>
NumberField<T> ParseNumberField(std::vector<std::string> const &l_poly,
                                std::vector<std::string> const &l_conj,
                                std::string const &input) {
  using Tint = typename NumberField<T>::Tint;
  PolyZ<Tint> Phi;
  for (auto const &s : l_poly) {
    Phi.push_back(ParseScalar<Tint>(s));
  }
  int deg = static_cast<int>(Phi.size()) - 1;
  if (deg < 1 || Phi[deg] != 1) {
    std::cerr << input << ": the polynomial of theta must be monic of "
              << "degree at least 1\n";
    throw TerminalException{1};
  }
  if (static_cast<int>(l_conj.size()) != deg) {
    std::cerr << input << ": the image of theta needs " << deg
              << " coordinates, " << l_conj.size() << " given\n";
    throw TerminalException{1};
  }
  NumberField<T> K;
  K.d = 0;
  K.Phi = Phi;
  K.deg = deg;
  K.conj = ElemE<T>(deg, T(0));
  for (int k = 0; k < deg; k++) {
    K.conj[k] = ParseScalar<T>(l_conj[k]);
  }
  // the checks of NumberFieldOfPolynomial, on the input
  ElemE<T> val(deg, T(0));
  for (int i = deg; i >= 0; i--) {
    val = EMul(val, K.conj, K);
    val[0] += UniversalScalarConversion<T, Tint>(Phi[i]);
  }
  if (!val.is_zero() || !(EConj(K.conj, K) == EZetaPower(1, K))) {
    std::cerr << input << ": the image of theta does not define an "
              << "involution of the field\n";
    throw TerminalException{1};
  }
  return K;
}
// g(theta) in E = Q(theta), g with integer coefficients.
template <typename T>
inline ElemE<T> EPolyOfTheta(PolyQ const &g, NumberField<T> const &K) {
  ElemE<T> res(K.deg, T(0));
  ElemE<T> pw = EZetaPower(0, K);
  ElemE<T> theta = EZetaPower(1, K);
  for (size_t i = 0; i < g.size(); i++) {
    if (g[i] != 0) {
      T g_i = UniversalScalarConversion<T, int64_t>(g[i]);
      for (int t = 0; t < K.deg; t++) {
        res[t] += g_i * pw[t];
      }
    }
    pw = EMul(pw, theta, K);
  }
  return res;
}

// Tr(theta^k), k = 0, ..., kmax, theta a root of the monic f (by
// increasing degree), from the coefficients of f by Newton's identities.
template <typename T, typename Tint>
inline std::vector<T> PowerTraces(PolyZ<Tint> const &f, int kmax) {
  int deg = static_cast<int>(f.size()) - 1;
  // f = x^deg + c_{deg-1} x^{deg-1} + ... + c_0
  std::vector<T> p(kmax + 1, T(0));
  p[0] = deg;
  for (int k = 1; k <= kmax; k++) {
    T s(0);
    // Newton: p_k + c_{deg-1} p_{k-1} + ... = -k c_{deg-k} for k <= deg
    for (int i = 1; i <= std::min(k - 1, deg); i++) {
      s += UniversalScalarConversion<T, Tint>(f[deg - i]) * p[k - i];
    }
    if (k <= deg) {
      s += UniversalScalarConversion<T, int64_t>(k) *
           UniversalScalarConversion<T, Tint>(f[deg - k]);
    }
    p[k] = -s;
  }
  return p;
}

// The trace form on the powers of theta: the matrix (Tr(theta^{a + b}))
// for 0 <= a, b < deg f, of determinant disc(f).
template <typename T, typename Tint>
inline MyMatrix<T> PowerTraceMatrix(PolyZ<Tint> const &f) {
  int deg = static_cast<int>(f.size()) - 1;
  std::vector<T> pt = PowerTraces<T>(f, 2 * deg);
  MyMatrix<T> M(deg, deg);
  for (int a = 0; a < deg; a++) {
    for (int b = 0; b < deg; b++) {
      M(a, b) = pt[a + b];
    }
  }
  return M;
}

// clang-format off
#endif  // SRC_GENERA_SCALARNUMBERFIELD_H_
// clang-format on
