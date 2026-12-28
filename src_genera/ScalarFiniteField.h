// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_SCALARFINITEFIELD_H_
#define SRC_GENERA_SCALARFINITEFIELD_H_

// clang-format off
#include "ScalarPolynomialModQ.h"
#include "RingDescription.h"
#include "NumberTheoryModular.h"
#include <compare>
#include <cstdint>
#include <functional>
#include <iostream>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_FINITE_FIELD
#endif

/*
  The finite fields F_q = F_p[x] / (mu), mu monic irreducible of degree f,
  q = p^f: the scalar type of the residue fields of the number fields and
  of the eigenvalues of the isometries modulo p. They are descriptions
  (RingDescription.h): the operations EAdd(a, b, F), EMul(a, b, F),
  EInv(a, F), ... take the field last, as do the other functions of the
  elements (FqTrace(a, F), FqSqrt(a, F), ...). The constructions over F_q
  (linear algebra, projective spaces, forms) are in the headers that use
  them.

  An element (FqElt) is a polynomial of degree < f in x, its coefficients
  in [0, p) by increasing degree, trimmed, so that 0 has no coefficient
  and equality is that of the coefficients. It does not carry the field:
  it is made and operated on through the FiniteField F (FqFromPoly,
  FqFromCoeffs, EAdd, ...), which reduces modulo p and mu.

  The codes: an element a_0 + a_1 x + ... is coded by the integer a_0 + a_1
  p + ... in [0, q), when q <= kMaxResidueModulus (q = 0 otherwise, and
  the codes are refused). The codes are the elements of two other
  descriptions of the same field: FiniteFieldCodes, whose operations do not
  allocate for f <= 2, and, for a small q, FqTables, which reads them in
  tables.
 */

// An element of F_q, by its coefficients on 1, x, ..., x^{f-1}, without
// the trailing zeros: the default one is 0.
struct FqElt {
  FqElt() = default;

  size_t size() const { return c.size(); }
  T_residue operator[](size_t i) const { return c[i]; }
  // the coefficient of x^i, 0 beyond the degree
  T_residue coeff(size_t i) const { return (i < c.size()) ? c[i] : 0; }
  auto begin() const { return c.begin(); }
  auto end() const { return c.end(); }
  // the equality of the coefficients, which is that of F_q (EEqual), so
  // that the elements can be keys
  bool operator==(FqElt const &b) const { return c == b.c; }
  auto operator<=>(FqElt const &b) const { return c <=> b.c; }

private:
  std::vector<T_residue> c;

  friend struct FqEltAccess;
};

struct FiniteField {
  using Elt = FqElt;
  static constexpr bool is_field = true;
  T_small_prime p;
  int f;
  PolyQ mu;
  // p^f, or 0 beyond kMaxResidueModulus
  uint64_t q;
  // F_p[x], the ring of mu and of the representatives of the elements
  PolyRingQ ring() const { return MakePolyRingQ(p); }
};

// the coefficients of an element, for the functions below only
struct FqEltAccess {
  static std::vector<T_residue> const &coeffs(FqElt const &a) { return a.c; }
  static FqElt make(std::vector<T_residue> c) {
    FqElt res;
    res.c = std::move(c);
    return res;
  }
};

inline FiniteField MakeFiniteField(T_small_prime p, PolyQ const &mu_in) {
  PolyRingQ R = MakePolyRingQ(p);
#ifdef SANITY_CHECK_FINITE_FIELD
  if (mu_in.degree() < 1) {
    std::cerr << "FQ: the modulus has degree < 1\n";
    throw TerminalException{1};
  }
#endif
  PolyQ mu = PolyMonic(mu_in, R);
  int f = mu.degree();
  uint64_t q = 1;
  for (int i = 0; i < f && q != 0; i++) {
    q = (q > kMaxResidueModulus / p) ? 0 : q * p;
  }
  return {p, f, std::move(mu), q};
}

// the class of a modulo mu, a a polynomial modulo p
inline FqElt FqFromPoly(PolyQ const &a, FiniteField const &F) {
  if (a.degree() >= F.f) {
    return FqEltAccess::make(PolyRem(a, F.mu, F.ring()).c);
  }
  return FqEltAccess::make(a.c);
}

// the class of sum_i a_i x^i, the a_i integers of any sign
template <typename Tcoef>
inline FqElt FqFromCoeffs(std::vector<Tcoef> const &a, FiniteField const &F) {
  PrimeField Fp{F.p};
  std::vector<T_residue> r(a.size());
  for (size_t i = 0; i < a.size(); i++) {
    r[i] = EFromInteger(a[i], Fp);
  }
  return FqFromPoly(PolyFromCoeffs(std::move(r), F.ring()), F);
}

// the polynomial of degree < f of a
inline PolyQ FqToPoly(FqElt const &a, FiniteField const &F) {
  return PolyFromCoeffs(FqEltAccess::coeffs(a), F.ring());
}

// the element of F_p, x in [0, p)
inline FqElt FqOfPrimeField(T_residue x, FiniteField const &F) {
  return FqFromPoly(PolyConstant(x, F.ring()), F);
}

inline FqElt EZero(FiniteField const &) { return FqElt(); }

inline FqElt EOne(FiniteField const &F) { return FqOfPrimeField(1, F); }

// x^k
inline FqElt FqXPower(int k, FiniteField const &F) {
  return FqFromPoly(PolyMonomial(UniversalScalarConversion<size_t, int>(k), F.ring()), F);
}

inline FqElt EAdd(FqElt const &a, FqElt const &b, FiniteField const &F) {
  return FqFromPoly(EAdd(FqToPoly(a, F), FqToPoly(b, F), F.ring()), F);
}

inline FqElt ESub(FqElt const &a, FqElt const &b, FiniteField const &F) {
  return FqFromPoly(ESub(FqToPoly(a, F), FqToPoly(b, F), F.ring()), F);
}

inline FqElt ENeg(FqElt const &a, FiniteField const &F) {
  return FqFromPoly(ENeg(FqToPoly(a, F), F.ring()), F);
}

inline FqElt EMul(FqElt const &a, FqElt const &b, FiniteField const &F) {
  return FqFromPoly(EMul(FqToPoly(a, F), FqToPoly(b, F), F.ring()), F);
}

inline bool EIsZero(FqElt const &a, FiniteField const &) { return a.size() == 0; }

inline bool EEqual(FqElt const &a, FqElt const &b, FiniteField const &) {
  return a == b;
}

inline FqElt EInv(FqElt const &a, FiniteField const &F) {
#ifdef SANITY_CHECK_FINITE_FIELD
  if (EIsZero(a, F)) {
    std::cerr << "FQ: the inverse of 0\n";
    throw TerminalException{1};
  }
#endif
  FqElt res = FqFromPoly(PolyInverseMod(FqToPoly(a, F), F.mu, F.ring()), F);
#ifdef SANITY_CHECK_FINITE_FIELD
  if (!EEqual(EMul(a, res, F), EOne(F), F)) {
    std::cerr << "FQ: the inverse is wrong\n";
    throw TerminalException{1};
  }
#endif
  return res;
}

// a^e, by the powers of the polynomial modulo mu (no conversion at each
// product, unlike the generic EPow)
inline FqElt EPow(FqElt const &a, uint64_t e, FiniteField const &F) {
  return FqFromPoly(PolyPowMod(FqToPoly(a, F), e, F.mu, F.ring()), F);
}

static_assert(FieldDescription<FiniteField>);

// a^(p^k)
inline FqElt FqFrobenius(FqElt a, int k, FiniteField const &F) {
  for (int i = 0; i < k; i++) {
    a = EPow(a, F.p, F);
  }
  return a;
}

// The trace to F_p, the sum of the f conjugates.
inline T_residue FqTrace(FqElt const &a, FiniteField const &F) {
  FqElt t;
  FqElt x = a;
  for (int i = 0; i < F.f; i++) {
    t = EAdd(t, x, F);
    x = FqFrobenius(x, 1, F);
  }
#ifdef SANITY_CHECK_FINITE_FIELD
  if (t.size() > 1) {
    std::cerr << "FQ: the trace is not in the prime field\n";
    throw TerminalException{1};
  }
#endif
  return t.coeff(0);
}

/*
  The quadratic character of u != 0, p odd: that of its norm to F_p, the
  product of its conjugates u^{p^i}, i < f (the norm is onto and takes the
  squares to the squares), with no exponent beyond p.
 */
inline int FqQuadraticCharacter(FqElt const &u, FiniteField const &F) {
#ifdef SANITY_CHECK_FINITE_FIELD
  if (EIsZero(u, F)) {
    std::cerr << "FQ: the quadratic character of 0\n";
    throw TerminalException{1};
  }
#endif
  FqElt prod = EOne(F);
  FqElt conj = u;
  for (int i = 0; i < F.f; i++) {
    prod = EMul(prod, conj, F);
    conj = FqFrobenius(conj, 1, F);
  }
#ifdef SANITY_CHECK_FINITE_FIELD
  if (prod.size() != 1) {
    std::cerr << "FQ: the norm is not in F_p\n";
    throw TerminalException{1};
  }
#endif
  return ResKronecker(prod[0], F.p);
}

// A field of more than 2^64 elements: a case not done.
inline void FqCheckCodes(FiniteField const &F) {
  if (F.q == 0) {
    std::cerr << "FQ: the field F_" << F.p << "^" << F.f
              << " is too large for the codes of its elements\n";
    throw TerminalException{1};
  }
}

inline uint64_t FqEncode(FqElt const &a, FiniteField const &F) {
  FqCheckCodes(F);
  uint64_t c = 0;
  for (size_t i = a.size(); i-- > 0;) {
    c = c * F.p + a[i];
  }
  return c;
}

inline FqElt FqDecode(uint64_t c, FiniteField const &F) {
  FqCheckCodes(F);
  std::vector<T_residue> a(F.f);
  for (int i = 0; i < F.f; i++) {
    a[i] = c % F.p;
    c /= F.p;
  }
  return FqFromPoly(PolyFromCoeffs(std::move(a), F.ring()), F);
}

/*
  A square root of a in F_q, none when a is not a square: a^(q/2) for p = 2,
  Tonelli-Shanks otherwise, with the first non-square by code as generator
  of the 2-part (half of the elements are non-squares, so it comes at once).
 */
inline std::optional<FqElt> FqSqrt(FqElt const &a, FiniteField const &F) {
  if (EIsZero(a, F)) {
    return a;
  }
  FqCheckCodes(F);
  uint64_t q = F.q;
  if (F.p == 2) {
    return EPow(a, q / 2, F);
  }
  if (FqQuadraticCharacter(a, F) != 1) {
    return {};
  }
  uint64_t Q = q - 1;
  int S = RemovePrimePower(Q, uint64_t(2));
  FqElt z;
  for (uint64_t code = 2; code < q; code++) {
    z = FqDecode(code, F);
    if (FqQuadraticCharacter(z, F) == -1) {
      break;
    }
  }
  FqElt one = EOne(F);
  FqElt c = EPow(z, Q, F);
  FqElt t = EPow(a, Q, F);
  FqElt r = EPow(a, (Q + 1) / 2, F);
  int M = S;
  while (!EEqual(t, one, F)) {
    int i = 0;
    FqElt t2 = t;
    while (!EEqual(t2, one, F)) {
      t2 = EMul(t2, t2, F);
      i++;
    }
    FqElt b = c;
    for (int j = 0; j < M - i - 1; j++) {
      b = EMul(b, b, F);
    }
    M = i;
    c = EMul(b, b, F);
    t = EMul(t, c, F);
    r = EMul(r, b, F);
  }
#ifdef SANITY_CHECK_FINITE_FIELD
  if (!EEqual(EMul(r, r, F), a, F)) {
    std::cerr << "FQ: the square root is wrong\n";
    throw TerminalException{1};
  }
#endif
  return r;
}

/*
  F_q on the codes of its elements: the operations do not allocate for
  f <= 2 (mu = x^2 + c_1 x + c_0, x^2 = -c_1 x - c_0) and go through the
  elements otherwise; under SANITY_CHECK_FINITE_FIELD they are checked
  against the operations on the elements.
 */
struct FiniteFieldCodes {
  using Elt = uint64_t;
  static constexpr bool is_field = true;
  // the field, which outlives the description
  std::reference_wrapper<FiniteField const> field;
};

inline FiniteFieldCodes MakeFiniteFieldCodes(FiniteField const &F) {
  FqCheckCodes(F);
  return {std::cref(F)};
}

inline uint64_t FqCodeAddFast(uint64_t x, uint64_t y, FiniteField const &F) {
  PrimeField Fp{F.p};
  if (F.f == 1) {
    return EAdd(x, y, Fp);
  }
  if (F.f == 2) {
    T_residue a = EAdd(x % F.p, y % F.p, Fp);
    T_residue b = EAdd(x / F.p, y / F.p, Fp);
    return a + F.p * b;
  }
  return FqEncode(EAdd(FqDecode(x, F), FqDecode(y, F), F), F);
}

inline uint64_t FqCodeNegFast(uint64_t x, FiniteField const &F) {
  PrimeField Fp{F.p};
  if (F.f == 1) {
    return ENeg(x, Fp);
  }
  if (F.f == 2) {
    return ENeg(x % F.p, Fp) + F.p * ENeg(x / F.p, Fp);
  }
  return FqEncode(ENeg(FqDecode(x, F), F), F);
}

inline uint64_t FqCodeMulFast(uint64_t x, uint64_t y, FiniteField const &F) {
  PrimeField Fp{F.p};
  if (F.f == 1) {
    return EMul(x, y, Fp);
  }
  if (F.f == 2) {
    T_residue p = F.p;
    T_residue a1 = x % p, b1 = x / p, a2 = y % p, b2 = y / p;
    T_residue bb = EMul(b1, b2, Fp);
    T_residue a = ESub(EMul(a1, a2, Fp), EMul(F.mu.c[0], bb, Fp), Fp);
    T_residue b = ESub(EAdd(EMul(a1, b2, Fp), EMul(a2, b1, Fp), Fp),
                       EMul(F.mu.c[1], bb, Fp), Fp);
    return a + p * b;
  }
  return FqEncode(EMul(FqDecode(x, F), FqDecode(y, F), F), F);
}

inline uint64_t FqCodeInvFast(uint64_t x, FiniteField const &F) {
#ifdef SANITY_CHECK_FINITE_FIELD
  if (x == 0) {
    std::cerr << "FQ: the inverse of 0\n";
    throw TerminalException{1};
  }
#endif
  PrimeField Fp{F.p};
  if (F.f == 1) {
    return EInv(x, Fp);
  }
  if (F.f == 2) {
    // (a + b x)(a + b x') = a^2 - c_1 a b + c_0 b^2, x' = -c_1 - x
    T_residue p = F.p;
    T_residue a = x % p, b = x / p;
    T_residue c0 = F.mu.c[0], c1 = F.mu.c[1];
    T_residue norm = EAdd(ESub(EMul(a, a, Fp), EMul(c1, EMul(a, b, Fp), Fp), Fp),
                          EMul(c0, EMul(b, b, Fp), Fp), Fp);
    T_residue ni = EInv(norm, Fp);
    T_residue ca = EMul(ESub(a, EMul(c1, b, Fp), Fp), ni, Fp);
    T_residue cb = EMul(ENeg(b, Fp), ni, Fp);
    return ca + p * cb;
  }
  return FqEncode(EInv(FqDecode(x, F), F), F);
}

inline uint64_t EZero(FiniteFieldCodes const &) { return 0; }
inline uint64_t EOne(FiniteFieldCodes const &) { return 1; }

inline uint64_t EAdd(uint64_t x, uint64_t y, FiniteFieldCodes const &C) {
  uint64_t z = FqCodeAddFast(x, y, C.field.get());
#ifdef SANITY_CHECK_FINITE_FIELD
  if (z != FqEncode(EAdd(FqDecode(x, C.field.get()), FqDecode(y, C.field.get()), C.field.get()), C.field.get())) {
    std::cerr << "FQ: the sum of the codes is wrong\n";
    throw TerminalException{1};
  }
#endif
  return z;
}

inline uint64_t ENeg(uint64_t x, FiniteFieldCodes const &C) {
  uint64_t z = FqCodeNegFast(x, C.field.get());
#ifdef SANITY_CHECK_FINITE_FIELD
  if (z != FqEncode(ENeg(FqDecode(x, C.field.get()), C.field.get()), C.field.get())) {
    std::cerr << "FQ: the opposite of the code is wrong\n";
    throw TerminalException{1};
  }
#endif
  return z;
}

inline uint64_t ESub(uint64_t x, uint64_t y, FiniteFieldCodes const &C) {
  return EAdd(x, ENeg(y, C), C);
}

inline uint64_t EMul(uint64_t x, uint64_t y, FiniteFieldCodes const &C) {
  uint64_t z = FqCodeMulFast(x, y, C.field.get());
#ifdef SANITY_CHECK_FINITE_FIELD
  if (z != FqEncode(EMul(FqDecode(x, C.field.get()), FqDecode(y, C.field.get()), C.field.get()), C.field.get())) {
    std::cerr << "FQ: the product of the codes is wrong\n";
    throw TerminalException{1};
  }
#endif
  return z;
}

inline uint64_t EInv(uint64_t x, FiniteFieldCodes const &C) {
  uint64_t z = FqCodeInvFast(x, C.field.get());
#ifdef SANITY_CHECK_FINITE_FIELD
  if (z != FqEncode(EInv(FqDecode(x, C.field.get()), C.field.get()), C.field.get())) {
    std::cerr << "FQ: the inverse of the code is wrong\n";
    throw TerminalException{1};
  }
#endif
  return z;
}

inline bool EIsZero(uint64_t x, FiniteFieldCodes const &) { return x == 0; }
inline bool EEqual(uint64_t x, uint64_t y, FiniteFieldCodes const &) {
  return x == y;
}

static_assert(FieldDescription<FiniteFieldCodes>);

/*
  F_q for a small q as tables on the codes: the products of the orbit
  enumerations are read there, without the polynomial arithmetic and the
  allocations of every product (the orbits of P^11(F_4), 5.6 10^6 points,
  under the centralizer of (A2^12, w) took about ten minutes per class).
 */
struct FqTables {
  using Elt = int;
  static constexpr bool is_field = true;
  uint64_t q;
  std::vector<int> add;
  std::vector<int> mul;
  std::vector<int> neg;
  std::vector<int> inv;
};

// the largest q for which BuildFqTables is used: q^2 entries per table
inline constexpr size_t fq_tables_max_q = 4096;

inline FqTables BuildFqTables(FiniteField const &F) {
  FiniteFieldCodes C = MakeFiniteFieldCodes(F);
  uint64_t q = F.q;
  FqTables tb{q, std::vector<int>(q * q), std::vector<int>(q * q),
              std::vector<int>(q, 0), std::vector<int>(q, 0)};
  for (uint64_t a = 0; a < q; a++) {
    for (uint64_t b = 0; b < q; b++) {
      int s = UniversalScalarConversion<int, uint64_t>(EAdd(a, b, C));
      tb.add[a * q + b] = s;
      if (s == 0) {
        tb.neg[a] = UniversalScalarConversion<int, uint64_t>(b);
      }
      int c = UniversalScalarConversion<int, uint64_t>(EMul(a, b, C));
      tb.mul[a * q + b] = c;
      if (c == 1) {
        tb.inv[a] = UniversalScalarConversion<int, uint64_t>(b);
      }
    }
  }
  return tb;
}

inline int EZero(FqTables const &) { return 0; }
inline int EOne(FqTables const &) { return 1; }
inline int EAdd(int x, int y, FqTables const &tb) {
  return tb.add[static_cast<size_t>(x) * tb.q + static_cast<size_t>(y)];
}
inline int ENeg(int x, FqTables const &tb) {
  return tb.neg[static_cast<size_t>(x)];
}
inline int ESub(int x, int y, FqTables const &tb) {
  return EAdd(x, ENeg(y, tb), tb);
}
inline int EMul(int x, int y, FqTables const &tb) {
  return tb.mul[static_cast<size_t>(x) * tb.q + static_cast<size_t>(y)];
}
inline int EInv(int x, FqTables const &tb) {
  return tb.inv[static_cast<size_t>(x)];
}
inline bool EIsZero(int x, FqTables const &) { return x == 0; }
inline bool EEqual(int x, int y, FqTables const &) { return x == y; }

static_assert(FieldDescription<FqTables>);

// clang-format off
#endif  // SRC_GENERA_SCALARFINITEFIELD_H_
// clang-format on
