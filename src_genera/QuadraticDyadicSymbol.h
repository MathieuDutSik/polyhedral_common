// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICDYADICSYMBOL_H_
#define SRC_GENERA_QUADRATICDYADICSYMBOL_H_

// clang-format off
#include "ScalarNumberField.h"
#include "ScalarFiniteField.h"
#include "LocalJordan.h"
#include "LocalSymbol.h"
#include "Valuation.h"
#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUADRATIC_DYADIC_SYMBOL
#endif

/*
  Quadratic lattices over a number field K at a dyadic prime P, of
  ramification index e and residue degree f over 2, on the powers of a local
  generator (PrimeIdealLocal of PrimeDecomposition.h):
  - the quadratic defect, the Hilbert symbol, the Hasse and the Witt
    invariants of elements and of diagonal forms (after Hecke.jl,
    NumField/Hilbert.jl, by Kirschmer);
  - the invariants of O'Meara 93:28 of a lattice (KirschmerSymbolDyadic):
    on a Jordan splitting with components L_i of scales s_i, the norm
    generators a_i, u_i = v(a_i), the weights w_i and the f_i, and the
    test of isometry of two lattices of the same space
    (IsLocallyIsometricDyadic);
  - the square classes of K_P^*: an F_2-basis of K_P^* / K_P^*2, the
    coordinates of an element and the Hilbert pairing on the basis
    (DyadicSquareClasses), so that a local symbol is integer data
    (QuadDyadicLocalSymbol, LocalSymbol.h) compared by
    QuadDyadicSymbolEquivalent without the elements.

  The square classes. K_P^* = pi^Z x U, and U / U^2 has dimension e f + 1
  over F_2 (O'Meara 63:9): with U_w = 1 + P^w, a unit is a square modulo
  U_{w+1} at an even w < 2 e (the residue field is perfect: 1 + b pi^w =
  (1 + t pi^{w/2})^2 modulo pi^{w+1}, t^2 = b, as 2 pi^{w/2} is in
  P^{w+1}); at an odd w < 2 e the classes of U_w / U_{w+1} U^2 are those of
  the residue field, of dimension f; at w = 2 e, 1 + 4 c is a square iff
  the trace of the residue of c is 0 (O'Meara 63:3); and U_{2e+1} is in U^2
  (63:1). So the basis: bit 0 the class of pi, the bit 1 + k f + j the
  class of 1 + theta^j pi^{2k+1} (0 <= k < e, 0 <= j < f, theta^j
  reducing to the monomial x^j of F = F_2[x] / g), and the bit 1 + e f the
  class of 1 + 4 delta, delta a lift of a monomial of trace 1. The
  coordinates of a unit are read off level by level: the residue of (u -
  1) / pi^w on the monomials at an odd level, a square removed at an even
  one, the trace at 2 e.

  The quadratic defect of a unit (O'Meara 63:2) depends only on its class:
  on the normalized form of the class it is pi^w for the least odd level w
  with a nonzero bit (the residue of (u - 1) / pi^w is then not 0, and a
  unit 1 + b pi^w with an odd w < 2 e and b a unit has defect pi^w), 4 when
  only the bit of 1 + 4 delta is set, and 0 (of valuation +infinity) for the squares. The
  Hilbert symbol is bilinear and is kept as the pairing of the basis.

  References:
  - O. T. O'Meara, Introduction to Quadratic Forms, Grundlehren 117,
    Springer, 1963. (63:1-63:9, the quadratic defect and the square
    classes; 93:28, the invariants of a lattice at a dyadic prime)
  - M. Kirschmer, Definite quadratic and hermitian forms with small class
    number, Habilitation thesis, RWTH Aachen, 2016. (Definition 3.1.1 and
    Algorithm 3.1.3: the quadratic defect; Theorem 3.3.13: the dyadic
    isometry test, after O'Meara 93:28)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language,
    ISSAC 2017, 157-164. (QuadForm/Quad/Genus.jl: _genus_symbol, ==)
 */

template <typename T>
inline ElemE<T> LiftResidue(FqElt const &r, NumberField<T> const &K) {
  ElemE<T> x = EZero(K);
  for (size_t i = 0; i < r.size(); i++) {
    x[i] = UniversalScalarConversion<T, T_residue>(r[i]);
  }
  return x;
}

// pi^k, pi the uniformizer of P.
template <typename T>
inline ElemE<T> PiPower(int k, PrimeIdealLocal<T> const &P) {
  return LocalShift(EOne(P.K), -k, P);
}

/*
  A lift of the square root of the residue of x in the residue field F of
  characteristic 2 (the Frobenius x -> x^2 is a bijection, its inverse
  x^{2^{f-1}}).
 */
template <typename T>
inline ElemE<T> ResidueSqrtLift(ElemE<T> const &x, PrimeIdealLocal<T> &P,
                                FiniteField const &F) {
  return LiftResidue(EApply(FrobeniusPower{F.f - 1}, LocalResidue(x, P), F), P.K);
}

// The quadratic defect of a unit at a dyadic prime.
template <typename T> struct QuadUnitDefect {
  // the defect (+infinity for a square)
  Valuation defect;
  // a unit in the same square class whose difference with 1 has that
  // valuation
  ElemE<T> unit;
};

template <typename T>
inline QuadUnitDefect<T> QuadDefectUnit(ElemE<T> a, PrimeIdealLocal<T> &P,
                                            FiniteField const &F) {
  NumberField<T> const &K = P.K;
  ElemE<T> s = ResidueSqrtLift(a, P, F);
  a = EMul(a, EInv(EMul(s, s, K), K), K);
  auto val1 = [&](ElemE<T> const &x) -> Valuation {
    return LocalVal(ESub(x, EOne(K), K), P);
  };
  Valuation w = val1(a);
  int ee = 2 * P.e;
  // w < ee: w is finite
  while (w < ee && w.value() % 2 == 0) {
    ElemE<T> am1 = ESub(a, EOne(K), K);
    ElemE<T> t = ResidueSqrtLift(LocalShift(am1, w.value(), P), P, F);
    ElemE<T> c = EAdd(EOne(K), EMul(t, PiPower(w.value() / 2, P), K), K);
    a = EMul(a, EInv(EMul(c, c, K), K), K);
    w = val1(a);
  }
  if (w > ee) {
    return {Valuation::infinite(), EOne(K)};
  }
  if (w == ee) {
    ElemE<T> am1 = ESub(a, EOne(K), K);
    FqElt c = LocalResidue(EScale(T(1) / T(4), am1, K), P);
    if (FqTrace(c, F) == 0) {
      return {Valuation::infinite(), EOne(K)};
    }
  }
  return {w, a};
}

template <typename T>
inline Valuation QuadDefect(ElemE<T> const &a, PrimeIdealLocal<T> &P,
                            FiniteField const &F) {
  if (EIsZero(a, P.K)) {
    return Valuation::infinite();
  }
  int v = LocalVal(a, P).value();
  if (v % 2 != 0) {
    return v;
  }
  return QuadDefectUnit(LocalShift(a, v, P), P, F).defect + v;
}

// The Hilbert symbol (a, b)_p at the dyadic prime p (Kirschmer).
template <typename T>
inline int HilbertSymbolDyadic(ElemE<T> a, ElemE<T> b, PrimeIdealLocal<T> &P,
                               FiniteField const &F) {
  NumberField<T> const &K = P.K;
  // a and b are nonzero
  int v = LocalVal(a, P).value();
  int w = LocalVal(b, P).value();
  if (v % 2 != 0) {
    if (w % 2 == 0) {
      std::swap(a, b);
      std::swap(v, w);
    } else {
      a = ENeg(EMul(a, b, K), K);
      v += w;
    }
  }
  a = LocalShift(a, v, P);
  QuadUnitDefect<T> qd = QuadDefectUnit(a, P, F);
  Valuation vd = qd.defect;
  a = qd.unit;
  // a finite odd defect (+infinity for a square)
  auto odd_defect = [](Valuation x) -> bool {
    return x.is_finite() && x.value() % 2 != 0;
  };
  int wf = (w >= 0) ? w / 2 : -((-w + 1) / 2);
  b = LocalShift(b, 2 * wf, P);
  w -= 2 * wf;
  if (odd_defect(vd) && w == 0) {
    ElemE<T> oma = ESub(EOne(K), a, K);
    b = LocalShift(EMul(oma, b, K), vd.value() - 1, P);
    w = 1;
  }
  while (odd_defect(vd)) {
    // t = b pi^{vd - 1}
    ElemE<T> t = LocalShift(b, 1 - vd.value(), P);
    ElemE<T> am1 = ESub(a, EOne(K), K);
    ElemE<T> sq = ResidueSqrtLift(EMul(am1, EInv(t, K), K), P, F);
    ElemE<T> fac = ESub(EOne(K), EMul(EMul(sq, sq, K), t, K), K);
    a = EMul(a, fac, K);
    QuadUnitDefect<T> pr = QuadDefectUnit(a, P, F);
    vd = pr.defect;
    a = pr.unit;
  }
  return (vd.is_finite() && w % 2 != 0) ? -1 : 1;
}

/*
  The diagonalization of a form over K, symmetric or, with hermitian,
  Hermitian for the involution of K (the congruences of FieldGram.h; the
  diagonal entries are then in the fixed field): the diagonal entries, and
  whether an isotropic vector was met on the way (a zero diagonal entry,
  as a basis vector of the transformed form, before it is replaced) or the
  form is degenerate (a zero row: the diagonal is then incomplete).
 */
template <typename T> struct KDiagonalization {
  std::vector<ElemE<T>> diag;
  bool isotropic_vector;
  bool degenerate;
};

template <typename T>
inline KDiagonalization<T> DiagonalizeKInfo(FieldGram<T> F,
                                            NumberField<T> const &K,
                                            bool hermitian) {
  size_t n = F.n;
  KDiagonalization<T> res{{}, false, false};
  for (size_t i = 0; i < n; i++) {
    if (EIsZero(F(i, i), K)) {
      res.isotropic_vector = true;
      size_t j = i + 1;
      while (j < n && EIsZero(F(j, j), K)) {
        j++;
      }
      if (j < n) {
        F.swap(i, j);
      } else {
        j = i + 1;
        while (j < n && EIsZero(F(i, j), K)) {
          j++;
        }
        if (j == n) {
          res.degenerate = true;
          return res;
        }
        // x_i <- x_i + c x_j, c = 1 / (2 F_ji): the new F_ii is
        // c F_ji + F_ij conj(c) = 1, F_ij being conj(F_ji)
        F.add_multiple(i, j, EInv(EScale(T(2), F(j, i), K), K), K, hermitian);
      }
    }
    ElemE<T> dinv = EInv(F(i, i), K);
    for (size_t t = i + 1; t < n; t++) {
      F.add_multiple(t, i, ENeg(EMul(F(t, i), dinv, K), K), K, hermitian);
    }
    res.diag.push_back(F(i, i));
  }
  return res;
}

// A diagonal form isometric to the nondegenerate G.
template <typename T>
inline std::vector<ElemE<T>> DiagonalizeK(FieldGram<T> const &F,
                                          NumberField<T> const &K) {
  KDiagonalization<T> res = DiagonalizeKInfo(F, K, false);
#ifdef SANITY_CHECK_QUADRATIC_DYADIC_SYMBOL
  if (res.degenerate) {
    std::cerr << "QDYADIC: a degenerate form\n";
    throw TerminalException{1};
  }
#endif
  return res.diag;
}

template <typename T>
inline int HasseInvariantDyadic(std::vector<ElemE<T>> const &D, PrimeIdealLocal<T> &P,
                                FiniteField const &F) {
  int h = 1;
  for (size_t i = 0; i < D.size(); i++) {
    for (size_t j = i + 1; j < D.size(); j++) {
      h *= HilbertSymbolDyadic(D[i], D[j], P, F);
    }
  }
  return h;
}

// The Witt invariant of the space of G (Hecke: _hasse_witt).
template <typename T>
inline int WittInvariantDyadic(FieldGram<T> const &G, PrimeIdealLocal<T> &P,
                               FiniteField const &F) {
  NumberField<T> const &K = P.K;
  std::vector<ElemE<T>> D = DiagonalizeK(G, K);
  int h = HasseInvariantDyadic(D, P, F);
  ElemE<T> d = EOne(K);
  for (auto const &x : D) {
    d = EMul(d, x, K);
  }
  int n = UniversalScalarConversion<int, size_t>(D.size()) % 8;
  ElemE<T> c = EOne(K);
  if (n == 3 || n == 4) {
    c = ENeg(d, K);
  } else if (n == 5 || n == 6) {
    c = ENeg(EOne(K), K);
  } else if (n == 7 || n == 0) {
    c = d;
  }
  return h * HilbertSymbolDyadic(ENeg(EOne(K), K), c, P, F);
}

/*
  The genus symbol of Kirschmer at a dyadic prime: for the Jordan
  components G_i of scales s_i, the norm generators a_i, u_i = v(a_i), the
  weights w_i and the f_i.
 */
template <typename T> struct QuadKirschmerSymbol {
  std::vector<int> dims, sL, wL, uL, fL;
  std::vector<ElemE<T>> aL;
  std::vector<std::vector<ElemE<T>>> diag;
  std::vector<ElemE<T>> dets;
};

template <typename T>
inline QuadKirschmerSymbol<T> KirschmerSymbolDyadic(FieldGram<T> const &G,
                                                    PrimeIdealLocal<T> &P,
                                                    FiniteField const &F) {
  NumberField<T> const &K = P.K;
  std::vector<LocalJordanComponent<T>> comps = LocalJordanSplit(G, P, JordanForm::Quadratic);
  QuadKirschmerSymbol<T> S;
  int t = UniversalScalarConversion<int, size_t>(comps.size());
  int e = P.e;
  // the diagonal entries of each component
  std::vector<std::vector<ElemE<T>>> Dc(t);
  for (int i = 0; i < t; i++) {
    S.dims.push_back(comps[i].rank());
    S.sL.push_back(comps[i].s);
    for (auto const &Gp : comps[i].pieces) {
      for (size_t a = 0; a < Gp.n; a++) {
        Dc[i].push_back(Gp(a, a));
      }
    }
    // a diagonalization of each piece, for the Hasse invariants
    std::vector<ElemE<T>> dg;
    for (auto const &Gp : comps[i].pieces) {
      for (auto const &x : DiagonalizeK(Gp, K)) {
        dg.push_back(x);
      }
    }
    S.diag.push_back(dg);
    S.dets.push_back(LocalComponentDet(comps[i], K));
  }
  for (int i = 0; i < t; i++) {
    std::vector<ElemE<T>> D;
    for (int j = 0; j < t; j++) {
      for (auto const &x : Dc[j]) {
        D.push_back(j < i ? EMul(x, PiPower(2 * (S.sL[i] - S.sL[j]), P), K)
                    : x);
      }
    }
    Valuation mv = Valuation::infinite();
    int pos = -1;
    for (size_t k = 0; k < D.size(); k++) {
      Valuation v = LocalVal(D[k], P);
      if (v < mv) {
        mv = v;
        pos = UniversalScalarConversion<int, size_t>(k);
      }
    }
    ElemE<T> a = (e + S.sL[i] <= mv) ? PiPower(e + S.sL[i], P) : D[pos];
    S.aL.push_back(a);
    // a is nonzero
    int u = LocalVal(a, P).value();
    S.uL.push_back(u);
    int w = e + S.sL[i];
    ElemE<T> ainv = EInv(a, K);
    for (auto const &x : D) {
      Valuation qd = QuadDefect(EMul(x, ainv, K), P, F);
      if (qd.is_finite()) {
        w = std::min(w, u + qd.value());
      }
    }
    S.wL.push_back(w);
  }
  for (int k = 0; k + 1 < t; k++) {
    int ex = S.uL[k] + S.uL[k + 1];
    int val;
    if (ex % 2 != 0) {
      val = ex;
    } else {
      // finite: the last three are
      val = std::min({QuadDefect(EMul(S.aL[k], S.aL[k + 1], K), P, F),
                      Valuation(S.uL[k] + S.wL[k + 1]),
                      Valuation(S.uL[k + 1] + S.wL[k]),
                      Valuation(e + ex / 2 + S.sL[k])})
                .value();
    }
    S.fL.push_back(val - 2 * S.sL[k]);
  }
  return S;
}

// Kirschmer's test (Hecke: is_locally_isometric_kirschmer) for two
// lattices of the same quadratic space at a dyadic prime.
template <typename T>
inline bool IsLocallyIsometricDyadic(QuadKirschmerSymbol<T> const &S1,
                                     QuadKirschmerSymbol<T> const &S2, PrimeIdealLocal<T> &P,
                                     FiniteField const &F) {
  NumberField<T> const &K = P.K;
  if (S1.dims != S2.dims || S1.sL != S2.sL || S1.wL != S2.wL ||
      S1.uL != S2.uL) {
    return false;
  }
  int e = P.e;
  for (size_t k = 0; k < S1.aL.size(); k++) {
    ElemE<T> b = EMul(S1.aL[k], EInv(S2.aL[k], K), K);
    Valuation qd = QuadDefect(b, P, F);
    if (qd < S1.wL[k] - S2.uL[k]) {
      return false;
    }
  }
  auto comp_hasse = [&](size_t i, ElemE<T> const &a) -> bool {
    std::vector<ElemE<T>> D1, D2;
    for (size_t j = 0; j <= i; j++) {
      for (auto const &x : S1.diag[j]) {
        D1.push_back(x);
      }
      for (auto const &x : S2.diag[j]) {
        D2.push_back(x);
      }
    }
    D2.push_back(a);
    ElemE<T> prod = EOne(K);
    for (auto const &x : D1) {
      prod = EMul(prod, x, K);
    }
    for (auto const &x : D2) {
      prod = EMul(prod, x, K);
    }
    D1.push_back(prod);
    return HasseInvariantDyadic(D1, P, F) == HasseInvariantDyadic(D2, P, F);
  };
  ElemE<T> d1 = EOne(K), d2 = EOne(K);
  for (size_t i = 0; i < S1.fL.size(); i++) {
    d1 = EMul(d1, S1.dets[i], K);
    d2 = EMul(d2, S2.dets[i], K);
    ElemE<T> dq = EMul(d1, EInv(d2, K), K);
    if (LocalVal(dq, P) != 0) {
      return false;
    }
    if (QuadDefect(dq, P, F) < S1.fL[i]) {
      return false;
    }
    if (S1.fL[i] > 2 * e + S1.uL[i + 1] - S2.wL[i + 1] &&
        !comp_hasse(i, S2.aL[i + 1])) {
      return false;
    }
    if (S1.fL[i] > 2 * e + S1.uL[i] - S2.wL[i] && !comp_hasse(i, S2.aL[i])) {
      return false;
    }
  }
  return true;
}

// The basis of the square classes at P, its representatives (reps[0] = pi)
// and its Hilbert pairing.
template <typename T> struct DyadicSquareClasses {
  DyadicSquareClassData data;
  std::vector<ElemE<T>> reps;
};

/*
  The class of the nonzero x: bit 0 the parity of v_P(x), the others the
  coordinates of the unit x / pi^{v(x)}.
 */
template <typename T>
uint64_t DyadicSquareClassOf(ElemE<T> const &x,
                             DyadicSquareClasses<T> const &C,
                             PrimeIdealLocal<T> &P) {
  NumberField<T> const &K = P.K;
  FiniteField const &F = P.F;
  int e = C.data.e, f = C.data.f;
#ifdef SANITY_CHECK_QUADRATIC_DYADIC_SYMBOL
  if (EIsZero(x, K)) {
    std::cerr << "QDYADIC: the square class of 0\n";
    throw TerminalException{1};
  }
#endif
  int v = LocalVal(x, P).value();
  uint64_t cls = (v % 2 != 0) ? uint64_t(1) : uint64_t(0);
  ElemE<T> a = LocalShift(x, v, P);
  auto am1_of = [&](ElemE<T> const &y) -> ElemE<T> {
    return ESub(y, EOne(K), K);
  };
  // a = 1 modulo P
  ElemE<T> s = ResidueSqrtLift(a, P, F);
  a = EMul(a, EInv(EMul(s, s, K), K), K);
  while (true) {
    ElemE<T> am1 = am1_of(a);
    Valuation w_val = LocalVal(am1, P);
    if (w_val > 2 * e) {
      return cls;
    }
    int w = w_val.value();
    if (w == 2 * e) {
      FqElt c = LocalResidue(EScale(T(1) / T(4), am1, K), P);
      if (FqTrace(c, F) != 0) {
        cls |= uint64_t(1) << DyadicTraceBit(e, f);
        a = EMul(a, EInv(C.reps[DyadicTraceBit(e, f)], K), K);
        // now a = 1 + 4 c' with Tr(c') = 0 modulo P^{2e+1}: a square
      }
      return cls;
    }
    if (w % 2 == 0) {
      ElemE<T> t = ResidueSqrtLift(LocalShift(am1, w, P), P, F);
      ElemE<T> c = EAdd(EOne(K), EMul(t, PiPower(w / 2, P), K), K);
      a = EMul(a, EInv(EMul(c, c, K), K), K);
      continue;
    }
    int k = (w - 1) / 2;
    FqElt r = LocalResidue(LocalShift(am1, w, P), P);
    for (int j = 0; j < f; j++) {
      if (r.coeff(j) != 0) {
        int b = DyadicLevelBit(f, k, j);
        cls |= uint64_t(1) << b;
        a = EMul(a, EInv(C.reps[b], K), K);
      }
    }
  }
}

// The basis and the Hilbert pairing at the dyadic prime P.
template <typename T>
DyadicSquareClasses<T> MakeDyadicSquareClasses(PrimeIdealLocal<T> &P) {
  NumberField<T> const &K = P.K;
  FiniteField const &F = P.F;
  DyadicSquareClasses<T> C;
  int e = P.e, f = P.f_res;
  C.data.e = e;
  C.data.f = f;
  int dim = C.data.dim();
  if (dim > 64) {
    std::cerr << "QDYADIC: the square classes at a dyadic prime with e f = "
              << e * f << " > 62 are not done\n";
    throw TerminalException{1};
  }
  C.reps.resize(dim);
  C.reps[0] = P.pi;
  for (int k = 0; k < e; k++) {
    for (int j = 0; j < f; j++) {
      C.reps[DyadicLevelBit(f, k, j)] =
          EAdd(EOne(K),
               EMul(LiftResidue(FqXPower(j, F), K), PiPower(2 * k + 1, P), K), K);
    }
  }
  int j_tr = -1;
  for (int j = 0; j < f; j++) {
    if (FqTrace(FqXPower(j, F), F) != 0) {
      j_tr = j;
      break;
    }
  }
#ifdef SANITY_CHECK_QUADRATIC_DYADIC_SYMBOL
  if (j_tr < 0) {
    std::cerr << "QDYADIC: no monomial of trace 1 in the residue field\n";
    throw TerminalException{1};
  }
#endif
  C.reps[DyadicTraceBit(e, f)] =
      EAdd(EOne(K), EScale(T(4), LiftResidue(FqXPower(j_tr, F), K), K), K);
  C.data.hilbert.assign(dim, 0);
  for (int b = 0; b < dim; b++) {
    for (int c = b; c < dim; c++) {
      if (HilbertSymbolDyadic(C.reps[b], C.reps[c], P, F) == -1) {
        C.data.hilbert[b] |= uint64_t(1) << c;
        C.data.hilbert[c] |= uint64_t(1) << b;
      }
    }
  }
#ifdef SANITY_CHECK_QUADRATIC_DYADIC_SYMBOL
  // the representatives have the classes of their bits
  for (int b = 0; b < dim; b++) {
    if (DyadicSquareClassOf(C.reps[b], C, P) != (uint64_t(1) << b)) {
      std::cerr << "QDYADIC: the representative of the bit " << b
                << " has another class\n";
      throw TerminalException{1};
    }
  }
#endif
  return C;
}

/*
  The local symbol (LocalSymbol.h, qdyadic set) of the lattice of Gram
  matrix H over K at the dyadic prime P, with the square classes C of P.
 */
template <typename T>
LocalSymbol QuadDyadicLocalSymbol(FieldGram<T> const &H, PrimeIdealLocal<T> &P,
                                  DyadicSquareClasses<T> const &C) {
  [[maybe_unused]] NumberField<T> const &K = P.K;
  QuadKirschmerSymbol<T> S = KirschmerSymbolDyadic(H, P, P.F);
  LocalSymbol sym;
  QuadDyadicData Q;
  Q.sq = C.data;
  for (size_t i = 0; i < S.dims.size(); i++) {
    sym.blocks.push_back({S.sL[i], S.dims[i], 0});
    sym.norms.push_back(S.uL[i]);
    Q.normgen_cls.push_back(DyadicSquareClassOf(S.aL[i], C, P));
    Q.det_cls.push_back(DyadicSquareClassOf(S.dets[i], C, P));
    Q.hasse.push_back(HasseInvariantDyadic(S.diag[i], P, P.F));
#ifdef SANITY_CHECK_QUADRATIC_DYADIC_SYMBOL
    ElemE<T> pd = EOne(K);
    for (auto const &x : S.diag[i]) {
      pd = EMul(pd, x, K);
    }
    if (DyadicSquareClassOf(pd, C, P) != Q.det_cls.back()) {
      std::cerr << "QDYADIC: the diagonal of a component has not its "
                   "determinant class\n";
      throw TerminalException{1};
    }
#endif
  }
  Q.weights = S.wL;
  Q.fvals = S.fL;
  sym.qdyadic = std::move(Q);
  return sym;
}

// clang-format off
#endif  // SRC_GENERA_QUADRATICDYADICSYMBOL_H_
// clang-format on
