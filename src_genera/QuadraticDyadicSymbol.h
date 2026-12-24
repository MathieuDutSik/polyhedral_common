// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_QUADRATICDYADICSYMBOL_H_
#define SRC_GENERA_QUADRATICDYADICSYMBOL_H_

// clang-format off
#include "ScalarNumberField.h"
#include "ScalarFiniteField.h"
#include "LocalJordan.h"
#include "LocalSymbol.h"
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
  only the bit of 1 + 4 delta is set, and 0 (QD_INF) for the squares. The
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

template <typename T> using KMat = std::vector<std::vector<ElemE<T>>>;

template <typename T>
inline ElemE<T> LiftResidue(FqElt const &r, NumberField<T> const &K) {
  ElemE<T> x(K.deg, T(0));
  for (size_t i = 0; i < r.size(); i++) {
    x[i] = UniversalScalarConversion<T, int64_t>(r[i]);
  }
  return x;
}

// (the defect of the unit a, a in the same square class with a - 1 of that
// valuation), at a dyadic prime
template <typename T>
inline std::pair<int, ElemE<T>> QuadDefectUnit(ElemE<T> a, PrimeIdealLocal<T> &P,
                                            FiniteField const &F) {
  NumberField<T> const &K = P.K;
  auto sqrt_res = [&](ElemE<T> const &x) -> ElemE<T> {
    return LiftResidue(FqFrobenius(F, LocalResidue(x, P), F.f - 1), K);
  };
  ElemE<T> s = sqrt_res(a);
  a = EMul(a, EInv(EMul(s, s, K), K), K);
  auto val1 = [&](ElemE<T> const &x) -> int {
    ElemE<T> y = x;
    y[0] -= 1;
    return y.is_zero() ? QD_INF : LocalVal(y, P);
  };
  int w = val1(a);
  int ee = 2 * P.e;
  while (w < ee && w % 2 == 0) {
    ElemE<T> am1 = a;
    am1[0] -= 1;
    ElemE<T> t = sqrt_res(LocalShift(am1, w, P));
    ElemE<T> c = EOne(K);
    ElemE<T> pw = EOne(K);
    for (int i = 0; i < w / 2; i++) {
      pw = EMul(pw, P.pi, K);
    }
    c += EMul(t, pw, K);
    a = EMul(a, EInv(EMul(c, c, K), K), K);
    w = val1(a);
  }
  if (w > ee) {
    return {QD_INF, EOne(K)};
  }
  if (w == ee) {
    ElemE<T> am1 = a;
    am1[0] -= 1;
    FqElt c = LocalResidue(am1 * (T(1) / T(4)), P);
    if (FqTrace(F, c) == 0) {
      return {QD_INF, EOne(K)};
    }
  }
  return {w, a};
}

template <typename T>
inline int QuadDefect(ElemE<T> const &a, PrimeIdealLocal<T> &P, FiniteField const &F) {
  if (a.is_zero()) {
    return QD_INF;
  }
  int v = LocalVal(a, P);
  if (v % 2 != 0) {
    return v;
  }
  int w = QuadDefectUnit(LocalShift(a, v, P), P, F).first;
  return (w == QD_INF) ? QD_INF : w + v;
}

// The Hilbert symbol (a, b)_p at the dyadic prime p (Kirschmer).
template <typename T>
inline int HilbertSymbolDyadic(ElemE<T> a, ElemE<T> b, PrimeIdealLocal<T> &P,
                               FiniteField const &F) {
  NumberField<T> const &K = P.K;
  int v = LocalVal(a, P);
  int w = LocalVal(b, P);
  if (v % 2 != 0) {
    if (w % 2 == 0) {
      std::swap(a, b);
      std::swap(v, w);
    } else {
      a = -EMul(a, b, K);
      v += w;
    }
  }
  a = LocalShift(a, v, P);
  auto [vd, a2] = QuadDefectUnit(a, P, F);
  a = a2;
  int wf = (w >= 0) ? w / 2 : -((-w + 1) / 2);
  b = LocalShift(b, 2 * wf, P);
  w -= 2 * wf;
  if (vd != QD_INF && vd % 2 != 0 && w == 0) {
    ElemE<T> oma = -a;
    oma[0] += 1;
    b = LocalShift(EMul(oma, b, K), vd - 1, P);
    w = 1;
  }
  while (vd != QD_INF && vd % 2 != 0) {
    ElemE<T> t = b;
    for (int i = 0; i < vd - 1; i++) {
      t = EMul(t, P.pi, K);
    }
    ElemE<T> am1 = a;
    am1[0] -= 1;
    ElemE<T> sq = LiftResidue(
        FqFrobenius(F, LocalResidue(EMul(am1, EInv(t, K), K), P), F.f - 1), K);
    ElemE<T> fac = -EMul(EMul(sq, sq, K), t, K);
    fac[0] += 1;
    a = EMul(a, fac, K);
    auto pr = QuadDefectUnit(a, P, F);
    vd = pr.first;
    a = pr.second;
  }
  return (vd != QD_INF && w % 2 != 0) ? -1 : 1;
}

// A diagonal form isometric to the nondegenerate G.
template <typename T>
inline std::vector<ElemE<T>> DiagonalizeK(KMat<T> F, NumberField<T> const &K) {
  int n = static_cast<int>(F.size());
  std::vector<ElemE<T>> res;
  for (int i = 0; i < n; i++) {
    if (F[i][i].is_zero()) {
      int j = -1;
      for (int t = i + 1; t < n; t++) {
        if (!F[t][t].is_zero()) {
          j = t;
          break;
        }
      }
      if (j >= 0) {
        std::swap(F[i], F[j]);
        for (auto &row : F) {
          std::swap(row[i], row[j]);
        }
      } else {
        for (int t = i + 1; t < n; t++) {
          if (!F[i][t].is_zero()) {
            j = t;
            break;
          }
        }
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
        if (j < 0) {
          std::cerr << "ABQUAD: a degenerate form\n";
          throw TerminalException{1};
        }
#endif
        // x_i <- x_i + c x_j, c = 1 / (2 F_ij)
        ElemE<T> c = EInv(F[i][j] * T(2), K);
        for (int u = 0; u < n; u++) {
          F[i][u] += EMul(c, F[j][u], K);
        }
        for (int u = 0; u < n; u++) {
          F[u][i] += EMul(F[u][j], c, K);
        }
      }
    }
    ElemE<T> dinv = EInv(F[i][i], K);
    for (int t = i + 1; t < n; t++) {
      ElemE<T> c = -EMul(F[t][i], dinv, K);
      for (int u = 0; u < n; u++) {
        F[t][u] += EMul(c, F[i][u], K);
      }
      for (int u = 0; u < n; u++) {
        F[u][t] += EMul(F[u][i], c, K);
      }
    }
    res.push_back(F[i][i]);
  }
  return res;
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

template <typename T>
inline ElemE<T> DetK(KMat<T> const &G, NumberField<T> const &K) {
  ElemE<T> d = EOne(K);
  for (auto const &x : DiagonalizeK(G, K)) {
    d = EMul(d, x, K);
  }
  return d;
}

// The Witt invariant of the space of G (Hecke: _hasse_witt).
template <typename T>
inline int WittInvariantDyadic(KMat<T> const &G, PrimeIdealLocal<T> &P,
                               FiniteField const &F) {
  NumberField<T> const &K = P.K;
  std::vector<ElemE<T>> D = DiagonalizeK(G, K);
  int h = HasseInvariantDyadic(D, P, F);
  ElemE<T> d = EOne(K);
  for (auto const &x : D) {
    d = EMul(d, x, K);
  }
  int n = static_cast<int>(D.size()) % 8;
  ElemE<T> c = EOne(K);
  if (n == 3 || n == 4) {
    c = -d;
  } else if (n == 5 || n == 6) {
    c = -EOne(K);
  } else if (n == 7 || n == 0) {
    c = d;
  }
  return h * HilbertSymbolDyadic(-EOne(K), c, P, F);
}

template <typename T>
inline ElemE<T> PiPower(int k, PrimeIdealLocal<T> const &P) {
  return LocalShift(EOne(P.K), -k, P);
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
inline QuadKirschmerSymbol<T> KirschmerSymbolDyadic(KMat<T> const &G, PrimeIdealLocal<T> &P,
                                             FiniteField const &F) {
  NumberField<T> const &K = P.K;
  std::vector<LocalJordanComponent<T>> comps = LocalJordanSplit(G, P, JordanForm::Quadratic);
  QuadKirschmerSymbol<T> S;
  int t = static_cast<int>(comps.size());
  int e = P.e;
  // the diagonal entries of each component
  std::vector<std::vector<ElemE<T>>> Dc(t);
  for (int i = 0; i < t; i++) {
    S.dims.push_back(comps[i].rank());
    S.sL.push_back(comps[i].s);
    for (auto const &Gp : comps[i].pieces) {
      for (size_t a = 0; a < Gp.size(); a++) {
        Dc[i].push_back(Gp[a][a]);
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
    int mv = QD_INF, pos = -1;
    for (size_t k = 0; k < D.size(); k++) {
      int v = D[k].is_zero() ? QD_INF : LocalVal(D[k], P);
      if (v < mv) {
        mv = v;
        pos = static_cast<int>(k);
      }
    }
    ElemE<T> a = (e + S.sL[i] <= mv) ? PiPower(e + S.sL[i], P) : D[pos];
    S.aL.push_back(a);
    int u = LocalVal(a, P);
    S.uL.push_back(u);
    int w = e + S.sL[i];
    ElemE<T> ainv = EInv(a, K);
    for (auto const &x : D) {
      int qd = QuadDefect(EMul(x, ainv, K), P, F);
      if (qd != QD_INF) {
        w = std::min(w, u + qd);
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
      val = std::min({QuadDefect(EMul(S.aL[k], S.aL[k + 1], K), P, F),
                      S.uL[k] + S.wL[k + 1], S.uL[k + 1] + S.wL[k],
                      e + ex / 2 + S.sL[k]});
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
    int qd = QuadDefect(b, P, F);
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
  if (x.is_zero()) {
    std::cerr << "QDYADIC: the square class of 0\n";
    throw TerminalException{1};
  }
#endif
  int v = LocalVal(x, P);
  uint64_t cls = (v % 2 != 0) ? uint64_t(1) : uint64_t(0);
  ElemE<T> a = LocalShift(x, v, P);
  auto sqrt_res = [&](ElemE<T> const &y) -> ElemE<T> {
    return LiftResidue(FqFrobenius(F, LocalResidue(y, P), F.f - 1), K);
  };
  auto am1_of = [&](ElemE<T> const &y) -> ElemE<T> {
    ElemE<T> z = y;
    z[0] -= 1;
    return z;
  };
  // a = 1 modulo P
  ElemE<T> s = sqrt_res(a);
  a = EMul(a, EInv(EMul(s, s, K), K), K);
  while (true) {
    ElemE<T> am1 = am1_of(a);
    int w = am1.is_zero() ? QD_INF : LocalVal(am1, P);
    if (w > 2 * e) {
      return cls;
    }
    if (w == 2 * e) {
      FqElt c = LocalResidue(am1 * (T(1) / T(4)), P);
      if (FqTrace(F, c) != 0) {
        cls |= uint64_t(1) << DyadicTraceBit(e, f);
        a = EMul(a, EInv(C.reps[DyadicTraceBit(e, f)], K), K);
        // now a = 1 + 4 c' with Tr(c') = 0 modulo P^{2e+1}: a square
      }
      return cls;
    }
    if (w % 2 == 0) {
      ElemE<T> t = sqrt_res(LocalShift(am1, w, P));
      ElemE<T> c = EOne(K) + EMul(t, PiPower(w / 2, P), K);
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
          EOne(K) + EMul(LiftResidue(FqXPower(F, j), K), PiPower(2 * k + 1, P), K);
    }
  }
  int j_tr = -1;
  for (int j = 0; j < f; j++) {
    if (FqTrace(F, FqXPower(F, j)) != 0) {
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
      EOne(K) + LiftResidue(FqXPower(F, j_tr), K) * T(4);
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
LocalSymbol QuadDyadicLocalSymbol(KMat<T> const &H, PrimeIdealLocal<T> &P,
                                  DyadicSquareClasses<T> const &C) {
  NumberField<T> const &K = P.K;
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
