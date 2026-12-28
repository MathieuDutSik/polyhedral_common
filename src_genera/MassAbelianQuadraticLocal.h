// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSABELIANQUADRATICLOCAL_H_
#define SRC_GENERA_MASSABELIANQUADRATICLOCAL_H_

// clang-format off
#include "PolynomialUtilities.h"
#include "CheckedArithmetic.h"
#include "MAT_MatrixModPrime.h"
#include "ScalarNumberField.h"
#include "ScalarAbelianField.h"
#include "LocalGramOverOK.h"
#include "LocalJordan.h"
#include "QuadraticDyadicSymbol.h"
#include "LocalFactorNonDyadic.h"
#include "ScalarFiniteField.h"
#include "ClassicalGroupOrders.h"
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "MassAbelianHermitian.h"
#include "ClassicLLL.h"
#include "PolynomialRealRoots.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_ABELIAN_QUADRATIC_MASS
#endif

/*
  The quadratic masses over a totally real abelian field K, their local
  part (MassAbelianQuadratic.h for the global mass of a lattice): the
  standard mass from the Dedekind zeta values of K, the local factors at
  the odd and the dyadic primes, the square classes, the Hilbert symbols
  and the Witt invariants at the dyadic primes, the fields K and E =
  K(sqrt d), and the choice of the L-value method.

  Masses of quadratic lattices over a totally real abelian field K, the
  subfield of Q(zeta_n) fixed by a subgroup H containing -1 (Hecke.jl,
  QuadForm/Quad/MassQuad.jl, after Siegel and Kirschmer). The standard mass
  of a lattice of rank m, r = floor(m / 2), is

      2^{-[K:Q] r} prod_{i odd, i <= m - 2} zeta_K(-i)            (m odd)
      2^{-[K:Q] r} prod_{i odd, i <= m - 3} zeta_K(-i) L_r        (m even)

  with L_r = zeta_K(1 - r) when the discriminant (-1)^{m(m-1)/2} det is a
  square in K, and L(1 - r, chi_{E/K}) for E = K(sqrt disc) otherwise. As
  K is abelian, zeta_K(1 - k) is the product of the L(1 - k, chi) over the
  Dirichlet characters trivial on H; when E is abelian too, given as the
  subfield of Q(zeta_n) fixed by H_E (of index 2 in H), L(1 - r, chi_{E/K})
  is the product over the characters trivial on H_E but not on H.

  References:
  - C. L. Siegel, Über die analytische Theorie der quadratischen Formen, Ann. of
    Math. (2) 36 (1935), 527-606. (the mass formula)
  - M. Kirschmer, Definite quadratic and hermitian forms with small class
    number, Habilitation thesis, RWTH Aachen, 2016. (Definition 4.2.6: the
    local factor; Proposition 4.3.5: the chains of lattices; Theorem 4.4.1:
    the p^k-maximal lattices; Section 4.4, Theorems 4.4.4, 4.4.6, 4.4.9,
    4.4.10 and Lemma 4.4.8: the unimodular dyadic lattices; Proposition
    3.3.11: the types; Theorem 3.3.13: the dyadic isometry test; Definition
    3.1.1 and Algorithm 3.1.3: the quadratic defect)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language, ISSAC
    2017, 157-164. (MassQuad.jl)
  - S. Cho, Group schemes and local densities of quadratic lattices in residue
    characteristic 2, Compos. Math. 151 (2015), 793-827. (LocalFactorCho)
  - S. Cho, C.-H. Lee and J. Lee, A uniform closed formula for local densities
    of dyadic quadratic lattices, preprint. (LocalFactorDyadic, the closed
    dyadic formula)
 */

template <typename T>
inline T DedekindZetaAbelian(AbelianField const &F, int k) {
  // zeta_K(1 - k): all the characters of K, even as K is real
  return ProductDirichletLValues<T>(F.n, k, 0, F.H);
}

/*
  The standard mass; for m even with a non-square discriminant, FE gives
  E = K(sqrt disc) as the subfield of Q(zeta_n) fixed by H_E (same n).
  Nothing when E is needed and not given.
 */
template <typename T>
inline std::optional<T>
StandardQuadraticMassAbelian(AbelianField const &FK, int m, bool disc_square,
                             std::optional<AbelianField> const &FE) {
  if (m == 0) {
    return T(1);
  }
  if (m == 1) {
    return T(1) / T(2);
  }
  int64_t deg = AbelianFieldDegree(FK);
  int r = m / 2;
  T res = T(1) / MyPow<T>(T(2), UniversalScalarConversion<int, int64_t>(deg * r));
  int top = (m % 2 == 1) ? m - 2 : m - 3;
  for (int i = 1; i <= top; i += 2) {
    res *= DedekindZetaAbelian<T>(FK, i + 1);
  }
  if (m % 2 == 0) {
    if (disc_square) {
      res *= DedekindZetaAbelian<T>(FK, r);
    } else {
      if (!FE || FE->n != FK.n) {
        return {};
      }
      // the characters of E not of K, whatever their parity
      T prod(1);
      for (int parity = 0; parity <= 1; parity++) {
        prod *= ProductDirichletLValues<T>(FK.n, r, parity, FE->H, FK.H);
      }
      res *= prod;
    }
  }
  return (res < 0) ? T(-res) : res;
}

/*
  The local factors (Hecke.jl, local_factor of MassQuad.jl). The lattice
  is given as for the Hermitian masses: the Gram matrix B of the trace form
  b = Tr_{K/Q} phi on the Z-lattice X, and the actions Omega of a Z-basis
  of O_K. At a prime q, with theta_q a generator of K with q prime to the
  index, phi is written over K on m vectors of X spanning X (x) Z_q over
  O_K (x) Z_q (LocalOKGram), and each prime p = (q, g(theta_q)) of K is
  handled on that Gram matrix with the exact arithmetic of K, v_p and the
  residues being read through the idempotent of p (PrimeIdealLocal), whatever
  the ramification and the number of primes over q.

  At an odd prime the factor only depends on the Jordan components: their
  scales s_i = v_p, ranks m_i and the square classes of their determinants
  divided by pi^{s_i m_i} (LocalJordanBlock, QuadLocalFactorOdd of
  LocalFactorNonDyadic.h). At a dyadic prime, of any ramification, it is
  the closed formula of Cho, Lee and Lee
  (LocalFactorDyadic); the former methods, Cho's formula (LocalFactorCho)
  for the primes unramified over 2 and the chain of overlattices
  (LocalFactorDyadicRamified) for the others, remain as the check of
  SANITY_CHECK_ABELIAN_QUADRATIC_MASS_EXTENSIVE. The common index divisors
  are not computed.
 */
// The square class (1 or -1) in F_q[x] / g of a residue, q odd.
template <typename T>
inline int ResidueSquareClass(FqElt const &u, PrimeIdealLocal<T> const &P) {
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
  if (EIsZero(u, P.F)) {
    std::cerr << "ABQUAD: the square class of zero\n";
    throw TerminalException{1};
  }
#endif
  return FqQuadraticCharacter(u, P.F);
}

// q^k for a signed exponent k, an int64_t of the exponent formulas.
template <typename T>
inline T QPowRat(T const &q, int64_t k) {
  return MyPowSigned<T>(q, UniversalScalarConversion<int, int64_t>(k));
}

// The local factor at an odd prime p from the Gram matrix over K.
template <typename T>
inline T LocalFactorOddGram(FieldGram<T> const &H, PrimeIdealLocal<T> &P) {
  std::vector<LocalJordanBlock> blocks;
  for (auto const &C : LocalJordanSplit(H, P, JordanForm::Quadratic)) {
    int mi = C.rank();
    ElemE<T> u = LocalShift(LocalComponentDet(C, P.K), C.s * mi, P);
    int chi = ResidueSquareClass(LocalResidue(u, P), P);
    blocks.push_back({C.s, mi, chi});
  }
  return QuadLocalFactorOdd<T>(
      blocks, UniversalScalarConversion<T, typename underlying_z_ring<T>::ring_type>(P.qf));
}

// The matrices over a residue field F (ScalarFiniteField.h).
using FqMat = std::vector<std::vector<FqElt>>;

// A basis of {v : v M = 0} for M with nr rows.
inline FqMat FqLeftKernel(FiniteField const &F, FqMat const &M, size_t nr, size_t nc) {
  // row reduce [M | I]
  FqMat A(nr, std::vector<FqElt>(nc + nr));
  for (size_t i = 0; i < nr; i++) {
    for (size_t j = 0; j < nc; j++) {
      A[i][j] = M[i][j];
    }
    A[i][nc + i] = EOne(F);
  }
  size_t row = 0;
  for (size_t col = 0; col < nc && row < nr; col++) {
    size_t piv = row;
    while (piv < nr && EIsZero(A[piv][col], F)) {
      piv++;
    }
    if (piv == nr) {
      continue;
    }
    std::swap(A[piv], A[row]);
    FqElt inv = EInv(A[row][col], F);
    for (auto &x : A[row]) {
      x = EMul(x, inv, F);
    }
    for (size_t i = 0; i < nr; i++) {
      if (i != row && !EIsZero(A[i][col], F)) {
        FqElt c = A[i][col];
        for (size_t j = 0; j < nc + nr; j++) {
          A[i][j] = EAdd(A[i][j], ENeg(EMul(c, A[row][j], F), F), F);
        }
      }
    }
    row++;
  }
  FqMat res;
  for (size_t i = row; i < nr; i++) {
    res.push_back(std::vector<FqElt>(A[i].begin() + nc, A[i].end()));
  }
  return res;
}

inline FqElt FqBil(FiniteField const &F, std::vector<FqElt> const &x, FqMat const &Q,
                   std::vector<FqElt> const &y) {
  FqElt res;
  for (size_t i = 0; i < x.size(); i++) {
    if (EIsZero(x[i], F)) {
      continue;
    }
    for (size_t j = 0; j < y.size(); j++) {
      if (!EIsZero(y[j], F) && !EIsZero(Q[i][j], F)) {
        res = EAdd(res, EMul(EMul(x[i], Q[i][j], F), y[j], F), F);
      }
    }
  }
  return res;
}

/*
  A quadratic form over F of characteristic 2 given by an upper triangular
  matrix Q (Q(x) = x Q x^T): the dimension of the quotient by its radical
  (the vectors of the radical of the polar form where Q vanishes) and, for
  that dimension even, the type: +1 when the Arf invariant has trace 0.
 */
struct QuadFormTypeCharTwo {
  // the dimension of the quotient by the radical
  int dim;
  // +1 or -1 for dim even and nonzero, +1 otherwise
  int type;
};

inline QuadFormTypeCharTwo QuadFormTypeChar2(FqMat const &Q, FiniteField const &F) {
  size_t n = Q.size();
  if (n == 0) {
    return {0, 1};
  }
  FqMat Bf(n, std::vector<FqElt>(n));
  for (size_t i = 0; i < n; i++) {
    for (size_t j = 0; j < n; j++) {
      Bf[i][j] = EAdd(Q[i][j], Q[j][i], F);
    }
  }
  FqMat N = FqLeftKernel(F, Bf, n, n);
  bool qzero = true;
  for (auto const &v : N) {
    if (!EIsZero(FqBil(F, v, Q, v), F)) {
      qzero = false;
    }
  }
  int dim_rad = UniversalScalarConversion<int, size_t>(N.size()) - (qzero ? 0 : 1);
  int mi = UniversalScalarConversion<int, size_t>(n) - dim_rad;
  if (mi % 2 == 1 || mi == 0) {
    return {mi, 1};
  }
  // a complement of N: standard vectors independent modulo N
  FqMat basis = N;
  FqMat comp;
  for (size_t k = 0; k < n && basis.size() < n; k++) {
    std::vector<FqElt> e(n);
    e[k] = EOne(F);
    FqMat test = basis;
    test.push_back(e);
    // independent iff the left kernel of test (as rows) is trivial
    if (FqLeftKernel(F, test, test.size(), n).empty()) {
      basis = test;
      comp.push_back(e);
    }
  }
  // symplectic reduction on comp
  FqElt arf;
  while (!comp.empty()) {
    std::vector<FqElt> x = comp[0];
    size_t j = 1;
    while (j < comp.size() && EIsZero(FqBil(F, x, Bf, comp[j]), F)) {
      j++;
    }
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
    if (j == comp.size()) {
      std::cerr << "ABQUAD: degenerate polar form\n";
      throw TerminalException{1};
    }
#endif
    FqElt c = EInv(FqBil(F, x, Bf, comp[j]), F);
    std::vector<FqElt> y = comp[j];
    for (auto &t : y) {
      t = EMul(t, c, F);
    }
    // b(x, y) = 1
    arf = EAdd(arf, EMul(FqBil(F, x, Q, x), FqBil(F, y, Q, y), F), F);
    FqMat rest;
    for (size_t k = 1; k < comp.size(); k++) {
      if (k == j) {
        continue;
      }
      std::vector<FqElt> z = comp[k];
      // z <- z + b(z, y) x + b(z, x) y (char 2)
      FqElt a1 = FqBil(F, z, Bf, y), a2 = FqBil(F, z, Bf, x);
      for (size_t u = 0; u < n; u++) {
        z[u] = EAdd(z[u], EAdd(EMul(a1, x[u], F), EMul(a2, y[u], F), F), F);
      }
      rest.push_back(z);
    }
    comp = rest;
  }
  return {mi, (FqTrace(arf, F) == 0) ? 1 : -1};
}

/*
  The square class data of an element d of K at a dyadic prime p
  unramified over 2 (Hecke: is_local_square, and the valuation at p of the
  relative discriminant of K(sqrt d) / K): returns 0 for a square, else
  that valuation (0 unramified, 2 or 3 ramified). With d = 2^v u, v odd
  gives 3; otherwise u = w^2 (1 + 2 t) with w lifting the square root of
  the residue of u; t not divisible by p gives 2, and t = 2 t' gives a
  square or the unramified extension as the trace of t' to F_2 is 0 or 1.
 */
template <typename T>
inline int DyadicUnramifiedSquareClass(ElemE<T> const &d, PrimeIdealLocal<T> &P,
                                       FiniteField const &F) {
  NumberField<T> const &K = P.K;
  int v = LocalVal(d, P);
  if (v % 2 != 0) {
    return 3;
  }
  ElemE<T> u = LocalShift(d, v, P);
  ElemE<T> w = ResidueSqrtLift(u, P, F);
  ElemE<T> x = EMul(u, EInv(EMul(w, w, K), K), K);
  ElemE<T> x1 = ESub(x, EOne(K), K);
  int vx = LocalVal(x1, P);
  if (vx == 1) {
    return 2;
  }
  if (vx >= 3) {
    return 0;
  }
  FqElt t = LocalResidue(LocalShift(x1, 2, P), P);
  return (FqTrace(t, F) == 0) ? 0 : -1;
}

/*
  The local factor at a dyadic prime p unramified over 2, after Cho
  (Hecke: _local_factor_cho), from the Jordan decomposition. Only used to
  check LocalFactorDyadic (SANITY_CHECK_ABELIAN_QUADRATIC_MASS_EXTENSIVE). For each scale
  s, the residues of the diagonal of the Gram matrix scaled by
  2^{2 (s - S_j)} below s and divided by 2^s define the space of the
  vectors where they vanish, with the quadratic form x A x^T / 2^{s+1} on
  the square roots of their coordinates; its quotient by the radical gives
  the group O_{m_s}(q) of type +/-. The parity type of a component is
  whether its norm has the valuation of its scale.
 */
template <typename T>
inline T LocalFactorCho(FieldGram<T> const &H, PrimeIdealLocal<T> &P) {
  NumberField<T> const &K = P.K;
  FiniteField const &F = P.F;
  T q = UniversalScalarConversion<T, typename underlying_z_ring<T>::ring_type>(P.qf);
  std::vector<LocalJordanComponent<T>> comps = LocalJordanSplit(H, P, JordanForm::Quadratic);
  int m = UniversalScalarConversion<int, size_t>(H.n);
  size_t nc = comps.size();
  std::vector<int> S(nc), M(nc);
  std::vector<bool> PT(nc);
  for (size_t i = 0; i < nc; i++) {
    S[i] = comps[i].s;
    M[i] = comps[i].rank();
    bool pt = false;
    for (auto const &G : comps[i].pieces) {
      for (size_t a = 0; a < G.n; a++) {
        if (LocalVal(G(a, a), P) == S[i]) {
          pt = true;
        }
      }
    }
    PT[i] = pt;
  }
  // the Gram matrix on the Jordan basis and the component of each index
  std::vector<FieldGram<T>> all_pieces;
  std::vector<size_t> comp_of;
  for (size_t i = 0; i < nc; i++) {
    for (auto const &G : comps[i].pieces) {
      all_pieces.push_back(G);
      comp_of.insert(comp_of.end(), G.n, i);
    }
  }
  FieldGram<T> AG0 = FieldGramBlockDiagonal(all_pieces, K);
  auto pow2 = [](int64_t k) -> T { return QPowRat(T(2), k); };
  // the forms V_s: dimension and type
  std::vector<QuadFormTypeCharTwo> V(nc);
  for (size_t is = 0; is < nc; is++) {
    int s = S[is];
    FieldGram<T> AG = AG0;
    for (int a = 0; a < m; a++) {
      for (int b = 0; b < m; b++) {
        int Sj = S[comp_of[a]];
        if (Sj < s) {
          AG(a, b) *= pow2(2 * (s - Sj));
        }
      }
    }
    FqMat Dcol(m, std::vector<FqElt>(1));
    for (int a = 0; a < m; a++) {
      Dcol[a][0] = LocalResidue(AG(a, a) * pow2(-s), P);
    }
    FqMat Bk = FqLeftKernel(F, Dcol, m, 1);
    size_t nb = Bk.size();
    std::vector<std::vector<ElemE<T>>> BK(nb, std::vector<ElemE<T>>(m, EZero(K)));
    for (size_t i = 0; i < nb; i++) {
      for (int a = 0; a < m; a++) {
        BK[i][a] = LiftResidue(FqFrobenius(Bk[i][a], F.f - 1, F), K);
      }
    }
    FqMat Q(nb, std::vector<FqElt>(nb));
    for (size_t i = 0; i < nb; i++) {
      for (size_t j = i; j < nb; j++) {
        ElemE<T> val = EZero(K);
        for (int a = 0; a < m; a++) {
          if (EIsZero(BK[i][a], K)) {
            continue;
          }
          for (int b = 0; b < m; b++) {
            if (EIsZero(BK[j][b], K) || EIsZero(AG(a, b), K)) {
              continue;
            }
            val = EAdd(val, EMul(EMul(BK[i][a], AG(a, b), K), BK[j][b], K), K);
          }
        }
        val = EScale(pow2(-(s + 1)), val, K);
        if (i < j) {
          val = EScale(T(2), val, K);
        }
        Q[i][j] = LocalResidue(val, P);
      }
    }
    V[is] = QuadFormTypeChar2(Q, F);
  }
  auto in_S = [&](int x) -> int {
    for (size_t i = 0; i < nc; i++) {
      if (S[i] == x) {
        return UniversalScalarConversion<int, size_t>(i);
      }
    }
    return -1;
  };
  int n_alpha = 0;
  for (size_t i = 0; i < nc; i++) {
    int below = in_S(S[i] - 1), above = in_S(S[i] + 1);
    if (V[i].dim != 0 && (below < 0 || !PT[below]) && (above < 0 || !PT[above])) {
      n_alpha++;
    }
  }
  int n_beta = 0;
  for (size_t i = 0; i < nc; i++) {
    if (!PT[i]) {
      continue;
    }
    int idx = in_S(S[i] + 2);
    if (idx < 0 || !PT[idx]) {
      n_beta++;
    }
  }
  T res = pow2(n_alpha + n_beta);
  int64_t N = 0;
  for (size_t i = 0; i < nc; i++) {
    if (PT[i]) {
      N++;
    } else {
      N += M[i];
    }
    if (i + 1 < nc && PT[i] && PT[i + 1] && S[i + 1] == S[i] + 1) {
      N--;
    }
  }
  // after: the total rank of the components after the i-th
  int64_t after = 0;
  for (size_t i = 0; i < nc; i++) {
    after += M[i];
  }
  for (size_t i = 0; i < nc; i++) {
    after -= M[i];
    int64_t sm = UniversalScalarConversion<int64_t, int>(S[i]) * M[i];
    N += sm * (M[i] + 1) / 2 + sm * after;
  }
  for (auto const &v : V) {
    if (v.dim == 0) {
      continue;
    }
    res *= HeckeGroupOrderO<T>(v.dim, v.type, q) / 2;
  }
  T beta = QPowRat(q, N) * res / 2;
  // twice the exponent
  int64_t exp2 = 0;
  for (size_t i = 0; i < nc; i++) {
    exp2 += UniversalScalarConversion<int64_t, int>(m + 1) * S[i] * M[i];
  }
  T Hord;
  if (m % 2 == 1) {
    exp2 += m + 1;
    Hord = HeckeGroupOrderO<T>(m, 1, q);
  } else {
    exp2 += 2 * m;
    ElemE<T> d = EZetaPower(0, K);
    for (auto const &C : comps) {
      d = EMul(d, LocalComponentDet(C, K), K);
    }
    if ((m * (m - 1) / 2) % 2 == 1) {
      d = ENeg(d, K);
    }
    int sc = DyadicUnramifiedSquareClass(d, P, F);
    if (sc == 0) {
      Hord = HeckeGroupOrderO<T>(m, 1, q);
    } else if (sc == -1) {
      Hord = HeckeGroupOrderO<T>(m, -1, q);
    } else {
      Hord = HeckeGroupOrderO<T>(m - 1, 1, q);
      exp2 += UniversalScalarConversion<int64_t, int>(sc) * (1 - m);
    }
  }
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
  if (exp2 % 2 != 0) {
    std::cerr << "ABQUAD: the exponent of Cho's factor is not integral\n";
    throw TerminalException{1};
  }
#endif
  return QPowRat(q, exp2 / 2) * Hord / 2 / beta;
}

/*
  The dyadic primes ramified over 2 (Hecke: local_factor of MassQuad.jl,
  with the quadratic defects and the Hilbert symbols of NumField/Hilbert.jl
  by Kirschmer, and his local isometry test of Quad/Legacy.jl). After a
  rescaling by a power of pi: the formula of a maximal lattice when L_p is
  maximal, that of a unimodular lattice when L_p is modular, and otherwise
  the chain L = L_0 < ... < L_k of integral overlattices of index p, L_k
  maximal, with the factor of the maximal lattice times the product over i
  of the number of sublattices of index p of L_{i+1} isometric to L_i
  divided by the number of superlattices of index p of L_i isometric to
  L_{i+1}. The lattices are kept by their Gram matrices over K on local
  bases; the factors do not depend on the rescaling. Only used to check
  LocalFactorDyadic (SANITY_CHECK_ABELIAN_QUADRATIC_MASS_EXTENSIVE), which
  agrees with it on every lattice of the CI.
 */

template <typename T>
inline int NormValK(FieldGram<T> const &G, PrimeIdealLocal<T> &P) {
  int v = VALUATION_OF_ZERO;
  for (size_t i = 0; i < G.n; i++) {
    v = std::min(v, LocalVal(G(i, i), P));
    for (size_t j = i + 1; j < G.n; j++) {
      int w = LocalVal(G(i, j), P);
      if (w != VALUATION_OF_ZERO) {
        v = std::min(v, w + P.e);
      }
    }
  }
  return v;
}

template <typename T>
inline int ScaleValK(FieldGram<T> const &G, PrimeIdealLocal<T> &P) {
  int v = VALUATION_OF_ZERO;
  for (auto const &x : G.entries) {
    v = std::min(v, LocalVal(x, P));
  }
  return v;
}

// Hecke: _local_factor_maximal, on the space of G
template <typename T>
inline T LocalFactorMaximalDyadic(FieldGram<T> const &G, PrimeIdealLocal<T> &P,
                                  FiniteField const &F) {
  NumberField<T> const &K = P.K;
  int m = UniversalScalarConversion<int, size_t>(G.n);
  int r = m / 2;
  if (m == 1) {
    return T(1);
  }
  int w = WittInvariantDyadic(G, P, F);
  ElemE<T> d = G.discriminant(K);
  T q = UniversalScalarConversion<T, typename underlying_z_ring<T>::ring_type>(P.qf);
  int vd = LocalVal(d, P);
  if (m % 2 == 1) {
    if (vd % 2 != 0) {
      return (QPowRat(q, r) + w) / 2;
    } else if (w == -1) {
      return (QPowRat(q, m - 1) - 1) / T(q + 1) / 2;
    }
  } else {
    int qd = QuadDefect(d, P, F);
    if (vd % 2 != 0) {
      return T(1) / T(2);
    } else if (qd == VALUATION_OF_ZERO) {
      if (w == -1) {
        return (QPowRat(q, r - 1) - 1) * (QPowRat(q, r) - 1) /
               T(q + 1) / 2;
      }
    } else if (qd % 2 != 0) {
      return T(1) / T(2);
    } else if (w == -1) {
      return (QPowRat(q, r - 1) + 1) * (QPowRat(q, r) + 1) /
             T(q + 1) / 2;
    }
  }
  return T(1);
}

// The vectors of k^m with first nonzero coordinate 1.
inline std::vector<std::vector<FqElt>> FqAllProjectivePoints(FiniteField const &F, int m) {
  std::vector<FqElt> elts;
  FqCheckCodes(F);
  int64_t qf = ResToSigned(F.q);
  for (int64_t u = 0; u < qf; u++) {
    elts.push_back(FqDecode(UniversalScalarConversion<uint64_t, int64_t>(u), F));
  }
  std::vector<std::vector<FqElt>> res;
  for (int lead = 0; lead < m; lead++) {
    int nfree = m - lead - 1;
    int64_t tot = CheckedPow<int64_t>(qf, nfree);
    for (int64_t u = 0; u < tot; u++) {
      std::vector<FqElt> v(m);
      v[lead] = EOne(F);
      int64_t t = u;
      for (int i = lead + 1; i < m; i++) {
        v[i] = elts[t % qf];
        t /= qf;
      }
      res.push_back(v);
    }
  }
  return res;
}

// L + pi^{-1} y with y = sum c_i b_i
template <typename T>
inline FieldGram<T> SuperlatticeGram(FieldGram<T> const &G,
                                     std::vector<FqElt> const &c,
                                     PrimeIdealLocal<T> const &P) {
  NumberField<T> const &K = P.K;
  size_t n = G.n;
  FieldGram<T> Tm(n, K);
  size_t lead = 0;
  while (EIsZero(c[lead], P.F)) {
    lead++;
  }
  ElemE<T> pinv = EInv(P.pi, K);
  for (size_t i = 0; i < n; i++) {
    if (i == lead) {
      for (size_t j = 0; j < n; j++) {
        Tm(i, j) = EMul(LiftResidue(c[j], K), pinv, K);
      }
    } else {
      Tm(i, i) = EOne(K);
    }
  }
  return FieldGramCongruence(Tm, G, K, false);
}

// {x in L : sum lambda_i x_i = 0 mod p}
template <typename T>
inline FieldGram<T> SublatticeGram(FieldGram<T> const &G,
                                   std::vector<FqElt> const &lambda,
                                   PrimeIdealLocal<T> const &P) {
  NumberField<T> const &K = P.K;
  size_t n = G.n;
  FieldGram<T> Tm(n, K);
  size_t lead = 0;
  while (EIsZero(lambda[lead], P.F)) {
    lead++;
  }
  for (size_t i = 0; i < n; i++) {
    if (i == lead) {
      Tm(i, i) = P.pi;
    } else {
      Tm(i, i) = EOne(K);
      Tm(i, lead) = ENeg(LiftResidue(lambda[i], K), K);
    }
  }
  return FieldGramCongruence(Tm, G, K, false);
}

// An integral overlattice of index p of G (of integral norm), if any.
template <typename T>
inline std::optional<FieldGram<T>> IntegralOverlattice(FieldGram<T> const &G,
                                                      PrimeIdealLocal<T> &P,
                                                      FiniteField const &F) {
  NumberField<T> const &K = P.K;
  size_t n = G.n;
  for (auto const &c : FqAllProjectivePoints(F, UniversalScalarConversion<int, size_t>(n))) {
    // y G: the products B(y, b_j)
    std::vector<ElemE<T>> cl;
    for (auto const &x : c) {
      cl.push_back(LiftResidue(x, K));
    }
    bool ok = true;
    ElemE<T> Qy = EZero(K);
    for (size_t j = 0; j < n && ok; j++) {
      ElemE<T> bj = EZero(K);
      for (size_t i = 0; i < n; i++) {
        if (!EIsZero(cl[i], K)) {
          bj = EAdd(bj, EMul(cl[i], G(i, j), K), K);
        }
      }
      if (!EIsZero(bj, K) && LocalVal(bj, P) < 1 - P.e) {
        ok = false;
      }
      if (!EIsZero(cl[j], K)) {
        Qy = EAdd(Qy, EMul(bj, cl[j], K), K);
      }
    }
    if (!ok) {
      continue;
    }
    if (!EIsZero(Qy, K) && LocalVal(Qy, P) < 2) {
      continue;
    }
    return SuperlatticeGram(G, c, P);
  }
  return {};
}

/*
  A correction of Theorem 4.4.10 and Lemma 4.4.8 of

    M. Kirschmer, Definite quadratic and hermitian forms with small class
    number, Habilitation, RWTH Aachen, 2016.

  (The row c >= 2 e, b < e of that theorem, corrected in
  LocalFactorUnimodularDyadic below, is also shown to be wrong in Remark 8.4
  of Cho, Lee and Lee, A uniform closed formula for local densities of
  dyadic quadratic lattices, on a lattice of rank 4 over Q_2(2^(1/3)) of
  factor 240, the value of LocalFactorUnimodularDyadic. Both corrections
  agree with their Theorem 8.1, LocalFactorDyadic.)

  Let L be unimodular of rank 2 r >= 4 over the dyadic o = o_p, q = |o / p|,
  e = ord(2), pi a uniformizer, Q(x) = Phi(x, x), with

    n(L) = p^a, w(L) = p^e (that is b = e), a + e odd, a + e < c < 2 e,

  c the order of the quadratic defect of disc(L). It is odd, as every defect
  between 0 and 2 e. The theorem gives lambda'(L) = 2 q^{(c-e-a)(r-1/2)}, the
  factor relative to a 2o-maximal lattice (one maximal for Q(L) in 2o).

  Claim. lambda'(L) = q^{(c-e-a)(r-1/2) - (r-1)} (q^{r-1} + eps), eps = 1 for
  the type (IIIa) of Prop. 3.3.11 and -1 for the type (IIIb).

  Proof. By Prop. 3.3.11, L = L' + M (orthogonal), where L' = <x, y> has the
  Gram matrix [alpha, 1; 1, -gamma / alpha], ord(alpha) = a, ord(gamma) = c,
  and M is unimodular of rank 2 r - 2 with Q(M) in 2o. The form Q/2 on M / p M
  is non-degenerate; it is hyperbolic, eps = 1, for (IIIa) and not, eps = -1,
  for (IIIb). Let i = (e - a + 1) / 2, j = (c - e - a) / 2 >= 1 and, as in the
  Lemma, for 0 <= t <= j

    L'_t = <X, pi^{j-t} Y>, X = pi^i x, Y = pi^{-j} y, L_t = L'_t + M.

  We have ord Q(X) = e + 1, ord Q(Y) = e, and Phi(X, Y) = pi^k with
  k = i - j = (2 e + 1 - c) / 2 >= 1.

  (1) ord Q(u X + v Y) = min(e + 1 + 2 ord(u), e + 2 ord(v)) for u, v in K.
  The two orders have different parities, so they are different, and the
  third term 2 u v pi^k has order >= e + 1 + ord(u) + ord(v), more than their
  half sum e + 1/2 + ord(u) + ord(v), so more than the smaller one.
  Hence the plane K L' is anisotropic, L'_j = {z in K L' : Q(z) in 2o} is its
  only 2o-maximal lattice, {z in K L' : Q(z) in 2p} = <X, pi Y> = L'_{j-1},
  and L_j is 2o-maximal.

  (2) lambda'(L) is a product over the steps of the chain, the step from L_t
  to L_{t-1} giving D_t / U_t, D_t the number of the sublattices of L_t
  isometric to L_{t-1}, U_t that of the lattices over L_{t-1} isometric to
  L_t. The Lemma finds that U_t is that of the planes L', and that D_t is
  q^{2r-2} times that of the planes. The second is right for t < j but not
  for t = j. Indeed it takes the sublattices as the duals of the lattices
  <L_t^#, (v + w) / pi>, v in L'_t^# and w in M, with v a norm generator of
  L'_t^#, so that Lemma 4.4.7 applies. The v for L_{t-1} is the vector
  Y_t^# dual to Y_t = pi^{j-t} Y in the basis (X, Y_t). Let s = j - t. The
  orders of Q on X^# and Y_t^# are e + 2 s - 2 (k + s) and e + 1 - 2 (k + s):
  Y_t^# is a norm generator for s >= 1, but not for s = 0. For s = 0 the
  quotient Q(v + w) / Q(v) is 1 + z with ord(z) >= 2 k - 1 = 2 e - c, and the
  Hilbert symbol (1 + z, 1 + gamma) can be -1: then v + w is not in the
  orbit of v, and the complement of the new plane is not isometric to M.

  (3) D_j. Let V = L_j / p L_j, with the quadratic form Q/2 over F_q, which
  is u Y^2 + Q_M, u != 0: X is in its radical, and the bilinear radical is
  <X, Y>. A sublattice N of index q of L_j contains p L_j; let W = N / p L_j,
  a hyperplane of V. Then N is isometric to L_{j-1} iff W contains X and
  W / <X> is non-degenerate, isometric to M / p M.
  If N = N_1 + M', N_1 = L'_{j-1} and M' = M up to isometry, then M' splits
  L_j = C + M', C / p C being the bilinear radical <X, Y>. By Witt's theorem K C
  is isometric to K L', so (1) holds for it; as L_j is 2o-maximal, so is C,
  and Q(N_1) in 2p gives N_1 = {z in C : Q(z) in 2p}, whose image in V is the
  line <X> of the isotropic vectors of <X, Y>. So W = <X> + M' / p M'.
  Conversely, lift a complement of <X> in W to M' in N: it is unimodular
  with Q(M') in 2o, and isometric to M as it is modulo p. Let L_j = C + M',
  N = N_1 + M'. Again C is the 2o-maximal lattice of a plane isometric to
  K L', so C = L'_j up to isometry. The image of N_1 in V is in the
  intersection <X> of W and <X, Y>, so Q(N_1) is in 2p and N_1 = L'_{j-1} by (1).

  (4) So D_j is the number of the hyperplanes of V / <X> = <Y> + M / p M, not
  containing the bilinear radical Y, of the type eps of M. They are the
  {m + f(m) Y}, f a linear form on M / p M, f(m) = B(m, w) for one w, with
  the form Q_M(m) + u B(m, w)^2, whose Arf invariant is that of Q_M plus
  u Q_M(w). Let h = r - 1. The number of the w with u Q_M(w) in the subgroup
  {z^2 + z} of F_q, of order q / 2, is

    (q^{2h-1} + eps (q^h - q^{h-1})) + (q/2 - 1) (q^{2h-1} - eps q^{h-1})

  from the number of the solutions of Q_M(w) = 0 and of Q_M(w) = z != 0. So
  D_j = q^{r-1} (q^{r-1} + eps) / 2.

  (5) U_j = 1: a 2o-maximal lattice over L_{j-1} contains M, so it is C + M, C
  the 2o-maximal lattice of K L', which is unique by (1). For the planes
  themselves D_j is 1. So lambda'(L) is lambda'(L') = 2 q^j (Theorem 4.4.6)
  times q^{(2r-2)(j-1)} for t < j times q^{r-1} (q^{r-1} + eps) / 2, which is
  q^{j(2r-1) - (r-1)} (q^{r-1} + eps), the claim.

  The case a + e even (Theorem 4.4.9) is right: there ord Q(X) = e and Y_t^#
  is always a norm generator. The claim was also checked, for q = 2, with the
  chain method used below for the lattices that are not modular, in ranks 4
  and 6, and by an enumeration: over the cubic field Q(s), s^3 - s^2 - 3 s +
  1 = 0, <1, 1, 1, 6 - s^2> (a = 0, e = 3, c = 5, type (IIIb)) has 11 classes
  and the mass 35/24, against 35/6 with the theorem.
 */
// Hecke: _local_factor_unimodular, G unimodular of integral norm
template <typename T>
inline T LocalFactorUnimodularDyadic(FieldGram<T> const &G, PrimeIdealLocal<T> &P,
                                     FiniteField const &F) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  NumberField<T> const &K = P.K;
  QuadKirschmerSymbol<T> S = KirschmerSymbolDyadic(G, P, F);
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
  if (S.sL.size() != 1 || S.sL[0] != 0) {
    std::cerr << "ABQUAD: the lattice is not unimodular\n";
    throw TerminalException{1};
  }
#endif
  int d = S.dims[0];
  int b = S.wL[0];
  int a = S.uL[0];
  T q = UniversalScalarConversion<T, typename underlying_z_ring<T>::ring_type>(P.qf);
  int e = P.e;
  auto qp = [&](T const &x) -> T {
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
    if (GetDenominator_z(x) != 1) {
      std::cerr << "ABQUAD: a non integral exponent\n";
      throw TerminalException{1};
    }
#endif
    return QPowRat(q, UniversalScalarConversion<int64_t, Tint>(GetNumerator_z(x)));
  };
  auto eps = [&](int c) -> int { return (c == VALUATION_OF_ZERO) ? 1 : -1; };
  T lf;
  if (d % 2 == 0) {
    int r = d / 2;
    ElemE<T> disc = S.dets[0];
    if (r % 2 == 1) {
      disc = ENeg(disc, K);
    }
    int c = QuadDefect(disc, P, F);
    T rh = UniversalScalarConversion<T, int>(r) - T(1) / T(2);
    if (d == 2) {
      // Kirschmer, Habilitation, Thm 4.4.6: the case a < b = e <= c/2, c
      // infinite (c = VALUATION_OF_ZERO) included. Hecke tests b == 2 && c == 2 * e,
      // which agrees only for e = 2, q = 2.
      if (a < b && b == e && c >= 2 * e) {
        lf = qp((e - a - 1) / 2) * (q - eps(c));
      } else if (b == e && a + e + 1 <= c && c < 2 * e) {
        lf = 2 * qp((c - e - a) / 2);
      } else {
        lf = 1;
      }
    } else if ((a + b) % 2 == 0) {
      if (e == a) {
        lf = 1;
      } else if (c >= 2 * e) {
        lf = qp(UniversalScalarConversion<T, int>(e - a) * rh - r) * (QPowRat(q, r) - eps(c));
      } else if (a + e + 1 <= c) {
        lf = 2 * qp(UniversalScalarConversion<T, int>(c - e - a - 1) * rh);
      } else {
        lf = qp(T((c - e - a - 1) * (r - 1)));
      }
    } else {
      if (c == a + b) {
        lf = 1;
      } else if (c >= 2 * e && b < e) {
        // The factor of L itself, not relative to the 2-maximal lattice of
        // the space: q^{s (r - 1/2) + r} (q^r - eps) (q^{2r-2} - 1) / 2, s =
        // 2 e - a - b - 3, the same for the types (IIIa) and (IIIb) of
        // Kirschmer's Habilitation, Prop. 3.3.11. The relative factors that
        // he lists in Thm 4.4.10 (and Hecke.jl after him) agree with it,
        // except at c = 2 e: the row c' = infinity lacks a factor q^{r-1} - 1
        // (see the end of his proof), and the rows c' = infinity and c' = 2 e
        // are to be exchanged when e - b is even, since each step b -> b + 1
        // of the induction exchanges (IIIa) and (IIIb).
        return qp(T(2 * e - b - a - 3) * rh + r) * (QPowRat(q, r) - eps(c)) *
               (QPowRat(q, 2 * r - 2) - 1) / 2;
      } else if (c >= 2 * e) {
        // b = e
        int hs = (c == VALUATION_OF_ZERO || a % 2 == 0) ? 1 : -1;
        int cc;
        if (WittInvariantDyadic(G, P, F) == hs) {
          cc = c;
        } else {
          cc = (c == VALUATION_OF_ZERO) ? 2 * e : VALUATION_OF_ZERO;
        }
        if (cc == VALUATION_OF_ZERO) {
          int ee = eps(c);
          lf = qp(UniversalScalarConversion<T, int>(e - a - 1) * rh) * (QPowRat(q, r) - ee) *
               (QPowRat(q, r - 1) + ee) / 2;
        } else {
          lf = qp(UniversalScalarConversion<T, int>(e - a - 1) * rh) * T(q + 1);
        }
      } else if (b == e) {
        // a + e < c < 2 e: the correction of Thm 4.4.10 proved above. By
        // Remark 3.3.12 of the Habilitation, L is of type (IIIa) iff its Witt
        // invariant is (alpha, disc), alpha a norm generator.
        int eps_M = (WittInvariantDyadic(G, P, F) ==
                     HilbertSymbolDyadic(S.aL[0], disc, P, F))
                        ? 1
                        : -1;
        lf = qp(UniversalScalarConversion<T, int>(c - e - a) * rh - (r - 1)) * (QPowRat(q, r - 1) + eps_M);
      } else {
        lf = (QPowRat(q, 2 * r - 2) - 1) * qp(UniversalScalarConversion<T, int>(c - a - b - 2) * rh + 1);
      }
    }
  } else {
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
    if (a != 0) {
      std::cerr << "ABQUAD: odd unimodular with a != 0\n";
      throw TerminalException{1};
    }
#endif
    int r = (d - 3) / 2;
    int w = WittInvariantDyadic(G, P, F);
    if (e == b) {
      lf = 1;
    } else if (e % 2 == 1) {
      lf = (QPowRat(q, r + 1) - w) * QPowRat(q, (r + 1) * (e - b - 1));
    } else {
      lf = (w == 1 ? T((QPowRat(q, 2 * r + 2) - 1) / 2)
                   : T(q + 1)) *
           QPowRat(q, (r + 1) * (e - b - 1));
    }
  }
  ElemE<T> two = EOfRational(T(2), K);
  return LocalFactorMaximalDyadic(G.scaled(two, K), P, F) * lf;
}

template <typename T>
inline T LocalFactorDyadicRamified(FieldGram<T> const &H, PrimeIdealLocal<T> &P) {
  NumberField<T> const &K = P.K;
  FiniteField const &F = P.F;
  int m = UniversalScalarConversion<int, size_t>(H.n);
  if (m == 1) {
    return T(1);
  }
  FieldGram<T> L = H.scaled(PiPower(-NormValK(H, P), P), K);
  std::optional<FieldGram<T>> over = IntegralOverlattice(L, P, F);
  if (!over) {
    return LocalFactorMaximalDyadic(L, P, F);
  }
  int sv = ScaleValK(H, P);
  if (sv * m == LocalVal(H.determinant(K), P)) {
    return LocalFactorUnimodularDyadic(H.scaled(PiPower(-sv, P), K), P, F);
  }
  std::vector<FieldGram<T>> chain{L};
  while (over) {
    chain.push_back(*over);
    over = IntegralOverlattice(chain.back(), P, F);
  }
  T f = LocalFactorMaximalDyadic(L, P, F);
  for (size_t i = 0; i + 1 < chain.size(); i++) {
    QuadKirschmerSymbol<T> Si = KirschmerSymbolDyadic(chain[i], P, F);
    QuadKirschmerSymbol<T> Sn = KirschmerSymbolDyadic(chain[i + 1], P, F);
    int64_t n_sub = 0, n_super = 0;
    for (auto const &lam : FqAllProjectivePoints(F, m)) {
      FieldGram<T> M = SublatticeGram(chain[i + 1], lam, P);
      if (IsLocallyIsometricDyadic(Si, KirschmerSymbolDyadic(M, P, F), P, F)) {
        n_sub++;
      }
    }
    for (auto const &c : FqAllProjectivePoints(F, m)) {
      FieldGram<T> M = SuperlatticeGram(chain[i], c, P);
      if (IsLocallyIsometricDyadic(Sn, KirschmerSymbolDyadic(M, P, F), P, F)) {
        n_super++;
      }
    }
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
    if (n_super == 0) {
      std::cerr << "ABQUAD: no superlattice isometric to the next in the chain\n";
      throw TerminalException{1};
    }
#endif
    f *= UniversalScalarConversion<T, int64_t>(n_sub) / UniversalScalarConversion<T, int64_t>(n_super);
  }
  return f;
}

/*
  The local density at a dyadic prime p, of any ramification index e, by
  the closed formula of

    S. Cho, C.-H. Lee, J. Lee, A uniform closed formula for local densities
    of dyadic quadratic lattices, Theorem 8.1,

  computed from one Jordan splitting L = sum_j L_j as in their Remark 8.2.
  For 0 <= i <= s_t + e (s_t the largest scale, the scales shifted so that
  the smallest is 0), A_i = {x : h(x, L) in p^i} has on the Jordan basis
  the Gram matrix of g_i = pi^-i h given by the blocks pi^|j - i| C_j, C_j
  the unimodular Gram matrix of pi^-j h on L_j. A basis of A_i is reduced
  as in their Lemma 6.1: at most two vectors have a norm of valuation below
  e, and then of opposite parities nu and omega. Then
  B_i = {x in A_i : g_i(x) in 2o} is spanned by pi^ceil((e - nu)/2) v_1,
  pi^ceil((e - omega)/2) v_2 and the other vectors, lambda_i = length(A_i /
  B_i) is the sum of the two exponents, and V^i is the quotient of
  B_i / pi B_i by the radical of the form g_i / 2. With m_i the rank of the
  components of scale above i,

    N = n e + sum_j j n_j - (n - 1) lambda_0
        + sum_{i < s_t} binom(m_i + lambda_i - lambda_{i+1}, 2)   (6.16)

  and beta = #I_odd - sum_{i <= s_t + e - 2} l_i (7.11), l_i = 1 when g_{i+1}
  represents a norm of valuation e - 1 on A_{i+1} (7.7). The density is

    2^{beta + #I_ev - 1} q^N prod_{I_ev} (1 - eps_i q^-r_i) P_{r_i - 1}(q)
                             prod_{I_odd} P_{r_i}(q),

  I_ev and I_odd the i with V^i of even and odd dimension 2 r_i or
  2 r_i + 1, eps_i the type of V^i and P_a(q) = prod_{j <= a} (1 - q^-2j).
  The result has the density and sum_j j n_j, the valuation of the
  determinant of the shifted lattice.
 */
template <typename T> struct LocalDensityDyadicResult {
  T density;
  // sum_j j n_j, the valuation of the determinant of the shifted lattice
  int det_valuation;
};

template <typename T>
inline LocalDensityDyadicResult<T>
LocalDensityDyadic(FieldGram<T> const &G, PrimeIdealLocal<T> &P,
                   FiniteField const &F) {
  NumberField<T> const &K = P.K;
  int n = UniversalScalarConversion<int, size_t>(G.n);
  int e = P.e;
  T q = UniversalScalarConversion<T, typename underlying_z_ring<T>::ring_type>(P.qf);
  std::vector<LocalJordanComponent<T>> comps = LocalJordanSplit(G, P, JordanForm::Quadratic);
  int s0 = comps[0].s;
  // the unimodular blocks C, the shifted scale of each, and the scale of
  // each basis vector
  std::vector<FieldGram<T>> blocks;
  std::vector<int> block_scale;
  std::vector<int> vec_scale;
  int D = 0;
  for (auto const &C : comps) {
    ElemE<T> sc = PiPower(-C.s, P);
    for (auto const &Gp : C.pieces) {
      blocks.push_back(Gp.scaled(sc, K));
      block_scale.push_back(C.s - s0);
      vec_scale.insert(vec_scale.end(), Gp.n, C.s - s0);
    }
    D += (C.s - s0) * C.rank();
  }
  int st = comps.back().s - s0;
  int imax = st + e;
  auto val = [&](ElemE<T> const &x) -> int {
    return EIsZero(x, K) ? VALUATION_OF_ZERO : LocalVal(x, P);
  };
  std::vector<int> lambda(imax + 1), nu(imax + 1), om(imax + 1);
  std::vector<QuadFormTypeCharTwo> V(imax + 1);
  for (int i = 0; i <= imax; i++) {
    std::vector<FieldGram<T>> blocks_i;
    for (size_t k = 0; k < blocks.size(); k++) {
      blocks_i.push_back(blocks[k].scaled(PiPower(std::abs(block_scale[k] - i), P), K));
    }
    FieldGram<T> M = FieldGramBlockDiagonal(blocks_i, K);
    // Lemma 6.1: the norms of valuation below e reduced to at most two
    std::vector<int> piv;
    while (true) {
      bool changed = false;
      for (int b = 0; b < n && !changed; b++) {
        if (std::find(piv.begin(), piv.end(), b) != piv.end()) {
          continue;
        }
        int vb = val(M(b, b));
        if (vb >= e) {
          continue;
        }
        for (int a : piv) {
          int va = val(M(a, a));
          if ((vb - va) % 2 == 0) {
            // g(v_b + c v_a) = g(v_b) + c^2 g(v_a) mod 2, c = u pi^k with
            // u^2 the residue of g(v_b) / (pi^2k g(v_a)) (characteristic 2)
            int k = (vb - va) / 2;
            ElemE<T> x =
                LocalShift(EMul(M(b, b), EInv(M(a, a), K), K), 2 * k, P);
            ElemE<T> u = ResidueSqrtLift(x, P, F);
            // v_b <- v_b + c v_a
            M.add_multiple(b, a, EMul(u, PiPower(k, P), K), K, false);
            changed = true;
            break;
          }
        }
      }
      if (changed) {
        continue;
      }
      int best = -1, best_v = e;
      for (int b = 0; b < n; b++) {
        if (std::find(piv.begin(), piv.end(), b) != piv.end()) {
          continue;
        }
        int vb = val(M(b, b));
        if (vb < best_v) {
          best_v = vb;
          best = b;
        }
      }
      if (best < 0) {
        break;
      }
      piv.push_back(best);
    }
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
    if (piv.size() > 2 ||
        (piv.size() == 2 && (val(M(piv[0], piv[0])) - val(M(piv[1], piv[1]))) % 2 == 0)) {
      std::cerr << "ABQUAD: the reduction of Lemma 6.1 failed\n";
      throw TerminalException{1};
    }
#endif
    nu[i] = VALUATION_OF_ZERO;
    om[i] = VALUATION_OF_ZERO;
    lambda[i] = 0;
    for (int a : piv) {
      int va = val(M(a, a));
      if (va < nu[i]) {
        om[i] = nu[i];
        nu[i] = va;
      } else {
        om[i] = va;
      }
      // B_i: v_a scaled by pi^ceil((e - va) / 2)
      int k = (e - va + 1) / 2;
      lambda[i] += k;
      M.scale(a, PiPower(k, P), K, false);
    }
    // the form g_i / 2 on B_i / pi B_i, upper triangular
    FqMat Q(n, std::vector<FqElt>(n));
    for (int a = 0; a < n; a++) {
      Q[a][a] = LocalResidue(EScale(T(1) / T(2), M(a, a), K), P);
      for (int b = a + 1; b < n; b++) {
        Q[a][b] = LocalResidue(M(a, b), P);
      }
    }
    V[i] = QuadFormTypeChar2(Q, F);
  }
  // N, by (6.16)
  int64_t N = UniversalScalarConversion<int64_t, int>(n) * e + D - UniversalScalarConversion<int64_t, int>(n - 1) * lambda[0];
  for (int i = 0; i < st; i++) {
    int64_t mi = 0;
    for (int sv : vec_scale) {
      if (sv > i) {
        mi++;
      }
    }
    int64_t x = mi + lambda[i] - lambda[i + 1];
    N += x * (x - 1) / 2;
  }
  // beta, by (7.11), and the residual factors
  auto Pa = [&](int a) -> T {
    T r(1);
    for (int j = 1; j <= a; j++) {
      r *= T(1) - QPowRat(q, -2 * j);
    }
    return r;
  };
  int beta = 0;
  int n_ev = 0;
  T prod(1);
  for (int i = 0; i <= imax; i++) {
    int dv = V[i].dim;
    if (dv == 0) {
      continue;
    }
    int r = dv / 2;
    if (dv % 2 == 0) {
      n_ev++;
      prod *= (T(1) - UniversalScalarConversion<T, int>(V[i].type) * QPowRat(q, -r)) * Pa(r - 1);
    } else {
      beta++;
      prod *= Pa(r);
    }
  }
  for (int i = 0; i + 2 <= imax; i++) {
    // g_{i+1} represents a norm of valuation e - 1
    bool ell = false;
    for (int v : {nu[i + 1], om[i + 1]}) {
      if (v <= e - 1 && (e - 1 - v) % 2 == 0) {
        ell = true;
      }
    }
    if (ell) {
      beta--;
    }
  }
  T dens = QPowRat(T(2), beta + n_ev - 1) * QPowRat(q, N) * prod;
  return {std::move(dens), D};
}

/*
  The local factor at a dyadic prime p from the local density beta_L of
  LocalDensityDyadic, with the normalization of Kirschmer (Habilitation,
  Definition 4.2.6, as recalled in Remark 8.4 of Cho, Lee and Lee): for n =
  2 r,

    lambda(L) beta_L = q^{((n + 1) D_L - (n - 1) d_Delta) / 2 + 2 r e}
                       (1 - chi q^-r) P_{r-1}(q),

  D_L the valuation of the determinant, d_Delta the exponent of the
  discriminant of K_p(sqrt Delta), Delta = (-1)^r det, and chi = 1, -1, 0 as
  that algebra is split, unramified or ramified; for n = 2 r + 1,

    lambda(L) beta_L = q^{(n + 1) D_L / 2 + (r + 1) e} P_r(q).

  Remark 8.4 of Cho, Lee and Lee recalls only the even case. The odd
  exponent (r + 1) e was fitted on the former methods (Cho's formula for e
  = 1, the chain of overlattices otherwise) for n = 3, 5, 7, 9 and e = 1,
  2, 4, the identity lattices giving the masses 1 / (2^n n!) of I_n over Z
  for n <= 7; it agrees with 2 r e only for n = 3, the exponent used
  before, which made the factor q^{(r - 1) e} too large for n >= 5.

  The factor does not change when the form is scaled, so D_L is taken on
  the lattice shifted to the scale o.
 */
template <typename T>
inline T LocalFactorDyadic(FieldGram<T> const &H, PrimeIdealLocal<T> &P) {
  NumberField<T> const &K = P.K;
  int n = UniversalScalarConversion<int, size_t>(H.n);
  if (n == 1) {
    return T(1);
  }
  FiniteField const &F = P.F;
  T q = UniversalScalarConversion<T, typename underlying_z_ring<T>::ring_type>(P.qf);
  int e = P.e;
  auto [dens, D] = LocalDensityDyadic(H, P, F);
  int r = n / 2;
  T Pr(1);
  for (int j = 1; j <= (n % 2 == 0 ? r - 1 : r); j++) {
    Pr *= T(1) - QPowRat(q, -2 * j);
  }
  int64_t exp2 = UniversalScalarConversion<int64_t, int>(n + 1) * D +
                 (n % 2 == 0 ? 4 * UniversalScalarConversion<int64_t, int>(r) * e
                             : 2 * UniversalScalarConversion<int64_t, int>(r + 1) * e);
  T res = Pr;
  if (n % 2 == 0) {
    ElemE<T> Delta = H.determinant(K);
    if (r % 2 == 1) {
      Delta = ENeg(Delta, K);
    }
    int vd = LocalVal(Delta, P);
    int dD, chi;
    if (vd % 2 != 0) {
      dD = 2 * e + 1;
      chi = 0;
    } else {
      int c = QuadDefect(Delta, P, F);
      if (c == VALUATION_OF_ZERO) {
        dD = 0;
        chi = 1;
      } else if (c - vd == 2 * e) {
        dD = 0;
        chi = -1;
      } else {
        dD = 2 * e - (c - vd) + 1;
        chi = 0;
      }
    }
    exp2 -= UniversalScalarConversion<int64_t, int>(n - 1) * dD;
    res *= T(1) - UniversalScalarConversion<T, int>(chi) * QPowRat(q, -r);
  }
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
  if (exp2 % 2 != 0) {
    std::cerr << "ABQUAD: the exponent of the dyadic local factor is not integral\n";
    throw TerminalException{1};
  }
#endif
  res *= QPowRat(q, exp2 / 2) / dens;
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS_EXTENSIVE
  {
    std::cerr << "ABQUAD: SANITY_CHECK_ABELIAN_QUADRATIC_MASS_EXTENSIVE, comparing "
                 "the dyadic local factor with the former methods\n";
    T old = (e == 1) ? LocalFactorCho(H, P) : LocalFactorDyadicRamified(H, P);
    if (old != res) {
      std::cerr << "ABQUAD: the dyadic local factor " << res << " differs from "
                << old << " (e=" << e << " n=" << n << " D=" << D << ")\n";
      throw TerminalException{1};
    }
    std::cerr << "ABQUAD: SANITY_CHECK_ABELIAN_QUADRATIC_MASS_EXTENSIVE, done\n";
  }
#endif
  return res;
}

/*
  A common index divisor q (no generator of O_K with q prime to its index)
  unramified in K, with primes of residue degree 1: the idempotents of the
  primes over q are refined from several elements of O_K
  (PrimeIdempotentsByRefinement), and K_p = Q_q, so the local lattice at p
  is the Z_q-lattice eps_p X with the trace form, handled over Q. Other
  common index divisors are not computed.
 */
template <typename T>
inline std::optional<T>
QuadLocalFactorsByIdempotents(MyMatrix<T> const &B,
                              std::vector<MyMatrix<T>> const &Omega,
                              typename underlying_z_ring<T>::ring_type const &q,
                              PrimeDecompositionData const &dK) {
  if (dK.e != 1 || dK.f != 1) {
    return {};
  }
  std::vector<MyMatrix<T>> idem =
      PrimeIdempotentsByRefinement(B, Omega, q, dK.g);
  if (idem.size() != UniversalScalarConversion<size_t, int>(dK.g)) {
    return {};
  }
  // Q as Q(theta), theta = 0, with the prime (q, x)
  LocalGenerator<T> lgQ;
  lgQ.S = ZeroMatrix<T>(1, 1);
  lgQ.f = {0, 1};
  lgQ.conj = {T(0)};
  using Tint = typename underlying_z_ring<T>::ring_type;
  T_small_prime q_u = UniversalScalarConversion<T_small_prime, Tint>(q);
  T res(1);
  for (auto const &E : idem) {
    // the rows of E independent modulo q: a Z_q-basis of eps_p X
    ModMatrix Emod = ModMatrixOfMatrix(E, q_u);
    ModMatrix acc(0, E.cols());
    std::vector<int> chosen;
    for (int i = 0; i < E.rows(); i++) {
      ModMatrix test(acc.rows() + 1, E.cols());
      test.topRows(acc.rows()) = acc;
      test.row(acc.rows()) = Emod.row(i);
      if (RankModPrime(test, q_u) == UniversalScalarConversion<size_t, Eigen::Index>(test.rows())) {
        chosen.push_back(i);
        acc = test;
      }
    }
    int m = UniversalScalarConversion<int, size_t>(chosen.size());
    if (m == 1) {
      continue;
    }
    MyMatrix<T> R(m, E.cols());
    for (int k = 0; k < m; k++) {
      for (int j = 0; j < E.cols(); j++) {
        R(k, j) = E(chosen[k], j);
      }
    }
    MyMatrix<T> Gq = R * B * R.transpose();
    PrimeIdealLocal<T> P =
        MakePrimeIdealLocal(lgQ, PolyMonomial(1, MakePolyRingQ(q_u)), 1, q);
    FieldGram<T> H(m, P.K);
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < m; j++) {
        H(i, j) = ElemE<T>{Gq(i, j)};
      }
    }
    res *= (q == 2) ? LocalFactorDyadic(H, P) : LocalFactorOddGram(H, P);
  }
  return res;
}

// The local factors at a common index divisor q, at each prime over q:
// LocalFactorOddGram at an odd q, Cho's at q = 2 unramified,
// LocalFactorDyadicRamified at q = 2 ramified.
template <typename T>
inline std::optional<T>
QuadLocalFactorsByPrimeGenerators(MyMatrix<T> const &B,
                                  std::vector<MyMatrix<T>> const &Omega,
                                  typename underlying_z_ring<T>::ring_type const &q,
                                  PrimeDecompositionData const &dK) {
  int m = B.rows() / UniversalScalarConversion<int, size_t>(Omega.size());
  std::optional<std::vector<PrimeLocalGenerator<T>>> pgs =
      PrimeLocalGenerators(B, Omega, q, dK, false);
  if (!pgs) {
    return {};
  }
  T res(1);
  if (m == 1) {
    return res;
  }
  for (auto const &pg : *pgs) {
    FieldGram<T> H = LocalOKGramFromVectors(B, pg.lg, pg.basis);
    PrimeIdealLocal<T> P = MakePrimeIdealLocal(pg.lg, pg.g, pg.e, q);
    if (q != 2) {
      res *= LocalFactorOddGram(H, P);
    } else {
      res *= LocalFactorDyadic(H, P);
    }
  }
  return res;
}

/*
  The product of the local factors at the primes of K over q, or nothing
  when not computed: the odd primes, and the dyadic primes unramified over
  2 (Cho) and those ramified over 2. dK is the decomposition of q in K, the
  same at every prime over q (K Galois), used when K has no local generator
  at q; nothing when it is not uniform.
 */
template <typename T>
inline std::optional<T>
QuadLocalFactorAtPrime(MyMatrix<T> const &B,
                       std::vector<MyMatrix<T>> const &Omega,
                       typename underlying_z_ring<T>::ring_type const &q,
                       std::optional<PrimeDecompositionData> const &dK) {
  std::optional<LocalGenerator<T>> lg = FindLocalGenerator(B, Omega, q);
  if (!lg) {
    if (!dK) {
      return {};
    }
    if (dK->e == 1 && dK->f == 1) {
      return QuadLocalFactorsByIdempotents(B, Omega, q, *dK);
    }
    return QuadLocalFactorsByPrimeGenerators(B, Omega, q, *dK);
  }
  using Tint = typename underlying_z_ring<T>::ring_type;
  PolyRingQ Rq = MakePolyRingQ(UniversalScalarConversion<T_small_prime, Tint>(q));
  std::vector<PolyQFactor> fac =
      FactorModQWithMultiplicity(PolyReduceSigned(lg->f, Rq), Rq);
  int m = B.rows() / (UniversalScalarConversion<int, size_t>(lg->f.size()) - 1);
  if (m == 1) {
    return T(1);
  }
  FieldGram<T> H = LocalOKGram(B, *lg, q);
  T res(1);
  for (auto const &[g, e] : fac) {
    PrimeIdealLocal<T> P = MakePrimeIdealLocal(*lg, g, e, q);
    if (q != 2) {
      res *= LocalFactorOddGram(H, P);
    } else {
      res *= LocalFactorDyadic(H, P);
    }
  }
  return res;
}

/*
  The local factors: q -> the factor, or nothing for q not computed. The
  odd primes where phi is unimodular up to scaling at every prime of K
  over q are left out (their factor is 1); 2 is always listed. K is given
  by its discriminant dK and the decomposition of the primes (Fdecomp, q ->
  the decomposition when uniform, QuadLocalFactorAtPrime).
 */
template <typename T, typename Fdecomp>
std::map<typename underlying_z_ring<T>::ring_type, std::optional<T>>
QuadraticLocalFactorsField(MyMatrix<T> const &B,
                           std::vector<MyMatrix<T>> const &Omega,
                           typename underlying_z_ring<T>::ring_type const &dK,
                           Fdecomp const &decomp) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int deg = UniversalScalarConversion<int, size_t>(Omega.size());
  int m = B.rows() / deg;
  // a rescaling with phi integral: b(X, X) in Z gives phi in the inverse
  // different
  T scale = MatrixDenominator(B) * UniversalScalarConversion<T, Tint>(dK);
  T detB = DeterminantMat(B) * MyPow<T>(scale, B.rows());
  std::set<Tint> primes{Tint(2)};
  for (Tint const &p : PrimeDivisors(Tint(GetNumerator_z(detB)))) {
    primes.insert(p);
  }
  std::map<Tint, std::optional<T>> res;
  for (Tint const &q_T : primes) {
    if (q_T != 2) {
      // the sum over the primes p of K over q of f_p v_p(det phi)
      int c = rational_prime_valuation(detB, q_T) -
              m * rational_prime_valuation(UniversalScalarConversion<T, Tint>(dK), q_T);
      if (c == 0) {
        continue;
      }
    }
    // the residue arithmetic at the primes over q converts q_T where it
    // starts (q below 2^64, a ConversionError otherwise)
    res[q_T] = QuadLocalFactorAtPrime(B, Omega, q_T, decomp(q_T));
  }
  return res;
}

// The local factors over the abelian field F.
template <typename T>
std::map<typename underlying_z_ring<T>::ring_type, std::optional<T>>
QuadraticLocalFactors(MyMatrix<T> const &B,
                      std::vector<MyMatrix<T>> const &Omega,
                      AbelianField const &F) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  DirichletGroup G = ComputeDirichletGroup(F.n);
  std::vector<std::vector<int64_t>> XK = FieldCharacters(G, F.H, true);
  Tint dK(1);
  for (int64_t p : PrimeDivisors(F.n)) {
    int v = DiscriminantValuationCharacters(G, XK, p);
    dK *= MyPow<Tint>(UniversalScalarConversion<Tint, int64_t>(p), v);
  }
  auto decomp = [&](Tint const &q) -> std::optional<PrimeDecompositionData> {
    return PrimeDecompositionCharacters(G, XK, q);
  };
  return QuadraticLocalFactorsField(B, Omega, dK, decomp);
}

template <typename T>
inline std::optional<ElemE<T>> SqrtInK(ElemE<T> const &d, NumberField<T> const &K) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int n = K.deg;
  if (EIsZero(d, K)) {
    return d;
  }
  auto [dz, den] = ClearDenominators(d);
  // dd = d den^2, integral
  ElemE<T> dd(n, T(0));
  for (int i = 0; i < n; i++) {
    Tint prod = dz[i] * den;
    dd[i] = UniversalScalarConversion<T, Tint>(prod);
  }
  Tint D = T_abs(DeterminantMat(PowerTraceMatrix(K.Phi)));
  // the precision, in bits, from the sizes of the data
  size_t bits_c = 1;
  for (auto const &x : dd) {
    bits_c = std::max(bits_c, BitLength(GetNumerator_z(x)));
  }
  size_t bits_f = 1;
  for (auto const &x : K.Phi) {
    bits_f = std::max(bits_f, BitLength(x));
  }
  size_t need = BitLength(D) + bits_c + 2 * n * (bits_f + 1) + 4 * BitLength(UniversalScalarConversion<Tint, int>(n + 1)) + 64;
  size_t prec = std::max<size_t>(256, 2 * need);
  T eps = T(1) / MyPow<T>(T(2), UniversalScalarConversion<int, size_t>(prec));
  std::vector<T> poly = UniversalStdVectorScalarConversion<T, Tint>(K.Phi);
  std::vector<T> th = real_roots_approximation(poly, eps);
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
  if (UniversalScalarConversion<int, size_t>(th.size()) != n) {
    std::cerr << "ABQUAD: the field is not totally real\n";
    throw TerminalException{1};
  }
#endif
  std::vector<T> sq;
  for (int j = 0; j < n; j++) {
    T v(0);
    for (int i = n - 1; i >= 0; i--) {
      v *= th[j];
      v += dd[i];
    }
    if (v <= 0) {
      return {};
    }
    sq.push_back(square_root_approximation(v, eps));
  }
  // the inverse of the Vandermonde matrix V(j, i) = th_j^i
  MyMatrix<T> V(n, n);
  for (int j = 0; j < n; j++) {
    T pw(1);
    for (int i = 0; i < n; i++) {
      V(j, i) = pw;
      pw *= th[j];
    }
  }
  MyMatrix<T> Vinv = Inverse(V);
  T DT = UniversalScalarConversion<T, Tint>(D);
  for (uint64_t pat = 0; pat < (uint64_t(1) << (n - 1)); pat++) {
    ElemE<T> y(n, T(0));
    for (int i = 0; i < n; i++) {
      T c(0);
      for (int j = 0; j < n; j++) {
        bool neg = (j > 0) && ((pat >> (j - 1)) & 1);
        T term = Vinv(i, j) * sq[j];
        if (neg) {
          c -= term;
        } else {
          c += term;
        }
      }
      T cD = c * DT;
      Tint zi = UniversalNearestScalarInteger<Tint, T>(cD);
      T yi = UniversalScalarConversion<T, Tint>(zi);
      yi /= DT;
      y[i] = yi;
    }
    if (EEqual(EMul(y, y, K), dd, K)) {
      T inv_den = T(1) / UniversalScalarConversion<T, Tint>(den);
      return EScale(inv_den, y, K);
    }
  }
  return {};
}

// A conductor as a machine integer: the units modulo N are listed, and the
// products of two residues modulo N are in int64_t.
template <typename Tint> int64_t ConductorAsInt64(Tint const &N) {
  if (N > Tint(1L << 31)) {
    std::cerr << "ABQUAD: the conductor " << N << " is too large\n";
    throw TerminalException{1};
  }
  return UniversalScalarConversion<int64_t, Tint>(N);
}

// The field (n, H) seen in Q(zeta_N), n | N.
inline AbelianField LiftAbelianField(AbelianField const &F, int64_t N) {
  std::set<int64_t> Hs(F.H.begin(), F.H.end());
  std::vector<int64_t> H;
  for (int64_t a = 1; a < N; a++) {
    if (std::gcd(a, N) == 1 && Hs.count(a % F.n) == 1) {
      H.push_back(a);
    }
  }
  return {N, std::move(H)};
}

// The field E = K(sqrt D) of RationalQuadraticTwist, with D.
template <typename Tint> struct RationalQuadraticTwistResult {
  Tint D;
  AbelianField FE;
};

/*
  E = K(sqrt d) written as K(sqrt D), D a rational fundamental
  discriminant: the product of the prime discriminants of a subset of the
  odd primes of ps (those of 2 n added) and of one of 1, -4, 8, -8, with
  D != 1 (D < 0 when negative_only). The field E is returned as (N, H_E) in
  Q(zeta_N), N = lcm(n, |D|), H_E the elements of H lifted to N with
  (D / a) = 1. Nothing when no such D exists.
 */
template <typename T, typename Tint>
std::optional<RationalQuadraticTwistResult<Tint>>
RationalQuadraticTwist(AbelianField const &FK, ElemE<T> const &d,
                       NumberField<T> const &K, std::set<Tint> ps,
                       bool negative_only) {
  for (Tint const &p :
       PrimeDivisors(UniversalScalarConversion<Tint, int64_t>(2 * FK.n))) {
    ps.insert(p);
  }
  ps.erase(Tint(2));
  std::vector<Tint> odd(ps.begin(), ps.end());
  if (odd.size() >= 63) {
    std::cerr << "ABQUAD: " << odd.size()
              << " odd primes for the rational twist, not done\n";
    throw TerminalException{1};
  }
  for (uint64_t sub = 0; sub < (uint64_t(1) << odd.size()); sub++) {
    Tint Dodd(1);
    for (size_t i = 0; i < odd.size(); i++) {
      if ((sub >> i) & 1) {
        Dodd *= (ResInt(odd[i], Tint(4)) == 1) ? odd[i] : Tint(-odd[i]);
      }
    }
    for (int two : {1, -4, 8, -8}) {
      Tint D = Dodd * UniversalScalarConversion<Tint, int>(two);
      if (D == 1 || (negative_only && D > 0)) {
        continue;
      }
      if (!SqrtInK(EScale(UniversalScalarConversion<T, Tint>(D), d, K), K)) {
        continue;
      }
      // the character group modulo N = lcm(n, |D|) is listed
      int64_t N = ConductorAsInt64(
          LCMpair(UniversalScalarConversion<Tint, int64_t>(FK.n), T_abs(D)));
      AbelianField FK2 = LiftAbelianField(FK, N);
      std::vector<int64_t> HE;
      for (int64_t a : FK2.H) {
        if (kronecker_symbol<Tint>(D, UniversalScalarConversion<Tint, int64_t>(a)) == 1) {
          HE.push_back(a);
        }
      }
      return RationalQuadraticTwistResult<Tint>{D, AbelianField{N, HE}};
    }
  }
  return {};
}

/*
  E = K(sqrt d) abelian over Q but not of the form K(sqrt D), D rational.

  - The automorphisms of K = Q(theta) (totally real, Galois) are the roots
    g(theta) of f in K. Writing g(theta_1) = theta_j at the real roots,
    the integer relation between 1, theta_1, ..., theta_1^{n-1} and
    theta_j is found by LLL on the Gram matrix I + W^2 v v^T at a working
    precision, and each candidate is checked exactly by f(g) = 0 in K.
  - E is Galois over Q iff sigma(d) / d is a square s_sigma^2 in K for
    every sigma, the lifts sending sqrt d to s_sigma sqrt d; it is then
    abelian iff sigma(s_tau) s_sigma = tau(s_sigma) s_tau for all sigma,
    tau. Both are exact (SqrtInK).
  - An abelian E has a conductor dividing N = lcm(n, l^{max(v_l(n), 1)} for
    the odd primes l dividing 2 n N(d), 2^{max(v_2(n) + 1, 3)}): a
    character chi of E has chi^2 a character of K, and at an odd l the
    square of a character of conductor l^k, k >= 2, keeps that conductor.
    So E is the field fixed by one of the subgroups of index 2 of the lift
    H_N of H to (Z/N)^*, containing -1 iff E is real. A prime l splitting
    completely in K (l mod N in H_N) is in the subgroup of E iff d is a
    square modulo a prime of K over l; such primes remove the other
    candidates one by one, all the computations being exact, and since E
    is among them the one left is E.
 */
template <typename T>
ElemE<T> EApplyAut(ElemE<T> const &x, ElemE<T> const &g,
                   NumberField<T> const &K) {
  return EEvalPolynomial(x.c, g, K);
}

template <typename T>
std::vector<ElemE<T>> AutomorphismsTotallyReal(NumberField<T> const &K,
                                               std::ostream &os) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int n = K.deg;
  auto is_root = [&](ElemE<T> const &g) -> bool {
    return EIsZero(
        EEvalPolynomial(UniversalStdVectorScalarConversion<T, Tint>(K.Phi), g, K),
        K);
  };
  std::vector<T> poly = UniversalStdVectorScalarConversion<T, Tint>(K.Phi);
  for (int prec : {256, 512, 1024, 2048, 4096}) {
    T W2 = MyPow<T>(T(2), prec);
    T eps = T(1) / W2;
    std::vector<T> th = real_roots_approximation(poly, eps);
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
    if (UniversalScalarConversion<int, size_t>(th.size()) != n) {
      std::cerr << "ABQUAD: the field is not totally real\n";
      throw TerminalException{1};
    }
#endif
    std::vector<ElemE<T>> res;
    for (int j = 0; j < n; j++) {
      std::vector<T> v(n + 1);
      T pw(1);
      for (int k = 0; k < n; k++) {
        v[k] = pw;
        pw *= th[0];
      }
      v[n] = th[j];
      MyMatrix<T> G(n + 1, n + 1);
      for (int a = 0; a <= n; a++) {
        for (int b = 0; b <= n; b++) {
          T val = W2 * v[a];
          val *= v[b];
          if (a == b) {
            val += 1;
          }
          G(a, b) = val;
        }
      }
      LLLreduction<T, Tint> red = LLLreducedBasis<T, Tint>(G, os);
      for (int r = 0; r <= n; r++) {
        Tint w = red.Pmat(r, n);
        if (w == 0) {
          continue;
        }
        ElemE<T> g(n, T(0));
        T wT = UniversalScalarConversion<T, Tint>(w);
        for (int k = 0; k < n; k++) {
          T c = UniversalScalarConversion<T, Tint>(red.Pmat(r, k));
          c /= wT;
          g[k] = -c;
        }
        if (is_root(g)) {
          if (std::none_of(res.begin(), res.end(), [&](ElemE<T> const &h) -> bool {
                return EEqual(h, g, K);
              })) {
            res.push_back(g);
          }
          break;
        }
      }
    }
    if (UniversalScalarConversion<int, size_t>(res.size()) == n) {
      return res;
    }
  }
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
  std::cerr << "ABQUAD: the automorphisms of K are not found\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

template <typename T>
bool IsAbelianQuadraticExtension(ElemE<T> const &d, NumberField<T> const &K,
                                 std::vector<ElemE<T>> const &auts) {
  ElemE<T> dinv = EInv(d, K);
  std::vector<ElemE<T>> sv;
  for (auto const &g : auts) {
    std::optional<ElemE<T>> opt =
        SqrtInK(EMul(EApplyAut(d, g, K), dinv, K), K);
    if (!opt) {
      return false;
    }
    sv.push_back(*opt);
  }
  for (size_t a = 0; a < auts.size(); a++) {
    for (size_t b = a + 1; b < auts.size(); b++) {
      ElemE<T> lhs = EMul(EApplyAut(sv[b], auts[a], K), sv[a], K);
      ElemE<T> rhs = EMul(EApplyAut(sv[a], auts[b], K), sv[b], K);
      if (!EEqual(lhs, rhs, K)) {
        return false;
      }
    }
  }
  return true;
}

// The subgroups of index 2 of the finite subgroup Hl of (Z/N)^*.
inline std::vector<std::vector<int64_t>>
IndexTwoSubgroups(std::vector<int64_t> const &Hl, int64_t N) {
  auto closure = [&](std::vector<int64_t> const &gens) -> std::set<int64_t> {
    std::set<int64_t> S{1 % N};
    std::vector<int64_t> queue{1 % N};
    while (!queue.empty()) {
      int64_t a = queue.back();
      queue.pop_back();
      for (int64_t g : gens) {
        int64_t b = (a * g) % N;
        if (S.insert(b).second) {
          queue.push_back(b);
        }
      }
    }
    return S;
  };
  std::vector<int64_t> squares;
  for (int64_t h : Hl) {
    squares.push_back((h * h) % N);
  }
  // a basis of Hl modulo the squares
  std::vector<int64_t> basis;
  std::vector<int64_t> gens = squares;
  std::set<int64_t> cur = closure(gens);
  for (int64_t h : Hl) {
    if (cur.count(h) == 0) {
      basis.push_back(h);
      gens.push_back(h);
      cur = closure(gens);
    }
  }
  size_t s = basis.size();
  // the coordinates of each element over F_2
  std::set<int64_t> Ssq = closure(squares);
  std::map<int64_t, uint64_t> coord;
  for (uint64_t c = 0; c < (uint64_t(1) << s); c++) {
    int64_t rep = 1 % N;
    for (size_t i = 0; i < s; i++) {
      if ((c >> i) & 1) {
        rep = (rep * basis[i]) % N;
      }
    }
    for (int64_t x : Ssq) {
      coord[(rep * x) % N] = c;
    }
  }
  std::vector<std::vector<int64_t>> res;
  for (uint64_t lam = 1; lam < (uint64_t(1) << s); lam++) {
    std::vector<int64_t> Hp;
    for (int64_t h : Hl) {
      if (__builtin_popcountll(coord[h] & lam) % 2 == 0) {
        Hp.push_back(h);
      }
    }
    res.push_back(Hp);
  }
  return res;
}

/*
  E = K(sqrt d) for the discriminant d of the quadratic lattice (B,
  Omega), when E is abelian over Q: (N, H_E). Nothing when E is not
  abelian. The conductor is bounded from the primes ps, which must
  contain those ramified in E (and those of 2 n): by default the primes
  of N(d), which may carry primes unramified in E when d was computed in
  a basis local at another prime.
 */
/*
  The sieve of AbelianQuadraticExtensionFieldPrimes tries the primes l
  below this bound. A prime splitting completely in K whose class in
  (Z/N)^* separates two candidates removes one of them, and such primes
  have a positive density (Chebotarev), so the sieve ends well below it:
  the bound only stops a search that could not end, which
  SANITY_CHECK_ABELIAN_QUADRATIC_MASS then reports.
 */
constexpr int64_t ABELIAN_EXTENSION_MAX_SIEVE_PRIME = 10000000;

template <typename T>
std::optional<AbelianField> AbelianQuadraticExtensionFieldPrimes(
    MyMatrix<T> const &B, std::vector<MyMatrix<T>> const &Omega,
    AbelianField const &FK, ElemE<T> const &d, NumberField<T> const &K,
    int m,
    std::set<typename underlying_z_ring<T>::ring_type> ps, std::ostream &os) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  std::vector<ElemE<T>> auts = AutomorphismsTotallyReal(K, os);
  if (!IsAbelianQuadraticExtension(d, K, auts)) {
    return {};
  }
  Tint n_T = UniversalScalarConversion<Tint, int64_t>(FK.n);
  for (Tint const &p : PrimeDivisors(Tint(2 * n_T))) {
    ps.insert(p);
  }
  Tint N_T = n_T;
  for (Tint const &p : ps) {
    int v = UniversalScalarConversion<int, size_t>(prime_valuation(n_T, p));
    int k = (p == 2) ? std::max(v + 1, 3) : std::max(v, 1);
    N_T = LCMpair(N_T, MyPow<Tint>(p, k));
  }
  int64_t N = ConductorAsInt64(N_T);
  AbelianField FK2 = LiftAbelianField(FK, N);
  bool real = (m % 4 == 0);
  std::vector<std::vector<int64_t>> cands;
  for (auto const &Hp : IndexTwoSubgroups(FK2.H, N)) {
    bool has_m1 = std::find(Hp.begin(), Hp.end(), N - 1) != Hp.end();
    if (has_m1 == real) {
      cands.push_back(Hp);
    }
  }
  std::set<int64_t> HN(FK2.H.begin(), FK2.H.end());
  for (int64_t l = 3; cands.size() > 1 && l < ABELIAN_EXTENSION_MAX_SIEVE_PRIME;
       l += 2) {
    Tint l_T = UniversalScalarConversion<Tint, int64_t>(l);
    if (N % l == 0 || HN.count(l % N) == 0 || ps.count(l_T) == 1 ||
        !IsPrime(l_T)) {
      continue;
    }
    std::optional<LocalGenerator<T>> lg = FindLocalGenerator(B, Omega, l_T);
    if (!lg) {
      continue;
    }
    NumberField<T> Kl = NumberFieldOfPolynomial<T>(lg->f, lg->conj);
    ElemE<T> dl = LocalOKGram(B, *lg, l_T).discriminant(Kl);
    std::vector<PolyQFactor> fac =
        FactorModQWithMultiplicity(PolyReduceSigned(lg->f, MakePolyRingQ(l)), MakePolyRingQ(l));
    PrimeIdealLocal<T> P = MakePrimeIdealLocal(*lg, fac[0].factor, 1, l_T);
    if (LocalVal(dl, P) != 0) {
      continue;
    }
    FqElt res = LocalResidue(dl, P);
    bool split = (FqQuadraticCharacter(res, P.F) == 1);
    std::vector<std::vector<int64_t>> next;
    for (auto const &Hp : cands) {
      bool in = std::binary_search(Hp.begin(), Hp.end(), l % N);
      if (in == split) {
        next.push_back(Hp);
      }
    }
    cands = next;
  }
#ifdef SANITY_CHECK_ABELIAN_QUADRATIC_MASS
  if (cands.size() != 1) {
    std::cerr << "ABQUAD: " << cands.size()
              << " candidates for the abelian field E\n";
    throw TerminalException{1};
  }
#endif
  return AbelianField{N, cands[0]};
}

/*
  The evaluation of L(1 - r, chi_{E/K}) when E is not abelian
  (MassQuadraticHeckeL.h): Mpfr rounds an MPFR value checked at two
  precisions, Arb moreover certifies the integer with Arb balls (proven
  error bounds, about twice the time), and Double evaluates every term of
  the sum in double precision (the kernel itself is still built with
  MPFR), which is enough when the integer to round has at most about 26
  bits and gives up otherwise. Arb needs a build with flint.
 */
enum class QuadLValueMethod { Double, Mpfr, Arb };

// clang-format off
#endif  // SRC_GENERA_MASSABELIANQUADRATICLOCAL_H_
// clang-format on
