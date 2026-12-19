// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSABELIANHERMITIAN_H_
#define SRC_GENERA_MASSABELIANHERMITIAN_H_

// clang-format off
#include "PolynomialUtilities.h"
#include "CheckedArithmetic.h"
#include "LocalGramOverOK.h"
#include "ScalarAbelianField.h"
#include "ClassicalGroupOrders.h"
#include "ScalarPolynomialModQ.h"
#include "MAT_MatrixModPrime.h"
#include "MassCyclotomicHermitian.h"
#include <map>
#include <memory>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_ABELIAN_HERMITIAN_MASS
#endif

/*
  Masses of Hermitian lattices over an abelian CM field E that need not be
  cyclotomic: E the subfield of Q(zeta_n) fixed by H (AbelianField), K
  its maximal real subfield.

  The lattice is given as a Z-lattice X with the Gram matrix B of the trace
  form b = Tr_{E/Q} h, and the action of a Z-basis omega_1, ..., omega_n of
  O_E (matrices on the row vectors). The standard mass is that of
  StandardHermitianMassAbelian. The local factors are computed prime by
  prime with the machinery of the cyclotomic case, on a generator theta_q
  of E in O_E chosen so that q does not divide [O_E : Z[theta_q]]: then
  Z_q[theta_q] = O_E (x) Z_q, the primes of E over q are the (q, g(theta_q))
  for the irreducible factors g of the minimal polynomial f modulo q
  (Dedekind), with the multiplicity of g as ramification index, and
  g(theta_q) is a uniformizer when that index exceeds 1. Such a theta_q is
  found among small combinations of the omega_i, v_q(disc f) = v_q(disc
  O_E) being the test; a prime dividing every index (a common index
  divisor) leaves the mass not computed.

  The primes of E over q are typed by the complex conjugation (the adjoint
  of theta_q for b, a polynomial in theta_q): split over K when conjugate
  to another one, otherwise ramified in E / K when their ramification index
  is twice that of K at q (from the characters), and inert otherwise.
  Unramified primes of K, including those over primes ramified in E / Q,
  get the local factor of HermitianLocalFactorUnramified, the different of
  E / Q being (f'(theta_q)) locally. A ramified prime P of K is treated
  on the Hermitian form over E of vectors spanning X (x) Z_q over O_E (x)
  Z_q, with v_P and the residues read through the idempotent of P
  (PrimeIdealLocal), so whatever the other primes over q: for q odd the
  Jordan splitting, the residue field F_q[x] / g of order q^f for the
  square classes, and the group orders of Hecke at q^{f_K}; for q = 2 the
  chain method with the relative different exponent.

  References:
  - L. C. Washington, Introduction to Cyclotomic Fields, 2nd ed., GTM 83,
    Springer, 1997. (Theorems 3.5 and 3.7, Corollary 3.6: the ramification
    and the splitting from the group of characters; Theorem 4.3: zeta_K as
    the product of the L(s, chi))
  - J. Neukirch, Algebraic Number Theory, Grundlehren 322, Springer, 1999.
    (Chapter I, Section 8, Proposition 8.3: Dedekind's factorization; Section
    10, Proposition 10.3: the primes of Q(zeta_n))
  - R. Jacobowitz, Hermitian forms over local fields, Amer. J. Math. 84 (1962),
    441-465. (local hermitian lattices)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language, ISSAC
    2017, 157-164. (local group orders)
 */

/*
  The Jordan data at a prime of E over q unramified over K (split: one of
  the pair), as HermitianJordanAtPrime does for Q(zeta_d).
 */
template <typename T>
inline HermitianLocalJordan
AbelianJordanAtPrime(MyMatrix<T> const &B, LocalGenerator<T> const &lg,
                     PrimeIdealLocal<T> const &ap, typename underlying_z_ring<T>::ring_type const &q) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int r = B.rows();
  int f_res = ap.f_res;
  int vdet = RationalValuation(DeterminantMat(B), q);
  PolyZ<Tint> const &f = lg.f;
  // the precision covers the discriminant group and the different
  int vdiscf = RationalValuation(DeterminantMat(PowerTraceMatrix(f)), q);
  int N = vdet + vdiscf + 6;
  MyMatrix<T> Id = IdentityMat<T>(r);
  MyMatrix<T> E = AbelianPrimeIdempotent(lg, ap.g, ap.e, q, N);
  // the uniformizer: q, or g(theta) when the prime is ramified over q
  MyMatrix<T> Pi =
      (ap.e == 1) ? MyMatrix<T>(Id * UniversalScalarConversion<T, Tint>(q))
                  : PolyOfMatrixQ(ap.g, lg.S);
  // delta = v_P(f'(theta)): v_q(det(f'(S) E + 1 - E)) on X is m f v_P
  PolyZ<Tint> fprime;
  for (size_t k = 1; k < f.size(); k++) {
    fprime.push_back(UniversalScalarConversion<Tint, int64_t>(static_cast<int64_t>(k)) * f[k]);
  }
  MyMatrix<T> FP = EvaluatePolynomialMatrix(fprime, lg.S);
  // the O_P-rank m
  T_small_prime q_u = UniversalScalarConversion<T_small_prime, Tint>(q);
  ModMatrix Emod = ModMatrixOfMatrix(E, q_u);
  int rk = static_cast<int>(RankModPrime(Emod, q_u));
  int m = rk / (ap.e * f_res);
  int delta = 0;
  {
    MyMatrix<T> M = FP * E + Id - E;
    int vv = RationalValuation(DeterminantMat(M), q);
    // on X the prime part has Z_q-rank m e f, and det = N(f')^m locally
    delta = vv / (m * f_res);
  }
  return JordanFromIdempotent(B, E, Pi, f_res, ap.e, delta, ap.type, ap.f_K, q,
                              4 * (vdet + vdiscf) + 8);
}

/*
  The local factor at a ramified prime P of K over the odd prime q: the
  formula of HermitianLocalFactorRamified with the residue field of P, of
  order q^f. The Hermitian Gram matrix over E is that of m vectors of X
  spanning X (x) Z_q over O_E (x) Z_q, and v_P and the residues are those
  of the PrimeIdealLocal P, so P need not be alone over q.
 */
// basis: the vectors of X spanning eps_P X over O_{E_P}, at a common index
// divisor (PrimeLocalGenerators); otherwise those of LocalOKGram.
template <typename T>
inline std::vector<std::vector<ElemE<T>>>
AbelianLocalHermitianGram(MyMatrix<T> const &B, LocalGenerator<T> const &lg,
                          PrimeIdealLocal<T> const &P,
                          std::vector<MyVector<T>> const *basis) {
  return basis ? LocalOKGramFromVectors(B, lg, *basis)
               : LocalOKGram(B, lg, P.ell);
}

template <typename T>
inline T AbelianLocalFactorRamified(MyMatrix<T> const &B,
                                    LocalGenerator<T> const &lg,
                                    PrimeIdealLocal<T> &ap,
                                    std::vector<MyVector<T>> const *basis) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  std::vector<std::vector<ElemE<T>>> H =
      AbelianLocalHermitianGram(B, lg, ap, basis);
  NumberField<T> const &K = ap.K;
  T qK = MyPow<T>(UniversalScalarConversion<T, Tint>(ap.ell), ap.f_K);
  // pi = g(theta), and pi pi-bar
  ElemE<T> pi = EPolyOfTheta(ap.g, K);
  ElemE<T> pipibar = EMul(pi, EConj(pi, K), K);
  // the square class of a P-unit in the residue field F_q[x] / g
  auto unit_class = [&](ElemE<T> const &u) -> int {
    FqElt ur = LocalResidue(u, ap);
    if (ur.is_zero()) {
      return 0;
    }
    return FqQuadraticCharacter(ap.F, ur);
  };
  auto val = [&](ElemE<T> const &x) -> int { return LocalVal(x, ap); };
  return HermitianRamifiedOddFactor(H, K, val, pipibar, qK, unit_class);
}

/*
  The local factor at a dyadic ramified prime P, of relative different
  exponent d: the chain method of HermitianDyadicChainFactor
  (MassCyclotomicHermitian.h) over the residue field of P.
 */
template <typename T>
inline T AbelianLocalFactorDyadic(MyMatrix<T> const &B,
                                  LocalGenerator<T> const &lg,
                                  PrimeIdealLocal<T> &ap, int d,
                                  std::vector<MyVector<T>> const *basis) {
  std::vector<std::vector<ElemE<T>>> H =
      AbelianLocalHermitianGram(B, lg, ap, basis);
  GenericDyadic<T> C;
  C.K = ap.K;
  C.val = [&ap](ElemE<T> const &x) -> int { return LocalVal(x, ap); };
  NumberField<T> const &K = C.K;
  int deg = K.deg;
  C.one = EZetaPower(0, K);
  C.pi = EPolyOfTheta(ap.g, K);
  C.pi_inv = EInv(C.pi, K);
  C.pipibar = EMul(C.pi, EConj(C.pi, K), K);
  C.pipibar_inv = EInv(C.pipibar, K);
  C.d = d;
  C.f = static_cast<int>(ap.g.size()) - 1;
  for (int64_t u = 0; u < (int64_t(1) << C.f); u++) {
    ElemE<T> x(deg, T(0));
    for (int j = 0; j < C.f; j++) {
      if (u & (int64_t(1) << j)) {
        ElemE<T> t = EZetaPower(j, K);
        for (int k = 0; k < deg; k++) {
          x[k] += t[k];
        }
      }
    }
    C.reps.push_back(x);
  }
  return HermitianDyadicChainFactor(H, C, MyPow<T>(T(2), ap.f_K));
}

// sum over the characters of v_q(conductor): v_q(|disc|) of their field;
// 0 for q > G.d, the conductors dividing G.d
template <typename Tint>
inline int DiscriminantValuationCharacters(DirichletGroup const &G,
                                           std::vector<std::vector<int64_t>> const &X,
                                           Tint const &q) {
  if (q > UniversalScalarConversion<Tint, int64_t>(G.d)) {
    return 0;
  }
  int64_t ql = UniversalScalarConversion<int64_t, Tint>(q);
  int res = 0;
  for (auto const &t : X) {
    int64_t c = PrimitiveCharacter(G, t).first;
    while (c % ql == 0) {
      c /= ql;
      res++;
    }
  }
  return res;
}

/*
  The idempotents on X of the primes over q of a field given by the
  actions Omega of a Z-basis of its ring of integers, q unramified: those
  of several elements, lifted by E <- 3 E^2 - 2 E^3 modulo q^N, N =
  v_q(det B) + 6, and refined by their products until there are n_primes
  of them (fewer when the refinement does not get there).
 */
template <typename T>
inline std::vector<MyMatrix<T>>
PrimeIdempotentsByRefinement(MyMatrix<T> const &B,
                             std::vector<MyMatrix<T>> const &Omega,
                             typename underlying_z_ring<T>::ring_type const &q, int n_primes) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int r = B.rows();
  int deg = static_cast<int>(Omega.size());
  int vdet = RationalValuation(DeterminantMat(B), q);
  int N = vdet + 6;
  Tint Q = MyPow<Tint>(q, N);
  Tint const &qz = q;
  T_small_prime q_u = UniversalScalarConversion<T_small_prime, Tint>(q);
  auto reduce_mod = [&](MyMatrix<T> M, Tint const &mod) {
    for (int i = 0; i < M.rows(); i++) {
      for (int j = 0; j < M.cols(); j++) {
        Tint num = GetNumerator_z(M(i, j)), den = GetDenominator_z(M(i, j));
        Tint inv = mod_inv(ResInt(den, mod), mod);
        Tint prod = num * inv;
        Tint v = ResInt(prod, mod);
        M(i, j) = UniversalScalarConversion<T, Tint>(v);
      }
    }
    return M;
  };
  auto lift_idempotent = [&](MyMatrix<T> E) {
    for (int it = 0; it < 64; it++) {
      MyMatrix<T> E2 = E * E;
      MyMatrix<T> En =
          reduce_mod(MyMatrix<T>(E2 * T(3) - E2 * E * T(2)), Q);
      if (En == E) {
        break;
      }
      E = En;
    }
    return E;
  };
  auto is_zero_mod_q = [&](MyMatrix<T> const &M) -> bool {
    MyMatrix<T> R = reduce_mod(M, qz);
    for (int i = 0; i < R.rows(); i++) {
      for (int j = 0; j < R.cols(); j++) {
        if (R(i, j) != 0) {
          return false;
        }
      }
    }
    return true;
  };
  std::vector<MyMatrix<T>> idem{IdentityMat<T>(r)};
  for (int i0 = 0; i0 < deg && idem.size() < static_cast<size_t>(n_primes); i0++) {
    for (int i1 = 0; i1 < deg && idem.size() < static_cast<size_t>(n_primes);
         i1++) {
      MyMatrix<T> S = Omega[i0] + Omega[i1] * T(i1 + 1);
      KrylovData<T> kd = KrylovMinimalPolynomial(S);
      PolyZ<Tint> f;
      for (auto const &x : kd.minpoly) {
        if (GetDenominator_z(x) != 1) {
          f.clear();
          break;
        }
        f.push_back(GetNumerator_z(x));
      }
      if (f.empty()) {
        continue;
      }
      PolyQ fq = PolyReduceSigned(f, q_u);
      std::vector<std::pair<PolyQ, int>> fac = FactorModQWithMultiplicity(fq);
      if (fac.size() <= 1) {
        continue;
      }
      std::vector<MyMatrix<T>> next;
      for (auto const &eps : idem) {
        for (auto const &[g, mult] : fac) {
          PolyQ P(g.q, {1});
          for (int k = 0; k < mult; k++) {
            P = P * g;
          }
          PolyQ Qp = fq / P;
          PolyQ e0 = Qp * PolyInverseModQ(Qp, P);
          MyMatrix<T> Eg = lift_idempotent(
              reduce_mod(PolyOfMatrixQ(e0, S), Q));
          MyMatrix<T> prod = reduce_mod(MyMatrix<T>(eps * Eg), Q);
          if (!is_zero_mod_q(prod)) {
            next.push_back(lift_idempotent(prod));
          }
        }
      }
      idem = next;
    }
  }
  return idem;
}

/*
  The local factors at a prime q unramified in E / Q that divides every
  index [O_E : Z[theta]] (a common index divisor, as 2 in Q(sqrt 5,
  sqrt -7)): the idempotents of the g primes over q are obtained by
  refining those of several elements of O_E, each lifted on X by E <- 3 E^2
  - 2 E^3 modulo q^N; the uniformizer is q and the different is a unit.
 */
template <typename T>
inline std::optional<T>
UnramifiedFactorsByIdempotents(MyMatrix<T> const &B,
                               std::vector<MyMatrix<T>> const &Omega,
                               typename underlying_z_ring<T>::ring_type const &q,
                               PrimeDecompositionData const &dE) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int r = B.rows();
  int vdet = RationalValuation(DeterminantMat(B), q);
  int N = vdet + 6;
  Tint Q = MyPow<Tint>(q, N);
  Tint const &qz = q;
  auto reduce_mod = [&](MyMatrix<T> M, Tint const &mod) {
    for (int i = 0; i < M.rows(); i++) {
      for (int j = 0; j < M.cols(); j++) {
        Tint num = GetNumerator_z(M(i, j)), den = GetDenominator_z(M(i, j));
        Tint inv = mod_inv(ResInt(den, mod), mod);
        Tint prod = num * inv;
        Tint v = ResInt(prod, mod);
        M(i, j) = UniversalScalarConversion<T, Tint>(v);
      }
    }
    return M;
  };
  auto is_zero_mod_q = [&](MyMatrix<T> const &M) -> bool {
    MyMatrix<T> R = reduce_mod(M, qz);
    for (int i = 0; i < R.rows(); i++) {
      for (int j = 0; j < R.cols(); j++) {
        if (R(i, j) != 0) {
          return false;
        }
      }
    }
    return true;
  };
  std::vector<MyMatrix<T>> idem =
      PrimeIdempotentsByRefinement(B, Omega, q, dE.g);
  if (idem.size() != static_cast<size_t>(dE.g)) {
    return {};
  }
  // the conjugation: E* = (B^{-1} E B)^T
  MyMatrix<T> Binv = Inverse(B);
  std::vector<int> conj_of(idem.size(), -1);
  for (size_t i = 0; i < idem.size(); i++) {
    MyMatrix<T> Es = reduce_mod((Binv * idem[i] * B).transpose(), Q);
    for (size_t j = 0; j < idem.size(); j++) {
      if (is_zero_mod_q(MyMatrix<T>(Es - idem[j]))) {
        conj_of[i] = static_cast<int>(j);
      }
    }
    if (conj_of[i] < 0) {
      return {};
    }
  }
  T res(1);
  std::set<size_t> done;
  MyMatrix<T> Pi =
      IdentityMat<T>(r) * UniversalScalarConversion<T, Tint>(q);
  for (size_t i = 0; i < idem.size(); i++) {
    if (done.count(i)) {
      continue;
    }
    size_t j = static_cast<size_t>(conj_of[i]);
    done.insert(i);
    done.insert(j);
    int f_res = static_cast<int>(dE.f);
    PrimeTypeData pt = PrimeTypeOverK0(j == i, false, f_res);
    res *= HermitianLocalFactorUnramified<T>(
        JordanFromIdempotent(B, idem[i], Pi, f_res, 1, 0, pt.type, pt.f_K, q,
                             4 * vdet + 8),
        q);
  }
  return res;
}

/*
  The mass of the genus of the Hermitian lattice over E given by the Gram
  matrix B of its trace form and the actions Omega of a Z-basis of O_E, or
  nothing in the cases not treated (see above).
 */
template <typename T>
inline std::optional<T>
HermitianMassAbelianLattice(MyMatrix<T> const &B,
                            std::vector<MyMatrix<T>> const &Omega,
                            AbelianField const &F) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int deg = static_cast<int>(AbelianFieldDegree(F));
#ifdef SANITY_CHECK_ABELIAN_HERMITIAN_MASS
  if (static_cast<int>(Omega.size()) != deg) {
    std::cerr << "ABHERM: " << Omega.size() << " basis elements for a field "
              << "of degree " << deg << "\n";
    throw TerminalException{1};
  }
#endif
  int r = B.rows();
  int m = r / deg;
  if (m == 1) {
    return RankOneHermitianMassAbelian<T>(F);
  }
  T res = StandardHermitianMassAbelian<T>(F, m);
  std::set<Tint> primes;
  for (Tint const &x : {Tint(GetNumerator_z(DeterminantMat(B))),
                        UniversalScalarConversion<Tint, int64_t>(F.n)}) {
    for (Tint const &p : PrimeDivisors(x)) {
      primes.insert(p);
    }
  }
  DirichletGroup G = ComputeDirichletGroup(F.n);
  std::vector<std::vector<int64_t>> XK = FieldCharacters(G, F.H, true);
  std::vector<std::vector<int64_t>> XE = FieldCharacters(G, F.H, false);
  for (Tint const &q_T : primes) {
    Tint const &q = q_T;
    std::optional<LocalGenerator<T>> lg = FindLocalGenerator(B, Omega, q);
    if (!lg) {
      // a common index divisor
      PrimeDecompositionData dE = PrimeDecompositionCharacters(G, XE, q);
      if (dE.e == 1) {
        std::optional<T> fac =
            UnramifiedFactorsByIdempotents(B, Omega, q, dE);
        if (!fac) {
          return {};
        }
        res *= *fac;
        continue;
      }
      // the primes over q ramified in E / K, each the only one over its
      // prime of K: a generator for each (PrimeLocalGenerators), and the local
      // factor on eps_P X; the primes ramified over Q but not in E / K are
      // not done
      PrimeDecompositionData dK = PrimeDecompositionCharacters(G, XK, q);
      if (dE.e != 2 * dK.e) {
        return {};
      }
      std::optional<std::vector<PrimeLocalGenerator<T>>> pgs =
          PrimeLocalGenerators(B, Omega, q, dE, true);
      if (!pgs) {
        return {};
      }
      for (auto const &pg : *pgs) {
        PrimeIdealLocal<T> ap = MakePrimeIdealLocal(pg.lg, pg.g, pg.e, q);
        ap.type = PrimeIdealType::Ramified;
        ap.f_K = static_cast<int>(dK.f);
        if (q == 2) {
          int vE = DiscriminantValuationCharacters(G, XE, 2);
          int vK = DiscriminantValuationCharacters(G, XK, 2);
          int dexp = (vE - 2 * vK) / (static_cast<int>(dE.g) * ap.f_K);
          res *= AbelianLocalFactorDyadic(B, pg.lg, ap, dexp, &pg.basis);
        } else {
          res *= AbelianLocalFactorRamified(B, pg.lg, ap, &pg.basis);
        }
      }
      continue;
    }
    int eK = (UniversalScalarConversion<Tint, int64_t>(F.n) % q == 0)
                 ? PrimeDecompositionCharacters(G, XK, q).e
                 : 1;
    std::vector<PrimeIdealLocal<T>> aps = PrimeIdealsLocalOverQ(*lg, q, eK);
    std::set<size_t> done;
    for (size_t i = 0; i < aps.size(); i++) {
      if (done.count(i)) {
        continue;
      }
      done.insert(i);
      done.insert(aps[i].conj_index);
      if (aps[i].type == PrimeIdealType::Ramified) {
        if (q == 2) {
          // d = v_p(d(E / K)): the g primes over 2 are all ramified over
          // K, so v_2 |disc E| - 2 v_2 |disc K| = g f_K d
          int vE = DiscriminantValuationCharacters(G, XE, 2);
          int vK = DiscriminantValuationCharacters(G, XK, 2);
          int g_primes = static_cast<int>(aps.size());
          int dexp = (vE - 2 * vK) / (g_primes * aps[i].f_K);
          res *= AbelianLocalFactorDyadic<T>(B, *lg, aps[i], dexp, nullptr);
        } else {
          res *= AbelianLocalFactorRamified<T>(B, *lg, aps[i], nullptr);
        }
      } else {
        res *= HermitianLocalFactorUnramified<T>(
            AbelianJordanAtPrime(B, *lg, aps[i], q), q);
      }
    }
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_MASSABELIANHERMITIAN_H_
// clang-format on
