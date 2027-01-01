// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_PRIMEDECOMPOSITION_H_
#define SRC_GENERA_PRIMEDECOMPOSITION_H_

// clang-format off
#include "PolynomialUtilities.h"
#include "RingDescription.h"
#include "CheckedArithmetic.h"
#include "MatrixUtilities.h"
#include "ScalarFiniteField.h"
#include "ScalarNumberField.h"
#include "ScalarPolynomialModQ.h"
#include "PrimeType.h"
#include "ScalarAbelianField.h"
#include "MAT_MatrixModPrime.h"
#include "factorizations.h"
#include "MAT_MatrixPolynomial.h"
#include "Valuation.h"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <optional>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_PRIME_DECOMPOSITION
#endif

/*
  The local arithmetic of a number field E at a rational prime q, E acting
  on a Z-lattice X through the matrices of a Z-basis of O_E:
  - a generator theta_q of E in O_E with q prime to the index
    [O_E : Z[theta_q]] (LocalGenerator), so that Z_q[theta_q] = O_E (x) Z_q;
  - the primes of E over q by Dedekind, the factors g of the minimal
    polynomial modulo q, with their ramification index, the conjugate
    factor and the type over the real subfield (PrimeIdealsLocalOverQ);
  - at a prime P = (q, g(theta_q)), whatever the other primes over q, the
    valuation v_P, the residues in F_q[x] / g and a uniformizer, through
    the idempotent of P (PrimeIdealLocal, the arithmetic on the powers of
    theta_q of a prime, beside the PrimeIdeal of PrimeIdeal.h on a basis
    of the maximal order);
  - at a common index divisor q (no theta_q), a generator theta_P for each
    prime P over q, regular at P (PrimeLocalGenerators).

  References:
  - J. Neukirch, Algebraic Number Theory, Grundlehren 322, Springer, 1999.
    (Chapter I, Section 8: Proposition 8.2, sum e_i f_i = n; Proposition 8.3,
    the factorization of p prime to the conductor of o[theta])
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Definition 6.1.1: p-maximality; Section 6.1.2, Theorem
    6.1.4: Dedekind's criterion; Chapter 6, Exercise 3: the criterion factor
    by factor; Proposition 6.2.3: the prime ideals (p, g(theta)))
 */

/*
  The minimal polynomial of a matrix S acting on an E-vector space (rows)
  through a generator of E: the first dependence of v, v S, v S^2, ... for
  a nonzero v, which is the minimal polynomial of the element. Also the
  coordinates of a vector w = v M in v, v S, ..., v S^{deg-1} (M in E).
 */
template <typename T> struct KrylovData {
  std::vector<T> minpoly;
  MyMatrix<T> basis;
};

template <typename T>
inline KrylovData<T> KrylovMinimalPolynomial(MyMatrix<T> const &S) {
  int r = S.rows();
  MyVector<T> v = ZeroVector<T>(r);
  v(0) = 1;
  std::vector<MyVector<T>> pw{v};
  for (int k = 1; k <= r; k++) {
    MyVector<T> w = S.transpose() * pw.back();
    std::vector<MyVector<T>> rows = pw;
    rows.push_back(w);
    MyMatrix<T> M = MatrixFromVectorFamily(rows);
    MyMatrix<T> ker = NullspaceMat(M);
    if (ker.rows() > 0) {
      // sum_i ker(0, i) v S^i = 0, normalized at i = k
      std::vector<T> mp(k + 1);
      for (int i = 0; i <= k; i++) {
        mp[i] = ker(0, i) / ker(0, k);
      }
      MyMatrix<T> basis(k, r);
      for (int i = 0; i < k; i++) {
        for (int j = 0; j < r; j++) {
          basis(i, j) = pw[i](j);
        }
      }
      return {std::move(mp), std::move(basis)};
    }
    pw.push_back(w);
  }
#ifdef SANITY_CHECK_PRIME_DECOMPOSITION
  std::cerr << "PRIMEDEC: no minimal polynomial\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

/*
  The complex conjugate of theta (acting by S on X, of Krylov data kd) as
  a polynomial in theta: the adjoint S* = (B^{-1} S B)^T for the trace
  form B, on the rows, and v S* in the Krylov basis of v.
 */
template <typename T>
inline ElemE<T> ConjugateOfGenerator(MyMatrix<T> const &B,
                                           MyMatrix<T> const &S,
                                           KrylovData<T> const &kd) {
  MyMatrix<T> Sstar = (Inverse(B) * S * B).transpose();
  MyVector<T> v = GetMatrixRow(kd.basis, 0);
  MyVector<T> w = Sstar.transpose() * v;
  // w = sum_i a_i v S^i
  std::optional<MyVector<T>> sol = SolutionMat(kd.basis, w);
#ifdef SANITY_CHECK_PRIME_DECOMPOSITION
  if (!sol) {
    std::cerr << "PRIMEDEC: the conjugate of theta is not in Q(theta)\n";
    throw TerminalException{1};
  }
#endif
  int deg = kd.basis.rows();
  ElemE<T> conj(deg);
  for (int i = 0; i < deg; i++) {
    conj[i] = (*sol)(i);
  }
  return conj;
}

/*
  The vectors of deg coefficients in [-bound, bound], by increasing sum of
  the absolute values (and, for a given sum, in a fixed order): the small
  elements sum_i c_i e_i of O_E tried as generators.
 */
inline std::vector<std::vector<int>> SmallCoefficientVectors(int deg,
                                                             int bound) {
  int width = 2 * bound + 1;
  std::vector<std::vector<int>> cands;
  int n_tot = CheckedPow<int>(width, deg);
  for (int u = 0; u < n_tot; u++) {
    std::vector<int> c(deg);
    int t = u;
    for (int i = 0; i < deg; i++) {
      c[i] = t % width - bound;
      t /= width;
    }
    cands.push_back(c);
  }
  auto size_of = [](std::vector<int> const &c) -> int {
    int n = 0;
    for (int x : c) {
      n += std::abs(x);
    }
    return n;
  };
  std::stable_sort(cands.begin(), cands.end(),
                   [&](std::vector<int> const &a, std::vector<int> const &b) {
                     return size_of(a) < size_of(b);
                   });
  return cands;
}

/*
  The matrix S = sum_i c_i Omega_i of the element of coefficients c, its
  Krylov data and its minimal polynomial f, when it generates E (deg f =
  [E : Q]) with f integral; nothing otherwise.
 */
template <typename T> struct SmallGeneratorCandidate {
  MyMatrix<T> S;
  KrylovData<T> kd;
  PolyZ<typename underlying_z_ring<T>::ring_type> f;
};

template <typename T>
std::optional<SmallGeneratorCandidate<T>>
SmallGeneratorOfCoefficients(std::vector<MyMatrix<T>> const &Omega,
                             std::vector<int> const &c) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int deg = UniversalScalarConversion<int, size_t>(Omega.size());
  int r = Omega[0].rows();
  MyMatrix<T> S = ZeroMatrix<T>(r, r);
  for (int i = 0; i < deg; i++) {
    if (c[i] != 0) {
      S += Omega[i] * UniversalScalarConversion<T, int>(c[i]);
    }
  }
  KrylovData<T> kd = KrylovMinimalPolynomial(S);
  if (UniversalScalarConversion<int, size_t>(kd.minpoly.size()) != deg + 1) {
    return {};
  }
  PolyZ<Tint> f;
  for (auto const &x : kd.minpoly) {
    if (GetDenominator_z(x) != 1) {
      return {};
    }
    f.push_back(GetNumerator_z(x));
  }
  return SmallGeneratorCandidate<T>{std::move(S), std::move(kd), std::move(f)};
}

// The bounds of the coefficients of the small elements tried as generators:
// most elements generate, so the smallest ones nearly always suffice, and
// the larger bound at a common index divisor is for the primes there to be
// all separated by some candidate.
inline constexpr int LOCAL_GENERATOR_COEFF_BOUND = 2;
inline constexpr int PRIME_LOCAL_GENERATOR_COEFF_BOUND = 3;

/*
  A generator theta of E in O_E with q prime to the index, its matrix S on
  X, its minimal polynomial f and the conjugate of theta as a polynomial in
  theta; for one found by FindLocalGenerator, theta = sum_i c_i e_i on the
  basis e of O_E of the matrices Omega_i (empty otherwise). Nothing when no
  small combination works.
 */
template <typename T> struct LocalGenerator {
  MyMatrix<T> S;
  PolyZ<typename underlying_z_ring<T>::ring_type> f;
  ElemE<T> conj;
  std::vector<int> c = {};
};

// The matrices of theta^t on X (of rank r), 0 <= t < deg, lg.S being that
// of theta.
template <typename T>
inline std::vector<MyMatrix<T>>
LocalGeneratorPowers(LocalGenerator<T> const &lg, int r, int deg) {
  std::vector<MyMatrix<T>> Spow{IdentityMat<T>(r)};
  for (int t = 1; t < deg; t++) {
    Spow.push_back(Spow.back() * lg.S);
  }
  return Spow;
}

template <typename T>
inline std::optional<LocalGenerator<T>>
FindLocalGenerator(MyMatrix<T> const &B,
                   std::vector<MyMatrix<T>> const &Omega,
                   typename underlying_z_ring<T>::ring_type const &q) {
  int deg = UniversalScalarConversion<int, size_t>(Omega.size());
  int m = B.rows() / deg;
  // disc O_E = det(Tr(omega_i omega_j)), Tr_{E/Q} = Tr on X / m
  int vdisc = RationalValuation(DeterminantMat(TraceGramMatrix(Omega, UniversalScalarConversion<T, int>(m))), q);
  for (auto const &c :
       SmallCoefficientVectors(deg, LOCAL_GENERATOR_COEFF_BOUND)) {
    std::optional<SmallGeneratorCandidate<T>> opt =
        SmallGeneratorOfCoefficients(Omega, c);
    if (!opt) {
      continue;
    }
    // disc f = det(Tr(theta^{i+j}))
    if (RationalValuation(DeterminantMat(PowerTraceMatrix(opt->f)), q) !=
        vdisc) {
      continue;
    }
    return LocalGenerator<T>{opt->S, opt->f,
                             ConjugateOfGenerator(B, opt->S, opt->kd), c};
  }
  return {};
}

// The matrix of g(S) for g modulo q, its residues read as integers.
template <typename T>
inline MyMatrix<T> PolyOfMatrixQ(PolyQ const &g, MyMatrix<T> const &S) {
  return EvaluatePolynomialMatrix(g.c, S);
}

/*
  The idempotent on X of the prime (q, g(theta)) of ramification index e,
  lifted modulo q^N: the CRT idempotent of g^e in F_q[x] / f, refined by e
  <- 3 e^2 - 2 e^3 modulo (f, q^N), evaluated at theta.
 */
template <typename Tint>
inline PolyZ<Tint> AbelianPrimeIdempotentPoly(PolyZ<Tint> const &f,
                                        PolyQ const &g, int e, Tint const &q,
                                        int N) {
  Tint Q = MyPow<Tint>(q, N);
  PolyRingQ R = MakePolyRingQ(UniversalScalarConversion<T_small_prime, Tint>(q));
  PolyQ fq = PolyReduceSigned(f, R);
  PolyQ P = EPow(g, UniversalScalarConversion<uint64_t, int>(e), R);
  PolyQ Qp = PolyDivRem(fq, P, R).quo;
  PolyQ e0 = EMul(Qp, PolyInverseMod(Qp, P, R), R);
  PolyZ<Tint> ez = PolyZOfPolyQ<Tint>(e0);
  ez = PolyZReduce(ez, f, Q);
  // the precision of the idempotent doubles at each step (from q to q^2,
  // ...), so 64 steps reach any int N; the loop ends at the fixed point
  for (int it = 0; it < 64; it++) {
    PolyZ<Tint> e2 = PolyZReduce(PolyZMul(ez, ez), f, Q);
    PolyZ<Tint> e3 = PolyZReduce(PolyZMul(e2, ez), f, Q);
    PolyZ<Tint> en(e2.size());
    for (size_t k = 0; k < e2.size(); k++) {
      en[k] = 3 * e2[k] - 2 * e3[k];
    }
    en = PolyZReduce(en, f, Q);
    if (en == ez) {
      break;
    }
    ez = en;
  }
  return ez;
}

template <typename T>
inline MyMatrix<T> AbelianPrimeIdempotent(LocalGenerator<T> const &lg,
                                                  PolyQ const &g, int e,
                                                  typename underlying_z_ring<T>::ring_type const &q,
                                                  int N) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int r = lg.S.rows();
  PolyZ<Tint> ez = AbelianPrimeIdempotentPoly<Tint>(lg.f, g, e, q, N);
  MyMatrix<T> E = ZeroMatrix<T>(r, r);
  MyMatrix<T> pw = IdentityMat<T>(r);
  for (size_t k = 0; k < ez.size(); k++) {
    E += pw * UniversalScalarConversion<T, Tint>(ez[k]);
    pw *= lg.S;
  }
  return E;
}

/*
  The arithmetic at a prime p = (q, g(theta)) of K, theta = theta_q with q
  prime to the index: the elements of K are kept exactly on the powers of
  theta, v_p(x) is v_q of the norm of eps x + 1 - eps over f (eps the
  idempotent of p in Z_q[theta], known modulo q^N for an N raised until
  the norm is nonzero modulo q^N), and the residue of x in F_q[x] / g is
  read on eps x. This holds whatever the other primes over q are. The
  same holds for a prime P of a CM field E, and LocalOKGram then gives the
  Hermitian form over E (h linear in its first argument).
 */
template <typename T> struct PrimeIdealLocal {
  using Tint = typename underlying_z_ring<T>::ring_type;
  NumberField<T> K;
  // the prime ell below, and the modulus of the residue arithmetic
  Tint ell;
  T_small_prime ell_u;
  PolyQ g;
  int e;
  int f_res;
  // the residue field F_ell[x] / g
  FiniteField F;
  // the order of the residue field, an abstract size
  Tint qf;
  ElemE<T> pi;
  ElemE<T> pi_inv;
  // the index of the conjugate prime among the primes over ell, the type
  // over K_0 and the residue degree of the prime of K_0 below
  size_t conj_index = 0;
  PrimeIdealType type = PrimeIdealType::Trivial;
  int f_K = 0;
  std::unordered_map<int, PolyZ<Tint>> eps;
};

// The prime (ell, g(theta)) of ramification index e, ell given in any
// integer type.
template <typename T, typename Tq>
inline PrimeIdealLocal<T>
MakePrimeIdealLocal(LocalGenerator<T> const &lg, PolyQ const &g, int e,
                    Tq const &ell_in) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  PrimeIdealLocal<T> P;
  int deg = UniversalScalarConversion<int, size_t>(lg.f.size()) - 1;
  P.K = NumberFieldOfPolynomial<T>(lg.f, lg.conj);
  P.ell = UniversalScalarConversion<Tint, Tq>(ell_in);
  P.ell_u = UniversalScalarConversion<T_small_prime, Tint>(P.ell);
  P.g = g;
  P.e = e;
  P.f_res = g.degree();
  P.F = MakeFiniteField(P.ell_u, g);
  P.qf = MyPow<Tint>(P.ell, P.f_res);
  if (e == 1) {
    P.pi = ElemE<T>(deg, T(0));
    P.pi[0] = UniversalScalarConversion<T, Tint>(P.ell);
  } else {
    P.pi = EPolyOfTheta(g, P.K);
  }
  P.pi_inv = EInv(P.pi, P.K);
  return P;
}

template <typename T>
inline PolyZ<typename underlying_z_ring<T>::ring_type> const &LocalEps(PrimeIdealLocal<T> &P, int N) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  auto it = P.eps.find(N);
  if (it == P.eps.end()) {
    it = P.eps.emplace(N, AbelianPrimeIdempotentPoly<Tint>(P.K.Phi, P.g, P.e, P.ell, N))
             .first;
  }
  return it->second;
}

// x = num / den with num in Z[theta] and den > 0
template <typename Tint> struct ClearedElement {
  PolyZ<Tint> num;
  Tint den;
};

template <typename T>
inline ClearedElement<typename underlying_z_ring<T>::ring_type>
ClearDenominators(ElemE<T> const &x) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  Tint d(1);
  for (auto const &c : x) {
    d = LCMpair(d, GetDenominator_z(c));
  }
  PolyZ<Tint> y;
  T d_T = UniversalScalarConversion<T, Tint>(d);
  for (auto const &c : x) {
    T t = c * d_T;
    y.push_back(GetNumerator_z(t));
  }
  return {std::move(y), std::move(d)};
}

template <typename T>
inline Valuation LocalVal(ElemE<T> const &x, PrimeIdealLocal<T> &P) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  if (EIsZero(x, P.K)) {
    return Valuation::infinite();
  }
  auto [y, d] = ClearDenominators(x);
  int k = IntegerValuation(d, P.ell);
  int N = P.f_res * (P.e * k + 4) + 4;
  while (true) {
    Tint Q = MyPow<Tint>(P.ell, N);
    PolyZ<Tint> const &eps = LocalEps(P, N);
    PolyZ<Tint> w = PolyZReduce(PolyZMul(eps, y), P.K.Phi, Q);
    for (size_t i = 0; i < eps.size(); i++) {
      w[i] -= eps[i];
    }
    w[0] += 1;
    w = PolyZReduce(w, P.K.Phi, Q);
    ElemE<T> we(w.size());
    for (size_t i = 0; i < w.size(); i++) {
      we[i] = UniversalScalarConversion<T, Tint>(w[i]);
    }
    T det = DeterminantMat(EMulMatrix(we, P.K));
    Tint dn = GetNumerator_z(det);
    if (ResInt(dn, Q) != 0) {
      int v = IntegerValuation(dn, P.ell);
      return v / P.f_res - P.e * k;
    }
    N *= 2;
  }
}

// The residue in F_q[x] / g of x with v_p(x) >= 0.
template <typename T>
inline FqElt LocalResidue(ElemE<T> const &x, PrimeIdealLocal<T> &P) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  auto [y, d] = ClearDenominators(x);
  int k = IntegerValuation(d, P.ell);
  Tint qk = MyPow<Tint>(P.ell, k);
  Tint Q = qk * P.ell;
  PolyZ<Tint> z = PolyZReduce(PolyZMul(LocalEps(P, k + 1), y), P.K.Phi, Q);
  T_small_prime q_u = P.ell_u;
  PrimeField const F_q_u{q_u};
  T_residue inv = EInv(ResModOf(QuoInt(d, qk), q_u), F_q_u);
  std::vector<T_residue> res;
  for (auto const &c : z) {
#ifdef SANITY_CHECK_PRIME_DECOMPOSITION
    if (ResInt(c, qk) != 0) {
      std::cerr << "PRIMEDEC: the residue of a non integral element\n";
      throw TerminalException{1};
    }
#endif
    res.push_back(EMul(ResModOf(QuoInt(c, qk), q_u), inv, F_q_u));
  }
  return FqFromPoly(PolyFromCoeffs(std::move(res), MakePolyRingQ(q_u)), P.F);
}

// x pi^{-k}
template <typename T>
inline ElemE<T> LocalShift(ElemE<T> x, int k, PrimeIdealLocal<T> const &P) {
  if (k > 0) {
    ElemE<T> pinv = (P.pi_inv.size() == 0) ? EInv(P.pi, P.K) : P.pi_inv;
    for (int i = 0; i < k; i++) {
      x = EMul(x, pinv, P.K);
    }
  }
  for (int i = 0; i < -k; i++) {
    x = EMul(x, P.pi, P.K);
  }
  return x;
}

/*
  The primes of E over q, through the factors g of the minimal polynomial
  of theta_q modulo q: each with its ramification index over q, the index
  of the conjugate prime (the factor dividing g(conj(x))) and its type over
  K_0, eK being the ramification index of q in K_0.
 */
template <typename T>
inline std::vector<PrimeIdealLocal<T>>
PrimeIdealsLocalOverQ(LocalGenerator<T> const &lg,
                      typename underlying_z_ring<T>::ring_type const &q,
                      int eK) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  T_small_prime q_u = UniversalScalarConversion<T_small_prime, Tint>(q);
  PolyRingQ R = MakePolyRingQ(q_u);
  std::vector<PolyQFactor> fac =
      FactorModQWithMultiplicity(PolyReduceSigned(lg.f, R), R);
  // the conjugate of the prime of g: the factor dividing g(conj(x)), with
  // c the conjugate of theta (q-integral) modulo q
  std::vector<T_residue> cc;
  for (auto const &x : lg.conj) {
    cc.push_back(ResModOfRational<T, Tint>(x, q_u));
  }
  PolyQ c = PolyFromCoeffs(std::move(cc), R);
  PolyQ fq = PolyReduceSigned(lg.f, R);
  auto compose_conj = [&](PolyQ const &g) -> PolyQ {
    // g(c(x)) modulo f and q, by Horner
    PolyQ res = EZero(R);
    for (size_t i = g.size(); i-- > 0;) {
      res = EAdd(PolyRem(EMul(res, c, R), fq, R), PolyConstant(g[i], R), R);
    }
    return res;
  };
  std::vector<PrimeIdealLocal<T>> res;
  for (size_t i = 0; i < fac.size(); i++) {
    PolyQ gc = compose_conj(fac[i].factor);
    size_t j = i;
    for (size_t u = 0; u < fac.size(); u++) {
      if (EIsZero(PolyRem(gc, fac[u].factor, R), R)) {
        j = u;
        break;
      }
    }
    PrimeIdealLocal<T> P =
        MakePrimeIdealLocal(lg, fac[i].factor, fac[i].mult, q);
    P.conj_index = j;
    PrimeTypeData pt = PrimeTypeOverK0(j == i, P.e == 2 * eK, P.f_res);
    P.type = pt.type;
    P.f_K = pt.f_K;
    res.push_back(std::move(P));
  }
  return res;
}

/*
  Dedekind's criterion: with f = prod g_i^{e_i} modulo q (f monic, the g_i
  monic) and F = (f - prod G_i^{e_i}) / q for lifts G_i of the g_i,
  Z_q[theta] is maximal at the prime (q, g(theta)) iff e = 1 or g does not
  divide F modulo q. Z_q[theta] is q-maximal (maximal at every prime over
  q) iff this holds for every g_i.

  References:
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Definition 6.1.1: p-maximality; Section 6.1.2, Theorem
    6.1.4: Dedekind's criterion, Z[theta] is p-maximal iff (g, h, F) = 1
    modulo p, and (3) its index; Chapter 6, Exercise 3: the criterion
    factor by factor, as here)
 */
template <typename Tint>
inline bool DedekindMaximalAt(PolyZ<Tint> const &f,
                              std::vector<PolyQFactor> const &fac,
                              PolyQ const &g, int e, Tint const &q) {
  if (e == 1) {
    return true;
  }
  PolyZ<Tint> prod{Tint(1)};
  for (auto const &[gi, ei] : fac) {
    PolyZ<Tint> gz = PolyZOfPolyQ<Tint>(gi);
    for (int k = 0; k < ei; k++) {
      prod = PolyZMul(prod, gz);
    }
  }
  PolyRingQ R = MakePolyRingQ(UniversalScalarConversion<T_small_prime, Tint>(q));
  std::vector<T_residue> Fc;
  for (size_t k = 0; k < f.size(); k++) {
    Tint c = f[k];
    if (k < prod.size()) {
      c -= prod[k];
    }
    // exact: f = prod modulo q
    Tint d = QuoInt(c, q);
    Fc.push_back(EFromInteger(d, R.base));
  }
  PolyQ Fq = PolyFromCoeffs(std::move(Fc), R);
  if (EIsZero(Fq, R)) {
    return false;
  }
  return !EIsZero(PolyRem(Fq, g, R), R);
}

/*
  The factor F of f over Z_ell of the prime (ell, g) of ramification index
  e, modulo ell^N: f = F H over Z_ell with F = g^e and H prime to g modulo
  ell, F monic of degree e deg g. Hensel's lifting, one ell-adic digit at a
  time: from s G_0 + t H_0 = 1 modulo ell and f = G H modulo ell^k, D =
  (f - G H) / ell^k modulo ell is written t D = Q G_0 + r, D = (s D + Q
  H_0) G_0 + r H_0, and G + ell^k r, H + ell^k (s D + Q H_0) agree with f
  modulo ell^{k+1}. Z_ell[x] / (F) is the completion of Z_ell[theta] at the
  prime, O_P itself when Z_ell[theta] is maximal at P (DedekindMaximalAt).
 */
template <typename Tint>
inline PolyZ<Tint> HenselPrimeFactor(PolyZ<Tint> const &f,
                                     std::vector<PolyQFactor> const &fac,
                                     size_t i, Tint const &ell, int N) {
  PolyRingQ R = MakePolyRingQ(UniversalScalarConversion<T_small_prime, Tint>(ell));
  auto pow_factor = [&](PolyQFactor const &fa) -> PolyQ {
    return EPow(fa.factor, UniversalScalarConversion<uint64_t, int>(fa.mult), R);
  };
  PolyQ G0 = pow_factor(fac[i]);
  PolyQ H0 = EOne(R);
  for (size_t j = 0; j < fac.size(); j++) {
    if (j != i) {
      H0 = EMul(H0, pow_factor(fac[j]), R);
    }
  }
  PolyQ t = PolyInverseMod(H0, G0, R);
  PolyQ s = PolyDivRem(ESub(EOne(R), EMul(t, H0, R), R), G0, R).quo;
  PolyZ<Tint> G = PolyZOfPolyQ<Tint>(G0);
  PolyZ<Tint> H = PolyZOfPolyQ<Tint>(H0);
  auto add_scaled = [](PolyZ<Tint> &A, PolyQ const &B, Tint const &pk) -> void {
    if (A.size() < B.size()) {
      A.resize(B.size(), Tint(0));
    }
    for (size_t a = 0; a < B.size(); a++) {
      A[a] += pk * UniversalScalarConversion<Tint, int64_t>(ResToSigned(B[a]));
    }
  };
  Tint pk = ell;
  for (int k = 1; k < N; k++) {
    PolyZ<Tint> GH = PolyZMul(G, H);
    std::vector<T_residue> Dc;
    for (size_t a = 0; a < f.size(); a++) {
      Tint c = f[a];
      if (a < GH.size()) {
        c -= GH[a];
      }
      // exact: f = G H modulo ell^k
      Dc.push_back(EFromInteger(QuoInt(c, pk), R.base));
    }
#ifdef SANITY_CHECK_PRIME_DECOMPOSITION
    for (size_t a = f.size(); a < GH.size(); a++) {
      if (ResInt(GH[a], pk) != 0) {
        std::cerr << "PRIMEDEC: the Hensel product has a degree above f\n";
        throw TerminalException{1};
      }
    }
#endif
    PolyQ D = PolyFromCoeffs(std::move(Dc), R);
    PolyDivision<T_residue> qr = PolyDivRem(EMul(t, D, R), G0, R);
    add_scaled(G, qr.rem, pk);
    add_scaled(H, EAdd(EMul(s, D, R), EMul(qr.quo, H0, R), R), pk);
    pk *= ell;
    PolyZReduceCoefficients(G, pk);
    PolyZReduceCoefficients(H, pk);
  }
#ifdef SANITY_CHECK_PRIME_DECOMPOSITION
  {
    PolyZ<Tint> GH = PolyZMul(G, H);
    for (size_t a = 0; a < std::max(f.size(), GH.size()); a++) {
      Tint c = (a < f.size()) ? f[a] : Tint(0);
      if (a < GH.size()) {
        c -= GH[a];
      }
      if (ResInt(c, pk) != 0) {
        std::cerr << "PRIMEDEC: the Hensel factorization is not that of f\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  G.resize(G0.size(), Tint(0));
  return G;
}

/*
  Whether the monic f of Z[x], of degree d >= 1, is irreducible over Q
  (Zassenhaus' algorithm, H. Cohen, A Course in Computational Algebraic
  Number Theory, GTM 138, Springer, 1993, Section 3.5):
  - f is squarefree when its resultant with f' is non-zero (the
    determinant of the Sylvester matrix);
  - f is factored modulo the first n_prime primes p not dividing that
    resultant (f squarefree modulo p): a factor of f over Q of degree k
    gives a subset of the factors modulo p of degrees summing to k, so f
    is irreducible when it is modulo some p, or when no k in [1, d - 1]
    is such a sum at every p;
  - otherwise the factors modulo the prime with the fewest of them are
    lifted modulo p^N (HenselPrimeFactor), p^N > 2 B with B = 2^d |f|_1
    beyond the coefficients of the monic factors of f (Mignotte's bound
    |g_j| <= C(m, j) |f|_2, M. Mignotte, An inequality about factors of
    polynomials, Math. Comp. 28 (1974), 1153-1157), and every product of
    at most half of them, of an allowed degree, its coefficients lifted to
    (-p^N / 2, p^N / 2], is tried as a divisor of f over Z: a factor g of f
    over Q, monic in Z[x] (Gauss), is such a product, and so is f / g, one
    of them taking at most half of the factors.
  The products are 2^{r - 1} at most for r factors: more than
  IRREDUCIBLE_OVER_Q_MAX_FACTORS at every prime tried is a case not done.
 */
inline constexpr size_t IRREDUCIBLE_OVER_Q_MAX_FACTORS = 20;

template <typename T, typename Tint>
bool IsIrreducibleOverQ(PolyZ<Tint> const &f, int n_prime = 10) {
  int d = UniversalScalarConversion<int, size_t>(f.size()) - 1;
#ifdef SANITY_CHECK_PRIME_DECOMPOSITION
  if (d < 1 || f[d] != 1) {
    std::cerr << "PRIMEDEC: IsIrreducibleOverQ needs a monic polynomial of "
              << "degree at least 1\n";
    throw TerminalException{1};
  }
#endif
  if (d == 1) {
    return true;
  }
  // the resultant of f and f', d - 1 shifts of f and d of f'
  int ns = 2 * d - 1;
  std::vector<T> f_T = UniversalStdVectorScalarConversion<T, Tint>(f);
  MyMatrix<T> Syl = ZeroMatrix<T>(ns, ns);
  for (int i = 0; i < d - 1; i++) {
    for (int j = 0; j <= d; j++) {
      Syl(i, i + j) = f_T[j];
    }
  }
  for (int i = 0; i < d; i++) {
    for (int j = 0; j < d; j++) {
      Syl(d - 1 + i, i + j) = UniversalScalarConversion<T, int>(j + 1) * f_T[j + 1];
    }
  }
  Tint res = UniversalScalarConversion<Tint, T>(DeterminantMat(Syl));
  if (res == 0) {
    return false;
  }
  // the degrees allowed for a factor over Q, and the best prime
  std::vector<bool> allowed(d + 1, true);
  Tint p_best(0);
  std::vector<PolyQFactor> fac_best;
  int n_good = 0;
  for (Tint p(2); n_good < n_prime; p += 1) {
    if (!IsPrime(p) || ResInt(res, p) == 0) {
      continue;
    }
    n_good++;
    T_small_prime p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
    std::vector<PolyQFactor> fac =
        FactorModQWithMultiplicity(PolyReduceSigned(f, MakePolyRingQ(p_s)), MakePolyRingQ(p_s));
    if (fac.size() == 1) {
      return true;
    }
    std::vector<bool> sums(d + 1, false);
    sums[0] = true;
    for (auto const &[g, e] : fac) {
      int k = g.degree();
      for (int s = d; s >= k; s--) {
        if (sums[s - k]) {
          sums[s] = true;
        }
      }
    }
    for (int s = 0; s <= d; s++) {
      allowed[s] = allowed[s] && sums[s];
    }
    if (fac_best.empty() || fac.size() < fac_best.size()) {
      p_best = p;
      fac_best = fac;
    }
  }
  bool any_allowed = false;
  for (int s = 1; s < d; s++) {
    if (allowed[s]) {
      any_allowed = true;
    }
  }
  if (!any_allowed) {
    return true;
  }
  size_t r = fac_best.size();
  if (r > IRREDUCIBLE_OVER_Q_MAX_FACTORS) {
    std::cerr << "PRIMEDEC: IsIrreducibleOverQ, " << r << " factors modulo "
              << p_best << " at best, more than "
              << IRREDUCIBLE_OVER_Q_MAX_FACTORS << " is not done\n";
    throw TerminalException{1};
  }
  Tint norm1(0);
  for (auto const &c : f) {
    norm1 += T_abs(c);
  }
  Tint bound = Tint(2) * MyPow<Tint>(Tint(2), d) * norm1;
  Tint pN = p_best;
  int N = 1;
  while (pN <= bound) {
    pN *= p_best;
    N++;
  }
  std::vector<PolyZ<Tint>> lifts;
  for (size_t i = 0; i < r; i++) {
    lifts.push_back(HenselPrimeFactor(f, fac_best, i, p_best, N));
  }
  Tint half = QuoInt(pN, Tint(2));
  // whether the monic g of Z[x] divides f
  auto divides = [&](PolyZ<Tint> const &g) -> bool {
    int m = UniversalScalarConversion<int, size_t>(g.size()) - 1;
    if (f[0] != 0 && (g[0] == 0 || ResInt(f[0], g[0]) != 0)) {
      return false;
    }
    PolyZ<Tint> rem = f;
    for (int k = d; k >= m; k--) {
      Tint c = rem[k];
      if (c != 0) {
        for (int j = 0; j <= m; j++) {
          rem[k - m + j] -= c * g[j];
        }
      }
    }
    for (int j = 0; j < m; j++) {
      if (rem[j] != 0) {
        return false;
      }
    }
    return true;
  };
  for (size_t s = 1; 2 * s <= r; s++) {
    std::vector<size_t> idx(s);
    for (size_t i = 0; i < s; i++) {
      idx[i] = i;
    }
    while (true) {
      int deg = 0;
      for (size_t i : idx) {
        deg += fac_best[i].factor.degree();
      }
      if (allowed[deg]) {
        PolyZ<Tint> g{Tint(1)};
        for (size_t i : idx) {
          g = PolyZMul(g, lifts[i]);
          PolyZReduceCoefficients(g, pN);
        }
        for (auto &x : g) {
          if (x > half) {
            x -= pN;
          }
        }
        if (divides(g)) {
          return false;
        }
      }
      // the next subset of size s
      size_t i = s;
      while (i > 0 && idx[i - 1] == r - s + i - 1) {
        i--;
      }
      if (i == 0) {
        break;
      }
      idx[i - 1]++;
      for (size_t j = i; j < s; j++) {
        idx[j] = idx[j - 1] + 1;
      }
    }
  }
  return true;
}

/*
  A common index divisor q: no generator of O_K has q prime to its index,
  but at a single prime P over q it suffices that the factor of f_theta
  modulo q belonging to P be g^e with Z_q[theta] maximal at P (Dedekind's
  criterion, automatic for e = 1), g coprime to the other factors: then the
  idempotent of P lies in Z_q[theta] and O_{K_P} = Z_q[theta] eps_P. So for
  each prime P a generator theta_P is searched among the small elements of
  O_K, P being recognized by its idempotent modulo q; the local arithmetic
  of P is that of PrimeIdealLocal for (theta_P, g, e), and the Gram matrix over
  K is taken on m vectors v_i with O_{K_P}-span eps_P X, that is with the
  theta^t eps_P v_i, t < e f, of F_q-rank m e f modulo q. Nothing when the
  g primes are not all found. For a totally real field the conjugate of
  theta is theta; for a CM field (cm) it is computed (ConjugateOfGenerator).
 */
template <typename T> struct PrimeLocalGenerator {
  LocalGenerator<T> lg;
  PolyQ g;
  int e;
  std::vector<MyVector<T>> basis;
};

template <typename T>
inline std::optional<std::vector<PrimeLocalGenerator<T>>>
PrimeLocalGenerators(MyMatrix<T> const &B, std::vector<MyMatrix<T>> const &Omega,
                     typename underlying_z_ring<T>::ring_type const &q,
                     PrimeDecompositionData const &dK, bool cm) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int e_ram = dK.e;
  int deg = UniversalScalarConversion<int, size_t>(Omega.size());
  int r = B.rows();
  int m = r / deg;
  int f_res = dK.f;
  T_small_prime q_u = UniversalScalarConversion<T_small_prime, Tint>(q);
  auto red = [&](T const &x) -> T_residue {
    return ResModOfRational<T, Tint>(x, q_u);
  };
  // the small elements of O_K, by increasing size
  std::set<std::vector<T_residue>> found;
  std::vector<PrimeLocalGenerator<T>> res;
  for (auto const &c :
       SmallCoefficientVectors(deg, PRIME_LOCAL_GENERATOR_COEFF_BOUND)) {
    if (found.size() == UniversalScalarConversion<size_t, int>(dK.g)) {
      break;
    }
    std::optional<SmallGeneratorCandidate<T>> opt =
        SmallGeneratorOfCoefficients(Omega, c);
    if (!opt) {
      continue;
    }
    MyMatrix<T> const &S = opt->S;
    PolyZ<Tint> const &f = opt->f;
    // the conjugate of theta: theta itself for a totally real field
    ElemE<T> conj(deg, T(0));
    if (cm) {
      conj = ConjugateOfGenerator(B, S, opt->kd);
    } else if (deg > 1) {
      conj[1] = T(1);
    }
    LocalGenerator<T> lg{S, f, conj};
    PolyRingQ R = MakePolyRingQ(q_u);
    std::vector<PolyQFactor> fac =
        FactorModQWithMultiplicity(PolyReduceSigned(f, R), R);
    for (auto const &[g, mult] : fac) {
      if (mult != e_ram || UniversalScalarConversion<int, size_t>(g.size()) - 1 != f_res ||
          !DedekindMaximalAt<Tint>(f, fac, g, mult, q)) {
        continue;
      }
      MyMatrix<T> E = AbelianPrimeIdempotent(lg, g, e_ram, q, 1);
      std::vector<T_residue> key;
      for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++) {
          key.push_back(red(E(i, j)));
        }
      }
      if (found.count(key) == 1) {
        continue;
      }
      found.insert(key);
      // m vectors with O_{K_P}-span eps_P X
      int ef = e_ram * f_res;
      std::vector<MyMatrix<T>> Spow = LocalGeneratorPowers(lg, r, ef);
      std::vector<MyVector<T>> chosen;
      ModMatrix acc(0, r);
      auto try_add = [&](MyVector<T> const &v) -> void {
        ModMatrix test(acc.rows() + ef, r);
        test.topRows(acc.rows()) = acc;
        for (int t = 0; t < ef; t++) {
          MyVector<T> w = E.transpose() * (Spow[t].transpose() * v);
          for (int j = 0; j < r; j++) {
            test(acc.rows() + t, j) = red(w(j));
          }
        }
        if (RankModPrime(test, q_u) == UniversalScalarConversion<size_t, Eigen::Index>(test.rows())) {
          chosen.push_back(v);
          acc = test;
        }
      };
      for (int k = 0; k < r && UniversalScalarConversion<int, size_t>(chosen.size()) < m; k++) {
        MyVector<T> v = ZeroVector<T>(r);
        v(k) = 1;
        try_add(v);
      }
#ifdef SANITY_CHECK_PRIME_DECOMPOSITION
      if (UniversalScalarConversion<int, size_t>(chosen.size()) != m) {
        std::cerr << "PRIMEDEC: no local basis at a prime over the common "
                     "index divisor "
                  << q << "\n";
        throw TerminalException{1};
      }
#endif
      res.push_back({lg, g, e_ram, chosen});
    }
  }
  if (found.size() != UniversalScalarConversion<size_t, int>(dK.g)) {
    return {};
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_PRIMEDECOMPOSITION_H_
// clang-format on
