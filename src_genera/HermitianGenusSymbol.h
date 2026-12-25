// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENUSSYMBOL_H_
#define SRC_GENERA_HERMITIANGENUSSYMBOL_H_

// clang-format off
#include "CheckedArithmetic.h"
#include "OrderLatticeNeighbor.h"
#include "NumberTheory.h"
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "CyclotomicArithmetic.h"
#include "ScalarAbelianField.h"
#include "ScalarPolynomialModQ.h"
#include "LocalSymbol.h"
#include "GenusSymbol.h"
#include "LocalGramOverOK.h"
#include "LocalJordan.h"
#include "QuadraticDyadicSymbol.h"
#include <any>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_HERMITIAN_GENUS_SYMBOL
#endif

/*
  The genus symbols of Hermitian lattices over the order O_E of a CM field
  E (NumberFieldOrder.h), relative to its real subfield K_0, as genus(L) of Hecke.jl
  (QuadForm/Herm/Genus.jl, after Kirschmer).

  The local symbol at a prime p of K_0 (LocalSymbol.h)
  is the list of the Jordan blocks (s, r, d) of L_p: s the valuation of the
  scale at the prime P of E above p, r the rank, d = 1 or -1 as the
  determinant of the block is a local norm from E_P or not. The global
  symbol lists the local symbols at the primes of K_0 where L is not
  unimodular, the primes ramified in E / K_0 and the dyadic primes (the
  bad primes of Hecke.jl, with discriminant and dyadic), the signatures
  being 0 for the positive definite lattices treated here.

  The Jordan blocks come from LocalJordanSplit (LocalJordan.h) on the
  Hermitian Gram matrix of a local basis at ell: m vectors of L whose
  O_E-span has an index prime to ell in L. The norm test of a in K_0 at p,
  at a prime that is not dyadic and ramified:
  - p split in E: every element is a norm;
  - p inert: the norms are the elements of even valuation;
  - p ramified: a = N(Pi)^k u, Pi a uniformizer of P, k = v_p(a), and a is
    a norm iff the unit u is a square in the residue field (the norms of
    the units are the squares of the residues, the residue extension being
    trivial).
  At a dyadic prime ramified in E / K_0 a block also has the p-valuation n
  of its norm (the ideal of the h(x, x)), written (s,r,+,n), and the norm
  test is HermDyadicNormClass.

  The notation of a prime of K_0: ell when it is the only one above ell,
  otherwise (ell,[c_0,...,c_{d-1}]) with an element sum_k c_k theta^k of
  O_{K_0} that is in it and in no other prime of K_0 above ell. A global
  symbol is written

    m=<rank>; <prime>: (s,r,+)(s,r,-)...; <prime>: ...

  the blocks as Hecke.jl prints them.

  References:
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language,
    ISSAC 2017, 157-164. (genus(L))
  - M. Kirschmer, Definite quadratic and hermitian forms with small class
    number, Habilitation thesis, RWTH Aachen, 2016. (Section 3.3: Theorem
    3.3.6, the symbols (s, r, d) at the good primes; Definition 3.3.14 and
    Theorem 3.3.18, the norms and the normic defect at the ramified dyadic
    primes)
  - R. Jacobowitz, Hermitian forms over local fields, Amer. J. Math. 84
    (1962), 441-465. (the local Hermitian forms)
 */

// The primes of K_0 above ell: the orbits of the conjugation on the primes
// of E, each given by its first prime.
template <typename Tint> struct HermK0Prime {
  size_t i_P;
  PrimeIdealType type;
  std::string name;
};

// An element of O_{K_0} in the prime P of E and in no prime of E of l_other.
template <typename T, typename Tint>
MyVector<Tint> HermK0ElementIn(NumberFieldOrder<T, Tint> const &ord,
                               PrimeIdeal<Tint> const &P,
                               std::vector<PrimeIdeal<Tint>> const &l_other) {
  auto outside = [&](MyVector<Tint> const &a) -> bool {
    for (auto const &Q : l_other) {
      if (PrimeIdealResidue(Q, a).is_zero()) {
        return false;
      }
    }
    return true;
  };
  std::optional<MyVector<Tint>> opt =
      FirstSmallRowCombination(PrimeIdealFixedPart(ord, P), outside, 1000);
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SYMBOL
  if (!opt) {
    std::cerr << "HERMSYM: no element of O_K0 separating the primes\n";
    throw TerminalException{1};
  }
#endif
  return *opt;
}

template <typename T, typename Tint>
std::string HermThetaString(NumberFieldOrder<T, Tint> const &ord, MyVector<Tint> const &a) {
  MyVector<T> a_T = UniversalVectorConversion<T, Tint>(a);
  MyVector<T> th = ord.basis_theta.transpose() * a_T;
  std::ostringstream os;
  os << "[";
  for (int k = 0; k < th.size(); k++) {
    os << (k > 0 ? "," : "") << th(k);
  }
  os << "]";
  return os.str();
}

template <typename T, typename Tint>
std::vector<HermK0Prime<Tint>>
HermK0PrimesAbove(NumberFieldOrder<T, Tint> const &ord,
                  std::vector<PrimeIdeal<Tint>> const &l_prime) {
  std::vector<HermK0Prime<Tint>> res;
  for (size_t i = 0; i < l_prime.size(); i++) {
    if (l_prime[i].conj_index < i) {
      continue;
    }
    res.push_back({i, l_prime[i].type, ""});
  }
  std::ostringstream os_ell;
  os_ell << l_prime[0].ell;
  std::string ell = os_ell.str();
  for (auto &p : res) {
    if (res.size() == 1) {
      p.name = ell;
      continue;
    }
    std::vector<PrimeIdeal<Tint>> l_other;
    for (size_t j = 0; j < l_prime.size(); j++) {
      if (j != p.i_P && j != l_prime[p.i_P].conj_index) {
        l_other.push_back(l_prime[j]);
      }
    }
    MyVector<Tint> a = HermK0ElementIn(ord, l_prime[p.i_P], l_other);
    p.name = "(" + ell + "," + HermThetaString(ord, a) + ")";
  }
  return res;
}

// The valuation v_P of the different of E / K_0 at a ramified prime P:
// O_{E,P} = O_{K_0,p}[Pi] for a uniformizer Pi (Eisenstein), so the
// different is generated by Pi - conj(Pi).
template <typename T, typename Tint>
int HermDifferentVal(NumberFieldOrder<T, Tint> const &ord,
                     std::vector<PrimeIdeal<Tint>> const &l_prime,
                     size_t i_P) {
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  MyVector<Tint> Pi = PrimeIdealUniformizer<T, Tint>(l_prime, i_P);
  MyVector<Tint> diff = Pi - ord.conjugate(Pi);
  return PrimeIdealVal(ord, P, UniversalVectorConversion<T, Tint>(diff));
}

/*
  The norm test at a dyadic prime ramified in E / K_0, e_0 = v_p(2): 1 +
  4 pi O_{K_0,p} consists of squares, so a is a norm iff N(y) / a is in it
  for some y = Pi^v w, v = v_P(a) / 2 and w a unit (a made integral by the
  square of its denominator, a rational norm); and since Tr(P^M) is in
  p^{floor(M / 2)}, w matters modulo P^M, M = 2 (2 e_0 + 1), only. The
  units w run over the representatives of O_E / P^M given by the row
  Hermite normal form H of a Z-basis of P^M: the w with coordinates
  0 <= w_c < H_cc, N(P)^M of them.
 */
template <typename T, typename Tint>
int HermDyadicNormClass(NumberFieldOrder<T, Tint> const &ord,
                        std::vector<PrimeIdeal<Tint>> const &l_prime,
                        size_t i_P, MyVector<T> const &a) {
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  int d = ord.deg;
  int e0 = P.e / 2;
  int M = 2 * (2 * e0 + 1);
  // the representatives of O_E / P^M: the diagonal of the row Hermite
  // normal form of P^M
  MyMatrix<Tint> const &H = PrimeIdealPowerHNF(ord, P, M);
  std::vector<int64_t> diag(d);
  int64_t total = 1;
  for (int c = 0; c < d; c++) {
    diag[c] = UniversalScalarConversion<int64_t, Tint>(T_abs(H(c, c)));
    total = CheckedMul<int64_t>(total, diag[c]);
  }
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SYMBOL
  if (UniversalScalarConversion<Tint, int64_t>(total) !=
      MyPow<Tint>(UniversalScalarConversion<Tint, uint64_t>(P.F.q), M)) {
    std::cerr << "HERMSYM: the representatives of O_E / P^M are not N(P)^M\n";
    throw TerminalException{1};
  }
#endif
  // a times the square of its denominator, of the same norm class, is
  // integral: N(y) / a is in 1 + P^M iff N(y) - a is in P^{M + v_P(a)}
  Tint den(1);
  for (int c = 0; c < d; c++) {
    den = LCMpair(den, GetDenominator_z(a(c)));
  }
  T den2 = UniversalScalarConversion<T, Tint>(den * den);
  MyVector<Tint> ai(d);
  for (int c = 0; c < d; c++) {
    ai(c) = UniversalScalarConversion<Tint, T>(a(c) * den2);
  }
  int va = PrimeIdealVal(ord, P, UniversalVectorConversion<T, Tint>(ai));
  MyMatrix<Tint> const &H_test = PrimeIdealPowerHNF(ord, P, M + va);
  // Pi^v, v = v_P(a) / 2
  MyVector<Tint> Pi = PrimeIdealUniformizer<T, Tint>(l_prime, i_P);
  MyVector<Tint> Pv = ZeroVector<Tint>(d);
  Pv(0) = 1;
  for (int i = 0; i < va / 2; i++) {
    Pv = ord.product(Pv, Pi);
  }
  for (int64_t idx = 0; idx < total; idx++) {
    MyVector<Tint> w(d);
    int64_t t = idx;
    for (int c = 0; c < d; c++) {
      w(c) = UniversalScalarConversion<Tint, int64_t>(t % diag[c]);
      t /= diag[c];
    }
    if (PrimeIdealResidue(P, w).is_zero()) {
      continue;
    }
    MyVector<Tint> y = ord.product(Pv, w);
    MyVector<Tint> Ny = ord.product(y, ord.conjugate(y));
    if (InRowHermiteLattice(H_test, MyVector<Tint>(Ny - ai))) {
      return 1;
    }
  }
  return -1;
}

/*
  The residue at P = l_prime[i_P] of an element u of E with v_P(u) >= 0,
  whatever its valuations at the other primes above ell: u is multiplied by
  y, a product of powers of uniformizers of those primes taken outside P,
  so that y u is integral at every prime above ell (its coordinates then
  have no ell in their denominators), and res(u) = res(y u) / res(y).
 */
template <typename T, typename Tint>
FqElt HermResidueAtP(NumberFieldOrder<T, Tint> const &ord,
                     std::vector<PrimeIdeal<Tint>> const &l_prime,
                     size_t i_P, MyVector<T> const &u) {
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  int d = ord.deg;
  MyVector<T> yu = u;
  MyVector<Tint> y = ZeroVector<Tint>(d);
  y(0) = 1;
  for (size_t j = 0; j < l_prime.size(); j++) {
    if (j == i_P) {
      continue;
    }
    int v = PrimeIdealVal(ord, l_prime[j], yu);
    if (v >= 0) {
      continue;
    }
    MyVector<Tint> pi =
        PrimeIdealUniformizer<T, Tint>(l_prime, j);
    MyMatrix<T> Mpi =
        UniversalMatrixConversion<T, Tint>(ord.mult_matrix(pi)).transpose();
    for (int t = 0; t < -v; t++) {
      yu = Mpi * yu;
      y = ord.product(y, pi);
    }
  }
  FqElt num = PrimeIdealResidueRat(P, yu);
  FqElt den = PrimeIdealResidue(P, y);
  return FqMul(P.F, num, FqInv(P.F, den));
}

/*
  The quadratic character of the residue at P of the unit a / y^k, y of
  valuation v_P(a) / k at P and a unit at the other primes above ell.
 */
template <typename T, typename Tint>
int HermUnitPartCharacter(NumberFieldOrder<T, Tint> const &ord,
                          std::vector<PrimeIdeal<Tint>> const &l_prime,
                          size_t i_P, MyVector<T> const &a,
                          MyVector<Tint> const &y, int k) {
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  MyMatrix<T> M = UniversalMatrixConversion<T, Tint>(ord.mult_matrix(y));
  MyMatrix<T> Minv = Inverse(M).transpose();
  MyMatrix<T> Mt = M.transpose();
  MyVector<T> u = a;
  for (int t = 0; t < k; t++) {
    u = Minv * u;
  }
  for (int t = 0; t < -k; t++) {
    u = Mt * u;
  }
  FqElt r = HermResidueAtP(ord, l_prime, i_P, u);
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SYMBOL
  if (r.is_zero()) {
    std::cerr << "HERMSYM: the unit part has a zero residue at a prime above "
              << P.ell << " (e=" << P.e << ", f=" << P.f << ")\n";
    throw TerminalException{1};
  }
#endif
  return FqQuadraticCharacter(P.F, r);
}

/*
  Whether a, an element of K_0 (coordinates on e), is a local norm from E
  at the prime of K_0 under P: 1 or -1. At a prime of type Trivial (the
  identity involution, E = K_0, an odd prime), the class of a quadratic
  Jordan block instead: whether a / Pi^v is a square at P, Pi the
  uniformizer of PrimeIdealUniformizer and v = v_P(a). Over a non-dyadic
  local field two lattices are isometric iff their Jordan splittings have
  the same scales, ranks and these classes (O'Meara, Introduction to
  quadratic forms, Theorem 92:2).
 */
template <typename T, typename Tint>
int HermLocalNormClass(NumberFieldOrder<T, Tint> const &ord,
                       std::vector<PrimeIdeal<Tint>> const &l_prime,
                       size_t i_P, MyVector<T> const &a) {
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  if (P.type == PrimeIdealType::Split) {
    return 1;
  }
  int v = PrimeIdealVal(ord, P, a);
  if (P.type == PrimeIdealType::Inert) {
    return (v % 2 == 0) ? 1 : -1;
  }
  MyVector<Tint> Pi = PrimeIdealUniformizer<T, Tint>(l_prime, i_P);
  if (P.type == PrimeIdealType::Trivial) {
    return HermUnitPartCharacter(ord, l_prime, i_P, a, Pi, v);
  }
  if (P.ell == 2) {
    return HermDyadicNormClass(ord, l_prime, i_P, a);
  }
  // v is even (a is in K_0); a negative valuation is that of a lattice
  // of negative scale
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SYMBOL
  if (v % 2 != 0) {
    std::cerr << "HERMSYM: an odd valuation v_P=" << v
              << " of an element of K_0 at a ramified prime above " << P.ell
              << "\n";
    throw TerminalException{1};
  }
#endif
  return HermUnitPartCharacter(ord, l_prime, i_P, a,
                               ord.product(Pi, ord.conjugate(Pi)), v / 2);
}

/*
  A local basis of L at ell: m vectors whose O_E-span has index prime to
  ell (LocalModuleBasis on the Z-basis Omega of O_E acting on L).
 */
template <typename T, typename Tint>
std::vector<MyVector<Tint>> HermLocalBasis(OrderLattice<T, Tint> const &L,
                                           Tint const &ell) {
  std::vector<MyMatrix<T>> ListA;
  for (auto const &Om : L.Omega) {
    ListA.push_back(UniversalMatrixConversion<T, Tint>(Om));
  }
  int m = L.n() / L.ord->deg;
  std::vector<MyVector<Tint>> l_v;
  for (auto const &v : LocalModuleBasis(ListA, m, UniversalScalarConversion<T_small_prime, Tint>(ell))) {
    l_v.push_back(UniversalVectorConversion<Tint, T>(v));
  }
  return l_v;
}

/*
  The discriminant (-1)^{m (m - 1) / 2} det h of the space of L, the
  determinant of the form h on the basis of L at ell of HermLocalBasis (a
  basis of the E-space), by an elimination over E, in the coordinates on
  the powers of theta. It is in K_0 (a Hermitian form) or in K (a
  quadratic one), defined up to the norms N(E^*) or the squares of K^*.
 */
template <typename T, typename Tint>
ElemE<T> OrderLatticeDiscriminant(OrderLattice<T, Tint> const &L,
                                  Tint const &ell) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  NumberField<T> const &K = ord.field;
  std::vector<MyVector<Tint>> l_v = HermLocalBasis(L, ell);
  int m = static_cast<int>(l_v.size());
  SmallGram<T> G(m, std::vector<ElemE<T>>(m));
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < m; j++) {
      G[i][j] = ord.to_theta(L.form(l_v[i], l_v[j]));
    }
  }
  ElemE<T> det = EOne(K);
  for (int c = 0; c < m; c++) {
    int piv = -1;
    for (int r = c; r < m; r++) {
      if (!G[r][c].is_zero()) {
        piv = r;
        break;
      }
    }
    if (piv != c) {
      std::swap(G[piv], G[c]);
      det = -det;
    }
    det = EMul(det, G[c][c], K);
    ElemE<T> inv = EInv(G[c][c], K);
    for (int r = c + 1; r < m; r++) {
      ElemE<T> f = EMul(G[r][c], inv, K);
      for (int k = c; k < m; k++) {
        G[r][k] = G[r][k] - EMul(f, G[c][k], K);
      }
    }
  }
  if ((m * (m - 1) / 2) % 2 == 1) {
    det = -det;
  }
  return det;
}

/*
  The local data of the quadratic lattice L over K at the dyadic prime
  l_prime[i_P]. A generator theta = sum_i c_i e_i of O_K at 2
  (FindLocalGenerator, from the basis of O_K alone, the same for every
  lattice over the order) gives O_K (x) Z_2 = Z_2[theta] = prod_P O_P, L (x)
  Z_2 a basis over it with Gram matrix H over K (LocalOKGram), and the
  primes over 2 as (2, g(theta)) for the factors g of its minimal
  polynomial modulo 2: that of l_prime[i_P] is the one with g(theta) in it
  (g(theta) is a unit at the other primes, the factors being coprime); and
  the square classes at that prime (MakeDyadicSquareClasses). A field
  where no small combination generates O_K at 2 is not done. The elements
  of P and C are on the powers of theta; e_to_local maps the coordinates
  of an element of K on the basis e (a row vector) to them.
 */
template <typename T> struct QuadDyadicLocalData {
  KMat<T> H;
  PrimeIdealLocal<T> P;
  DyadicSquareClasses<T> C;
  MyMatrix<T> e_to_local;
};

/*
  The part of QuadDyadicLocalData that depends on the order and the prime
  only: the coefficients c of theta on e, its minimal polynomial f and
  conjugate, the prime P over the powers of theta, the square classes and
  e_to_local. It is kept in the PrimeIdeal (quad_dyadic), as finding theta
  and the square classes is most of the cost of a symbol.
 */
template <typename T> struct QuadDyadicPrimeData {
  std::vector<int> c;
  PolyZ<typename underlying_z_ring<T>::ring_type> f;
  ElemE<T> conj;
  PrimeIdealLocal<T> P;
  DyadicSquareClasses<T> C;
  MyMatrix<T> e_to_local;
};

template <typename T, typename Tint>
QuadDyadicPrimeData<T>
QuadDyadicPrimeDataOf(NumberFieldOrder<T, Tint> const &ord,
                      LocalGenerator<T> const &lg,
                      PrimeIdeal<Tint> const &Pq) {
  Tint two(2);
  MyVector<Tint> theta = ZeroVector<Tint>(ord.deg);
  for (int i = 0; i < ord.deg; i++) {
    theta(i) = lg.c[i];
  }
  std::vector<std::pair<PolyQ, int>> fac =
      FactorModQWithMultiplicity(PolyReduceSigned(lg.f, T_small_prime(2)));
  for (auto const &[g, e] : fac) {
    // g(theta) on the basis e, e_0 = 1
    MyVector<Tint> y = ZeroVector<Tint>(ord.deg);
    for (int k = g.degree(); k >= 0; k--) {
      y = ord.product(y, theta);
      y(0) += UniversalScalarConversion<Tint, int64_t>(
          static_cast<int64_t>(g.coeff(k)));
    }
    if (PrimeIdealVal(ord, Pq, UniversalVectorConversion<T, Tint>(y)) == 0) {
      continue;
    }
    PrimeIdealLocal<T> P = MakePrimeIdealLocal(lg, g, e, two);
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SYMBOL
    if (P.e != Pq.e || P.f_res != Pq.f) {
      std::cerr << "HERMSYM: the dyadic prime of the local generator has "
                   "other e, f\n";
      throw TerminalException{1};
    }
#endif
    DyadicSquareClasses<T> C = MakeDyadicSquareClasses(P);
    // the rows theta^k on the basis e
    MyMatrix<T> Pw(ord.deg, ord.deg);
    MyVector<Tint> pw = ZeroVector<Tint>(ord.deg);
    pw(0) = 1;
    for (int k = 0; k < ord.deg; k++) {
      for (int a = 0; a < ord.deg; a++) {
        Pw(k, a) = UniversalScalarConversion<T, Tint>(pw(a));
      }
      pw = ord.product(pw, theta);
    }
    return {lg.c, lg.f, lg.conj, std::move(P), std::move(C), Inverse(Pw)};
  }
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SYMBOL
  std::cerr << "HERMSYM: no factor modulo 2 of the local generator is in "
            << Pq.name << "\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

template <typename T, typename Tint>
QuadDyadicLocalData<T> QuadDyadicLocalDataOfOrderLattice(
    OrderLattice<T, Tint> const &L,
    std::vector<PrimeIdeal<Tint>> const &l_prime, size_t i_P) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  MyMatrix<T> B = UniversalMatrixConversion<T, Tint>(L.G);
  std::vector<MyMatrix<T>> Omega;
  for (auto const &O : L.Omega) {
    Omega.push_back(UniversalMatrixConversion<T, Tint>(O));
  }
  Tint two(2);
  PrimeIdeal<Tint> const &Pq = l_prime[i_P];
  QuadDyadicPrimeData<T> const *pd =
      std::any_cast<QuadDyadicPrimeData<T>>(&Pq.quad_dyadic);
  if (pd == nullptr) {
    std::optional<LocalGenerator<T>> lg = FindLocalGenerator(B, Omega, two);
    if (!lg) {
      std::cerr << "HERMSYM: the local symbol of a quadratic lattice at a "
                   "dyadic prime of a field without a small generator of "
                   "O_K at 2 is not done\n";
      throw TerminalException{1};
    }
    Pq.quad_dyadic = QuadDyadicPrimeDataOf(ord, *lg, Pq);
    pd = std::any_cast<QuadDyadicPrimeData<T>>(&Pq.quad_dyadic);
  }
  // theta on L, from its coefficients (the same for every lattice)
  int r = B.rows();
  MyMatrix<T> S = ZeroMatrix<T>(r, r);
  for (int i = 0; i < ord.deg; i++) {
    if (pd->c[i] != 0) {
      S += Omega[i] * T(pd->c[i]);
    }
  }
  LocalGenerator<T> lg{S, pd->f, pd->conj, pd->c};
  KMat<T> H = LocalOKGram(B, lg, two);
  return {std::move(H), pd->P, pd->C, pd->e_to_local};
}

// The local symbol (qdyadic set, LocalSymbol.h) of the quadratic lattice L
// over K at the dyadic prime l_prime[i_P].
template <typename T, typename Tint>
LocalSymbol QuadDyadicSymbolOfOrderLattice(
    OrderLattice<T, Tint> const &L,
    std::vector<PrimeIdeal<Tint>> const &l_prime, size_t i_P) {
  QuadDyadicLocalData<T> D = QuadDyadicLocalDataOfOrderLattice(L, l_prime, i_P);
  return QuadDyadicLocalSymbol(D.H, D.P, D.C);
}

/*
  The local symbol of L at the prime of K_0 under l_prime[i_P].
 */
template <typename T, typename Tint>
LocalSymbol LocalSymbolOfOrderLattice(
    OrderLattice<T, Tint> const &L,
    std::vector<PrimeIdeal<Tint>> const &l_prime, size_t i_P) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  NumberField<T> const &K = ord.field;
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  bool dyadic_ram = P.type == PrimeIdealType::Ramified && P.ell == 2;
  bool trivial = P.type == PrimeIdealType::Trivial;
  if (trivial && P.ell == 2) {
    return QuadDyadicSymbolOfOrderLattice(L, l_prime, i_P);
  }
  std::vector<MyVector<Tint>> l_v = HermLocalBasis(L, P.ell);
  int m = static_cast<int>(l_v.size());
  SmallGram<T> H(m, std::vector<ElemE<T>>(m));
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < m; j++) {
      H[i][j] = ord.to_theta(L.form(l_v[i], l_v[j]));
    }
  }
  auto val = [&](ElemE<T> const &x) -> int {
    return x.is_zero() ? (1 << 28) : PrimeIdealVal(ord, P, ord.to_e(x));
  };
  if (P.type == PrimeIdealType::Split) {
    /*
      At a split prime O_E (x) O_{K_0,p} = O_P x O_conj(P) is not a local
      ring: L_p is a pair of lattices paired by h, and the symbol is given
      by the elementary divisors of that pairing at P, the blocks (s, r, +)
      (every element is a norm). They are those of H over the localization
      of O_E at P, a discrete valuation ring: a Smith elimination with
      independent row and column operations, the pivot of least v_P.
     */
    SmallGram<T> M = H;
    std::map<int, int> count;
    int sz = m;
    while (sz > 0) {
      int bi = 0, bj = 0, bv = 1 << 28;
      for (int i = 0; i < sz; i++) {
        for (int j = 0; j < sz; j++) {
          int v = val(M[i][j]);
          if (v < bv) {
            bv = v;
            bi = i;
            bj = j;
          }
        }
      }
      if (bv == (1 << 28)) {
        std::cerr << "HERMSYM: the form is degenerate at a split prime\n";
        throw TerminalException{1};
      }
      count[bv]++;
      ElemE<T> inv = EInv(M[bi][bj], K);
      // clear the column bj and the row bi, then remove them
      for (int i = 0; i < sz; i++) {
        if (i == bi || M[i][bj].is_zero()) {
          continue;
        }
        ElemE<T> c = EMul(M[i][bj], inv, K);
        for (int j = 0; j < sz; j++) {
          M[i][j] = M[i][j] - EMul(c, M[bi][j], K);
        }
      }
      SmallGram<T> M2;
      for (int i = 0; i < sz; i++) {
        if (i == bi) {
          continue;
        }
        std::vector<ElemE<T>> row;
        for (int j = 0; j < sz; j++) {
          if (j != bj) {
            row.push_back(M[i][j]);
          }
        }
        M2.push_back(row);
      }
      M = M2;
      sz--;
    }
    LocalSymbol sym;
    for (auto const &[sv, r] : count) {
      sym.blocks.push_back({sv, r, 1});
    }
    return sym;
  }
  std::vector<LocalJordanComponent<T>> comps = LocalJordanSplitVal<T>(
      H, K, val, P.ell == 2,
      trivial ? JordanForm::Quadratic : JordanForm::Hermitian, nullptr);
  LocalSymbol sym;
  for (auto const &C : comps) {
    MyVector<T> det_e = ord.to_e(LocalComponentDet(C, K));
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SYMBOL
    if (UniversalMatrixConversion<T, Tint>(ord.conj).transpose() * det_e !=
        det_e) {
      std::cerr << "HERMSYM: the determinant of a block is not in K_0\n";
      throw TerminalException{1};
    }
#endif
    int cls = HermLocalNormClass(ord, l_prime, i_P, det_e);
    sym.blocks.push_back({C.s, C.rank(), cls});
    if (dyadic_ram) {
      // the norm: the diagonal entries and the traces Tr_{E/K_0}(x O_E) of
      // the others (_get_normsuation_from_gram_matrix of Hecke.jl)
      int nv = 1 << 28;
      MyMatrix<T> Cj = UniversalMatrixConversion<T, Tint>(ord.conj).transpose();
      for (auto const &G : C.pieces) {
        int sz = static_cast<int>(G.size());
        for (int i = 0; i < sz; i++) {
          nv = std::min(nv, PrimeIdealVal(ord, P, ord.to_e(G[i][i])));
          for (int j = i + 1; j < sz; j++) {
            MyVector<T> x = ord.to_e(G[i][j]);
            for (int a = 0; a < K.deg; a++) {
              MyVector<Tint> ea = ZeroVector<Tint>(K.deg);
              ea(a) = 1;
              MyVector<T> xe = UniversalMatrixConversion<T, Tint>(
                                   ord.mult_matrix(ea)).transpose() * x;
              nv = std::min(nv, PrimeIdealVal(ord, P, MyVector<T>(xe + Cj * xe)));
            }
          }
        }
      }
      if (nv % 2 != 0) {
        std::cerr << "HERMSYM: the norm valuation is odd at a ramified prime\n";
        throw TerminalException{1};
      }
      sym.norms.push_back(nv / 2);
    }
  }
  return sym;
}

// The global symbol (OrderGenusSymbol, LocalSymbol.h): the primes of K_0,
// their rational primes and their local symbols.

/*
  The global symbol of L: the primes of K_0 above the divisors of 2 det of
  the trace form (which contains those of the discriminant of O_E), kept
  when dyadic, ramified in E / K_0 or with a symbol that is not unimodular.
  Over the order Z it is the Conway-Sloane symbol (GenusSymbol.h), which
  has the 2-adic symbol; its odd local symbols are checked against those
  of LocalSymbolOfOrderLattice under SANITY_CHECK_HERMITIAN_GENUS_SYMBOL.
  With conway_sloane false it is, over Z too, the symbol of the general
  code, with the dyadic symbol of a quadratic lattice over a field
  (QuadDyadicSymbolOfOrderLattice), to compare the two.
 */
template <typename T, typename Tint>
OrderGenusSymbol<Tint> GenusSymbolOfOrderLattice(OrderLattice<T, Tint> const &L,
                                                 bool conway_sloane = true) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  int m = L.n() / ord.deg;
  if (ord.deg == 1 && conway_sloane) {
    OrderGenusSymbol<Tint> res = OrderGenusSymbolOfGenusSymbol<Tint>(
        GenusSymbolOfGram<T, Tint>(UniversalMatrixConversion<T, Tint>(L.G)));
#ifdef SANITY_CHECK_HERMITIAN_GENUS_SYMBOL
    for (auto const &e : res.entries) {
      if (e.ell == 2) {
        continue;
      }
      std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, e.ell);
      if (!(LocalSymbolOfOrderLattice(L, l_prime, 0) == e.sym)) {
        std::cerr << "HERMSYM: the local symbol at " << e.ell
                  << " over the order Z differs from the Conway-Sloane one\n";
        throw TerminalException{1};
      }
    }
#endif
    return res;
  }
  Tint det = T_abs(DeterminantMat(L.G));
  std::vector<Tint> l_ell{Tint(2)};
  for (Tint const &p : OddPrimeDivisors(det)) {
    l_ell.push_back(p);
  }
  OrderGenusSymbol<Tint> G;
  G.m = m;
  LocalSymbol unimod;
  unimod.blocks.push_back({0, m, 1});
  for (Tint const &ell : l_ell) {
    std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, ell);
    for (auto const &p : HermK0PrimesAbove(ord, l_prime)) {
      LocalSymbol sym = LocalSymbolOfOrderLattice(L, l_prime, p.i_P);
      if (ell == 2 || p.type == PrimeIdealType::Ramified || !(sym == unimod)) {
        G.entries.push_back({ell, p.name, sym});
      }
    }
  }
  return G;
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANGENUSSYMBOL_H_
// clang-format on
