// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_ORDERLATTICENEIGHBOR_H_
#define SRC_GENERA_ORDERLATTICENEIGHBOR_H_

// clang-format off
#include "OrderLattice.h"
#include "LineSpaceOrbits.h"
#include "PrimeIdeal.h"
#include "ResidueModInteger.h"
#include "ScalarFiniteField.h"
#include "ScalarPolynomialModQ.h"
#include "FiniteFieldProjective.h"
#include "Basic_random.h"
#include "PrimeSets.h"
#include <functional>
#include <map>
#include <queue>
#include <tuple>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_ORDER_LATTICE_NEIGHBOR
#endif

/*
  The Kneser neighbors of a lattice over the order O_E of a number field
  with an involution (OrderLattice.h) at a prime P of O_E: a Hermitian
  lattice over a CM field at any P, as the neighbours of Hecke.jl
  (QuadForm/Herm/GenusRep.jl), and a quadratic lattice over a totally real
  field at an odd P. The Z-lattices have their own code at every p, the
  dyadic one included (GenusNeighbor of GenusEnumeration.h); it is the
  case O_E = Z of the type Trivial below at an odd p, which
  SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE checks. The lines of L / C L
  are those of LineSpaceOrbits.h.

  The primes of O_E and their arithmetic are those of PrimeIdeal.h.

  The neighbors, for L unimodular at the primes above ell (h(L, L) in O_E
  and L equal to its dual there: v_ell(det Tr h) = m v_ell(disc O_E)), at a
  prime P over p, C = conj(P) when p splits and C = P otherwise, for a
  vector x of L:

    M = { y in L : h(x, y) in C },   L' = M + C^{-1} x,

  which is an O_E-lattice, integral and unimodular at p, of the covolume
  of L:
  - p split: x = pi w, pi in P but not in P^2 nor in C, for any line w of
    L / C L; every line gives one neighbor;
  - p inert: w isotropic, h(w, w) in p, and x = w + pi s e_k, pi a
    uniformizer of p in K_0 and e_k a basis vector with h(e_k, w) not in
    P, for the q_p elements s of O_E / P with h(x, x) in p^2 (an affine
    condition on s: Tr(s h(e_k, w)) = -h(w, w) / pi modulo P);
  - p ramified: w isotropic, x = w + pi s e_k, pi a uniformizer of P, for
    the q elements s of O_E / P (x modulo pi M: they give all the
    neighbors of the line).
  - p ramified and dyadic: the genus records the norm ideal n(L), so a
    neighbor must keep it. P^{-1} x has its norm in n(L) iff h(x, x) is in
    p n(L), that is v_P(h(x, x)) >= v_P(n(L)) + 2, a condition on x modulo
    pi M (it moves h(x, x) by Tr(P^2) = p Tr(O_E), in p n(L) as Tr h(L, L)
    is in n(L)); the other norms of L' are in n(L) then. L' is unimodular
    with a determinant of the class of det(L), but n(L') can be smaller
    than n(L): such an L' is in another genus and is not kept. The
    relation stays symmetric, so the Hecke operators remain self-adjoint.
  - the involution the identity (type Trivial: a quadratic lattice over a
    totally real field, h = B symmetric), P odd: w isotropic, B(w, w) in P,
    and x = w + pi s e_k, pi a uniformizer of P and B(e_k, w) not in P, for
    the one s of O_E / P with B(x, x) in P^2, that is 2 s B(e_k, w) =
    -B(w, w) / pi modulo P: Kneser's neighbor of the line of w. The dyadic
    primes are not done.
  The odd scales at a ramified prime (special in Hecke.jl) are not
  treated.

  References:
  - M. Kneser, Klassenzahlen definiter quadratischer Formen, Arch. Math. 8
    (1957), 241-250. (neighbors)
  - A. Schiemann, Classification of Hermitian forms with the neighbour method,
    J. Symbolic Comput. 26 (1998), 487-508. (hermitian neighbors)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language, ISSAC
    2017, 157-164. (neighbours in GenusRep.jl)
 */

/*
  An ideal of O_E written as a product of prime powers (ell,k)^v, (ell,k) the
  k-th prime above ell as PrimeIdealsAbove lists them (their names),
  separated by spaces; "1" is the unit ideal and v may be negative. The
  factors, or nothing with the reason in error (an input to report).
 */
template <typename Tint> struct IdealFactor {
  Tint ell;
  size_t k;
  int v;
};

template <typename Tint>
std::optional<std::vector<IdealFactor<Tint>>>
ParseIdealFactors(std::string const &str, std::string &error) {
  std::vector<IdealFactor<Tint>> res;
  if (str == "1") {
    return res;
  }
  for (std::string const &tok : STRING_Split(str, " ")) {
    Tint ell(0);
    int64_t k = 0, v = 1;
    char c1 = 0, c2 = 0, c3 = 0;
    std::istringstream is(tok);
    is >> c1 >> ell >> c2 >> k >> c3;
    if (!is || c1 != '(' || c2 != ',' || c3 != ')' || ell < 2 || k < 0) {
      error = "the factor " + tok + " is not of the form (ell,k) or (ell,k)^v";
      return {};
    }
    char c4 = 0;
    if (is >> c4) {
      if (c4 != '^' || !(is >> v)) {
        error = "the exponent of " + tok + " is not valid";
        return {};
      }
    }
    res.push_back({ell, static_cast<size_t>(k), static_cast<int>(v)});
  }
  return res;
}

/*
  The fractional ideal C^{-1} = ell^{-1} { b in O_E : b C in ell O_E }, as
  the rows of a Z-basis on e.
 */
template <typename T, typename Tint>
MyMatrix<T> PrimeIdealInverse(NumberFieldOrder<T, Tint> const &ord,
                             PrimeIdeal<Tint> const &C) {
  int d = ord.deg;
  Tint const &ell = C.ell;
  MyMatrix<Tint> Cond(d, d * C.ideal.rows());
  for (int a = 0; a < d; a++) {
    MyVector<Tint> ea = ZeroVector<Tint>(d);
    ea(a) = 1;
    for (int r = 0; r < C.ideal.rows(); r++) {
      MyVector<Tint> pr = ord.product(ea, GetMatrixRow(C.ideal, r));
      for (int c = 0; c < d; c++) {
        Cond(a, r * d + c) = pr(c);
      }
    }
  }
  MyMatrix<Tint> Ker = NullspaceMatMod(Cond, ell);
  MyMatrix<Tint> Gen(Ker.rows() + d, d);
  for (int r = 0; r < Ker.rows(); r++) {
    for (int a = 0; a < d; a++) {
      Gen(r, a) = Ker(r, a);
    }
  }
  for (int a = 0; a < d; a++) {
    for (int b = 0; b < d; b++) {
      Gen(Ker.rows() + a, b) = (a == b) ? ell : Tint(0);
    }
  }
  MyMatrix<Tint> D = GetZbasis(Gen);
  return UniversalMatrixConversion<T, Tint>(D) /
         UniversalScalarConversion<T, Tint>(ell);
}

/*
  The data of the neighbors at P: the prime C of the line space, the
  uniformizer, the Z-basis of C^{-1} (rows on e, rational).
 */
template <typename T, typename Tint> struct NeighborPrime {
  PrimeIdeal<Tint> P;
  PrimeIdeal<Tint> C;
  MyVector<Tint> pi;
  MyMatrix<T> C_inv;
};

template <typename T, typename Tint>
NeighborPrime<T, Tint>
GetNeighborPrime(NumberFieldOrder<T, Tint> const &ord,
                     std::vector<PrimeIdeal<Tint>> const &l_prime, size_t i) {
  NeighborPrime<T, Tint> np;
  np.P = l_prime[i];
  np.C = l_prime[np.P.conj_index];
  std::vector<PrimeIdeal<Tint>> l_other;
  for (size_t j = 0; j < l_prime.size(); j++) {
    if (j != i) {
      l_other.push_back(l_prime[j]);
    }
  }
  if (np.P.type == PrimeIdealType::Inert) {
    // a uniformizer of p in K_0: P cap K_0, the elements fixed by conj
    np.pi = PrimeIdealFindUniformizer<T, Tint>(PrimeIdealFixedPart(ord, np.P),
                                               np.P, l_other);
  } else {
    np.pi = PrimeIdealUniformizer<T, Tint>(l_prime, i);
  }
  np.C_inv = PrimeIdealInverse(ord, np.C);
  return np;
}

/*
  The neighbors of L at P for the line of the residue vector z of L / C L,
  as Z-bases in the coordinates of L.
 */
template <typename T, typename Tint>
std::vector<MyMatrix<T>>
OrderLatticeNeighbors(OrderLattice<T, Tint> const &L,
              NeighborPrime<T, Tint> const &np,
              std::vector<int64_t> const &z) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  int n = L.n();
  int d = ord.deg;
  Tint const &ell = np.P.ell;
  PrimeIdeal<Tint> const &P = np.P;
  PrimeIdeal<Tint> const &C = np.C;
  MyVector<Tint> w(n);
  for (int k = 0; k < n; k++) {
    w(k) = UniversalScalarConversion<Tint, int64_t>(z[k]);
  }
  MyMatrix<Tint> Mpi = L.mult_of(np.pi);
  // the vectors x of the neighbors
  std::vector<MyVector<Tint>> l_x;
  bool trivial = P.type == PrimeIdealType::Trivial;
  if (trivial && ell == 2) {
    std::cerr << "ORDNB: the neighbors of a quadratic lattice at a dyadic "
                 "prime are not done\n";
    throw TerminalException{1};
  }
  if (P.type == PrimeIdealType::Split) {
    l_x.push_back(Mpi.transpose() * w);
  } else {
    MyVector<T> hww = L.form(w, w);
    if (!PrimeIdealResidueRat(P, hww).is_zero()) {
      return {};
    }
    // a basis vector e_k with h(e_k, w) not in P
    std::optional<int> opt_k;
    FqElt lambda;
    for (int k = 0; k < n && !opt_k; k++) {
      MyVector<Tint> ek = ZeroVector<Tint>(n);
      ek(k) = 1;
      FqElt r = PrimeIdealResidueRat(P, L.form(ek, w));
      if (!r.is_zero()) {
        opt_k = k;
        lambda = r;
      }
    }
    if (!opt_k) {
      std::cerr << "ORDNB: w is in the radical, L is not unimodular\n";
      throw TerminalException{1};
    }
    // the elements s of O_E / P, as polynomials in z
    uint64_t q = P.F.q;
    std::optional<FqElt> target;
    int half = P.f / 2;
    if (P.type == PrimeIdealType::Inert || trivial) {
      // Tr(s lambda) = -h(w, w) / pi modulo P, and 2 s lambda = -h(w, w) /
      // pi for a quadratic lattice
      MyMatrix<T> Mpi_e = UniversalMatrixConversion<T, Tint>(ord.mult_matrix(np.pi));
      MyVector<T> hww_pi = Inverse(Mpi_e).transpose() * hww;
      target = FqNeg(P.F, PrimeIdealResidueRat(P, hww_pi));
    }
    MyMatrix<Tint> Mz = L.mult_of(P.z);
    bool dyadic = P.type == PrimeIdealType::Ramified && ell == 2;
    int norm_val = dyadic ? OrderLatticeNormValAt(L, P) : 0;
    for (uint64_t code = 0; code < q; code++) {
      FqElt s = FqDecode(P.F, code);
      if (target) {
        FqElt sl = FqMul(P.F, s, lambda);
        FqElt tr = FqAdd(P.F, sl, trivial ? sl : FqFrobenius(P.F, sl, half));
        if (!(tr == *target)) {
          continue;
        }
      }
      // pi s e_k, s = sum_t s_t z^t
      MyVector<Tint> v = ZeroVector<Tint>(n);
      v(*opt_k) = 1;
      MyVector<Tint> sv = ZeroVector<Tint>(n);
      for (int t = 0; t < P.f; t++) {
        int64_t c = s.coeff(t);
        if (c != 0) {
          sv += UniversalScalarConversion<Tint, int64_t>(c) * v;
        }
        v = Mz.transpose() * v;
      }
      MyVector<Tint> x = w + Mpi.transpose() * sv;
      if (dyadic && PrimeIdealVal(ord, P, L.form(x, x)) < norm_val + 2) {
        continue;
      }
      l_x.push_back(x);
    }
  }
  // at a dyadic ramified prime, the norm of a neighbor
  bool dyadic_ram = P.type == PrimeIdealType::Ramified && ell == 2;
  auto norm_val_of = [&](MyMatrix<T> const &B) -> int {
    // the P-valuation of n on the rows of B (coordinates of L): h(D b, D b)
    // / D^2, D a common denominator
    Tint D(1);
    for (int i = 0; i < B.rows(); i++) {
      for (int k = 0; k < n; k++) {
        D = LCMpair(D, GetDenominator_z(B(i, k)));
      }
    }
    T D2 = UniversalScalarConversion<T, Tint>(D * D);
    MyMatrix<T> C = UniversalMatrixConversion<T, Tint>(ord.conj).transpose();
    std::vector<MyVector<Tint>> l_b;
    for (int i = 0; i < B.rows(); i++) {
      MyVector<Tint> b(n);
      for (int k = 0; k < n; k++) {
        b(k) = UniversalScalarConversion<Tint, T>(
            B(i, k) * UniversalScalarConversion<T, Tint>(D));
      }
      l_b.push_back(b);
    }
    int best = 1 << 28;
    for (size_t k = 0; k < l_b.size(); k++) {
      MyVector<T> hkk = L.form(l_b[k], l_b[k]) / D2;
      best = std::min(best, PrimeIdealVal(ord, P, hkk));
      for (size_t l = k + 1; l < l_b.size(); l++) {
        MyVector<T> h = L.form(l_b[k], l_b[l]);
        best = std::min(best, PrimeIdealVal(ord, P, MyVector<T>((h + C * h) / D2)));
      }
    }
    return best;
  };
  int norm_val_L = dyadic_ram ? OrderLatticeNormValAt(L, P) : 0;
  std::vector<MyMatrix<T>> l_basis;
  for (auto const &x : l_x) {
    // M: the kernel of y -> h(x, y) = conj(h(y, x)) modulo C
    std::vector<std::vector<int64_t>> func;
    for (int k = 0; k < n; k++) {
      MyVector<Tint> ek = ZeroVector<Tint>(n);
      ek(k) = 1;
      MyVector<T> hyx = L.form(ek, x);
      MyVector<T> hxy =
          UniversalMatrixConversion<T, Tint>(ord.conj).transpose() * hyx;
      FqElt r = PrimeIdealResidueRat(C, hxy);
      std::vector<int64_t> row(C.f, 0);
      for (int t = 0; t < C.f; t++) {
        row[t] = r.coeff(t);
      }
      func.push_back(row);
    }
    MyMatrix<Tint> Ker = NullspaceMatMod(RowsToMatrix<Tint>(func, C.f), ell);
    MyMatrix<T> Gens(Ker.rows() + n + np.C_inv.rows(), n);
    int pos = 0;
    for (int i = 0; i < Ker.rows(); i++) {
      for (int k = 0; k < n; k++) {
        Gens(pos, k) = UniversalScalarConversion<T, Tint>(Ker(i, k));
      }
      pos++;
    }
    for (int i = 0; i < n; i++) {
      for (int k = 0; k < n; k++) {
        Gens(pos, k) = (i == k) ? UniversalScalarConversion<T, Tint>(ell) : T(0);
      }
      pos++;
    }
    MyVector<T> x_T = UniversalVectorConversion<T, Tint>(x);
    for (int r = 0; r < np.C_inv.rows(); r++) {
      MyMatrix<T> Mc = ZeroMatrix<T>(n, n);
      for (int a = 0; a < d; a++) {
        if (np.C_inv(r, a) != 0) {
          Mc += np.C_inv(r, a) * UniversalMatrixConversion<T, Tint>(L.Omega[a]);
        }
      }
      MyVector<T> cx = Mc.transpose() * x_T;
      for (int k = 0; k < n; k++) {
        Gens(pos, k) = cx(k);
      }
      pos++;
    }
    MyMatrix<T> Basis = GetZbasis(Gens);
#ifdef SANITY_CHECK_ORDER_LATTICE_NEIGHBOR
    if (Basis.rows() != n || T_abs(DeterminantMat(Basis)) != 1) {
      std::cerr << "ORDNB: the neighbor does not have the covolume of L\n";
      throw TerminalException{1};
    }
    MyMatrix<T> Binv = Inverse(Basis);
    for (auto &O : L.Omega) {
      if (!IsIntegralMatrix(MyMatrix<T>(
              Basis * UniversalMatrixConversion<T, Tint>(O) * Binv))) {
        std::cerr << "ORDNB: the neighbor is not an O_E-module\n";
        throw TerminalException{1};
      }
    }
    if (!IsIntegralMatrix(MyMatrix<T>(
            Basis * UniversalMatrixConversion<T, Tint>(L.G) *
            Basis.transpose()))) {
      std::cerr << "ORDNB: the neighbor is not integral\n";
      throw TerminalException{1};
    }
#endif
    if (dyadic_ram && norm_val_of(Basis) != norm_val_L) {
      continue;
    }
    l_basis.push_back(Basis);
  }
  return l_basis;
}

/*
  The neighbor primes of a genus, in the order they are brought in: the
  primes P of O_E above the rational primes ell <= max_prime where the
  genus is unimodular (L0 any of its lattices), by increasing norm N(P).
  The cost of the neighbors at P grows with N(P) (the lines of L / P L),
  and an inert prime of norm ell^2 never changes the special genus, so a
  split prime of small norm comes before it. As N(P) >= ell, the primes
  above every ell <= N(P) are known before P is taken. One prime of each
  conjugate pair is taken: the neighbors at conj(P) are the reversed edges
  of those at P (Hecke.jl uses a single prime too). The dyadic primes of a
  quadratic lattice are not taken (OrderLatticeNeighbors does not do them).
 */
template <typename T, typename Tint> struct NeighborPrimeSchedule {
  NumberFieldOrder<T, Tint> const *ord;
  OrderLattice<T, Tint> L0;
  Tint max_prime;
  // the primes brought in, with all the primes above their ell
  std::vector<NeighborPrime<T, Tint>> l_np;
  std::vector<std::vector<PrimeIdeal<Tint>>> l_above;
  std::map<Tint, std::vector<PrimeIdeal<Tint>>> primes_above;
  // (N(P), ell, index of P above ell), smallest first
  using Tpending = std::tuple<Tint, Tint, size_t>;
  std::priority_queue<Tpending, std::vector<Tpending>, std::greater<Tpending>>
      pending;
  Tint next_ell = Tint(2);
  NeighborPrimeSchedule(NumberFieldOrder<T, Tint> const &_ord,
                        OrderLattice<T, Tint> const &_L0,
                        Tint const &_max_prime)
      : ord(&_ord), L0(_L0), max_prime(_max_prime) {}
  void decompose_up_to(Tint const &bound) {
    while (next_ell <= max_prime && next_ell <= bound) {
      Tint ell = next_ell;
      next_ell = NextPrime(ell);
      if (!OrderLatticeIsUnimodularAt(L0, ell)) {
        continue;
      }
      std::vector<PrimeIdeal<Tint>> l_p = PrimeIdealsAbove(*ord, ell);
      for (size_t ip = 0; ip < l_p.size(); ip++) {
        bool dyadic_trivial =
            l_p[ip].type == PrimeIdealType::Trivial && ell == 2;
        if (l_p[ip].conj_index >= ip && !dyadic_trivial) {
          pending.push({MyPow<Tint>(ell, l_p[ip].f), ell, ip});
        }
      }
      primes_above[ell] = l_p;
    }
  }
  // The rational prime under the i-th neighbor prime, computed if needed;
  // nothing when there are fewer than i + 1 primes above the ell <=
  // max_prime.
  std::optional<Tint> ell_of(size_t i) {
    while (l_np.size() <= i) {
      if (pending.empty()) {
        if (next_ell > max_prime) {
          return {};
        }
        decompose_up_to(next_ell);
        continue;
      }
      // every ell <= N(P) must be decomposed before the smallest P is taken
      Tint top_norm = std::get<0>(pending.top());
      if (next_ell <= max_prime && next_ell <= top_norm) {
        decompose_up_to(top_norm);
        continue;
      }
      auto [norm, ell, ip] = pending.top();
      pending.pop();
      std::vector<PrimeIdeal<Tint>> const &l_prime = primes_above[ell];
      l_np.push_back(GetNeighborPrime(*ord, l_prime, ip));
      l_above.push_back(l_prime);
    }
    return l_np[i].P.ell;
  }
};

// clang-format off
#endif  // SRC_GENERA_ORDERLATTICENEIGHBOR_H_
// clang-format on
