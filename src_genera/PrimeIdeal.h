// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_PRIMEIDEAL_H_
#define SRC_GENERA_PRIMEIDEAL_H_

// clang-format off
#include "MatrixUtilities.h"
#include "RingDescription.h"
#include "RingAlgebra.h"
#include "NumberFieldOrder.h"
#include "PrimeType.h"
#include "RingAutomorphism.h"
#include "ResidueModInteger.h"
#include "ScalarFiniteField.h"
#include "ScalarPolynomialModQ.h"
#include "NumberTheoryModular.h"
#include "Valuation.h"
#include <any>
#include <cstdint>
#include <functional>
#include <optional>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_PRIME_IDEAL
#endif

/*
  The primes of the order O_E of a number field with an involution
  (NumberFieldOrder.h), on the Z-basis e of O_E: the prime P above the
  rational prime ell (a Tint), its residue field, the valuation v_P, the
  residue map, a uniformizer, the conjugate prime and the type of P over
  the fixed field K_0 of the involution. The elements of E are kept on the
  basis e; the arithmetic at a prime on the powers of a local generator
  (the ElemE of ScalarNumberField.h), faster for the mass formulas, is the
  PrimeIdealLocal of PrimeDecomposition.h.

  Over a rational prime ell, A = O_E / ell O_E is a finite
  commutative F_ell-algebra. Its radical R is the kernel of x -> x^(ell^j),
  ell^j >= [E : Q], and A / R is the product of the residue fields of the
  primes above ell. An element z (from a generator of fixed seed, the same
  on every run) whose minimal polynomial has
  distinct irreducible factors g_i of total degree dim A / R generates every
  residue field: the primary idempotents of F_ell[z] are then the primitive
  idempotents of A, the prime P_i is the kernel of O_E -> F_ell[x] / g_i, z
  -> x, its residue degree is deg g_i and its ramification index is dim
  eps_i A / deg g_i. This needs neither a generator of O_E at ell nor the
  index of Z[theta]. The conjugate of P is the prime containing the
  conjugates of its elements, and P is, over the real subfield K_0 with
  p = P cap K_0: split when conj(P) != P, ramified when conj(P) = P and the
  conjugation is trivial on O_E / P, inert otherwise.

  When the involution is the identity (quadratic forms over a totally real
  field) there is no K_0 below E and the type is Trivial.

  References:
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Section 4.8.2, Theorem 4.8.13; Section 6.2: Proposition
    6.2.8, the splitting of separable F_p-algebras, and Algorithm 6.2.9, the
    decomposition of primes)
 */

/*
  A prime P of O_E above ell: the residue field F = F_ell[x] / g with z ->
  x, the residues of the basis e, the Z-basis of P and of P^2 (rows, on e),
  e and f over Q, the index of conj(P), the automorphism of O_E / P induced
  by the involution when conj(P) = P, and the type over K_0.
 */

template <typename Tint> struct PrimeIdeal {
  Tint ell;
  int e;
  int f;
  FiniteField F;
  // the residue of e_a, and the lift of the generator x of F in O_E
  std::vector<FqElt> res_basis;
  MyVector<Tint> z;
  MyMatrix<Tint> ideal;
  MyMatrix<Tint> ideal_sq;
  size_t conj_index;
  // when conj(P) = P, the automorphism of O_E / P induced by the
  // involution, a power of the Frobenius: the identity at a ramified or
  // Trivial prime, x -> x^(ell^(f/2)) at an inert one
  std::optional<FrobeniusPower> residue_conj;
  PrimeIdealType type;
  std::string name;
  // P^1, P^2, ... as Z-bases, computed on demand by PrimeIdealPowerBasis,
  // and their row Hermite normal forms (PrimeIdealPowerHNF)
  mutable std::vector<MyMatrix<Tint>> powers;
  mutable std::vector<MyMatrix<Tint>> powers_hnf;
  // the uniformizer, computed on demand by PrimeIdealUniformizer
  mutable std::optional<MyVector<Tint>> uniformizer;
  // at a dyadic prime of a totally real field, the local data that depend
  // on the order and the prime only (QuadDyadicPrimeData of
  // HermitianGenusSymbol.h), computed on demand
  mutable std::any quad_dyadic;
  uint64_t q() const { return F.q; }
};

// sum_k c_k res(e_k), the c_k the residues modulo ell of the coordinates
template <typename Tint>
FqElt PrimeIdealResidueOfCoordinates(PrimeIdeal<Tint> const &P,
                                     std::vector<int64_t> const &l_c) {
  FqElt res = FqElt();
  for (size_t k = 0; k < l_c.size(); k++) {
    if (l_c[k] != 0) {
      FqElt term = EMul(FqFromCoeffs(std::vector<int64_t>{l_c[k]}, P.F), P.res_basis[k], P.F);
      res = EAdd(res, term, P.F);
    }
  }
  return res;
}

template <typename Tint>
FqElt PrimeIdealResidue(PrimeIdeal<Tint> const &P, MyVector<Tint> const &a) {
  std::vector<int64_t> l_c;
  for (int k = 0; k < a.size(); k++) {
    l_c.push_back(order_residue(a(k), ResToSigned(P.F.p)));
  }
  return PrimeIdealResidueOfCoordinates(P, l_c);
}

// The residue of an element of E with denominators prime to ell.
template <typename T, typename Tint>
FqElt PrimeIdealResidueRat(PrimeIdeal<Tint> const &P, MyVector<T> const &a) {
  std::vector<int64_t> l_c;
  for (int k = 0; k < a.size(); k++) {
    l_c.push_back(order_residue_rat(a(k), ResToSigned(P.F.p)));
  }
  return PrimeIdealResidueOfCoordinates(P, l_c);
}

/*
  The first nonzero integral combination of the rows of B satisfying pred,
  the combinations taken by increasing sum s of the absolute values of the
  coefficients and, for a given s, in a fixed order: the result is the same
  on every run and on every process of an MPI computation. The elements
  sought (uniformizers, elements outside finitely many primes) have a
  positive density, so a small s is reached quickly; max_sum is a safety
  net for the searches that cannot fail.
 */
template <typename Tint, typename F>
std::optional<MyVector<Tint>> FirstSmallRowCombination(MyMatrix<Tint> const &B,
                                                       F const &pred,
                                                       int max_sum) {
  int k = B.rows();
  int d = B.cols();
  std::vector<int> c(k, 0);
  std::optional<MyVector<Tint>> found;
  auto test = [&]() -> void {
    MyVector<Tint> a = ZeroVector<Tint>(d);
    for (int j = 0; j < k; j++) {
      if (c[j] != 0) {
        a += UniversalScalarConversion<Tint, int>(c[j]) * GetMatrixRow(B, j);
      }
    }
    if (!IsZeroVector(a) && pred(a)) {
      found = a;
    }
  };
  // the coefficients c_i, ..., c_{k-1} of sum of absolute values rem
  std::function<void(int, int)> rec = [&](int i, int rem) {
    if (i == k - 1) {
      c[i] = rem;
      test();
      if (rem != 0 && !found) {
        c[i] = -rem;
        test();
      }
      return;
    }
    for (int x = 0; x <= rem && !found; x++) {
      c[i] = x;
      rec(i + 1, rem - x);
      if (x != 0 && !found) {
        c[i] = -x;
        rec(i + 1, rem - x);
      }
    }
  };
  for (int s = 1; s <= max_sum && !found && k > 0; s++) {
    rec(0, s);
  }
  return found;
}

/*
  The bound on the sum of the absolute values of the coefficients in the
  searches of FirstSmallRowCombination that cannot fail (a uniformizer, an
  element outside finitely many primes): a safety net, the elements sought
  having a positive density, so that a small sum is reached quickly.
 */
inline constexpr int PRIME_IDEAL_MAX_COMBINATION_SUM = 1000;

/*
  The Z-lattice spanned by the rows of Ker (integral, d columns) and by ell
  Z^d: the preimage in Z^d of the subspace of F_ell^d spanned by Ker.
 */
template <typename Tint>
MyMatrix<Tint> LatticeOfRowsModEll(MyMatrix<Tint> const &Ker,
                                   Tint const &ell) {
  int d = Ker.cols();
  MyMatrix<Tint> Gen = ZeroMatrix<Tint>(Ker.rows() + d, d);
  Gen.topRows(Ker.rows()) = Ker;
  for (int a = 0; a < d; a++) {
    Gen(Ker.rows() + a, a) = ell;
  }
  return GetZbasis(Gen);
}

/*
  The Z-basis of the product of the ideals of Z-bases A and B (rows on e):
  the products of their basis elements.
 */
template <typename T, typename Tint>
MyMatrix<Tint> OrderIdealProduct(NumberFieldOrder<T, Tint> const &ord,
                                 MyMatrix<Tint> const &A,
                                 MyMatrix<Tint> const &B) {
  int d = ord.deg;
  MyMatrix<Tint> Gen(A.rows() * B.rows(), d);
  for (int i = 0; i < A.rows(); i++) {
    for (int j = 0; j < B.rows(); j++) {
      MyVector<Tint> pr = EMul(GetMatrixRow(A, i), GetMatrixRow(B, j), ord);
      for (int c = 0; c < d; c++) {
        Gen(i * B.rows() + j, c) = pr(c);
      }
    }
  }
  return GetZbasis(Gen);
}

/*
  An element of the Z-lattice of the rows of B (the ideal P, or P cap K_0)
  of valuation 1 at P and outside the primes of l_other (the other primes
  above ell), by FirstSmallRowCombination.
 */
template <typename T, typename Tint>
MyVector<Tint>
PrimeIdealFindUniformizer(MyMatrix<Tint> const &B, PrimeIdeal<Tint> const &P,
                          std::vector<PrimeIdeal<Tint>> const &l_other) {
  auto is_uniformizer = [&](MyVector<Tint> const &a) -> bool {
    if (InRowLattice<T, Tint>(P.ideal_sq, a)) {
      return false;
    }
    for (auto const &Q : l_other) {
      if (EIsZero(PrimeIdealResidue(Q, a), Q.F)) {
        return false;
      }
    }
    return true;
  };
  std::optional<MyVector<Tint>> opt =
      FirstSmallRowCombination(B, is_uniformizer,
                               PRIME_IDEAL_MAX_COMBINATION_SUM);
#ifdef SANITY_CHECK_PRIME_IDEAL
  if (!opt) {
    std::cerr << "PRIMEIDEAL: no uniformizer found at " << P.name << "\n";
    throw TerminalException{1};
  }
#endif
  return *opt;
}

/*
  The elements of the Z-lattice of O_E spanned by the rows of Pc that are
  fixed by the involution (its intersection with K_0, as the rows of a
  Z-basis): the kernel of conj - 1 on it.
 */
template <typename T, typename Tint>
MyMatrix<Tint> OrderLatticeFixedPart(NumberFieldOrder<T, Tint> const &ord,
                                     MyMatrix<Tint> const &Pc) {
  int d = ord.deg;
  MyMatrix<Tint> Diff(Pc.rows(), d);
  for (int r = 0; r < Pc.rows(); r++) {
    MyVector<Tint> v = GetMatrixRow(Pc, r);
    MyVector<Tint> w = ESub(EApply(ord.conj, v, ord), v, ord);
    for (int a = 0; a < d; a++) {
      Diff(r, a) = w(a);
    }
  }
  return NullspaceIntMat(Diff) * Pc;
}

// The elements of P fixed by the involution (P cap K_0).
template <typename T, typename Tint>
MyMatrix<Tint> PrimeIdealFixedPart(NumberFieldOrder<T, Tint> const &ord,
                                   PrimeIdeal<Tint> const &P) {
  return OrderLatticeFixedPart(ord, P.ideal);
}

/*
  The uniformizer of l_prime[i_P], the list of the primes above ell: of
  valuation 1 at it and a unit at the other primes above ell. Computed
  once, then kept in the prime.
 */
template <typename T, typename Tint>
MyVector<Tint> const &
PrimeIdealUniformizer(std::vector<PrimeIdeal<Tint>> const &l_prime,
                      size_t i_P) {
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  if (!P.uniformizer) {
    std::vector<PrimeIdeal<Tint>> l_other;
    for (size_t j = 0; j < l_prime.size(); j++) {
      if (j != i_P) {
        l_other.push_back(l_prime[j]);
      }
    }
    P.uniformizer = PrimeIdealFindUniformizer<T, Tint>(P.ideal, P, l_other);
  }
  return *P.uniformizer;
}

/*
  A Z-basis of P^k (k >= 1), the powers kept in P.powers.
 */
template <typename T, typename Tint>
MyMatrix<Tint> const &PrimeIdealPowerBasis(NumberFieldOrder<T, Tint> const &ord,
                                           PrimeIdeal<Tint> const &P, int k) {
  if (P.powers.empty()) {
    P.powers.push_back(P.ideal);
  }
  while (UniversalScalarConversion<int, size_t>(P.powers.size()) < k) {
    P.powers.push_back(OrderIdealProduct(ord, P.powers.back(), P.ideal));
  }
  return P.powers[k - 1];
}

// The row Hermite normal form of P^k (k >= 1), kept in P.powers_hnf.
template <typename T, typename Tint>
MyMatrix<Tint> const &PrimeIdealPowerHNF(NumberFieldOrder<T, Tint> const &ord,
                                         PrimeIdeal<Tint> const &P, int k) {
  while (UniversalScalarConversion<int, size_t>(P.powers_hnf.size()) < k) {
    int j = UniversalScalarConversion<int, size_t>(P.powers_hnf.size()) + 1;
    MyMatrix<Tint> H =
        ComputeRowHermiteNormalForm(PrimeIdealPowerBasis(ord, P, j)).second;
#ifdef SANITY_CHECK_PRIME_IDEAL
    for (int i = 0; i < H.rows(); i++) {
      bool ok = H.rows() == H.cols() && H(i, i) != 0;
      for (int c = 0; c < i && ok; c++) {
        ok = H(i, c) == 0;
      }
      if (!ok) {
        std::cerr << "PRIMEIDEAL: the Hermite normal form of P^" << j
                  << " is not square upper triangular\n";
        throw TerminalException{1};
      }
    }
#endif
    P.powers_hnf.push_back(std::move(H));
  }
  return P.powers_hnf[k - 1];
}

/*
  The valuation v_P of an element of E (rational coordinates on e): the
  powers of ell are removed (v_P(ell) = e), then the membership in the
  successive powers of P, kept in P.powers.
 */
template <typename T, typename Tint>
Valuation PrimeIdealVal(NumberFieldOrder<T, Tint> const &ord,
                        PrimeIdeal<Tint> const &P,
                        MyVector<std::type_identity_t<T>> const &a) {
  int d = ord.deg;
  if (IsZeroVector(a)) {
    return Valuation::infinite();
  }
  Tint const &ell_T = P.ell;
  Tint den(1);
  for (int k = 0; k < d; k++) {
    den = LCMpair(den, GetDenominator_z(a(k)));
  }
  // a = num / den: v_P(a) = v_P(num) - e v_ell(den)
  T den_T = UniversalScalarConversion<T, Tint>(den);
  MyVector<Tint> num(d);
  for (int k = 0; k < d; k++) {
    num(k) = UniversalScalarConversion<Tint, T>(a(k) * den_T);
  }
  int val = -P.e * RemovePrimePower(den, ell_T);
  while (true) {
    bool all = true;
    for (int k = 0; k < d && all; k++) {
      all = (num(k) % ell_T == 0);
    }
    if (!all) {
      break;
    }
    num /= ell_T;
    val += P.e;
  }
  int k = 0;
  while (true) {
    if (!InRowHermiteLattice(PrimeIdealPowerHNF(ord, P, k + 1), num)) {
      return val + k;
    }
    k++;
  }
}

/*
  The primes of O_E above ell.
 */
template <typename T, typename Tint>
std::vector<PrimeIdeal<Tint>> PrimeIdealsAbove(NumberFieldOrder<T, Tint> const &ord,
                                             Tint const &ell) {
  int d = ord.deg;
  // the decomposition is computed in the algebra O_E / ell O_E
  T_small_prime ell_u = UniversalScalarConversion<T_small_prime, Tint>(ell);
  PrimeField const F_ell_u{ell_u};
  // the algebra O_E / ell O_E on the basis e of the order: e_a e_b has
  // the coordinates ord.mult[a](b, .), the unit is e_0
  size_t d_s = UniversalScalarConversion<size_t, int>(d);
  std::vector<ModVector> table(d_s * d_s, ModVector(d_s));
  for (int a = 0; a < d; a++) {
    for (int b = 0; b < d; b++) {
      for (int c = 0; c < d; c++) {
        table[UniversalScalarConversion<size_t, int>(a * d + b)]
             [UniversalScalarConversion<size_t, int>(c)] =
            ResModOf(ord.mult[a](b, c), ell_u);
      }
    }
  }
  ModVector one(d_s, 0);
  one[0] = 1;
  StructureConstantAlgebra<PrimeField> const A =
      MakeStructureConstantAlgebra(F_ell_u, d_s, std::move(table), std::move(one));
  // the radical: the kernel of the Frobenius power
  uint64_t qj = ell_u;
  while (qj < UniversalScalarConversion<uint64_t, int>(d)) {
    qj *= ell_u;
  }
  std::vector<ModVector> frob;
  for (int a = 0; a < d; a++) {
    ModVector ea = AlgebraBasisElement(a, A);
    frob.push_back(EPow(ea, qj, A));
  }
  MyMatrix<Tint> Rad = NullspaceMatMod(RowsToMatrix<Tint>(frob, d), ell);
  int dim_ss = d - UniversalScalarConversion<int, Eigen::Index>(Rad.rows());
  std::vector<ModVector> rad_rows;
  for (int i = 0; i < Rad.rows(); i++) {
    ModVector r(d);
    for (int a = 0; a < d; a++) {
      r[a] = ResModOf(Rad(i, a), ell_u);
    }
    rad_rows.push_back(r);
  }
  auto rank_of = [&](std::vector<ModVector> const &rows) -> int {
    if (rows.empty()) {
      return 0;
    }
    return UniversalScalarConversion<int, size_t>(rows.size()) -
           UniversalScalarConversion<int, Eigen::Index>(
               NullspaceMatMod(RowsToMatrix<Tint>(rows, d), ell).rows());
  };
  // the dimension of eps A / eps R, for an idempotent eps
  auto ss_dim = [&](ModVector const &eps) -> int {
    std::vector<ModVector> rows_r;
    for (auto const &r : rad_rows) {
      rows_r.push_back(EMul(eps, r, A));
    }
    std::vector<ModVector> rows = rows_r;
    for (int a = 0; a < d; a++) {
      rows.push_back(EMul(eps, AlgebraBasisElement(a, A), A));
    }
    return rank_of(rows) - rank_of(rows_r);
  };
  // the minimal polynomial of z eps in the algebra eps A (of unit eps)
  auto min_poly = [&](ModVector const &eps, ModVector const &z) -> PolyQ {
    std::vector<ModVector> pows{eps};
    while (true) {
      pows.push_back(EMul(pows.back(), z, A));
      MyMatrix<Tint> NSP =
          NullspaceMatMod(RowsToMatrix<Tint>(pows, d), ell);
      if (NSP.rows() > 0) {
        int k = UniversalScalarConversion<int, size_t>(pows.size()) - 1;
        T_residue inv = EInv(ResModOf(NSP(0, k), ell_u), F_ell_u);
        std::vector<T_residue> c(k + 1);
        for (int i = 0; i <= k; i++) {
          c[i] = EMul(ResModOf(NSP(0, i), ell_u), inv, F_ell_u);
        }
        return PolyFromCoeffs(std::move(c), MakePolyRingQ(ell_u));
      }
    }
  };
  // the idempotent of the g-primary part of F_ell[z eps] in eps A
  auto primary_idempotent = [&](ModVector const &eps, ModVector const &z,
                                PolyQ const &mu, PolyQ const &g,
                                int mult) -> ModVector {
    PolyRingQ R = MakePolyRingQ(ell_u);
    PolyQ gk = EPow(g, UniversalScalarConversion<uint64_t, int>(mult), R);
    PolyQ rest = PolyDivRem(mu, gk, R).quo;
    PolyQ u = EMul(rest, PolyInverseMod(PolyRem(rest, gk, R), gk, R), R);
    return EMul(eps, AlgebraEvalPolynomial(u, z, A), A);
  };
  // The candidates come from a linear congruential generator of fixed seed,
  // so that every process of an MPI computation gets the same primes, in
  // the same order, and the same line spaces.
  uint64_t state = 0x9E3779B97F4A7C15ULL;
  auto next_z = [&]() -> ModVector {
    ModVector z(d);
    for (int a = 0; a < d; a++) {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      z[a] = (state >> 33) % ell_u;
    }
    return z;
  };
  // the prime of the primitive idempotent eps of A / R, whose residue field
  // is F_ell[z eps] = F_ell[x] / g
  auto make_prime = [&](ModVector const &eps, ModVector const &z,
                        PolyQ const &g) -> PrimeIdeal<Tint> {
    MyVector<Tint> z_lift(d);
    for (int a = 0; a < d; a++) {
      z_lift(a) = UniversalScalarConversion<Tint, T_residue>(z[a]);
    }
    // eps A, of dimension e f
    std::vector<ModVector> rows;
    for (int a = 0; a < d; a++) {
      rows.push_back(EMul(eps, AlgebraBasisElement(a, A), A));
    }
    int dim_loc = rank_of(rows);
    PrimeIdeal<Tint> P;
    P.ell = ell;
    P.f = g.degree();
    P.e = dim_loc / P.f;
    P.F = MakeFiniteField(ell_u, g);
    P.z = z_lift;
    // eps R, then the residues: a eps = sum_k c_k z^k eps + (eps R)
    std::vector<ModVector> eps_rad;
    for (auto const &r : rad_rows) {
      eps_rad.push_back(EMul(eps, r, A));
    }
    std::vector<ModVector> zk_eps;
    ModVector zk = EOne(A);
    for (int k = 0; k < P.f; k++) {
      zk_eps.push_back(EMul(zk, eps, A));
      zk = EMul(zk, z, A);
    }
    for (int a = 0; a < d; a++) {
      ModVector ea = AlgebraBasisElement(a, A);
      std::vector<ModVector> sys = zk_eps;
      for (auto &r : eps_rad) {
        sys.push_back(r);
      }
      sys.push_back(EMul(ea, eps, A));
      MyMatrix<Tint> NSP =
          NullspaceMatMod(RowsToMatrix<Tint>(sys, d), ell);
      int last = UniversalScalarConversion<int, size_t>(sys.size()) - 1;
      std::optional<ModVector> coef;
      for (int i = 0; i < NSP.rows() && !coef; i++) {
        T_residue lv = ResModOf(NSP(i, last), ell_u);
        if (lv != 0) {
          T_residue inv = EInv(ENeg(lv, F_ell_u), F_ell_u);
          ModVector c(P.f);
          for (int k = 0; k < P.f; k++) {
            c[k] = EMul(ResModOf(NSP(i, k), ell_u), inv, F_ell_u);
          }
          coef = c;
        }
      }
#ifdef SANITY_CHECK_PRIME_IDEAL
      if (!coef) {
        std::cerr << "PRIMEIDEAL: no residue for a basis element\n";
        throw TerminalException{1};
      }
#endif
      P.res_basis.push_back(FqFromCoeffs(*coef, P.F));
    }
    // P: the kernel of the residue map, and ell O_E
    std::vector<ModVector> res_rows;
    for (int a = 0; a < d; a++) {
      ModVector r(P.f, 0);
      for (int k = 0; k < P.f; k++) {
        r[k] = P.res_basis[a].coeff(k);
      }
      res_rows.push_back(r);
    }
    MyMatrix<Tint> Ker =
        NullspaceMatMod(RowsToMatrix<Tint>(res_rows, P.f), ell);
    P.ideal = LatticeOfRowsModEll(Ker, ell);
    P.ideal_sq = OrderIdealProduct(ord, P.ideal, P.ideal);
    return P;
  };
  std::vector<PrimeIdeal<Tint>> l_prime;
  // the number of candidates z tried: by a single z, then block by block
  // (most z generate, so this is a safety net)
  int const max_iter = 1000;
  // First, one generator z of A / R: distinct irreducible factors of total
  // degree dim A / R in its minimal polynomial, one per prime.
  for (int iter = 0; iter < max_iter && l_prime.empty(); iter++) {
    ModVector z = next_z();
    PolyQ mu = min_poly(EOne(A), z);
    std::vector<PolyQFactor> fac =
        FactorModQWithMultiplicity(mu, MakePolyRingQ(ell_u));
    int tot = 0;
    for (auto &pr : fac) {
      tot += pr.factor.degree();
    }
    if (tot != dim_ss) {
      continue;
    }
    for (auto &[g, mult] : fac) {
      l_prime.push_back(
          make_prime(primary_idempotent(EOne(A), z, mu, g, mult), z, g));
    }
  }
  // There is none when more primes of residue degree f lie above ell than
  // there are monic irreducible polynomials of degree f over F_ell (2 in
  // Q(sqrt -7, sqrt 17), four primes of degree 1): the idempotents are then
  // refined block by block, each block with its own z, until each block of
  // A / R is a field generated by its z.
  if (l_prime.empty()) {
    std::vector<ModVector> open{EOne(A)};
    // a block that is a field: its idempotent eps, generated by z of
    // minimal polynomial g
    struct FieldBlock {
      ModVector eps;
      ModVector z;
      PolyQ g;
    };
    std::vector<FieldBlock> done;
    for (int iter = 0; iter < max_iter && !open.empty(); iter++) {
      ModVector z = next_z();
      std::vector<ModVector> next_open;
      for (auto const &eps : open) {
        PolyQ mu = min_poly(eps, z);
        std::vector<PolyQFactor> fac =
            FactorModQWithMultiplicity(mu, MakePolyRingQ(ell_u));
        for (auto &[g, mult] : fac) {
          ModVector sub = (fac.size() == 1)
                              ? eps
                              : primary_idempotent(eps, z, mu, g, mult);
          if (g.degree() == ss_dim(sub)) {
            done.push_back({sub, z, g});
          } else {
            next_open.push_back(sub);
          }
        }
      }
      open = next_open;
    }
#ifdef SANITY_CHECK_PRIME_IDEAL
    if (!open.empty()) {
      std::cerr << "PRIMEIDEAL: no splitting of O_E / rad modulo " << ell << "\n";
      throw TerminalException{1};
    }
#endif
    for (auto const &[eps, z, g] : done) {
      l_prime.push_back(make_prime(eps, z, g));
    }
  }
  // the conjugate primes and the types
  bool trivial_involution = EAutIsIdentity(ord.conj, ord);
  for (size_t i = 0; i < l_prime.size(); i++) {
    PrimeIdeal<Tint> &P = l_prime[i];
    std::optional<size_t> opt_j;
    for (size_t j = 0; j < l_prime.size() && !opt_j; j++) {
      bool all = true;
      for (int r = 0; r < P.ideal.rows() && all; r++) {
        MyVector<Tint> c = EApply(ord.conj, GetMatrixRow(P.ideal, r), ord);
        all = EIsZero(PrimeIdealResidue(l_prime[j], c), l_prime[j].F);
      }
      if (all) {
        opt_j = j;
      }
    }
#ifdef SANITY_CHECK_PRIME_IDEAL
    if (!opt_j) {
      std::cerr << "PRIMEIDEAL: the conjugate of a prime is not found\n";
      throw TerminalException{1};
    }
#endif
    P.conj_index = *opt_j;
    if (*opt_j == i) {
      // the residue x of z generates O_E / P, so the induced automorphism
      // is the Frobenius power k with x^(ell^k) = res(conj(z))
      FqElt x = PrimeIdealResidue(P, P.z);
      FqElt cx = PrimeIdealResidue(P, EApply(ord.conj, P.z, ord));
      for (int k = 0; k < P.f && !P.residue_conj; k++) {
        if (EApply(FrobeniusPower{k}, x, P.F) == cx) {
          P.residue_conj = FrobeniusPower{k};
        }
      }
#ifdef SANITY_CHECK_PRIME_IDEAL
      if (!P.residue_conj || !EAutIsInvolution(*P.residue_conj, P.F)) {
        std::cerr << "PRIMEIDEAL: the involution does not induce an "
                     "involution of the residue field\n";
        throw TerminalException{1};
      }
#endif
    }
    if (trivial_involution) {
      P.type = PrimeIdealType::Trivial;
    } else {
      // conj(P) = P is ramified over K_0 iff conj is trivial on O_E / P
      bool ramified = P.residue_conj &&
                      EAutIsIdentity(*P.residue_conj, P.F);
      P.type = PrimeTypeOverK0(*opt_j == i, ramified, P.f).type;
    }
    std::ostringstream os_name;
    os_name << "(" << ell << "," << i << ")";
    P.name = os_name.str();
  }
  return l_prime;
}

// clang-format off
#endif  // SRC_GENERA_PRIMEIDEAL_H_
// clang-format on
