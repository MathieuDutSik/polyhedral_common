// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MAXIMALORDERS_H_
#define SRC_GENERA_MAXIMALORDERS_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "MatrixCommutant.h"
#include "MAT_Matrix.h"
#include "MAT_MatrixInt.h"
#include "MAT_MatrixModPrime.h"
#include "MatrixUtilities.h"
#include <cstdint>
#include <optional>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_MAXIMAL_ORDERS
#endif

/*
  Maximal orders of the semisimple Q-algebras given by matrices (an order
  as a Z-basis of k x k rational matrices closed under the product), a
  construction on the number fields and the algebras of the
  representations:
  - MaximalOrderOfSpanAt, for any order, at one prime p: the overorders
    inside p^{-1} Lambda tried in p^{-1} Lambda / Lambda, of p^dim
    elements (a bound refuses the larger ones), the method of the
    algebras Z rho(G), which need not be commutative;
  - CommutativeMaximalOrder, for a commutative algebra (a number field, a
    product of them): Round 2 at each prime whose square divides the
    discriminant, polynomial in the dimension (checked against the search
    under SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE).
  The maximal orders of the quaternion algebras are in MassQuaternionic.h
  (QuatMaximalOrder, through the dual for the reduced trace).

  Where the semisimplicity is used (it is not simplicity: a product of
  fields or of matrix algebras is fine):
  - the existence of maximal orders. A non-semisimple algebra has a
    nonzero ideal J with J^2 = 0 (the last nonzero power of its radical);
    then the Lambda + p^{-k} (Lambda cap J) are orders for every k, there
    is no maximal order, and the search of MaximalOrderOfSpanAt does not
    end;
  - the discriminant of Round 2: the trace form of a Q-algebra is
    nondegenerate iff the algebra is semisimple (characteristic 0), so
    the discriminant is nonzero and its primes are those to treat. A zero
    discriminant would give no prime and return the input order; it is
    checked under SANITY_CHECK_MAXIMAL_ORDERS.
  The algebras met are semisimple: the number fields, and Q rho(G) for a
  finite group G (Maschke).

  References:
  - I. Reiner, Maximal Orders, London Math. Soc. Monographs 5, Academic
    Press, 1975. (Section 10, Corollary 10.4: the existence of maximal
    orders; Section 11, Corollary 11.2: maximality is local)
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Section 6.1: Definition 6.1.1, the p-radical and
    p-maximality; Theorem 6.1.3 (Pohst-Zassenhaus); Algorithm 6.1.8, Round 2)
 */

// A maximal order Lambda'_p at p of an algebra B containing the order
// Lambda: a Z-basis, and the least a with p^a Lambda' in Lambda.
template <typename T, typename Tint> struct MaximalOrderData {
  std::vector<MyMatrix<T>> basis;
  int a;
};

/*
  The default bound on the p^dim cosets of p^{-1} Lambda / Lambda that
  MaximalOrderOfSpanAt visits, one test of O(dim^3) products modulo p each:
  a bound on the time, not on the correctness. Beyond it the search gives
  nullopt, and its callers report that no complete search applies instead
  of returning a result that could miss something. At p = 2 it allows an
  order of dimension up to 26.
 */
constexpr size_t MAXIMAL_ORDER_MAX_COSETS = 100000000;

/*
  The bound of the comparison of Round 2 with MaximalOrderOfSpanAt under
  SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE: a check only, smaller than the
  bound of the computations so that it stays short; the primes beyond it
  are not compared.
 */
constexpr size_t MAXIMAL_ORDER_CHECK_MAX_COSETS = 1000000;

/*
  A maximal order Lambda'_p of B_p containing Lambda, the order spanned by
  mats (k x k matrices, e.g. the elements of G for Z rho(G)), as a Z-basis
  of Lambda + (p-power denominators), with a, p^a Lambda' in Lambda;
  nullopt when p^dim B is beyond max_elt.
 */
template <typename T, typename Tint>
std::optional<MaximalOrderData<T, Tint>>
MaximalOrderOfSpanAt(std::vector<MyMatrix<T>> const &mats, Tint const &p,
                     size_t max_elt) {
  int n = mats[0].rows();
  MyMatrix<T> Lam0 = GetZbasis(FlattenMatrices(mats));
  int dim = Lam0.rows();
  T p_T = UniversalScalarConversion<T, Tint>(p);
  // p^dim against max_elt in Tint, so that a large p gives nullopt
  if (dim > 0 && p > UniversalScalarConversion<Tint, size_t>(max_elt)) {
    return {};
  }
  // p <= max_elt: the residue arithmetic starts here
  T_small_prime p_u = UniversalScalarConversion<T_small_prime, Tint>(p);
  size_t n_elt = 1;
  for (int i = 0; i < dim; i++) {
    if (n_elt > max_elt / p_u) {
      return {};
    }
    n_elt *= p_u;
  }
  // the coordinates of rows of B (rational span of Lam0) in the basis Lam0,
  // and the volume of a lattice of B relative to Lam0
  MyMatrix<T> Lam0T = Lam0.transpose();
  MyMatrix<T> Pinv = Lam0T * Inverse(MyMatrix<T>(Lam0 * Lam0T));
  auto coords = [&](MyMatrix<T> const &S) -> MyMatrix<T> { return S * Pinv; };
  auto volume = [&](MyMatrix<T> const &S) -> T {
    return T_abs(DeterminantMat(coords(S)));
  };
  MyMatrix<T> Lam = Lam0;
  // the ring generated by the rows of S and the products, inside
  // p^{-1} Lam, or nullopt
  auto closure = [&](MyMatrix<T> S) -> std::optional<MyMatrix<T>> {
    MyMatrix<T> LamInv = Inverse(coords(Lam));
    while (true) {
      std::vector<MyMatrix<T>> mats = UnflattenMatrices(S, n);
      std::vector<MyMatrix<T>> prods = mats;
      for (auto const &x : mats) {
        for (auto const &y : mats) {
          prods.push_back(x * y);
        }
      }
      MyMatrix<T> S2 = GetZbasis(FlattenMatrices(prods));
      // inside p^{-1} Lam: p S2 Lam^{-1} integral
      MyMatrix<T> C = p_T * coords(S2) * LamInv;
      if (!IsIntegralMatrix(C)) {
        return {};
      }
      if (volume(S2) == volume(S)) {
        return S2;
      }
      S = S2;
    }
  };
  bool changed = true;
  while (changed) {
    changed = false;
    // a necessary condition on x = y / p: y Lam y in p Lam, the quadratic
    // forms sum_{j,k} c_j c_k [b_j b_i b_k] modulo p (Lam a ring: integral
    // coordinates)
    std::vector<MyMatrix<T>> bas = UnflattenMatrices(Lam, n);
    MyMatrix<T> LamCoordInv = Inverse(coords(Lam));
    // tri[(j * dim + i) * dim + k] = coordinates of b_j b_i b_k mod p
    std::vector<ModVector> tri(dim * dim * dim);
    for (int j = 0; j < dim; j++) {
      for (int i = 0; i < dim; i++) {
        MyMatrix<T> ji = bas[j] * bas[i];
        for (int k = 0; k < dim; k++) {
          MyMatrix<T> prod = ji * bas[k];
          MyMatrix<T> fl = FlattenMatrices(std::vector<MyMatrix<T>>{prod});
          MyMatrix<T> co = coords(fl) * LamCoordInv;
          ModVector v(dim);
          for (int u = 0; u < dim; u++) {
            v[u] = ResModOf(UniversalScalarConversion<Tint, T>(co(0, u)), p_u);
          }
          tri[(j * dim + i) * dim + k] = v;
        }
      }
    }
    auto passes = [&](ModVector const &c) -> bool {
      for (int i = 0; i < dim; i++) {
        ModVector acc(dim, 0);
        for (int j = 0; j < dim; j++) {
          if (c[j] == 0) {
            continue;
          }
          for (int k = 0; k < dim; k++) {
            if (c[k] == 0) {
              continue;
            }
            T_residue f = ResMul(c[j], c[k], p_u);
            ModVector const &t = tri[(j * dim + i) * dim + k];
            for (int u = 0; u < dim; u++) {
              acc[u] = ResAdd(acc[u], ResMul(f, t[u], p_u), p_u);
            }
          }
        }
        for (int u = 0; u < dim; u++) {
          if (acc[u] != 0) {
            return false;
          }
        }
      }
      return true;
    };
    ModVector c(dim, 0);
    for (size_t idx = 1; idx < n_elt && !changed; idx++) {
      size_t x = idx;
      int lead = -1;
      for (int i = 0; i < dim; i++) {
        c[i] = x % p_u;
        x /= p_u;
        if (c[i] != 0 && lead < 0) {
          lead = i;
        }
      }
      // up to the scalars, and the cheap condition first
      if (c[lead] != 1 || !passes(c)) {
        continue;
      }
      MyMatrix<T> S(dim + 1, n * n);
      for (int i = 0; i < dim; i++) {
        S.row(i) = Lam.row(i);
      }
      for (int j = 0; j < n * n; j++) {
        T v(0);
        for (int i = 0; i < dim; i++) {
          v += UniversalScalarConversion<T, T_residue>(c[i]) * Lam(i, j);
        }
        S(dim, j) = v / p_T;
      }
      std::optional<MyMatrix<T>> opt = closure(GetZbasis(S));
      if (opt && volume(*opt) < volume(Lam)) {
        Lam = *opt;
        changed = true;
      }
    }
  }
  // a: p^a Lam in Lam0
  MyMatrix<T> C = coords(Lam);
  int a = 0;
  while (!IsIntegralMatrix(C)) {
    C *= p_T;
    a++;
  }
  return MaximalOrderData<T, Tint>{UnflattenMatrices(Lam, n), a};
}

/*
  The maximal order of a commutative Q-algebra E (a field) given by a
  Z-basis O of an order (k x k integral matrices), by Round 2 at each p
  with p^2 dividing the discriminant: I the p-radical, the kernel of the
  Frobenius x -> x^q (q = p^j >= rank) on O / pO, which is additive, and
  O' = {x in E : x I subset I}, contained in p^{-1} O; O is p-maximal when
  O' = O. The elements are coordinate vectors on the given basis O, with
  its integral structure constants.
 */
template <typename T, typename Tint>
std::vector<MyMatrix<T>>
CommutativeMaximalOrder(std::vector<MyMatrix<T>> const &O0) {
  int n = UniversalScalarConversion<int, size_t>(O0.size());
  MyMatrix<T> F = FlattenMatrices(O0);
  auto coords0 = [&](MyMatrix<T> const &Y) -> MyVector<T> {
    std::optional<MyVector<T>> s = MatrixCoordinates(F, Y);
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
    if (!s) {
      std::cerr << "MAX_ORDER: a product is not in the algebra\n";
      throw TerminalException{1};
    }
#endif
    return *s;
  };
  // the structure constants on O0: e_i e_j = sum_l C0[i][j](l) e_l
  std::vector<std::vector<MyVector<T>>> C0(n, std::vector<MyVector<T>>(n));
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      C0[i][j] = coords0(MyMatrix<T>(O0[i] * O0[j]));
    }
  }
  auto mult = [&](MyVector<T> const &a, MyVector<T> const &b) -> MyVector<T> {
    MyVector<T> c = ZeroVector<T>(n);
    for (int i = 0; i < n; i++) {
      if (a(i) != 0) {
        for (int j = 0; j < n; j++) {
          if (b(j) != 0) {
            c += a(i) * b(j) * C0[i][j];
          }
        }
      }
    }
    return c;
  };
  // the current order: rows of Bo, coordinates on O0
  MyMatrix<T> Bo = IdentityMat<T>(n);
  // the discriminant of the trace form of O0
  T D = T_abs(TraceGramDeterminant(O0));
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
  if (D == 0) {
    std::cerr << "MAX_ORDER: the discriminant is zero, the algebra is not "
                 "semisimple\n";
    throw TerminalException{1};
  }
#endif
  std::vector<Tint> primes;
  {
    Tint num = GetNumerator_z(D);
    if (num > 1) {
      for (auto const &[q, mult_q] : FactorsIntMap(num)) {
        if (mult_q >= 2) {
          primes.push_back(q);
        }
      }
    }
  }
  for (Tint const &p : primes) {
    // residues modulo p: p below 2^64, a ConversionError otherwise
    T_small_prime pu = UniversalScalarConversion<T_small_prime, Tint>(p);
    T pT = UniversalScalarConversion<T, Tint>(p);
    while (true) {
      MyMatrix<T> Boinv = Inverse(Bo);
      auto row = [&](int i) -> MyVector<T> { return GetMatrixRow(Bo, i); };
      auto in_basis = [&](MyVector<T> const &a, MyMatrix<T> const &Binv) -> MyVector<T> {
        return Binv.transpose() * a;
      };
      // the Frobenius on O / p O, x^q by squarings, reduced modulo p O to
      // keep the entries small
      uint64_t q = pu;
      while (q < UniversalScalarConversion<uint64_t, int>(n)) {
        q *= pu;
      }
      auto reduce = [&](MyVector<T> const &y) -> MyVector<T> {
        MyVector<T> cy = in_basis(y, Boinv);
        for (int l = 0; l < n; l++) {
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
          if (!IsInteger(cy(l))) {
            std::cerr << "MAX_ORDER: the order is not closed\n";
            throw TerminalException{1};
          }
#endif
          cy(l) = UniversalScalarConversion<T, T_residue>(
              ResModOf(GetNumerator_z(cy(l)), pu));
        }
        return Bo.transpose() * cy;
      };
      ModMatrix Frob(n, n);
      for (int i = 0; i < n; i++) {
        MyVector<T> x = row(i);
        MyVector<T> y = x;
        MyVector<T> base = x;
        for (uint64_t e = q - 1; e > 0; e >>= 1) {
          if (e & 1) {
            y = reduce(mult(y, base));
          }
          if (e > 1) {
            base = reduce(mult(base, base));
          }
        }
        MyVector<T> cy = in_basis(y, Boinv);
        for (int l = 0; l < n; l++) {
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
          if (!IsInteger(cy(l))) {
            std::cerr << "MAX_ORDER: the order is not closed\n";
            throw TerminalException{1};
          }
#endif
          Frob(i, l) = ResModOf(GetNumerator_z(cy(l)), pu);
        }
      }
      // the radical: the a with sum_i a_i x_i^q = 0 mod p
      ModMatrix rad = LeftNullspaceModP(Frob, pu);
      std::vector<MyVector<T>> gensI;
      for (int t = 0; t < rad.rows(); t++) {
        MyVector<T> a = ZeroVector<T>(n);
        for (int i = 0; i < n; i++) {
          a += UniversalScalarConversion<T, T_residue>(rad(t, i)) * row(i);
        }
        gensI.push_back(a);
      }
      for (int i = 0; i < n; i++) {
        gensI.push_back(MyVector<T>(pT * row(i)));
      }
      MyMatrix<T> BI = GetZbasis(MatrixFromVectorFamily(gensI));
      MyMatrix<T> BIinv = Inverse(BI);
      // the a modulo p with (sum a_i x_i) y in p I for the basis y of I
      ModMatrix Cond(n, n * n);
      for (int i = 0; i < n; i++) {
        for (int t = 0; t < n; t++) {
          MyVector<T> c = in_basis(mult(row(i), GetMatrixRow(BI, t)), BIinv);
          for (int l = 0; l < n; l++) {
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
            if (!IsInteger(c(l))) {
              std::cerr << "MAX_ORDER: O I is not in I\n";
              throw TerminalException{1};
            }
#endif
            Cond(i, t * n + l) = ResModOf(GetNumerator_z(c(l)), pu);
          }
        }
      }
      ModMatrix ker = LeftNullspaceModP(Cond, pu);
      if (ker.rows() == 0) {
        break;
      }
      MyMatrix<T> Gn(n + ker.rows(), n);
      for (int i = 0; i < n; i++) {
        for (int l = 0; l < n; l++) {
          Gn(i, l) = Bo(i, l);
        }
      }
      for (int t = 0; t < ker.rows(); t++) {
        MyVector<T> a = ZeroVector<T>(n);
        for (int i = 0; i < n; i++) {
          a += UniversalScalarConversion<T, T_residue>(ker(t, i)) * row(i);
        }
        for (int l = 0; l < n; l++) {
          Gn(n + t, l) = a(l) / pT;
        }
      }
      MyMatrix<T> Bnew = GetZbasis(Gn);
      if (T_abs(DeterminantMat(Bnew)) == T_abs(DeterminantMat(Bo))) {
        break;
      }
      Bo = Bnew;
    }
  }
  std::vector<MyMatrix<T>> res = CombinationsOfBasis(Bo, O0);
#ifdef SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE
  // the discriminant against the search of MaximalOrderOfSpanAt, prime by
  // prime from O0, when p^n is small enough to search
  {
    std::cerr << "MAX_ORDER: SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE, "
                 "Round 2 against the search\n";
    auto disc_of = [&](std::vector<MyMatrix<T>> const &O) -> T {
      return T_abs(TraceGramDeterminant(O));
    };
    std::vector<MyMatrix<T>> Os = O0;
    bool searched = true;
    for (Tint const &p : primes) {
      std::optional<MaximalOrderData<T, Tint>> opt =
          MaximalOrderOfSpanAt<T, Tint>(Os, p, MAXIMAL_ORDER_CHECK_MAX_COSETS);
      if (!opt) {
        searched = false;
        break;
      }
      Os = opt->basis;
    }
    if (searched && disc_of(Os) != disc_of(res)) {
      std::cerr << "MAX_ORDER: Round 2 and the search give discriminants "
                << disc_of(res) << " and " << disc_of(Os) << "\n";
      throw TerminalException{1};
    }
    std::cerr << "MAX_ORDER: SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE, done\n";
  }
#endif
  return res;
}

// clang-format off
#endif  // SRC_GENERA_MAXIMALORDERS_H_
// clang-format on
