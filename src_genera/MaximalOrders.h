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
  - MaximalOrderOfSpanRadicalAt, for any order, at one prime p: the
    radical idealizers, then the idealizers of the maximal ideals above
    the radical, polynomial in the dimension; the method of the algebras
    Z rho(G), which need not be commutative;
  - MaximalOrderOfSpanAt, the same by a search: the overorders inside
    p^{-1} Lambda tried in p^{-1} Lambda / Lambda, of p^dim elements (a
    bound refuses the larger ones), the check of the two others under
    SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE;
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
    orders; Section 11, Corollary 11.2: maximality is local; Sections 39
    and 40: the hereditary orders, the radical idealizer, the overorders
    of a hereditary order)
  - A. M. Cohen, G. Ivanyos and D. B. Wales, Finding the radical of an
    algebra of linear transformations, J. Pure Appl. Algebra 117/118
    (1997), 177-193. (the radical in characteristic p)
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
  The bound of the comparisons of Round 2 and of the radical idealizers
  with MaximalOrderOfSpanAt under SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE,
  on the p^dim cosets the search visits: a check only, so that it stays
  short; the primes beyond it are not compared.
 */
constexpr size_t MAXIMAL_ORDER_CHECK_MAX_COSETS = 1000000;

/*
  A maximal order Lambda'_p of B_p containing Lambda, the order spanned by
  mats (k x k matrices, e.g. the elements of G for Z rho(G)), as a Z-basis
  of Lambda + (p-power denominators), with a, p^a Lambda' in Lambda;
  nullopt when p^dim B is beyond max_elt. If Lambda is not maximal,
  Lambda + p^{a-1} Lambda' (Lambda' maximal containing it, p^a Lambda' in
  Lambda, a >= 1 minimal) is a ring between Lambda and p^{-1} Lambda, so
  some x in p^{-1} Lambda generates with Lambda a ring inside
  p^{-1} Lambda, larger than Lambda; and none exists once Lambda is
  maximal.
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
  The structure constants of the Q-algebra spanned by a Z-basis O0 of
  matrices closed under the product, e_i e_j = sum_l C[i][j](l) e_l: the
  elements are the coordinate vectors on O0.
 */
template <typename T> struct AlgebraOnBasis {
  int dim;
  std::vector<std::vector<MyVector<T>>> C;
  MyVector<T> mult(MyVector<T> const &a, MyVector<T> const &b) const {
    MyVector<T> c = ZeroVector<T>(dim);
    for (int i = 0; i < dim; i++) {
      if (a(i) != 0) {
        for (int j = 0; j < dim; j++) {
          if (b(j) != 0) {
            c += a(i) * b(j) * C[i][j];
          }
        }
      }
    }
    return c;
  }
};

template <typename T>
AlgebraOnBasis<T> AlgebraOfBasis(std::vector<MyMatrix<T>> const &O0) {
  int n = UniversalScalarConversion<int, size_t>(O0.size());
  MyMatrix<T> F = FlattenMatrices(O0);
  AlgebraOnBasis<T> alg{n, std::vector<std::vector<MyVector<T>>>(
                               n, std::vector<MyVector<T>>(n))};
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      std::optional<MyVector<T>> s =
          MatrixCoordinates(F, MyMatrix<T>(O0[i] * O0[j]));
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
      if (!s) {
        std::cerr << "MAX_ORDER: a product is not in the algebra\n";
        throw TerminalException{1};
      }
#endif
      alg.C[i][j] = *s;
    }
  }
  return alg;
}

/*
  The left idealizer {x in p^{-1} Lambda : x I in I} (left true) or the
  right one {x in p^{-1} Lambda : I x in I} of a lattice I with
  p Lambda in I in Lambda, for an order Lambda of alg: the rows of Bo
  (Lambda) and BI (I) are coordinates on the basis of alg. With x = y / p,
  y in Lambda, the condition is y I in p I, linear in y modulo p. For a
  two-sided ideal I it is an order containing Lambda. Its basis (rows).
 */
template <typename T>
MyMatrix<T> IdealizerAt(AlgebraOnBasis<T> const &alg, MyMatrix<T> const &Bo,
                        MyMatrix<T> const &BI, T_small_prime pu, bool left) {
  int n = alg.dim;
  T pT = UniversalScalarConversion<T, T_small_prime>(pu);
  MyMatrix<T> BIinvT = MyMatrix<T>(Inverse(BI).transpose());
  ModMatrix Cond(n, n * n);
  for (int i = 0; i < n; i++) {
    MyVector<T> x = GetMatrixRow(Bo, i);
    for (int t = 0; t < n; t++) {
      MyVector<T> y = GetMatrixRow(BI, t);
      MyVector<T> c = BIinvT * (left ? alg.mult(x, y) : alg.mult(y, x));
      for (int l = 0; l < n; l++) {
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
        if (!IsInteger(c(l))) {
          std::cerr << "MAX_ORDER: Lambda I or I Lambda is not in I\n";
          throw TerminalException{1};
        }
#endif
        Cond(i, t * n + l) = ResModOf(GetNumerator_z(c(l)), pu);
      }
    }
  }
  ModMatrix ker = LeftNullspaceModP(Cond, pu);
  MyMatrix<T> Gn(n + ker.rows(), n);
  Gn.topRows(n) = Bo;
  for (int t = 0; t < ker.rows(); t++) {
    MyVector<T> a = ZeroVector<T>(n);
    for (int i = 0; i < n; i++) {
      a += UniversalScalarConversion<T, T_residue>(ker(t, i)) *
           GetMatrixRow(Bo, i);
    }
    for (int l = 0; l < n; l++) {
      Gn(n + t, l) = a(l) / pT;
    }
  }
  return GetZbasis(Gn);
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
  AlgebraOnBasis<T> alg = AlgebraOfBasis(O0);
  auto mult = [&](MyVector<T> const &a, MyVector<T> const &b) -> MyVector<T> {
    return alg.mult(a, b);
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
      // O' = {x in p^{-1} O : x I in I}
      MyMatrix<T> Bnew = IdealizerAt(alg, Bo, BI, pu, true);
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

/*
  An order Lambda of alg (rows Bo, coordinates on the basis of alg) modulo
  p: the structure constants on Bo, integral, as residues (Cp) and as
  integers (L[i], the matrix of the left multiplication by the i-th
  basis element, L[i](l, k) = C[i][k](l)), and the unit.
 */
// The row r of a matrix of residues, as a vector.
inline ModVector ModRow(ModMatrix const &X, int r) {
  ModVector v(X.cols());
  for (int l = 0; l < X.cols(); l++) {
    v[l] = X(r, l);
  }
  return v;
}

template <typename Tint> struct OrderModP {
  int dim;
  T_small_prime p;
  std::vector<std::vector<ModVector>> Cp;
  std::vector<MyMatrix<Tint>> L;
  ModVector one;
  ModVector mult(ModVector const &a, ModVector const &b) const {
    ModVector c(dim, 0);
    for (int i = 0; i < dim; i++) {
      if (a[i] != 0) {
        for (int j = 0; j < dim; j++) {
          if (b[j] != 0) {
            T_residue f = ResMul(a[i], b[j], p);
            for (int l = 0; l < dim; l++) {
              c[l] = ResAdd(c[l], ResMul(f, Cp[i][j][l], p), p);
            }
          }
        }
      }
    }
    return c;
  }
  ModVector power(ModVector const &a, uint64_t e) const {
    ModVector res = one;
    ModVector base = a;
    for (; e > 0; e >>= 1) {
      if (e & 1) {
        res = mult(res, base);
      }
      if (e > 1) {
        base = mult(base, base);
      }
    }
    return res;
  }
};

template <typename T, typename Tint>
OrderModP<Tint> OrderModPOf(AlgebraOnBasis<T> const &alg,
                            MyMatrix<T> const &Bo, MyVector<T> const &one0,
                            T_small_prime pu) {
  int n = alg.dim;
  MyMatrix<T> BoinvT = MyMatrix<T>(Inverse(Bo).transpose());
  OrderModP<Tint> om{n, pu, std::vector<std::vector<ModVector>>(
                                n, std::vector<ModVector>(n)),
                     std::vector<MyMatrix<Tint>>(n, MyMatrix<Tint>(n, n)),
                     ModVector(n, 0)};
  for (int i = 0; i < n; i++) {
    for (int k = 0; k < n; k++) {
      MyVector<T> c =
          BoinvT * alg.mult(GetMatrixRow(Bo, i), GetMatrixRow(Bo, k));
      om.Cp[i][k] = ModVector(n, 0);
      for (int l = 0; l < n; l++) {
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
        if (!IsInteger(c(l))) {
          std::cerr << "MAX_ORDER: the order is not closed\n";
          throw TerminalException{1};
        }
#endif
        Tint v = GetNumerator_z(c(l));
        om.L[i](l, k) = v;
        om.Cp[i][k][l] = ResModOf(v, pu);
      }
    }
  }
  MyVector<T> c1 = BoinvT * one0;
  for (int l = 0; l < n; l++) {
    om.one[l] = ResModOf(GetNumerator_z(c1(l)), pu);
  }
  return om;
}

/*
  The radical of A = Lambda / p Lambda, the rows of the result (F_p
  coordinates on the basis of Lambda), by Cohen, Ivanyos and Wales, in the
  regular representation of A (faithful, of dimension n): I_{-1} = A and
  I_j = {x in I_{j-1} : g_j(x y) = 0 for all y in A}, with
  g_j(x) = Tr(L(x~)^{p^j}) / p^j mod p for an integral lift x~ of x, a
  linear form on I_{j-1}; then rad A = I_l, p^l <= n < p^{l+1}.
 */
template <typename Tint>
ModMatrix RadicalOfOrderModP(OrderModP<Tint> const &om) {
  int n = om.dim;
  T_small_prime pu = om.p;
  Tint p_T = UniversalScalarConversion<Tint, T_small_prime>(pu);
  ModMatrix K = ModMatrixIdentity(n);
  Tint pj(1);
  // pj = p^j for the j = 0, ..., l
  while (pj <= UniversalScalarConversion<Tint, int>(n)) {
    Tint q = pj * p_T;
    auto reduce = [&](MyMatrix<Tint> &X) -> void {
      for (int u = 0; u < n; u++) {
        for (int v = 0; v < n; v++) {
          X(u, v) = ResInt(X(u, v), q);
        }
      }
    };
    // the trace of the p^j-th power modulo q = p^{j+1}, divided by p^j
    auto g = [&](ModVector const &w) -> T_residue {
      MyMatrix<Tint> X = ZeroMatrix<Tint>(n, n);
      for (int i = 0; i < n; i++) {
        if (w[i] != 0) {
          X += UniversalScalarConversion<Tint, T_residue>(w[i]) * om.L[i];
        }
      }
      reduce(X);
      for (Tint e(1); e < pj; e *= p_T) {
        // X^p, p - 1 products
        MyMatrix<Tint> Y = X;
        for (T_small_prime k = 1; k < pu; k++) {
          Y = Y * X;
          reduce(Y);
        }
        X = Y;
      }
      Tint tr(0);
      for (int u = 0; u < n; u++) {
        tr += X(u, u);
      }
      tr = ResInt(tr, q);
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
      if (ResInt(tr, pj) != 0) {
        std::cerr << "MAX_ORDER: the trace of a p^j-th power is not "
                     "divisible by p^j\n";
        throw TerminalException{1};
      }
#endif
      return ResModOf(Tint(tr / pj), pu);
    };
    ModMatrix G(K.rows(), n);
    for (int r = 0; r < K.rows(); r++) {
      ModVector x = ModRow(K, r);
      for (int m = 0; m < n; m++) {
        ModVector e(n, 0);
        e[m] = 1;
        G(r, m) = g(om.mult(x, e));
      }
    }
    ModMatrix ker = LeftNullspaceModP(G, pu);
    K = ModMatrixProduct(ker, K, pu);
    pj *= p_T;
  }
  return K;
}

/*
  The maximal two-sided ideals of A = Lambda / p Lambda (rows of F_p
  coordinates on the basis of Lambda), given its radical J, when A / J is
  not simple: the kernels of the projections of A / J onto its simple
  components, M_i = J + (1 - e_i) A for the primitive central idempotents
  e_i of A / J. They are those of the center Z of A / J, a product of
  finite fields: in the subalgebra {z : z^p = z} of Z, F_p^r for r
  components, an element z splits an idempotent e into the
  e (1 - (z - c)^{p-1}), c in F_p. Empty when A / J is simple.
 */
template <typename Tint>
std::vector<ModMatrix> MaximalIdealsModP(OrderModP<Tint> const &om,
                                         ModMatrix const &J) {
  int n = om.dim;
  T_small_prime pu = om.p;
  // x in J iff x NJ^T = 0
  ModMatrix NJ = LeftNullspaceModP(MyMatrix<T_residue>(J.transpose()), pu);
  int c = NJ.rows();
  auto modJ = [&](ModVector const &x) -> ModVector {
    ModVector y(c, 0);
    for (int t = 0; t < c; t++) {
      for (int l = 0; l < n; l++) {
        y[t] = ResAdd(y[t], ResMul(x[l], NJ(t, l), pu), pu);
      }
    }
    return y;
  };
  auto in_J = [&](ModVector const &x) -> bool {
    for (T_residue v : modJ(x)) {
      if (v != 0) {
        return false;
      }
    }
    return true;
  };
  auto unit = [&](int m) -> ModVector {
    ModVector e(n, 0);
    e[m] = 1;
    return e;
  };
  // the center of A / J: x b - b x in J for the basis b
  ModMatrix Cc(n, n * c);
  for (int i = 0; i < n; i++) {
    for (int m = 0; m < n; m++) {
      ModVector xb = om.mult(unit(i), unit(m));
      ModVector bx = om.mult(unit(m), unit(i));
      ModVector d(n);
      for (int l = 0; l < n; l++) {
        d[l] = ResSub(xb[l], bx[l], pu);
      }
      ModVector y = modJ(d);
      for (int t = 0; t < c; t++) {
        Cc(i, m * c + t) = y[t];
      }
    }
  }
  ModMatrix Z = LeftNullspaceModP(Cc, pu);
  // the z of Z with z^p - z in J, the Frobenius being additive on Z mod J
  ModMatrix Fr(Z.rows(), c);
  for (int r = 0; r < Z.rows(); r++) {
    ModVector z = ModRow(Z, r);
    ModVector zp = om.power(z, pu);
    ModVector d(n);
    for (int l = 0; l < n; l++) {
      d[l] = ResSub(zp[l], z[l], pu);
    }
    ModVector y = modJ(d);
    for (int t = 0; t < c; t++) {
      Fr(r, t) = y[t];
    }
  }
  ModMatrix Fix = ModMatrixProduct(LeftNullspaceModP(Fr, pu), Z, pu);
  int r_comp = UniversalScalarConversion<int, size_t>(
                   RankModPrime(Concatenate(Fix, J), pu)) -
               UniversalScalarConversion<int, size_t>(RankModPrime(J, pu));
  if (r_comp <= 1) {
    return {};
  }
  std::vector<ModVector> idem{om.one};
  for (int r = 0; r < Fix.rows(); r++) {
    ModVector z = ModRow(Fix, r);
    std::vector<ModVector> next;
    for (auto const &e : idem) {
      for (T_residue cst = 0; cst < pu; cst++) {
        ModVector d(n);
        for (int l = 0; l < n; l++) {
          d[l] = ResSub(z[l], ResMul(cst, om.one[l], pu), pu);
        }
        ModVector pw = om.power(d, pu - 1);
        ModVector f1(n);
        for (int l = 0; l < n; l++) {
          f1[l] = ResSub(om.one[l], pw[l], pu);
        }
        ModVector f = om.mult(e, f1);
        if (!in_J(f)) {
          next.push_back(f);
        }
      }
    }
    idem = next;
  }
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
  if (UniversalScalarConversion<int, size_t>(idem.size()) != r_comp) {
    std::cerr << "MAX_ORDER: " << idem.size() << " idempotents for "
              << r_comp << " simple components\n";
    throw TerminalException{1};
  }
#endif
  std::vector<ModMatrix> res;
  for (auto const &e : idem) {
    ModVector f(n);
    for (int l = 0; l < n; l++) {
      f[l] = ResSub(om.one[l], e[l], pu);
    }
    ModMatrix Mi = J;
    for (int m = 0; m < n; m++) {
      AppendModRow(Mi, om.mult(f, unit(m)));
    }
    res.push_back(ComputeRowSpaceModP(Mi, pu).basis);
  }
  return res;
}

/*
  A maximal order Lambda'_p at p containing the order Lambda spanned by
  mats (as MaximalOrderOfSpanAt, in polynomial time), by the radical
  idealizers (Reiner, Sections 39 and 40): while the left
  idealizer of the p-radical J is larger, take it; it ends at a
  hereditary order, then larger only through the idealizers of the
  maximal two-sided ideals above J (MaximalIdealsModP); none larger, the
  order is maximal at p.
 */
template <typename T, typename Tint>
MaximalOrderData<T, Tint>
MaximalOrderOfSpanRadicalAt(std::vector<MyMatrix<T>> const &mats,
                            Tint const &p) {
  int nm = mats[0].rows();
  std::vector<MyMatrix<T>> O0 =
      UnflattenMatrices(GetZbasis(FlattenMatrices(mats)), nm);
  AlgebraOnBasis<T> alg = AlgebraOfBasis(O0);
  int n = alg.dim;
  T_small_prime pu = UniversalScalarConversion<T_small_prime, Tint>(p);
  T pT = UniversalScalarConversion<T, Tint>(p);
  std::optional<MyVector<T>> opt_one = MatrixCoordinates(
      FlattenMatrices(O0), MyMatrix<T>(IdentityMat<T>(nm)));
#ifdef SANITY_CHECK_MAXIMAL_ORDERS
  if (!opt_one) {
    std::cerr << "MAX_ORDER: the identity is not in the order\n";
    throw TerminalException{1};
  }
#endif
  MyVector<T> one0 = *opt_one;
  MyMatrix<T> Bo = IdentityMat<T>(n);
  // the lattice of the rows U (modulo p, on Bo) and p Lambda
  auto lift = [&](ModMatrix const &U) -> MyMatrix<T> {
    MyMatrix<T> Gen(U.rows() + n, n);
    Gen.topRows(U.rows()) = UniversalMatrixConversion<T, T_residue>(U) * Bo;
    Gen.bottomRows(n) = pT * Bo;
    return GetZbasis(Gen);
  };
  auto larger = [&](MyMatrix<T> const &B) -> bool {
    return T_abs(DeterminantMat(B)) < T_abs(DeterminantMat(Bo));
  };
  while (true) {
    OrderModP<Tint> om = OrderModPOf<T, Tint>(alg, Bo, one0, pu);
    ModMatrix J = RadicalOfOrderModP(om);
    MyMatrix<T> B = IdealizerAt(alg, Bo, lift(J), pu, true);
    if (larger(B)) {
      Bo = B;
      continue;
    }
    bool found = false;
    for (auto const &Mi : MaximalIdealsModP(om, J)) {
      for (bool left : {true, false}) {
        B = IdealizerAt(alg, Bo, lift(Mi), pu, left);
        if (larger(B)) {
          found = true;
          break;
        }
      }
      if (found) {
        break;
      }
    }
    if (!found) {
      break;
    }
    Bo = B;
  }
  int a = 0;
  MyMatrix<T> C = Bo;
  while (!IsIntegralMatrix(C)) {
    C *= pT;
    a++;
  }
#ifdef SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE
  {
    std::cerr << "MAX_ORDER: SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE, the "
                 "radical idealizers against the search\n";
    std::optional<MaximalOrderData<T, Tint>> opt =
        MaximalOrderOfSpanAt<T, Tint>(mats, p, MAXIMAL_ORDER_CHECK_MAX_COSETS);
    if (opt) {
      MyMatrix<T> F0 = FlattenMatrices(O0);
      MyMatrix<T> Cs(n, n);
      for (int i = 0; i < n; i++) {
        Cs.row(i) = *MatrixCoordinates(F0, opt->basis[i]);
      }
      T v_search = T_abs(DeterminantMat(Cs));
      T v_rad = T_abs(DeterminantMat(Bo));
      if (v_search != v_rad) {
        std::cerr << "MAX_ORDER: the radical idealizers and the search give "
                     "the volumes "
                  << v_rad << " and " << v_search << "\n";
        throw TerminalException{1};
      }
    }
    std::cerr << "MAX_ORDER: SANITY_CHECK_MAXIMAL_ORDERS_EXTENSIVE, done\n";
  }
#endif
  return MaximalOrderData<T, Tint>{CombinationsOfBasis(Bo, O0), a};
}

// clang-format off
#endif  // SRC_GENERA_MAXIMALORDERS_H_
// clang-format on
