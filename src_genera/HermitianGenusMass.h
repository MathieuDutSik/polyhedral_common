// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENUSMASS_H_
#define SRC_GENERA_HERMITIANGENUSMASS_H_

// clang-format off
#include "PolynomialUtilities.h"
#include "HermitianGenusSeed.h"
#include "ClassicalGroupOrders.h"
#include "LocalFactorNonDyadic.h"
#include "MassQuadraticHeckeL.h"
#include "Valuation.h"
#include <algorithm>
#include <cstdint>
#include <functional>
#include <optional>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_HERMITIAN_GENUS_MASS
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_HERMITIAN_GENUS_MASS
#endif

/*
  The local factors of the mass of a genus of positive definite Hermitian
  lattices over the order O_E of any CM field (NumberFieldOrder.h), as local_factor
  of Hecke.jl (QuadForm/Herm/Mass.jl, after Gan-Hanke-Yu and Cho), from the
  local symbols of HermitianGenusSymbol.h. The mass is the standard mass
  times the product of the local factors at the primes of the symbol.

  At a prime p of K_0 that is not dyadic and ramified, the formula of
  HermitianLocalFactorNonDyadic (LocalFactorNonDyadic.h) on the Jordan
  blocks of the local symbol.

  At a dyadic ramified prime, the chain method of Hecke.jl: with the
  lattices whose norm has the p-valuation at least that of L (a-maximal for
  a = n(L)_p, which is the maximal integral case of Hecke.jl after its
  rescaling), the chain L = L_0 in L_1 in ... in L_k of overlattices M +
  P^{-1} x up to an a-maximal L_k gives the factor
  f_max prod_i #{M in L_{i+1} of index N(P), M ~ L_i} / #{N over L_i of
  index N(P), N ~ L_{i+1}}, the lattices compared by their local symbols
  (complete invariants), f_max the factor of a maximal lattice: 1/2 for an
  odd m, and when the discriminant of the space is not a norm (q^m - 1) /
  (2 q + 2) (ramified), 1 otherwise.

  References:
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language,
    ISSAC 2017, 157-164. (local_factor, the chain method)
  - W. T. Gan, J. P. Hanke and J.-K. Yu, On an exact mass formula of Shimura,
    Duke Math. J. 107 (2001), 103-133. (the local factors)
  - D. W. Hoffmann, On positive definite Hermitian forms, Manuscripta Math. 71
    (1991), 399-429. (Hermitian masses)
  - S. Cho, Group schemes and local densities of quadratic lattices in residue
    characteristic 2, Compos. Math. 151 (2015), 793-827. (the local factors)
  - T. Dokchitser, Computing special values of motivic L-functions, Experiment.
    Math. 13 (2004), 137-149. (the L-values by the functional equation)
 */

// The norm of the prime of K_0 under P: N(P) when p splits or ramifies,
// its square root when p is inert.
template <typename Tint> Tint HermK0Norm(PrimeIdeal<Tint> const &P) {
  int f = (P.type == PrimeIdealType::Inert) ? P.f / 2 : P.f;
  return MyPow<Tint>(P.ell, f);
}

template <typename T, typename Tint>
T HermLocalFactor(OrderLattice<T, Tint> const &L,
                  std::vector<PrimeIdeal<Tint>> const &l_prime, size_t i_P) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  PrimeIdeal<Tint> const &P = l_prime[i_P];
  int m = L.n() / ord.deg;
  T q = UniversalScalarConversion<T, Tint>(HermK0Norm(P));
  bool ram = P.type == PrimeIdealType::Ramified;
  auto disc_norm_class = [&]() -> int {
    // the discriminant (-1)^{m (m - 1) / 2} det of the space, in K_0
    return HermLocalNormClass(ord, l_prime, i_P,
                              ord.to_e(OrderLatticeDiscriminant(L, P.ell)));
  };
  if (ram && P.ell == 2) {
    // the chain method
    auto f_max = [&]() -> T {
      if (m % 2 == 1) {
        return T(1) / T(2);
      }
      if (disc_norm_class() == -1) {
        return (MyPow<T>(q, m) - 1) / (2 * q + 2);
      }
      return T(1);
    };
    int a = OrderLatticeNormValAt(L, P);
    int diff_val = HermDifferentVal(ord, l_prime, i_P);
    auto symbol = [&](MyMatrix<T> const &B) -> LocalSymbol {
      return LocalSymbolOfOrderLattice(OrderSublatticeOfBasis(L, B),
                                      l_prime, i_P);
    };
    auto same = [&](LocalSymbol const &x, LocalSymbol const &y) -> bool {
      return HermLocalSymbolEquivalent(x, y, true, true, diff_val);
    };
    MyMatrix<T> P_inv = PrimeIdealInverse(ord, P);
    MyMatrix<T> G_T = UniversalMatrixConversion<T, Tint>(L.G);
    auto admissible = [&](MyMatrix<T> const &B) -> bool {
      MyMatrix<T> G = B * G_T * B.transpose();
      if (!IsIntegralMatrix(G)) {
        return false;
      }
      return OrderLatticeNormValAt(OrderSublatticeOfBasis(L, B), P) >= a;
    };
    // the overlattices M + P^{-1} x of the lattice of basis B
    auto overlattices = [&](MyMatrix<T> const &B) -> std::vector<MyMatrix<T>> {
      OrderLattice<T, Tint> LB = OrderSublatticeOfBasis(L, B);
      OrderLineSpace ls = OrderLineSpaceOf(LB, P);
      std::vector<MyMatrix<T>> res;
      for (size_t idx = 0; idx < ls.n_line(); idx++) {
        MyVector<Tint> x = ls.line_vector<Tint>(idx);
        res.push_back(HermAddIdealTimes(LB, P_inv, x) * B);
      }
      return res;
    };
    auto sublattices = [&](MyMatrix<T> const &B) -> std::vector<MyMatrix<T>> {
      OrderLattice<T, Tint> LB = OrderSublatticeOfBasis(L, B);
      OrderLineSpace ls = OrderLineSpaceOf(LB, P);
      std::vector<MyMatrix<T>> res;
      for (size_t idx = 0; idx < ls.n_line(); idx++) {
        ModVector c = ProjectiveLineOfIndex(ls.m, ls.F.q, idx);
        res.push_back(HermHyperplaneSublattice(LB, ls, c) * B);
      }
      return res;
    };
    std::vector<MyMatrix<T>> chain{IdentityMat<T>(L.n())};
    while (true) {
      std::optional<MyMatrix<T>> next;
      for (auto const &Bn : overlattices(chain.back())) {
        if (admissible(Bn)) {
          next = Bn;
          break;
        }
      }
      if (!next) {
        break;
      }
      chain.push_back(*next);
    }
    T f = f_max();
    for (size_t i = 0; i + 1 < chain.size(); i++) {
      LocalSymbol si = symbol(chain[i]), sn = symbol(chain[i + 1]);
      size_t n_sub = 0, n_over = 0;
      for (auto const &B : sublattices(chain[i + 1])) {
        if (same(symbol(B), si)) {
          n_sub++;
        }
      }
      for (auto const &B : overlattices(chain[i])) {
        if (admissible(B) && same(symbol(B), sn)) {
          n_over++;
        }
      }
      f *= UniversalScalarConversion<T, size_t>(n_sub);
      f /= UniversalScalarConversion<T, size_t>(n_over);
    }
    return f;
  }
  LocalSymbol sym = LocalSymbolOfOrderLattice(L, l_prime, i_P);
  int neg_one = 1;
  if (ram) {
    MyVector<T> v = ZeroVector<T>(ord.deg);
    v(0) = -1;
    neg_one = HermLocalNormClass(ord, l_prime, i_P, v);
  }
  return HermitianLocalFactorNonDyadic<T>(P.type, sym.blocks, q, neg_one);
}

/*
  The product of the local factors of L at the primes of its genus symbol
  (the primes of GenusSymbolOfOrderLattice).
 */
template <typename T, typename Tint>
T HermLocalMass(OrderLattice<T, Tint> const &L,
                [[maybe_unused]] std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  Tint det = T_abs(DeterminantMat(L.G));
  std::set<Tint> l_ell{Tint(2)};
  for (Tint const &p : PrimeDivisors(det)) {
    l_ell.insert(p);
  }
  T res(1);
  for (Tint const &ell : l_ell) {
    std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, ell);
    for (size_t j = 0; j < l_prime.size(); j++) {
      if (HermK0Representative(l_prime, j) != j) {
        continue;
      }
      T lf = HermLocalFactor<T, Tint>(L, l_prime, j);
#ifdef DEBUG_HERMITIAN_GENUS_MASS
      os << "HERMMASS: local factor " << lf << " at a prime above " << ell
         << "\n";
#endif
      res *= lf;
    }
  }
  return res;
}

/*
  The value zeta_{K_0}(1 - 2k) of the Dedekind zeta function of the real
  subfield K_0 of E, of degree n, exactly; for an order with the identity
  involution, K_0 = E is totally real. For n >= 2, by Siegel's formula
  (Berechnung von Zetafunktionen an ganzzahligen Stellen, 1969). The
  restriction to the diagonal of the Hilbert Eisenstein series of parallel
  weight 2k,

    F = zeta_{K_0}(1 - 2k) / 2^n + sum_{j >= 1} c_j q^j,
    c_j = sum_{nu in d^{-1}, nu >> 0, Tr nu = j} sigma_{2k-1}(nu d),

  is in M_h(SL_2(Z)), h = 2 k n. For T in M^!_{2-h}, F T has weight 2 and no
  constant term; with T = E_w Delta^{-N}, w = 12 N + 2 - h in {0, 4, 6, 8,
  10, 14}, scaled to the constant term 1, this gives c_0 = - sum_{j=1}^{N}
  t_{-j} c_j. The nu are the short vectors of the inverse different d^{-1}
  (the dual of O_{K_0} for the trace) with Tr(nu^2) <= j^2, kept when
  totally positive (Tr(nu y^2) > 0) of trace j; sigma_{2k-1}(a) = prod_p
  sum_{i <= v_p(a)} N(p)^{i (2k - 1)}, the valuations of a = nu d at the
  primes of K_0 being those at the primes of E above them.
 */
template <typename T, typename Tint>
T DedekindZetaTotallyRealExact(NumberFieldOrder<T, Tint> const &ord, int k,
                               std::ostream &os) {
  int d = ord.deg;
  // the degree [E : K_0]
  int rel = (EAutIsIdentity(ord.conj, ord)) ? 1 : 2;
  int n = d / rel;
  if (n == 1) {
    // K_0 = Q: zeta(1 - 2k) = -B_{2k} / (2k), the Bernoulli numbers by
    // sum_{j <= m} binom(m + 1, j) B_j = 0
    std::vector<T> Bn{T(1)};
    for (int mm = 1; mm <= 2 * k; mm++) {
      T sum(0);
      T binom(1);
      for (int j = 0; j < mm; j++) {
        sum += binom * Bn[j];
        binom = binom * UniversalScalarConversion<T, int>(mm + 1 - j) /
                UniversalScalarConversion<T, int>(j + 1);
      }
      Bn.push_back(-sum / UniversalScalarConversion<T, int>(mm + 1));
    }
    return -Bn[2 * k] / UniversalScalarConversion<T, int>(2 * k);
  }
  int h = 2 * k * n;
  // T = E_w Delta^{-N}
  int N = std::max(0, (h - 2 + 11) / 12);
  auto w_of = [&](int NN) -> int { return 12 * NN + 2 - h; };
  std::set<int> good_w{0, 4, 6, 8, 10, 14};
  while (!good_w.count(w_of(N))) {
    N++;
  }
  int w = w_of(N);
  int prec = N + 1;
  // the q-expansions up to q^N, with integer coefficients
  auto mul = [&](std::vector<Tint> const &x, std::vector<Tint> const &y) {
    std::vector<Tint> z(prec, Tint(0));
    for (int i = 0; i < prec; i++) {
      for (int j = 0; i + j < prec; j++) {
        z[i + j] += x[i] * y[j];
      }
    }
    return z;
  };
  auto eis = [&](int c, int e) -> std::vector<Tint> {
    // 1 + c sum sigma_e(m) q^m
    std::vector<Tint> z(prec, Tint(0));
    z[0] = 1;
    for (int m = 1; m < prec; m++) {
      Tint sg(0);
      for (int dv = 1; dv <= m; dv++) {
        if (m % dv == 0) {
          sg += MyPow<Tint>(UniversalScalarConversion<Tint, int>(dv), e);
        }
      }
      z[m] = UniversalScalarConversion<Tint, int>(c) * sg;
    }
    return z;
  };
  std::vector<Tint> E4 = eis(240, 3), E6 = eis(-504, 5);
  std::vector<Tint> Ew(prec, Tint(0));
  Ew[0] = 1;
  if (w == 4) {
    Ew = E4;
  } else if (w == 6) {
    Ew = E6;
  } else if (w == 8) {
    Ew = mul(E4, E4);
  } else if (w == 10) {
    Ew = mul(E4, E6);
  } else if (w == 14) {
    Ew = mul(mul(E4, E4), E6);
  }
  // prod_{m >= 1} (1 - q^m)^{-24 N}: the inverse of prod (1 - q^m)^{24 N}
  std::vector<Tint> P(prec, Tint(0));
  P[0] = 1;
  for (int m = 1; m < prec; m++) {
    for (int t = 0; t < 24 * N; t++) {
      // multiply by (1 - q^m)
      for (int i = prec - 1; i >= m; i--) {
        P[i] -= P[i - m];
      }
    }
  }
  std::vector<Tint> Pinv(prec, Tint(0));
  Pinv[0] = 1;
  for (int i = 1; i < prec; i++) {
    Tint sum(0);
    for (int j = 1; j <= i; j++) {
      sum += P[j] * Pinv[i - j];
    }
    Pinv[i] = -sum;
  }
  std::vector<Tint> G = mul(Ew, Pinv);
  // T = q^{-N} G: t_{-j} = G[N - j], t_0 = G[N]
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
  if (G[N] == 0) {
    std::cerr << "HERMMASS: the form of weight 2 - h has no constant term\n";
    throw TerminalException{1};
  }
#endif
  // O_{K_0}: the fixed points of the conjugation on O_E
  MyMatrix<Tint> B0 = NullspaceIntMat(ord.conj.on_basis - IdentityMat<Tint>(d));
  MyMatrix<Tint> Q = ord.trace_norm_form();
  // Tr_{K_0}(x y) = Tr_E(x y) / [E : K_0] on K_0
  T rel_T = UniversalScalarConversion<T, int>(rel);
  MyMatrix<T> TK = UniversalMatrixConversion<T, Tint>(B0 * Q * B0.transpose()) / rel_T;
  MyMatrix<T> TKinv = Inverse(TK);
  MyMatrix<T> B0_T = UniversalMatrixConversion<T, Tint>(B0);
  // the dual basis, on e
  MyMatrix<T> Dual = TKinv * B0_T;
  // the primes of K_0 of the different: v_p(D) = - min v_p(dual basis)
  auto elem_of = [&](MyVector<T> const &y) -> MyVector<T> {
    return Dual.transpose() * y;
  };
  T c0(0);
  // the c_j, j <= N
  std::vector<T> cj(N + 1, T(0));
  if (N >= 1) {
    std::unordered_map<Tint, std::vector<PrimeIdeal<Tint>>> cache;
    auto primes = [&](Tint const &ell) -> std::vector<PrimeIdeal<Tint>> const & {
      auto it = cache.find(ell);
      if (it == cache.end()) {
        it = cache.emplace(ell, PrimeIdealsAbove(ord, ell)).first;
      }
      return it->second;
    };
    // v_P(D), once per prime
    std::unordered_map<HermK0Ref<Tint>, int> cache_vD;
    T dK = DeterminantMat(TK);
    int n0 = B0.rows();
    MyMatrix<T> Q_T = UniversalMatrixConversion<T, Tint>(Q);
    std::vector<MyMatrix<T>> l_mult_T =
        UniversalStdVectorMatrixConversion<T, Tint>(ord.mult);
    std::vector<T> trace_T = UniversalStdVectorScalarConversion<T, Tint>(ord.trace);
    // nu = sum_r y_r dual_r is linear in y, and so are its trace over K_0
    // and the Gram matrix Tnu = sum_r y_r T_r of Tr_E(nu x conj(z)) on
    // O_{K_0} (nu is totally positive iff Tnu is positive definite). They
    // are scaled to integers by a common denominator D, the signs and the
    // integrality of Tr(nu) = tr / D being all that the filters use: the
    // trace in (0, N], the diagonal and the 2 x 2 minors of Tnu positive,
    // before the test of positive definiteness.
    std::vector<MyMatrix<T>> l_M, l_T;
    std::vector<T> l_tr;
    for (int r = 0; r < n0; r++) {
      MyMatrix<T> Mr = ZeroMatrix<T>(d, d);
      T tr(0);
      for (int a = 0; a < d; a++) {
        if (Dual(r, a) != 0) {
          Mr += Dual(r, a) * l_mult_T[a];
          tr += Dual(r, a) * trace_T[a];
        }
      }
      l_tr.push_back(tr / rel_T);
      l_T.push_back(B0_T * Mr * Q_T * B0_T.transpose());
      l_M.push_back(std::move(Mr));
    }
    T D_T(1);
    for (int r = 0; r < n0; r++) {
      D_T = LCMpair(D_T, GetDenominator(l_tr[r]));
      D_T = LCMpair(D_T, MatrixDenominator(l_T[r]));
    }
    Tint D = UniversalScalarConversion<Tint, T>(D_T);
    MyVector<Tint> tr_int(n0);
    std::vector<MyMatrix<Tint>> l_T_int;
    for (int r = 0; r < n0; r++) {
      tr_int(r) = UniversalScalarConversion<Tint, T>(l_tr[r] * D_T);
      l_T_int.push_back(UniversalMatrixConversion<Tint, T>(l_T[r] * D_T));
    }
    MyMatrix<Tint> Tnu_int(n0, n0);
    // y of trace j > 0: the filters, then nu = sum_r y_r dual_r
    auto f_vec = [&](MyVector<Tint> const &v0, int j) -> void {
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
      Tint tr(0);
      for (int r = 0; r < n0; r++) {
        tr += v0(r) * tr_int(r);
      }
      if (tr != UniversalScalarConversion<Tint, int>(j) * D) {
        std::cerr << "HERMMASS: a vector of the wrong trace\n";
        throw TerminalException{1};
      }
#endif
      for (int a = 0; a < n0; a++) {
        for (int b = a; b < n0; b++) {
          Tint x(0);
          for (int r = 0; r < n0; r++) {
            if (v0(r) != 0) {
              x += v0(r) * l_T_int[r](a, b);
            }
          }
          Tnu_int(a, b) = x;
          Tnu_int(b, a) = x;
        }
        if (Tnu_int(a, a) <= 0) {
          return;
        }
      }
      for (int a = 0; a < n0; a++) {
        for (int b = a + 1; b < n0; b++) {
          if (Tnu_int(a, a) * Tnu_int(b, b) <= Tnu_int(a, b) * Tnu_int(a, b)) {
            return;
          }
        }
      }
      // Sylvester: the leading principal minors positive, by the
      // fraction-free elimination of Bareiss (the pivot k is the minor of
      // size k + 1)
      MyMatrix<Tint> A = Tnu_int;
      Tint prev(1);
      for (int kk = 0; kk < n0; kk++) {
        if (A(kk, kk) <= 0) {
          return;
        }
        for (int a = kk + 1; a < n0; a++) {
          for (int b = kk + 1; b < n0; b++) {
            A(a, b) = (A(a, b) * A(kk, kk) - A(a, kk) * A(kk, b)) / prev;
          }
        }
        prev = A(kk, kk);
      }
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
      if (!IsPositiveDefinite(UniversalMatrixConversion<T, Tint>(Tnu_int),
                              os)) {
        std::cerr << "HERMMASS: the Bareiss minors and IsPositiveDefinite "
                     "disagree\n";
        throw TerminalException{1};
      }
#endif
      MyVector<T> y = UniversalVectorConversion<T, Tint>(v0);
      MyVector<T> nu = elem_of(y);
      MyMatrix<T> Mnu = ZeroMatrix<T>(d, d);
      for (int r = 0; r < n0; r++) {
        if (y(r) != 0) {
          Mnu += y(r) * l_M[r];
        }
      }
      // N_{K_0}(nu)^2 = N_E(nu); a = nu d has the norm N(nu) |d_{K_0}|
      T NE = DeterminantMat(Mnu);
      T Na2 = NE * dK * dK;
      // the primes of a: the divisors of the numerator of N(a)^2
      Tint num = GetNumerator_z(Na2);
      std::vector<Tint> l_ell = PrimeDivisors(num);
      T sigma(1);
      for (Tint const &ell : l_ell) {
        std::vector<PrimeIdeal<Tint>> const &lp = primes(ell);
        for (size_t i = 0; i < lp.size(); i++) {
          if (HermK0Representative(lp, i) != i) {
            continue;
          }
          int e_rel = (lp[i].type == PrimeIdealType::Ramified) ? 2 : 1;
          // nu is nonzero
          int v_nu = PrimeIdealVal(ord, lp[i], nu).value() / e_rel;
          auto it = cache_vD.find(HermK0Ref<Tint>{ell, i});
          if (it == cache_vD.end()) {
            Valuation v_D = Valuation::infinite();
            for (int r = 0; r < Dual.rows(); r++) {
              v_D = std::min(v_D, PrimeIdealVal(ord, lp[i], GetMatrixRow(Dual, r)));
            }
            // the rows of Dual, a basis, are nonzero; the division by e_rel
            // is monotone, so it commutes with the minimum
            it = cache_vD.emplace(HermK0Ref<Tint>{ell, i}, v_D.value() / e_rel).first;
          }
          int v = v_nu - it->second;
          T Np = UniversalScalarConversion<T, Tint>(HermK0Norm(lp[i]));
          T term(0), pw(1);
          T step = MyPow<T>(Np, 2 * k - 1);
          for (int t = 0; t <= v; t++) {
            term += pw;
            pw *= step;
          }
          sigma *= term;
        }
      }
      cj[j] += sigma;
    };
    // The totally positive nu of trace j (sum_i nu_i = j over the real
    // embeddings, nu_i > 0) satisfy sum_i (nu_i - j / n)^2 = Tr(nu^2) - j^2 /
    // n < j^2 (1 - 1 / n): they are the vectors y = j y0 + z Ker of the
    // hyperplane of trace j (y0 of trace 1, Ker a basis of the kernel of the
    // trace) at most that far from the element j / n, of coordinates c_r =
    // Tr(j / n b_r) on the dual basis. Tr(d^{-1}) = Z, 1 being primitive in
    // O_{K_0}, so y0 exists.
    MyMatrix<Tint> TrCol(n0, 1);
    for (int r = 0; r < n0; r++) {
      TrCol(r, 0) = tr_int(r);
    }
    MyMatrix<Tint> Ker = NullspaceIntMat(TrCol);
    MyVector<Tint> target(1);
    target(0) = D;
    std::optional<MyVector<Tint>> opt_y0 = SolutionIntMat(TrCol, target);
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
    if (!opt_y0) {
      std::cerr << "HERMMASS: no element of trace 1 in the inverse different\n";
      throw TerminalException{1};
    }
#endif
    MyVector<T> y0_T = UniversalVectorConversion<T, Tint>(*opt_y0);
    MyVector<T> tr1(n0);
    for (int r = 0; r < n0; r++) {
      T t(0);
      for (int a = 0; a < d; a++) {
        t += B0_T(r, a) * trace_T[a];
      }
      tr1(r) = t / rel_T;
    }
    MyMatrix<T> Ker_T = UniversalMatrixConversion<T, Tint>(Ker);
    MyMatrix<T> GK = Ker_T * TKinv * Ker_T.transpose();
    CVPSolver<T, Tint> solver(GK, os);
    T n_T = UniversalScalarConversion<T, int>(n);
    for (int j = 1; j <= N; j++) {
      T j_T = UniversalScalarConversion<T, int>(j);
      MyVector<T> t = tr1 * j_T / n_T - y0_T * j_T;
      std::optional<MyVector<T>> opt_zc = SolutionMat(Ker_T, t);
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
      if (!opt_zc) {
        std::cerr << "HERMMASS: the center is not in the hyperplane\n";
        throw TerminalException{1};
      }
#endif
      T radius = j_T * j_T * (T(1) - T(1) / n_T);
      for (auto const &z : solver.at_most_dist_vectors(*opt_zc, radius)) {
        MyVector<Tint> y =
            *opt_y0 * UniversalScalarConversion<Tint, int>(j) + Ker.transpose() * z;
        f_vec(y, j);
      }
    }
  }
  for (int j = 1; j <= N; j++) {
    c0 -= UniversalScalarConversion<T, Tint>(G[N - j]) * cj[j];
  }
  c0 /= UniversalScalarConversion<T, Tint>(G[N]);
  return c0 * MyPow<T>(T(2), n);
}

// The minimal polynomial (integer, by increasing degree) of the element x
// of O_E (coordinates on e), from its powers on the basis e.
template <typename T, typename Tint>
PolyZ<Tint> HermMinimalPolynomial(NumberFieldOrder<T, Tint> const &ord,
                                  MyVector<Tint> const &x) {
  int d = ord.deg;
  // the rows x^i, i <= k, on the basis e
  MyMatrix<T> M(d + 1, d);
  MyVector<Tint> pw = EOne(ord);
  for (int k = 0; k <= d; k++) {
    M.row(k) = UniversalVectorConversion<T, Tint>(pw).transpose();
    MyMatrix<T> NSP = NullspaceMat(M.topRows(k + 1));
    if (NSP.rows() > 0) {
      PolyZ<Tint> res;
      T lead = NSP(0, k);
      for (int i = 0; i <= k; i++) {
        T c = NSP(0, i) / lead;
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
        if (!IsInteger(c)) {
          std::cerr << "HERMMASS: the minimal polynomial is not integral\n";
          throw TerminalException{1};
        }
#endif
        res.push_back(UniversalScalarConversion<Tint, T>(c));
      }
      return res;
    }
    pw = EMul(pw, x, ord);
  }
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
  std::cerr << "HERMMASS: no minimal polynomial found\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

/*
  The bounds of PowXModMonicSmall: with the residues below 2^28 a product
  is below 2^56, and a coefficient of a square reduced modulo g sums at
  most 2 d - 1 such products (d from the square, d - 1 from the
  reduction), below 128 * 2^56 = 2^63 for d <= 64, so that the sums are
  taken in 64 bits with one reduction per coefficient. The primes of the
  Dirichlet series are below the number of terms, a few million in
  practice: the larger ones take the generic way (PolyPowMod).
 */
constexpr T_small_prime kPowXSmallPrimeBound = T_small_prime(1) << 28;
constexpr int kPowXSmallMaxDegree = 64;

/*
  x^q modulo g over F_q, g monic of degree d with 1 <= d <=
  kPowXSmallMaxDegree and q < kPowXSmallPrimeBound (the coefficients of g
  by increasing degree, g[d] = 1): by squarings and multiplications by x,
  left to right over the bits of q. The result has d coefficients.
 */
inline std::vector<T_residue> PowXModMonicSmall(std::vector<T_residue> const &g,
                                                T_small_prime q) {
  size_t d = g.size() - 1;
  // -g[j] modulo q, so that the reduction only adds
  std::vector<T_residue> gneg(d);
  for (size_t j = 0; j < d; j++) {
    gneg[j] = (g[j] == 0) ? 0 : q - g[j];
  }
  std::vector<T_residue> r(d, 0);
  r[0] = 1;
  std::vector<uint64_t> acc(2 * d - 1);
  auto mul_x = [&]() -> void {
    T_residue top = r[d - 1];
    for (size_t k = d - 1; k > 0; k--) {
      r[k] = r[k - 1];
    }
    r[0] = 0;
    if (top != 0) {
      for (size_t k = 0; k < d; k++) {
        r[k] = (r[k] + top * gneg[k]) % q;
      }
    }
  };
  auto square = [&]() -> void {
    std::fill(acc.begin(), acc.end(), 0);
    for (size_t i = 0; i < d; i++) {
      if (r[i] == 0) {
        continue;
      }
      acc[2 * i] += r[i] * r[i];
      uint64_t ri2 = 2 * r[i];
      for (size_t j = i + 1; j < d; j++) {
        acc[i + j] += ri2 * r[j];
      }
    }
    for (size_t i = 2 * d - 2; i >= d; i--) {
      uint64_t c = acc[i] % q;
      if (c != 0) {
        for (size_t j = 0; j < d; j++) {
          acc[i - d + j] += c * gneg[j];
        }
      }
    }
    for (size_t k = 0; k < d; k++) {
      r[k] = acc[k] % q;
    }
  };
  int top_bit = 63 - __builtin_clzll(q);
  for (int b = top_bit; b >= 0; b--) {
    square();
    if ((q >> b) & 1) {
      mul_x();
    }
  }
  return r;
}

// The number of the roots modulo the prime q of the integer polynomial f
// (q a prime of the Dirichlet series, of the residue arithmetic).
template <typename Tint>
int HermRootCountModQ(PolyZ<Tint> const &f, T_small_prime q) {
  PolyRingQ R = MakePolyRingQ(q);
  PolyQ fq = PolyReduceSigned(f, R);
  if (fq.degree() <= 0) {
    return 0;
  }
  PolyQ x = PolyMonomial(1, R);
  PolyQ xq;
  if (q < kPowXSmallPrimeBound && fq.degree() <= kPowXSmallMaxDegree) {
    // x^q modulo the monic associate of fq, which is x^q modulo fq
    T_residue li = ResInv(fq.lead(), q);
    std::vector<T_residue> g(fq.size());
    for (size_t k = 0; k < fq.size(); k++) {
      g[k] = ResMul(fq[k], li, q);
    }
    xq = PolyFromCoeffs(PowXModMonicSmall(g, q), R);
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
    if (!EEqual(xq, PolyPowMod(x, q, fq, R), R)) {
      std::cerr << "HERMMASS: PowXModMonicSmall differs from PolyPowMod\n";
      throw TerminalException{1};
    }
#endif
  } else {
    xq = PolyPowMod(x, q, fq, R);
  }
  PolyQ g = PolyGcd(ESub(xq, x, R), fq, R);
  return std::max(0, g.degree());
}

/*
  The numbers of the irreducible factors of each degree of the squarefree f
  modulo q, f of positive degree: res[k] for the degree k, 1 <= k <=
  deg f, by the distinct degree factorization (the gcd of x^{q^k} - x
  with what remains).
 */
inline std::vector<int> DistinctDegreeCounts(PolyQ const &f, PolyRingQ const &R) {
  T_small_prime q = R.base.p;
  PolyQ rem = PolyMonic(f, R);
  int deg = rem.degree();
  std::vector<int> res(deg + 1, 0);
  PolyQ xpol = PolyMonomial(1, R);
  PolyQ y = xpol;
  for (int k = 1; 2 * k <= rem.degree(); k++) {
    y = PolyPowMod(y, q, rem, R);
    PolyQ g = PolyGcd(ESub(y, xpol, R), rem, R);
    if (g.degree() > 0) {
      res[k] = g.degree() / k;
      rem = PolyDivRem(rem, g, R).quo;
      y = PolyRem(y, rem, R);
    }
  }
  if (rem.degree() > 0) {
    res[rem.degree()]++;
  }
  return res;
}

/*
  The primes of K_0 over a prime p that is not bad for CMQuadHeckeLData (p
  odd, prime to the discriminants of Phi_E and Phi_{K_0}, so that both
  factor modulo p as the primes of E and of K_0 by Dedekind and Kummer,
  without ramification) as QuadHeckePrime: a prime of K_0 of degree f is
  split in E (two primes of degree f, chi = 1) or inert (one of degree
  2 f, chi = -1). With a_f and b_f the numbers of the factors of degree f
  of Phi_{K_0} and of Phi_E, the split ones of degree f are (b_f - i_{f/2})
  / 2, i_{f/2} the inert ones of degree f / 2 (0 for f odd), and the inert
  ones are a_f minus the split ones.
 */
template <typename Tint>
std::vector<QuadHeckePrime> CMGoodPrimePattern(PolyZ<Tint> const &PhiE,
                                               PolyZ<Tint> const &PhiK0,
                                               T_small_prime p) {
  PolyRingQ R = MakePolyRingQ(p);
  std::vector<int> a = DistinctDegreeCounts(PolyReduceSigned(PhiK0, R), R);
  std::vector<int> b = DistinctDegreeCounts(PolyReduceSigned(PhiE, R), R);
  int n = static_cast<int>(a.size()) - 1;
  std::vector<int> inert(n + 1, 0);
  std::vector<QuadHeckePrime> res;
  for (int f = 1; f <= n; f++) {
    int ih = (f % 2 == 0) ? inert[f / 2] : 0;
    int split = (b[f] - ih) / 2;
    inert[f] = a[f] - split;
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
    if ((b[f] - ih) % 2 != 0 || split < 0 || inert[f] < 0) {
      std::cerr << "HERMMASS: inconsistent factorization pattern at p = " << p
                << "\n";
      throw TerminalException{1};
    }
#endif
    for (int i = 0; i < split; i++) {
      res.push_back({f, 1, 0});
    }
    for (int i = 0; i < inert[f]; i++) {
      res.push_back({f, -1, 0});
    }
  }
  return res;
}

/*
  Minkowski's bound M(N) = prod_p p^{e_p}, e_p = sum_{j >= 0} floor(N /
  (p^j (p - 1))): every finite subgroup of GL_N(Z) has an order dividing
  it. Only the primes p <= N + 1 enter, so they and the p^j <= N are
  bounded by the dimension N.
 */
template <typename Tint> Tint MinkowskiBoundGL(int Nmink) {
  Tint M(1);
  for (int p = 2; p <= Nmink + 1; p++) {
    Tint p_T = UniversalScalarConversion<Tint, int>(p);
    if (!IsPrime(p_T)) {
      continue;
    }
    int e = 0;
    for (int pj = 1; Nmink / (pj * (p - 1)) > 0; pj *= p) {
      e += Nmink / (pj * (p - 1));
    }
    M *= MyPow<Tint>(p_T, e);
  }
  return M;
}

/*
  The data of L(s, chi_{E/K_0}) (MakeQuadHeckeLDataGeneric) for the CM
  order ord over its real subfield K_0, the value being L(1 - r, chi):
  the primes from PrimeIdealsAbove, the coefficient c_1(q) at a good prime
  #roots(Phi_E mod q) - #roots(Phi_{K_0} mod q) (a degree one prime of K_0
  splits into two of degree one, or stays inert with one of degree two),
  the conductor A^2 = |d_E| / |d_{K_0}|. PhiK0_in is the minimal polynomial
  of a generator of K_0 when known, otherwise one is searched. The order
  must outlive the data, whose primes are computed from it.
 */
template <typename T, typename Tint>
std::vector<QuadHeckeLData<T>>
CMQuadHeckeLData(NumberFieldOrder<T, Tint> const &ord,
                 std::optional<PolyZ<Tint>> const &PhiK0_in,
                 std::vector<int> const &l_r) {
  int d = ord.deg;
  int n = d / 2;
  MyVector<Tint> theta = ord.theta;
  PolyZ<Tint> PhiE = ord.field.Phi;
  std::optional<PolyZ<Tint>> PhiK0 = PhiK0_in;
  for (int t = 0; t < 4 && !PhiK0; t++) {
    MyVector<Tint> x;
    if (t == 0) {
      x = EAdd(theta, EApply(ord.conj, theta, ord), ord);
    } else if (t == 1) {
      x = EMul(theta, EApply(ord.conj, theta, ord), ord);
    } else {
      MyVector<Tint> y = theta;
      for (int i = 1; i < t; i++) {
        y = EMul(y, theta, ord);
      }
      x = EAdd(EAdd(y, EApply(ord.conj, y, ord), ord),
               EMul(theta, EApply(ord.conj, theta, ord), ord), ord);
    }
    PolyZ<Tint> f = HermMinimalPolynomial(ord, x);
    if (f.size() == UniversalScalarConversion<size_t, int>(n + 1)) {
      PhiK0 = f;
    }
  }
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
  if (!PhiK0) {
    std::cerr << "HERMMASS: no generator of K_0 found\n";
    throw TerminalException{1};
  }
#endif
  auto disc_of = [](PolyZ<Tint> const &f) -> Tint {
    return DeterminantMat(PowerTraceMatrix(f));
  };
  std::set<Tint> bad{Tint(2)};
  for (Tint D : {disc_of(PhiE), disc_of(*PhiK0)}) {
    for (Tint const &p : PrimeDivisors(D)) {
      bad.insert(p);
    }
  }
  PolyZ<Tint> PhiK0v = *PhiK0;
  // kept in the data: a reference to the order, not to this frame
  auto primes_fn = [ord_ref = std::cref(ord), bad, PhiE, PhiK0v](
                       Tint const &p) -> std::vector<QuadHeckePrime> {
    std::optional<std::vector<QuadHeckePrime>> pattern;
    if (bad.count(p) == 0) {
      pattern = CMGoodPrimePattern(PhiE, PhiK0v, UniversalScalarConversion<T_small_prime, Tint>(p));
#ifndef SANITY_CHECK_HERMITIAN_GENUS_MASS
      return *pattern;
#endif
    }
    std::vector<PrimeIdeal<Tint>> lp = PrimeIdealsAbove(ord_ref.get(), p);
    std::vector<QuadHeckePrime> res;
    for (size_t i = 0; i < lp.size(); i++) {
      if (HermK0Representative(lp, i) != i) {
        continue;
      }
      if (lp[i].type == PrimeIdealType::Split) {
        res.push_back({lp[i].f, 1, 0});
      } else if (lp[i].type == PrimeIdealType::Inert) {
        res.push_back({lp[i].f / 2, -1, 0});
      } else {
        res.push_back({lp[i].f, 0, 0});
      }
    }
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
    if (pattern) {
      auto key = [](QuadHeckePrime const &P) -> std::pair<int, int> {
        return {P.f, P.chi};
      };
      auto sorted = [&](std::vector<QuadHeckePrime> v) -> std::vector<QuadHeckePrime> {
        std::sort(v.begin(), v.end(),
                  [&](QuadHeckePrime const &x, QuadHeckePrime const &y) -> bool {
                    return key(x) < key(y);
                  });
        return v;
      };
      std::vector<QuadHeckePrime> s1 = sorted(*pattern), s2 = sorted(res);
      bool same = s1.size() == s2.size();
      for (size_t i = 0; same && i < s1.size(); i++) {
        same = key(s1[i]) == key(s2[i]) && s2[i].cond_exp == 0;
      }
      if (!same) {
        std::cerr << "HERMMASS: CMGoodPrimePattern differs from PrimeIdealsAbove at p = "
                  << p << "\n";
        throw TerminalException{1};
      }
    }
#endif
    return res;
  };
  // a root of Phi_E modulo q (a prime of degree one of E) lies over a root
  // of Phi_{K_0} (one of K_0): without the latter, c_1(q) = 0
  auto c1_fn = [PhiE, PhiK0v](T_small_prime q) -> int {
    int r0 = HermRootCountModQ(PhiK0v, q);
    if (r0 == 0) {
      return 0;
    }
    return HermRootCountModQ(PhiE, q) - r0;
  };
  MyMatrix<Tint> Q = ord.trace_norm_form();
  MyMatrix<Tint> B0 = NullspaceIntMat(ord.conj.on_basis - IdentityMat<Tint>(d));
  T dE = T_abs(UniversalScalarConversion<T, Tint>(DeterminantMat(Q)));
  T dK = T_abs(DeterminantMat(
      UniversalMatrixConversion<T, Tint>(B0 * Q * B0.transpose()) / T(2)));
  T A2_T = dE / dK;
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
  if (!IsInteger(A2_T)) {
    std::cerr << "HERMMASS: |d_E| / |d_K0| is not an integer\n";
    throw TerminalException{1};
  }
#endif
  Tint A2 = UniversalScalarConversion<Tint, T>(A2_T);
  std::vector<QuadHeckeLData<T>> l_data;
  for (int r : l_r) {
    l_data.push_back(MakeQuadHeckeLDataGeneric<T>(n, 1, A2, bad, primes_fn, c1_fn, r));
  }
  return l_data;
}

/*
  The rational number b / M for the integer b = factor prod L, the
  L-values of l_data (QuadHeckeLNegative): as in Hecke.jl, b is known to be
  an integer (M a multiple of the orders of the groups of the classes), and
  the product is evaluated in Arb balls (with flint) until one integer only
  is in the ball, or else rounded at two precisions that must agree. A
  numerical failure ends with a plain exception.
 */
template <typename T, typename Tint>
T ExactMassFromLValues(T const &factor, std::vector<QuadHeckeLData<T>> &l_data,
                       Tint const &M, std::ostream &os) {
  using mpfr::mpreal;
  // the working precision of what follows, restored at the return
  RealPrecisionGuard<mpreal> prec_guard(256);
  // the size of b
  mpreal prod0 = mpreal_from_rational(factor, 256);
  for (auto &Ld : l_data) {
    std::optional<mpreal> L0 = QuadHeckeLNegative<mpreal>(Ld, 24, false);
    if (!L0) {
      std::cerr << "HERMMASS: an L-value cannot be computed\n";
      throw TerminalException{1};
    }
    prod0 *= *L0;
  }
  double log2_b = mpfr::log2(mpfr::abs(prod0) + 1).toDouble();
  int bits =
      std::max(48, UniversalScalarConversion<int, double>(std::ceil(log2_b)) + 32);
  for (int iter = 0; iter < 6; iter++, bits *= 2) {
#ifdef ENABLE_FLINT_SUPPORT
    ArbPrecisionGuard g(bits + 128);
    ArbReal prod = arb_from_rational(factor);
    bool ok = true;
    for (auto &Ld : l_data) {
      std::optional<ArbReal> La = QuadHeckeLNegative<ArbReal>(Ld, bits, false);
      if (!La) {
        ok = false;
        break;
      }
      prod = prod * *La;
    }
    if (!ok) {
      continue;
    }
    std::optional<Tint> b = arb_unique_integer<Tint>(prod);
    if (!b) {
      continue;
    }
#else
    auto rounded = [&](int prec) -> std::optional<Tint> {
      mpfr_prec_t wp = prec + 64;
      mpreal bf = mpreal_from_rational(factor, wp);
      for (auto &Ld : l_data) {
        std::optional<mpreal> L = QuadHeckeLNegative<mpreal>(Ld, prec, false);
        if (!L) {
          return {};
        }
        bf *= *L;
      }
      Tint bi = mpreal_nearest_integer<Tint>(bf);
      if (mpfr::abs(bf - mpreal_from_integer(bi, wp)) > mpfr::pow(mpreal(2, wp), -8)) {
        return {};
      }
      return bi;
    };
    std::optional<Tint> b = rounded(bits);
    std::optional<Tint> b2 = rounded(bits + 16);
    if (!b || !b2 || *b != *b2) {
      continue;
    }
#endif
    T mass = T_abs(UniversalScalarConversion<T, Tint>(*b)) /
             UniversalScalarConversion<T, Tint>(M);
#ifdef DEBUG_HERMITIAN_GENUS_MASS
    os << "HERMMASS: mass " << mass << " (b = " << *b << ")\n";
#endif
    (void)os;
    return mass;
  }
  std::cerr << "HERMMASS: the mass could not be made exact\n";
  throw TerminalException{1};
}

/*
  The mass of the genus of the lattice L over any CM field: the
  standard mass 2^{1 - n m} prod_{i even <= m} zeta_{K_0}(1 - i) prod_{i odd
  <= m} L(1 - i, chi_{E/K_0}) times the local factors (HermLocalMass). The
  zeta values are exact (DedekindZetaTotallyRealExact); the L-values are
  computed numerically (QuadHeckeLNegative of MassQuadraticHeckeL.h, by
  Dokchitser's method, gamma factor Gamma_R(s + 1)^n, conductor A^2 =
  |d_E| / |d_{K_0}|) from the primes of PrimeIdealsAbove, the
  coefficient c_1(q) at a good prime being #roots(Phi_E mod q) -
  #roots(Phi_{K_0} mod q) (a degree one prime of K_0 splits into two of
  degree one, or stays inert with one of degree two). The mass is made
  exact as in Hecke.jl: every U(L) is a finite subgroup of GL_{d m}(Z), so
  its order divides Minkowski's bound M(d m) and b = M(d m) mass is an
  integer (ExactMassFromLValues).
 */
template <typename T, typename Tint>
T HermMassAnyField(OrderLattice<T, Tint> const &L, std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  int d = ord.deg;
  int n = d / 2;
  int m = L.n() / d;
  T local = HermLocalMass<T, Tint>(L, os);
  // the exact part
  T exact = MyPowSigned<T>(T(2), 1 - n * m);
  for (int i = 2; i <= m; i += 2) {
    exact *= DedekindZetaTotallyRealExact<T, Tint>(ord, i / 2, os);
  }
  Tint M = MinkowskiBoundGL<Tint>(d * m);
  T factor = exact * local * UniversalScalarConversion<T, Tint>(M);
  std::vector<int> l_r;
  for (int i = 1; i <= m; i += 2) {
    l_r.push_back(i);
  }
  std::vector<QuadHeckeLData<T>> l_data = CMQuadHeckeLData<T, Tint>(ord, {}, l_r);
#ifdef DEBUG_HERMITIAN_GENUS_MASS
  os << "HERMMASS: local mass " << local << "\n";
#endif
  return ExactMassFromLValues<T, Tint>(factor, l_data, M, os);
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANGENUSMASS_H_
// clang-format on
