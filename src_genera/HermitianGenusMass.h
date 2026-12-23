// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENUSMASS_H_
#define SRC_GENERA_HERMITIANGENUSMASS_H_

// clang-format off
#include "PolynomialUtilities.h"
#include "HermitianGenusSeed.h"
#include "ClassicalGroupOrders.h"
#include "LocalFactorNonDyadic.h"
#include "MassQuadraticHeckeL.h"
#include <map>
#include <string>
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

template <typename T, typename Tint, typename Tgroup>
T HermLocalFactor(OrderLattice<T, Tint> const &L,
                  std::vector<PrimeIdeal<Tint>> const &l_prime, size_t i_P) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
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
        T qm(1);
        for (int i = 0; i < m; i++) {
          qm *= q;
        }
        return (qm - 1) / (2 * q + 2);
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
    auto admissible = [&](MyMatrix<T> const &B) -> bool {
      MyMatrix<T> G = B * UniversalMatrixConversion<T, Tint>(L.G) *
                      B.transpose();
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
        std::vector<int64_t> z = ls.line_vector(idx);
        MyVector<Tint> x(LB.n());
        for (int k = 0; k < LB.n(); k++) {
          x(k) = UniversalScalarConversion<Tint, int64_t>(z[k]);
        }
        res.push_back(MyMatrix<T>(HermAddIdealTimes(LB, P_inv, x) * B));
      }
      return res;
    };
    auto sublattices = [&](MyMatrix<T> const &B) -> std::vector<MyMatrix<T>> {
      OrderLattice<T, Tint> LB = OrderSublatticeOfBasis(L, B);
      OrderLineSpace ls = OrderLineSpaceOf(LB, P);
      std::vector<MyMatrix<T>> res;
      for (size_t idx = 0; idx < ls.n_line(); idx++) {
        ModVector c = ProjectiveLineOfIndex(ls.m, ls.F.q, idx);
        res.push_back(MyMatrix<T>(HermHyperplaneSublattice(LB, ls, c) * B));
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
      int64_t n_sub = 0, n_over = 0;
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
      f *= UniversalScalarConversion<T, int64_t>(n_sub);
      f /= UniversalScalarConversion<T, int64_t>(n_over);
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
template <typename T, typename Tint, typename Tgroup>
T HermLocalMass(OrderLattice<T, Tint> const &L,
                [[maybe_unused]] std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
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
      T lf = HermLocalFactor<T, Tint, Tgroup>(L, l_prime, j);
#ifdef DEBUG_HERMITIAN_GENUS_MASS
      os << "HERMMASS: local factor " << lf << " at a prime above " << ell
         << "\n";
#endif
      res *= lf;
    }
  }
  (void)os;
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
  int rel = (ord.conj == IdentityMat<Tint>(d)) ? 1 : 2;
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
        binom = binom * T(mm + 1 - j) / T(j + 1);
      }
      Bn.push_back(-sum / T(mm + 1));
    }
    return -Bn[2 * k] / T(2 * k);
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
  auto eis = [&](int64_t c, int e) -> std::vector<Tint> {
    // 1 + c sum sigma_e(m) q^m
    std::vector<Tint> z(prec, Tint(0));
    z[0] = 1;
    for (int m = 1; m < prec; m++) {
      Tint sg(0);
      for (int dv = 1; dv <= m; dv++) {
        if (m % dv == 0) {
          Tint p(1);
          for (int i = 0; i < e; i++) {
            p *= Tint(dv);
          }
          sg += p;
        }
      }
      z[m] = UniversalScalarConversion<Tint, int64_t>(c) * sg;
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
  MyMatrix<Tint> B0 = NullspaceIntMat(MyMatrix<Tint>(ord.conj - IdentityMat<Tint>(d)));
  MyMatrix<Tint> Q = ord.trace_norm_form();
  // Tr_{K_0}(x y) = Tr_E(x y) / [E : K_0] on K_0
  MyMatrix<T> TK = UniversalMatrixConversion<T, Tint>(MyMatrix<Tint>(B0 * Q * B0.transpose())) / T(rel);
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
    std::map<Tint, std::vector<PrimeIdeal<Tint>>> cache;
    auto primes = [&](Tint const &ell) -> std::vector<PrimeIdeal<Tint>> const & {
      auto it = cache.find(ell);
      if (it == cache.end()) {
        it = cache.emplace(ell, PrimeIdealsAbove(ord, ell)).first;
      }
      return it->second;
    };
    // v_P(D), once per prime
    std::map<std::pair<Tint, size_t>, int> cache_vD;
    T dK = DeterminantMat(TK);
    int n0 = B0.rows();
    MyMatrix<T> Q_T = UniversalMatrixConversion<T, Tint>(Q);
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
          Mr += Dual(r, a) * UniversalMatrixConversion<T, Tint>(ord.mult[a]);
          tr += Dual(r, a) * UniversalScalarConversion<T, Tint>(ord.trace[a]);
        }
      }
      l_tr.push_back(tr / T(rel));
      l_T.push_back(B0_T * Mr * Q_T * B0_T.transpose());
      l_M.push_back(std::move(Mr));
    }
    Tint D(1);
    auto add_den = [&](T const &x) -> void {
      D = LCMpair(D, GetDenominator_z(x));
    };
    for (int r = 0; r < n0; r++) {
      add_den(l_tr[r]);
      for (int i = 0; i < n0; i++) {
        for (int j = 0; j < n0; j++) {
          add_den(l_T[r](i, j));
        }
      }
    }
    T D_T = UniversalScalarConversion<T, Tint>(D);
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
      if (tr != Tint(j) * D) {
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
          int v_nu = PrimeIdealVal(ord, lp[i], nu) / e_rel;
          auto it = cache_vD.find({ell, i});
          if (it == cache_vD.end()) {
            int v_D = 1 << 28;
            for (int r = 0; r < Dual.rows(); r++) {
              v_D = std::min(v_D, PrimeIdealVal(ord, lp[i], MyVector<T>(GetMatrixRow(Dual, r))) / e_rel);
            }
            it = cache_vD.emplace(std::make_pair(ell, i), v_D).first;
          }
          int v = v_nu - it->second;
          T Np = UniversalScalarConversion<T, Tint>(HermK0Norm(lp[i]));
          T term(0), pw(1), step(1);
          for (int t = 0; t < 2 * k - 1; t++) {
            step *= Np;
          }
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
        t += B0_T(r, a) * UniversalScalarConversion<T, Tint>(ord.trace[a]);
      }
      tr1(r) = t / T(rel);
    }
    MyMatrix<T> Ker_T = UniversalMatrixConversion<T, Tint>(Ker);
    MyMatrix<T> GK = Ker_T * TKinv * Ker_T.transpose();
    CVPSolver<T, Tint> solver(GK, os);
    for (int j = 1; j <= N; j++) {
      MyVector<T> t = tr1 * T(j) / T(n) - y0_T * T(j);
      std::optional<MyVector<T>> opt_zc = SolutionMat(Ker_T, t);
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
      if (!opt_zc) {
        std::cerr << "HERMMASS: the center is not in the hyperplane\n";
        throw TerminalException{1};
      }
#endif
      T radius = T(j) * T(j) * (T(1) - T(1) / T(n));
      for (auto const &z : solver.at_most_dist_vectors(*opt_zc, radius)) {
        MyVector<Tint> y = *opt_y0 * Tint(j) + Ker.transpose() * z;
        f_vec(y, j);
      }
    }
  }
  for (int j = 1; j <= N; j++) {
    c0 -= UniversalScalarConversion<T, Tint>(G[N - j]) * cj[j];
  }
  c0 /= UniversalScalarConversion<T, Tint>(G[N]);
  T res = c0;
  for (int i = 0; i < n; i++) {
    res *= T(2);
  }
  return res;
}

// The minimal polynomial (integer, by increasing degree) of the element x
// of O_E (coordinates on e), from its powers on the basis e.
template <typename T, typename Tint>
PolyZ<Tint> HermMinimalPolynomial(NumberFieldOrder<T, Tint> const &ord,
                                  MyVector<Tint> const &x) {
  int d = ord.deg;
  std::vector<MyVector<Tint>> pows;
  MyVector<Tint> pw = ZeroVector<Tint>(d);
  pw(0) = 1;
  for (int k = 0; k <= d; k++) {
    pows.push_back(pw);
    MyMatrix<T> M(k + 1, d);
    for (int i = 0; i <= k; i++) {
      for (int j = 0; j < d; j++) {
        M(i, j) = UniversalScalarConversion<T, Tint>(pows[i](j));
      }
    }
    MyMatrix<T> NSP = NullspaceMat(M);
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
    pw = ord.product(pw, x);
  }
#ifdef SANITY_CHECK_HERMITIAN_GENUS_MASS
  std::cerr << "HERMMASS: no minimal polynomial found\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

// The number of the roots modulo the prime q of the integer polynomial f.
template <typename Tint>
int HermRootCountModQ(PolyZ<Tint> const &f, int64_t q) {
  T_small_prime qu = static_cast<T_small_prime>(q);
  PolyQ fq = PolyReduceSigned(f, qu);
  if (fq.degree() <= 0) {
    return 0;
  }
  PolyQ x = PolyQ::X(qu);
  PolyQ xq = PolyPowModQ(x, static_cast<uint64_t>(q), fq);
  PolyQ g = PolyGcdQ(xq - x, fq);
  return std::max(0, g.degree());
}

// Minkowski's bound M(N): every finite subgroup of GL_N(Z) has an order
// dividing it.
template <typename Tint> Tint MinkowskiBoundGL(int Nmink) {
  Tint M(1);
  for (int64_t p = 2; p <= Nmink + 1; p++) {
    bool is_prime = true;
    for (int64_t q = 2; q * q <= p; q++) {
      if (p % q == 0) {
        is_prime = false;
      }
    }
    if (!is_prime) {
      continue;
    }
    int64_t e = 0;
    for (int64_t pj = 1; Nmink / (pj * (p - 1)) > 0; pj *= p) {
      e += Nmink / (pj * (p - 1));
    }
    for (int64_t i = 0; i < e; i++) {
      M *= UniversalScalarConversion<Tint, int64_t>(p);
    }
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
      x = theta + ord.conjugate(theta);
    } else if (t == 1) {
      x = ord.product(theta, ord.conjugate(theta));
    } else {
      MyVector<Tint> y = theta;
      for (int i = 1; i < t; i++) {
        y = ord.product(y, theta);
      }
      x = y + ord.conjugate(y) + ord.product(theta, ord.conjugate(theta));
    }
    PolyZ<Tint> f = HermMinimalPolynomial(ord, x);
    if (static_cast<int>(f.size()) - 1 == n) {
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
  std::set<int64_t> bad{2};
  for (Tint D : {disc_of(PhiE), disc_of(*PhiK0)}) {
    for (Tint const &p : PrimeDivisors(D)) {
      bad.insert(ResToSigned(UniversalScalarConversion<T_small_prime, Tint>(p)));
    }
  }
  // kept in the data: the order by its address, not this frame
  NumberFieldOrder<T, Tint> const *ord_ptr = &ord;
  auto primes_fn = [ord_ptr](int64_t p) -> std::vector<QuadHeckePrime> {
    std::vector<PrimeIdeal<Tint>> lp = PrimeIdealsAbove(
        *ord_ptr, UniversalScalarConversion<Tint, int64_t>(p));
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
    return res;
  };
  PolyZ<Tint> PhiK0v = *PhiK0;
  auto c1_fn = [PhiE, PhiK0v](int64_t q) -> int {
    return HermRootCountModQ(PhiE, q) - HermRootCountModQ(PhiK0v, q);
  };
  MyMatrix<Tint> Q = ord.trace_norm_form();
  MyMatrix<Tint> B0 = NullspaceIntMat(MyMatrix<Tint>(ord.conj - IdentityMat<Tint>(d)));
  T dE = T_abs(UniversalScalarConversion<T, Tint>(DeterminantMat(Q)));
  T dK = T_abs(DeterminantMat(MyMatrix<T>(
      UniversalMatrixConversion<T, Tint>(MyMatrix<Tint>(B0 * Q * B0.transpose())) / T(2))));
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
  // the size of b
  mpreal::set_default_prec(256);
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
  int bits = std::max(48, static_cast<int>(std::ceil(log2_b)) + 32);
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
template <typename T, typename Tint, typename Tgroup>
T HermMassAnyField(OrderLattice<T, Tint> const &L, std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  int d = ord.deg;
  int n = d / 2;
  int m = L.n() / d;
  T local = HermLocalMass<T, Tint, Tgroup>(L, os);
  // the exact part
  T exact(1);
  for (int i = 0; i < n * m - 1; i++) {
    exact /= T(2);
  }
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
