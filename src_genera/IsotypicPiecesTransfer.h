// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_ISOTYPICPIECESTRANSFER_H_
#define SRC_GENERA_ISOTYPICPIECESTRANSFER_H_

// clang-format off
#include "IsotypicPieces.h"
#include "QuadraticGenusSeed.h"
#include "HermitianEnumeration.h"
#include "MassOrderLattice.h"
#include "NumberFieldOrder_parsing.h"
#include "MAT_MatrixPolynomial.h"
#include <algorithm>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_ISOTYPIC_PIECES_TRANSFER
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_ISOTYPIC_PIECES_TRANSFER
#endif

/*
  The isotypic pieces with c copies of rho when End_G(M) is a totally real
  field K (the adjoint is the identity on K, Schur index 1), through the
  quadratic O_K-lattices of rank c, as Oscar does for an isometry of
  irreducible minimal polynomial (representatives_of_hermitian_type): the
  pieces are found from the classes of a finite list of genera of
  quadratic lattices over K (QuadraticGenera.h, enumerated by
  HermitianEnumeration with the mass of MassOrderLattice.h), not from
  sums of twists.

  The transfer. M'' = Lambda' O_K M (PieceModuleOverMaximalOrders), of
  rank n, Lambda' a maximal order of the simple algebra spanned by G, of
  center K of degree d, so Lambda' = End_{O_K}(M'') and M'' is a
  K-vector space of dimension m = n / d. For an O_K-lattice X of K^c with
  a symmetric K-bilinear form h, X (x) M'' is the lattice of V^c, V =
  M'' (x) Q, spanned by the (x_1 m, ..., x_c m), x in X and m in M'', with
  b(x (x) m, y (x) m') = b_M''(h(x, y) m, m'): the Gram block (i, j) is
  C(h_ij)^T A, A the Gram matrix of M'' and C(k) the action of k in K on
  M'' (self-adjoint, so b is symmetric). It is a Lambda'-lattice, G acting
  on each block, positive definite when h is totally positive definite,
  of determinant N(disc X)^m det(A)^c. Conversely every Lambda'-lattice N
  of V^c is X (x) M'' for X = Hom_G(M'', N) (Morita, Lambda' maximal), and
  an isometry of O_K-lattices X -> X' gives a G-isometry of the transfers.

  The pieces. For a piece P (even, of determinant in dets), N = Lambda' P
  is X_P (x) M''. As b(lambda x, mu y) = b(x, lambda^* mu y), b(N, N) is
  in s_b^{-1} Z, s_b = prod p^{e_p}, p^{e_p} lambda^* mu in Z_p rho(G) for
  lambda, mu in Lambda'_p (a_p <= e_p <= 2 a_p, p^{a_p} Lambda'_p in Z_p
  rho(G)), so h(X_P, X_P) is in a = s_b^{-1} dd, dd
  = {k : b(k M'', M'') in Z} (an O_K-ideal); and N_q = P_q at the primes q
  outside G. The lattice X~ = 2 t X_P, t in Q with t a in O_K, is
  integral, of scale in 2 t a, so v_P(det X~) >= c v_P(2 t a), and its
  determinant has the valuations:
  - at a prime q outside G, fixed by det(P) (det N = det P there);
  - at a prime q of G, det N at most det P (N contains P): a bound on the
    sum over the P above q of f_P v_P.
  So X~ is a class of one of the genera of rank c of those determinants
  (positive definite at every real place), and P is a G-sublattice of N
  with Lambda' P = N. Every L between P and N has Lambda' L = N as well,
  so the steps down from N at the primes of G (DownNeighborBases) with
  that cut, and the determinant cut at the primes of G, reach P; the cut
  bounds them by s N, s = prod p^{a_p} (s Lambda' in Z rho(G)). The cut
  depends on Lambda', not only on the isometry class of L, so the lattices
  of one start are told apart by their Hermite normal form in the basis
  of N, and only the pieces are reduced up to isometry. The genera that
  are not those of an X_P only add starts; the pieces are the even
  lattices of determinant in dets among the lattices reached.

  Nothing (the caller turns to IsotypicPiecesTwisted) when the commutant is
  not a totally real field, when no element of the first sums of the basis
  of O_K on M'' generates K, or when the mass of a genus is not computed.

  References:
  - S. Brandhorst and T. Hofmann, Finite subgroups of automorphisms of K3
    surfaces, Forum Math. Sigma 11 (2023), e54. (the lattices with an
    isometry as Hermitian lattices, then their genera)
  - I. Reiner, Maximal Orders, London Math. Soc. Monographs 5, Academic
    Press, 1975. (Theorem 21.6: the maximal orders of M_m(K) are the
    End_{O_K}(Y), and their lattices the Y (x) X)
 */

/*
  The sublattices L of the G-lattice N with Lambda' L = N (lambda the
  operators of Lambda' on the coordinates of N), as their bases (rows, in
  the coordinates of N): the steps down at the primes of primes from N
  (DownNeighborBases), each L kept when keep(gram of L) holds, a condition
  true on every lattice containing one that is looked for. Every L between
  a lattice looked for and N has Lambda' L = N too, so the chains of steps
  reach them all. The cut depends on Lambda', not only on the class of L:
  the lattices are told apart by their Hermite normal forms.
 */
template <typename T, typename Tint, typename F>
std::vector<MyMatrix<T>>
TransferStepsDown(GroupLattice<T> const &NG,
                  std::vector<MyMatrix<T>> const &lambda,
                  std::vector<Tint> const &primes, F keep) {
  int nN = NG.gram.rows();
  std::set<MyMatrix<Tint>> seen;
  std::vector<MyMatrix<T>> queue;
  auto insert = [&](MyMatrix<T> const &B) -> void {
    if (!keep(MyMatrix<T>(B * NG.gram * B.transpose()))) {
      return;
    }
    // Lambda' L = N: the rows of B and their images span N
    MyMatrix<T> Gen = B;
    for (auto const &lam : lambda) {
      Gen = Concatenate(Gen, MyMatrix<T>(B * lam.transpose()));
    }
    if (T_abs(DeterminantMat(GetZbasis(Gen))) != 1) {
      return;
    }
    MyMatrix<Tint> H = ComputeRowHermiteNormalForm_second(
        UniversalMatrixConversion<Tint, T>(B));
    if (seen.insert(H).second) {
      queue.push_back(B);
    }
  };
  insert(IdentityMat<T>(nN));
  for (size_t pos = 0; pos < queue.size(); pos++) {
    MyMatrix<T> B = queue[pos];
    GroupLattice<T> L = GroupLatticeInBasis(NG, B);
    for (auto const &p : primes) {
      T_small_prime p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
      for (auto const &Z : DownNeighborBases(L, p_s)) {
        insert(MyMatrix<T>(Z * B));
      }
    }
  }
  return queue;
}

// The block diagonal matrix of c copies of X.
template <typename T>
MyMatrix<T> TransferBlockDiagonal(MyMatrix<T> const &X, int c) {
  int n = X.rows();
  MyMatrix<T> R = ZeroMatrix<T>(c * n, c * n);
  for (int i = 0; i < c; i++) {
    R.block(i * n, i * n, n, n) = X;
  }
  return R;
}

template <typename T, typename Tint, typename Tgroup>
std::optional<std::vector<GroupLattice<T>>>
IsotypicPiecesQuadraticTransfer(GroupLattice<T> const &M_in, int c,
                                std::vector<Tint> const &dets,
                                std::ostream &os) {
  std::vector<MyMatrix<T>> C = IntegralCommutantBasis<T, Tint>(M_in);
  int d = UniversalScalarConversion<int, size_t>(C.size());
  if (d < 2 || SelfAdjointCommutantBasis<T, Tint>(M_in).size() != C.size()) {
    return {};
  }
  for (auto const &x : C) {
    for (auto const &y : C) {
      if (x * y != y * x) {
        return {};
      }
    }
  }
  std::optional<PieceModuleData<T, Tint>> opt_md =
      PieceModuleOverMaximalOrders<T, Tint>(M_in, C, dets);
  if (!opt_md) {
    return {};
  }
  GroupLattice<T> const &M = opt_md->M;
  std::vector<Tint> const &gp = opt_md->gp;
  std::vector<int> const &hi = opt_md->hi;
  int n = M.gram.rows();
  int m = n / d;
  MyMatrix<T> const &A = M.gram;
  // the primes of G with a_p > 0 (elsewhere Lambda'_p = Z_p rho(G) and P_p
  // = N_p), and Lambda' on c copies of M''
  std::vector<Tint> gp_s;
  for (size_t ip = 0; ip < gp.size(); ip++) {
    if (opt_md->orders[ip].a > 0) {
      gp_s.push_back(gp[ip]);
    }
  }
  std::vector<MyMatrix<T>> lambda_c;
  for (auto const &o : opt_md->orders) {
    for (auto const &lam : o.basis) {
      lambda_c.push_back(TransferBlockDiagonal(lam, c));
    }
  }
  std::vector<MyMatrix<T>> gens_c;
  for (auto const &g : M.gens) {
    gens_c.push_back(TransferBlockDiagonal(g, c));
  }
  // s_b = prod p^{e_p}, e_p the least e with p^e lambda^* mu in Z_p rho(G)
  // for the lambda, mu of Lambda'_p (a_p <= e_p <= 2 a_p): b(lambda x, mu
  // y) = b(x, lambda^* mu y), so b(Lambda' P, Lambda' P) is in s_b^{-1} Z
  // for an integral G-lattice P
  T s_b(1);
  {
    MyMatrix<T> Lb = GetZbasis(FlattenMatrices(GroupElementsOnLattice(M)));
    MyMatrix<T> Ainv = Inverse(A);
    for (size_t ip = 0; ip < gp.size(); ip++) {
      int e = 0;
      for (auto const &lam : opt_md->orders[ip].basis) {
        MyMatrix<T> lam_adj = Ainv * lam.transpose() * A;
        for (auto const &mu : opt_md->orders[ip].basis) {
          MyMatrix<T> Y = lam_adj * mu;
          std::optional<MyVector<T>> opt =
              SolutionMat(Lb, GetMatrixRow(FlattenMatrices<T>({Y}), 0));
#ifdef SANITY_CHECK_ISOTYPIC_PIECES_TRANSFER
          if (!opt) {
            std::cerr << "ISOM_PIECES: transfer, lambda^* mu is not in the "
                         "algebra of G\n";
            throw TerminalException{1};
          }
#endif
          for (int i = 0; i < opt->size(); i++) {
            if ((*opt)(i) != 0) {
              e = std::max(e, -RationalValuation<T, Tint>((*opt)(i), gp[ip]));
            }
          }
        }
      }
      s_b *= MyPow<T>(UniversalScalarConversion<T, Tint>(gp[ip]), e);
    }
  }
  // iota(p): the largest v_p [N : L], L a G-sublattice with Lambda' L = N.
  // N_p is M''_p^c as a Lambda'_p-module (X_p free over O_K), and the L
  // only depend on that module, so the steps from M''^c give it.
  std::map<Tint, int> iota;
  {
    GroupLattice<T> N0{TransferBlockDiagonal(A, c), gens_c};
    for (auto const &B : TransferStepsDown<T, Tint>(
             N0, lambda_c, gp_s,
             [](MyMatrix<T> const &) -> bool {
               return true;
             })) {
      T idx = T_abs(DeterminantMat(B));
      for (auto const &p : gp_s) {
        iota[p] = std::max(iota[p], RationalValuation<T, Tint>(idx, p));
      }
    }
  }
  // theta: an element of O_K generating K, among the basis of O_K on M''
  // and the sums of two of its elements
  std::vector<MyMatrix<T>> OK =
      CommutativeMaximalOrder<T, Tint>(IntegralCommutantBasis<T, Tint>(M));
  std::vector<MyMatrix<T>> l_cand = OK;
  for (size_t i = 0; i < OK.size(); i++) {
    for (size_t j = i + 1; j < OK.size(); j++) {
      l_cand.push_back(OK[i] + OK[j]);
    }
  }
  std::optional<MyMatrix<T>> opt_theta;
  std::vector<T> mu;
  for (auto const &x : l_cand) {
    std::vector<T> mu_x = MinimalPolynomialCoeffs(x);
    if (UniversalScalarConversion<int, size_t>(mu_x.size()) == d + 1) {
      opt_theta = x;
      mu = mu_x;
      break;
    }
  }
  if (!opt_theta) {
    return {};
  }
  std::vector<std::string> l_poly;
  for (auto const &a : mu) {
    std::ostringstream ss;
    ss << a;
    l_poly.push_back(ss.str());
  }
  NumberFieldOrder<T, Tint> ord = TotallyRealOrderOfPolynomial<T, Tint>(
      l_poly, "ISOM_PIECES: the commutant field");
  // C(e_a), the basis of O_K on M''
  std::vector<MyMatrix<T>> pw{IdentityMat<T>(n)};
  for (int k = 1; k < d; k++) {
    pw.push_back(pw.back() * *opt_theta);
  }
  std::vector<MyMatrix<T>> Ce;
  for (int a = 0; a < d; a++) {
    MyMatrix<T> X = ZeroMatrix<T>(n, n);
    for (int k = 0; k < d; k++) {
      X += ord.basis_theta(a, k) * pw[k];
    }
    Ce.push_back(X);
  }
  auto action = [&](MyVector<T> const &x_e) -> MyMatrix<T> {
    MyMatrix<T> X = ZeroMatrix<T>(n, n);
    for (int a = 0; a < d; a++) {
      if (x_e(a) != 0) {
        X += x_e(a) * Ce[a];
      }
    }
    return X;
  };
#ifdef SANITY_CHECK_ISOTYPIC_PIECES_TRANSFER
  // O_K preserves M'' (it is in the maximal orders), commutes with G and
  // is self-adjoint
  for (auto const &X : Ce) {
    if (!IsIntegralMatrix(X) || X.transpose() * A != A * X) {
      std::cerr << "ISOM_PIECES: transfer, O_K is not integral and "
                   "self-adjoint on M''\n";
      throw TerminalException{1};
    }
    for (auto const &g : M.gens) {
      if (g * X != X * g) {
        std::cerr << "ISOM_PIECES: transfer, O_K does not commute with G\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  // dd = {y : A C(y) integral} on the basis e: the dual of the Z-span of
  // the columns of the matrix of the A C(e_a) (rows a, n^2 columns)
  MyMatrix<T> F(n * n, d);
  for (int a = 0; a < d; a++) {
    MyMatrix<T> AC = A * Ce[a];
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        F(i * n + j, a) = AC(i, j);
      }
    }
  }
  MyMatrix<T> Rb = GetZbasis(F);
  MyMatrix<T> Dd = MyMatrix<T>(Inverse(Rb).transpose());
  // t = s_b / g, g the content of dd (dd in g O_K, as large as possible)
  Tint den_dd(1);
  for (int i = 0; i < d; i++) {
    for (int a = 0; a < d; a++) {
      den_dd = LCMpair(den_dd, GetDenominator_z(Dd(i, a)));
    }
  }
  T den_dd_T = UniversalScalarConversion<T, Tint>(den_dd);
  Tint num_dd(0);
  for (int i = 0; i < d; i++) {
    for (int a = 0; a < d; a++) {
      num_dd = GcdPair(num_dd,
                       UniversalScalarConversion<Tint, T>(Dd(i, a) * den_dd_T));
    }
  }
  T g_dd = UniversalScalarConversion<T, Tint>(T_abs(num_dd)) / den_dd_T;
  T two_t = T(2) * s_b / g_dd;
  // the rational primes where the valuations are not 0
  std::set<Tint> l_q{Tint(2)};
  auto add_primes = [&](T const &x) -> void {
    for (auto const &q : PrimeDivisors(GetNumerator_z(x))) {
      l_q.insert(q);
    }
    for (auto const &q : PrimeDivisors(GetDenominator_z(x))) {
      l_q.insert(q);
    }
  };
  for (auto const &dd : dets) {
    add_primes(UniversalScalarConversion<T, Tint>(dd));
  }
  for (auto const &p : gp) {
    l_q.insert(p);
  }
  add_primes(two_t);
  T detA = DeterminantMat(A);
  add_primes(detA);
  HermPrimeCache<T, Tint> cache(ord);
  // the valuations dv_of of the determinants of the X~, by det of P
  std::set<std::map<QuadGeneraPrimeKey<Tint>, int>> l_dv;
  for (auto const &dd : dets) {
    T dd_T = UniversalScalarConversion<T, Tint>(dd);
    // per q, the lists of the valuations at the primes above q
    std::vector<std::vector<std::vector<int>>> per_q;
    std::vector<Tint> l_ell;
    bool possible = true;
    for (auto const &q : l_q) {
      std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(q);
      bool in_G = std::find(gp.begin(), gp.end(), q) != gp.end();
      int v_t = c * d * RationalValuation<T, Tint>(two_t, q);
      int v_A = c * RationalValuation<T, Tint>(detA, q);
      int v_P = RationalValuation<T, Tint>(dd_T, q);
      // v_q(det N) in [v_q(det P) - 2 iota(q), v_q(det P)] (exactly
      // v_q(det P) outside G), det N = N(disc X)^m det(A)^c: the sum of
      // the f_P v_P(det X~) in [tot_lo, tot]
      int io = in_G ? iota[q] : 0;
      int num = v_P - v_A;
      auto floor_div = [&](int a) -> int {
        return a >= 0 ? a / m : -((-a + m - 1) / m);
      };
      int tot = v_t + floor_div(num);
      int tot_lo = v_t - floor_div(-(num - 2 * io));
      if (tot < 0 || tot_lo > tot) {
        possible = false;
        break;
      }
      tot_lo = std::max(tot_lo, 0);
      // v_P >= c w, w = v_P(2 t a), the scale of X~ being in 2 t a
      std::vector<int> lo(l_prime.size(), 0), up(l_prime.size(), tot);
      for (size_t k = 0; k < l_prime.size(); k++) {
        int w = VALUATION_OF_ZERO;
        for (int i = 0; i < d; i++) {
          MyVector<T> y = two_t / s_b * GetMatrixRow(Dd, i);
          w = std::min(w, PrimeIdealVal(ord, l_prime[k], y));
        }
        lo[k] = c * w;
      }
      std::vector<std::vector<int>> l_vec;
      std::vector<int> cur(l_prime.size(), 0);
      std::function<void(size_t, int)> rec = [&](size_t k, int sum) -> void {
        if (k == l_prime.size()) {
          if (sum >= tot_lo && sum <= tot) {
            l_vec.push_back(cur);
          }
          return;
        }
        for (int v = lo[k]; v <= up[k] && sum + l_prime[k].f * v <= tot; v++) {
          cur[k] = v;
          rec(k + 1, sum + l_prime[k].f * v);
        }
      };
      rec(0, 0);
      if (l_vec.empty()) {
        possible = false;
        break;
      }
      per_q.push_back(l_vec);
      l_ell.push_back(q);
    }
    if (!possible) {
      continue;
    }
    std::vector<int> sizes;
    for (auto const &l : per_q) {
      sizes.push_back(UniversalScalarConversion<int, size_t>(l.size()));
    }
    for (std::vector<int> const &idx : BlockIterationMultiple(sizes)) {
      std::map<QuadGeneraPrimeKey<Tint>, int> dv_of;
      for (size_t iq = 0; iq < per_q.size(); iq++) {
        std::vector<int> const &vec = per_q[iq][idx[iq]];
        for (size_t k = 0; k < vec.size(); k++) {
          if (vec[k] > 0) {
            dv_of[{l_ell[iq], k}] = vec[k];
          }
        }
      }
      l_dv.insert(dv_of);
    }
  }
  // the classes of the genera, transferred
  std::vector<int> negatives(d, 0);
  std::vector<GroupLattice<T>> starts;
#ifdef DEBUG_ISOTYPIC_PIECES_TRANSFER
  size_t n_genus = 0, n_class = 0;
#endif
  for (auto const &dv_of : l_dv) {
    QuadGeneraGlobalData<T, Tint> gd = QuadGeneraSetup(ord, dv_of, os);
    for (auto const &G : QuadraticGenera(gd, c, negatives, os)) {
#ifdef DEBUG_ISOTYPIC_PIECES_TRANSFER
      n_genus++;
#endif
      HermSeed<T, Tint> seed = QuadSeedOfGenus(gd, G, negatives, os);
      OrderLattice<T, Tint> L0 =
          OrderLatticeOfBasis(ord, seed.ring, seed.basis);
      OrderLatticeMass<T> om =
          MassOfOrderLattice<T, Tint>(L0, {}, QuadLValueMethod::Mpfr, os);
      if (!om.mass) {
#ifdef DEBUG_ISOTYPIC_PIECES_TRANSFER
        os << "ISOM_PIECES: transfer, no mass for a genus\n";
#endif
        return {};
      }
      HermEnumResult<T, Tint> res = HermitianEnumeration<T, Tint, Tgroup>(
          ord, seed, *om.mass, OrderEnumOptions<Tint>{}, os);
      if (!res.complete) {
        return {};
      }
      // the ambient V^c: blocks C(h_ij / 2t)^T A, G on each block
      MyMatrix<T> Gram(c * n, c * n);
      for (int i = 0; i < c; i++) {
        for (int j = 0; j < c; j++) {
          MyMatrix<T> Hij = ZeroMatrix<T>(n, n);
          for (int k = 0; k < d; k++) {
            Hij += (seed.h[k](i, j) / two_t) * pw[k];
          }
          MyMatrix<T> blk = Hij.transpose() * A;
          for (int u = 0; u < n; u++) {
            for (int v = 0; v < n; v++) {
              Gram(i * n + u, j * n + v) = blk(u, v);
            }
          }
        }
      }
      // G on each block, then Lambda' on each block
      GroupLattice<T> amb{Gram, gens_c};
      amb.gens.insert(amb.gens.end(), lambda_c.begin(), lambda_c.end());
      for (auto const &cl : res.l_class) {
#ifdef DEBUG_ISOTYPIC_PIECES_TRANSFER
        n_class++;
#endif
        // the x (x) e_r: block j the column r of C(x_j), x_j = sum_a
        // x(a c + j) e_a
        MyMatrix<T> Gen(cl.basis.rows() * n, c * n);
        int row = 0;
        for (int ix = 0; ix < cl.basis.rows(); ix++) {
          std::vector<MyMatrix<T>> Cx;
          for (int j = 0; j < c; j++) {
            MyVector<T> x_e(d);
            for (int a = 0; a < d; a++) {
              x_e(a) = cl.basis(ix, a * c + j);
            }
            Cx.push_back(action(x_e));
          }
          for (int r = 0; r < n; r++) {
            for (int j = 0; j < c; j++) {
              for (int u = 0; u < n; u++) {
                Gen(row, j * n + u) = Cx[j](u, r);
              }
            }
            row++;
          }
        }
        GroupLattice<T> N = GroupLatticeOfRows(amb, Gen);
#ifdef SANITY_CHECK_ISOTYPIC_PIECES_TRANSFER
        if (!IsPositiveDefinite(N.gram, os)) {
          std::cerr << "ISOM_PIECES: transfer, X (x) M'' is not positive "
                       "definite\n";
          throw TerminalException{1};
        }
#endif
        // N is integral outside the primes of G, else not an N_P
        bool ok = true;
        for (auto const &q :
             PrimeDivisors(UniversalScalarConversion<Tint, T>(
                 MatrixDenominator(N.gram)))) {
          if (std::find(gp.begin(), gp.end(), q) == gp.end()) {
            ok = false;
          }
        }
        if (ok) {
          starts.push_back(N);
        }
      }
    }
  }
#ifdef DEBUG_ISOTYPIC_PIECES_TRANSFER
  for (auto const &[p, v] : iota) {
    os << "ISOM_PIECES: transfer, iota(" << p << ") = " << v << "\n";
  }
  os << "ISOM_PIECES: transfer, [K:Q] = " << d << ", s_b = " << s_b
     << ", 2t = " << two_t << ", "
     << l_dv.size() << " determinants, " << n_genus << " genera, " << n_class
     << " classes, " << starts.size() << " starts\n";
#endif
  // the steps down from each start N, with the cuts Lambda' L = N and
  // v_p(det L) <= hi at the primes of G
  std::set<std::vector<MyMatrix<T>>> known_P;
  std::vector<GroupLattice<T>> res;
#ifdef DEBUG_ISOTYPIC_PIECES_TRANSFER
  size_t n_lattice = 0;
#endif
  for (size_t i_s = 0; i_s < starts.size(); i_s++) {
    GroupLattice<T> NG = starts[i_s];
    std::vector<MyMatrix<T>> lambda(NG.gens.begin() + gens_c.size(),
                                    NG.gens.end());
    NG.gens.resize(gens_c.size());
    std::vector<MyMatrix<T>> queue = TransferStepsDown<T, Tint>(
        NG, lambda, gp_s,
        [&](MyMatrix<T> const &G_B) -> bool {
          T det = DeterminantMat(G_B);
          for (size_t ip = 0; ip < gp.size(); ip++) {
            if (RationalValuation<T, Tint>(det, gp[ip]) > hi[ip]) {
              return false;
            }
          }
          return true;
        });
#ifdef DEBUG_ISOTYPIC_PIECES_TRANSFER
    n_lattice += queue.size();
#endif
#ifdef DEBUG_ISOTYPIC_PIECES_TRANSFER
    os << "ISOM_PIECES: transfer, start " << i_s << " of det "
       << DeterminantMat(NG.gram) << ", " << queue.size() << " lattices\n";
#endif
    for (auto const &B : queue) {
      GroupLattice<T> L = GroupLatticeInBasis(NG, B);
      if (!IsEvenIntegralGram(L.gram)) {
        continue;
      }
      Tint det_L = UniversalScalarConversion<Tint, T>(DeterminantMat(L.gram));
      if (!std::binary_search(dets.begin(), dets.end(), det_L)) {
        continue;
      }
      auto [key, Lc] = PieceCanonicalKey<T, Tint, Tgroup>(L, os);
      if (known_P.insert(key).second) {
        res.push_back(Lc);
      }
    }
  }
#ifdef DEBUG_ISOTYPIC_PIECES_TRANSFER
  os << "ISOM_PIECES: transfer, " << n_lattice << " lattices, " << res.size()
     << " pieces of admissible determinant\n";
#endif
  return res;
}

// clang-format off
#endif  // SRC_GENERA_ISOTYPICPIECESTRANSFER_H_
// clang-format on
