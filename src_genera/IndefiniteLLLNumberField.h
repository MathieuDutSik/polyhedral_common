// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_INDEFINITELLLNUMBERFIELD_H_
#define SRC_GENERA_INDEFINITELLLNUMBERFIELD_H_

// clang-format off
#include "NumberFieldOrder.h"
#include "NumberFieldSquareRoot.h"
#include "QuadraticIsotropy.h"
#include "FieldGram.h"
#include "ExceptionsFunc.h"
#include <cstddef>
#include <iostream>
#include <optional>
#include <string>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_INDEFINITE_LLL_NUMBER_FIELD
#endif

/*
  The indefinite LLL of D. Simon (src_isotropy/Indefinite_LLL.h) over the
  ring of integers O_K of a number field, on the free module O_K^n with a
  nondegenerate symmetric form G over K (not necessarily definite). An
  experiment: no such algorithm is known in the literature (C. Fieker,
  D. Stehle, Short bases of lattices over number fields, ANTS-IX (2010),
  reduce O_K-modules through the Z-lattice of rank nd instead).

  The Gram-Schmidt orthogonalization is over K, from the Gram matrix: the
  values r_i = q(b*_i) and the coefficients mu_ij in K. A zero r_i (the
  first one) gives the isotropic vector b*_i, as over Q. The size reduction
  subtracts from b_i an element r of O_K close to mu_ij times b_j. The
  exchange of b_{k-1} and b_k is done when

      |N(r_k + mu_{k,k-1}^2 r_{k-1})| < c |N(r_{k-1})|,

  N the norm of K / Q: the new r_{k-1} is the left-hand side, so the norm
  of the leading minor d_{k-1} of the Gram matrix is multiplied by less
  than c and the others are unchanged. The form being first scaled by an
  integer so that its entries are in O_K, the d_i are in O_K, of norm at
  least 1 in absolute value: the algorithm ends, for any K.

  What is not carried over from Q is the quality of the output. Over Q the
  size reduction gives |mu| <= 1/2, so the exchange condition fails only
  when |r_k| >= (c - 1/4) |r_{k-1}|, and |r_1| is bounded by the
  determinant. Over K the bound needs |sigma(mu - r)| small at every
  archimedean place sigma: for an imaginary quadratic field, |N(mu - r)|
  < 1 for every mu (norm-Euclidean), which fails for Q(sqrt(-5)); with
  several places, the units let |sigma(r_k)| / |sigma(r_{k-1})| differ
  from place to place, which no norm condition controls. The result
  records the largest |N(mu - r)| left by the size reduction
  (max_residual_norm) to measure the first point.
 */

// How the coefficient mu in K is rounded to an element of O_K.
enum class KRounding {
  // the coordinates on the integral basis e of O_K, rounded
  Coordinates,
  // then steps of +-e_a as long as |N(mu - r)| decreases
  NormGreedy
};

/*
  The constant c of the exchange condition, on the norms: any c < 1 makes
  the algorithm end; 3/4 is the classical value of LLL, (7/8 on |.| in
  Indefinite_LLL.h over Q), taken here on |N| for a first experiment.
 */
inline constexpr int K_INDEFINITE_LLL_C_NUM = 3;
inline constexpr int K_INDEFINITE_LLL_C_DEN = 4;

template <typename T> struct KIndefiniteLLLResult {
  // the reduced Gram matrix and the basis (rows, on the input basis)
  FieldGram<T> Gred;
  FieldGram<T> B;
  // an isotropic vector met by the Gram-Schmidt process (on the input basis)
  std::optional<std::vector<ElemE<T>>> isotropic;
  size_t n_swap;
  size_t n_size_reduction;
  // the largest |N(mu - r)| left by the size reductions
  T max_residual_norm;
};

/*
  The units balancing the b_i: with several archimedean places the norm
  conditions above do not see how |sigma(r_i)| is spread over the places,
  and b_i -> u b_i (u a unit) changes r_i into u^2 r_i and the mu_ij into
  u mu_ij, so that their rounding differs. The size of x is measured by
  F(x) = ||M_x||_F^2, the squared Frobenius norm of the multiplication
  matrix of x on the integral basis e: a positive definite quadratic form
  on K (x R), within factors depending on K of T2(x) = sum |sigma(x)|^2, and
  exact for any field, complex places included (T2 is only rational for a
  totally real or CM field). b_i is multiplied by the units u of the list
  as long as F(r_i) decreases (r_i u^2 has a fixed norm). The units are
  those of small F: a subgroup of finite index is enough to balance.
 */
template <typename T> struct KIndefiniteLLLOptions {
  KRounding rounding;
  // the units (with their inverses); empty: no balancing
  std::vector<ElemE<T>> units;
};

/*
  The bound on F(u) / [K : Q]^2 of the units searched (KSmallUnits), for
  the experiments: 64 contains the fundamental units of the real quadratic
  fields of the tests (F(eps) = 7, 15, 3, 119 for 1 + sqrt(2), 2 + sqrt(3),
  (1 + sqrt(5)) / 2, 3 + sqrt(10), against 64 * 4 = 256).
 */
inline constexpr int K_INDEFINITE_LLL_UNIT_BOUND_PER_DEGREE_SQ = 64;

// The Gram matrix of F(x) = ||M_x||_F^2 on the basis e: Tr(M_a^T M_b).
template <typename T, typename Tint>
MyMatrix<T> KFrobeniusForm(NumberFieldOrder<T, Tint> const &ord) {
  int d = ord.deg;
  MyMatrix<T> Q(d, d);
  for (int a = 0; a < d; a++) {
    for (int b = 0; b < d; b++) {
      MyMatrix<Tint> P = ord.mult[a].transpose() * ord.mult[b];
      Q(a, b) = UniversalScalarConversion<T, Tint>(P.trace());
    }
  }
  return Q;
}

template <typename T> T KAbsNorm(ElemE<T> const &x, NumberField<T> const &K) {
  return T_abs(DeterminantMat(EMulMatrix(x, K)));
}

// The units u != +-1 of O_K with F(u) at most the bound (both of each pair
// +-u, and the inverses being among them).
template <typename T, typename Tint>
std::vector<ElemE<T>> KSmallUnits(NumberFieldOrder<T, Tint> const &ord,
                                  std::ostream &os) {
  NumberField<T> const &K = ord.field;
  std::vector<ElemE<T>> res;
  if (ord.deg == 1) {
    return res;
  }
  CVPSolver<T, Tint> solver(KFrobeniusForm(ord), os);
  T bound = UniversalScalarConversion<T, int>(
      K_INDEFINITE_LLL_UNIT_BOUND_PER_DEGREE_SQ * ord.deg * ord.deg);
  for (auto const &v : solver.at_most_norm_vectors(bound)) {
    if (IsZeroVector(v)) {
      continue;
    }
    ElemE<T> x = ord.to_theta(UniversalVectorConversion<T, Tint>(v));
    if (KAbsNorm(x, K) != 1 || EIsZero(ESub(x, EOne(K), K), K) ||
        EIsZero(EAdd(x, EOne(K), K), K)) {
      continue;
    }
    res.push_back(x);
  }
  return res;
}

// An element r of O_K close to mu (on the powers of theta).
template <typename T, typename Tint>
ElemE<T> KRoundToOrder(NumberFieldOrder<T, Tint> const &ord, ElemE<T> const &mu,
                       KRounding rounding) {
  NumberField<T> const &K = ord.field;
  int d = ord.deg;
  MyVector<T> c = ord.to_e(mu);
  MyVector<T> r(d);
  for (int a = 0; a < d; a++) {
    r(a) = UniversalScalarConversion<T, Tint>(
        UniversalNearestScalarInteger<Tint, T>(c(a)));
  }
  if (rounding == KRounding::NormGreedy) {
    auto residual = [&](MyVector<T> const &v) -> T {
      return KAbsNorm(ESub(mu, ord.to_theta(v), K), K);
    };
    // each step decreases |N(mu - r)|, a rational of bounded denominator
    T best = residual(r);
    bool improved = true;
    while (improved && best > 0) {
      improved = false;
      for (int a = 0; a < d && !improved; a++) {
        for (int s : {1, -1}) {
          MyVector<T> v = r;
          v(a) += s;
          T val = residual(v);
          if (val < best) {
            best = val;
            r = v;
            improved = true;
            break;
          }
        }
      }
    }
  }
  return ord.to_theta(r);
}

/*
  The Gram-Schmidt values r_i and coefficients mu_ij of the Gram matrix G,
  and the first i with r_i = 0 if any (n otherwise), with the coefficients
  on the b_j of the isotropic b*_i.
 */
template <typename T> struct KGramSchmidt {
  std::vector<ElemE<T>> r;
  FieldGram<T> mu;
  size_t i_zero;
  std::vector<ElemE<T>> isotropic_coeff;
};

template <typename T>
KGramSchmidt<T> KGramSchmidtOfGram(FieldGram<T> const &G,
                                   NumberField<T> const &K) {
  size_t n = G.n;
  KGramSchmidt<T> res{{}, FieldGram<T>(n, K), n, {}};
  // the coefficients of the b*_i on the b_j
  std::vector<std::vector<ElemE<T>>> C;
  for (size_t i = 0; i < n; i++) {
    std::vector<ElemE<T>> Ci(n, EZero(K));
    Ci[i] = EOne(K);
    for (size_t j = 0; j < i; j++) {
      ElemE<T> s = G(i, j);
      for (size_t l = 0; l < j; l++) {
        s = ESub(s, EMul(EMul(res.mu(j, l), res.mu(i, l), K), res.r[l], K), K);
      }
      res.mu(i, j) = EMul(s, EInv(res.r[j], K), K);
      for (size_t t = 0; t < n; t++) {
        Ci[t] = ESub(Ci[t], EMul(res.mu(i, j), C[j][t], K), K);
      }
    }
    ElemE<T> ri = G(i, i);
    for (size_t l = 0; l < i; l++) {
      ri = ESub(ri, EMul(EMul(res.mu(i, l), res.mu(i, l), K), res.r[l], K), K);
    }
    if (EIsZero(ri, K)) {
      res.i_zero = i;
      res.isotropic_coeff = Ci;
      return res;
    }
    res.r.push_back(ri);
    C.push_back(Ci);
  }
  return res;
}

// The integer m such that m G has its entries in O_K.
template <typename T, typename Tint>
T KIntegralScale(NumberFieldOrder<T, Tint> const &ord, FieldGram<T> const &G) {
  Tint m(1);
  for (auto const &x : G.entries) {
    MyVector<T> c = ord.to_e(x);
    for (int a = 0; a < ord.deg; a++) {
      m = LCMpair(m, UniversalScalarConversion<Tint, T>(GetDenominator(c(a))));
    }
  }
  return UniversalScalarConversion<T, Tint>(m);
}

template <typename T, typename Tint>
KIndefiniteLLLResult<T> KIndefiniteLLL(NumberFieldOrder<T, Tint> const &ord,
                                       FieldGram<T> const &G_in,
                                       KIndefiniteLLLOptions<T> const &opt) {
  KRounding rounding = opt.rounding;
  NumberField<T> const &K = ord.field;
  size_t n = G_in.n;
  T m = KIntegralScale(ord, G_in);
  FieldGram<T> G = G_in;
  for (auto &x : G.entries) {
    x = EScale(m, x, K);
  }
  FieldGram<T> B(n, K);
  for (size_t i = 0; i < n; i++) {
    B(i, i) = EOne(K);
  }
  T c = T(K_INDEFINITE_LLL_C_NUM) / T(K_INDEFINITE_LLL_C_DEN);
  KIndefiniteLLLResult<T> res{{}, {}, {}, 0, 0, T(0)};
  auto finish = [&]() -> KIndefiniteLLLResult<T> {
    for (auto &x : G.entries) {
      x = EScale(T(1) / m, x, K);
    }
    res.Gred = G;
    res.B = B;
    return res;
  };
  // b_i <- b_i - r b_j
  auto sub_row = [&](size_t i, size_t j, ElemE<T> const &r) -> void {
    G.add_multiple(i, j, ENeg(r, K), K, false);
    for (size_t t = 0; t < n; t++) {
      B(i, t) = ESub(B(i, t), EMul(r, B(j, t), K), K);
    }
  };
  if (n < 2) {
    return finish();
  }
  MyMatrix<T> QF = KFrobeniusForm(ord);
  auto size_f = [&](ElemE<T> const &x) -> T {
    MyVector<T> v = ord.to_e(x);
    return v.dot(QF * v);
  };
  // b_i <- u b_i for the units u decreasing F(r_i); whether one was
  // applied
  auto balance = [&](KGramSchmidt<T> const &gs) -> bool {
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
      ElemE<T> ri = gs.r[i];
      T best = size_f(ri);
      bool improved = true;
      while (improved) {
        improved = false;
        for (auto const &u : opt.units) {
          ElemE<T> u2 = EMul(u, u, K);
          T val = size_f(EMul(u2, ri, K));
          if (val < best) {
            best = val;
            ri = EMul(u2, ri, K);
            G.scale(i, u, K, false);
            for (size_t t = 0; t < n; t++) {
              B(i, t) = EMul(u, B(i, t), K);
            }
            improved = true;
            changed = true;
            break;
          }
        }
      }
    }
    return changed;
  };
  size_t k = 1;
  while (true) {
    KGramSchmidt<T> gs = KGramSchmidtOfGram(G, K);
    if (gs.i_zero == n && !opt.units.empty() && balance(gs)) {
      gs = KGramSchmidtOfGram(G, K);
    }
    if (gs.i_zero < n) {
      std::vector<ElemE<T>> v(n, EZero(K));
      for (size_t j = 0; j < n; j++) {
        for (size_t t = 0; t < n; t++) {
          v[t] = EAdd(v[t], EMul(gs.isotropic_coeff[j], B(j, t), K), K);
        }
      }
      res.isotropic = v;
      return finish();
    }
    // the size reduction, as in Indefinite_LLL.h
    for (size_t ip1 = n; ip1 > 0; ip1--) {
      size_t i = ip1 - 1;
      for (size_t jp1 = i; jp1 > 0; jp1--) {
        size_t j = jp1 - 1;
        ElemE<T> r = KRoundToOrder(ord, gs.mu(i, j), rounding);
        if (!EIsZero(r, K)) {
          res.n_size_reduction++;
          sub_row(i, j, r);
          for (size_t l = 0; l < j; l++) {
            gs.mu(i, l) = ESub(gs.mu(i, l), EMul(r, gs.mu(j, l), K), K);
          }
          gs.mu(i, j) = ESub(gs.mu(i, j), r, K);
        }
        T resid = KAbsNorm(gs.mu(i, j), K);
        if (resid > res.max_residual_norm) {
          res.max_residual_norm = resid;
        }
      }
    }
    ElemE<T> const &mu = gs.mu(k, k - 1);
    ElemE<T> lhs = EAdd(gs.r[k], EMul(EMul(mu, mu, K), gs.r[k - 1], K), K);
    if (KAbsNorm(lhs, K) < c * KAbsNorm(gs.r[k - 1], K)) {
      res.n_swap++;
      G.swap(k - 1, k);
      B.swap_rows(k - 1, k);
      k = (k > 1) ? k - 1 : 1;
    } else {
      k++;
    }
    if (k >= n) {
      break;
    }
  }
  return finish();
}

/*
  An isotropic vector read off a reduced Gram matrix: a zero diagonal
  entry, or a binary principal block [[a, b], [b, c]] whose b^2 - a c is a
  square s^2 in K, giving the vector (s - b) x_i + a x_j (a != 0, else x_i).
  On the basis of G.
 */
template <typename T, typename Tint>
std::optional<std::vector<ElemE<T>>>
KIsotropicFromReducedGram(NumberFieldOrder<T, Tint> const &ord,
                          FieldGram<T> const &G) {
  NumberField<T> const &K = ord.field;
  size_t n = G.n;
  for (size_t i = 0; i < n; i++) {
    if (EIsZero(G(i, i), K)) {
      std::vector<ElemE<T>> v(n, EZero(K));
      v[i] = EOne(K);
      return v;
    }
  }
  for (size_t i = 0; i < n; i++) {
    for (size_t j = i + 1; j < n; j++) {
      ElemE<T> const &a = G(i, i);
      ElemE<T> const &b = G(i, j);
      ElemE<T> disc = ESub(EMul(b, b, K), EMul(a, G(j, j), K), K);
      // disc times the square of an integer den, in O_K
      MyVector<Tint> y = QuadIsotropyIntegralRepresentative(ord, disc);
      std::optional<MyVector<Tint>> opt = NumberFieldSquareRoot(ord, y);
      if (opt) {
        T den = T(1);
        MyVector<T> dc = ord.to_e(disc);
        Tint den_i(1);
        for (int t = 0; t < ord.deg; t++) {
          den_i = LCMpair(den_i, UniversalScalarConversion<Tint, T>(GetDenominator(dc(t))));
        }
        den = UniversalScalarConversion<T, Tint>(den_i);
        ElemE<T> s = EScale(T(1) / den, ord.to_theta(UniversalVectorConversion<T, Tint>(*opt)), K);
        std::vector<ElemE<T>> v(n, EZero(K));
        v[i] = ESub(s, b, K);
        v[j] = a;
        return v;
      }
    }
  }
  return {};
}

// The value q(v) of the form G at v.
template <typename T>
ElemE<T> KEvaluateForm(FieldGram<T> const &G, std::vector<ElemE<T>> const &v,
                       NumberField<T> const &K) {
  ElemE<T> s = EZero(K);
  for (size_t i = 0; i < G.n; i++) {
    for (size_t j = 0; j < G.n; j++) {
      s = EAdd(s, EMul(EMul(v[i], G(i, j), K), v[j], K), K);
    }
  }
  return s;
}

// clang-format off
#endif  // SRC_GENERA_INDEFINITELLLNUMBERFIELD_H_
// clang-format on
