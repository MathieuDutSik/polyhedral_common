// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_THETASERIES_H_
#define SRC_GENERA_THETASERIES_H_

// clang-format off
#include "Shvec_exact.h"
#include <unordered_map>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_THETA_SERIES
#endif

/*
  The theta series of a positive definite integral lattice L of Gram matrix
  G, the generating series of its representation numbers:

  - of degree 1, theta_L = sum_k r_L(k) q^k, r_L(k) the number of x in L
    with x^T G x = k (for an even lattice the classical series in q^{x.x/2}
    has the same coefficients at the even k);
  - of degree 2, the number r_L(T) of the pairs (x, y) of vectors of L with
    Gram matrix T = [[a, b], [b, c]], for the reduced T, 0 <= 2 b <= a <= c
    (every T is GL_2(Z)-equivalent to one of them, and r_L is invariant).

  The coefficients are counts of vectors that are not listed (only those of
  norm at most N are, for degree 2), so they are a Tint. Their average over
  the genus, weighted by 1 / |O(L)|, is the coefficient of the Siegel
  Eisenstein series (Siegel's theorem), which the CI checks against the
  local densities of GENUS_LocalDensity.

  References:
  - J. H. Conway and N. J. A. Sloane, Sphere Packings, Lattices and Groups,
    Springer, 3rd ed., 1999. (Chapter 2, Section 2.3, the theta series)
  - C. L. Siegel, Über die analytische Theorie der quadratischen Formen,
    Ann. of Math. 36, 1935.
 */

/*
  The vectors of norm k <= N up to sign, by norm: the list of norm k at the
  index k (index 0 empty).
 */
template <typename T, typename Tint>
std::vector<std::vector<MyVector<Tint>>>
ThetaVectorsByNorm(MyMatrix<T> const &G, int N, std::ostream &os) {
  std::vector<std::vector<MyVector<Tint>>> by_norm(N + 1);
  if (N < 1) {
    return by_norm;
  }
  auto f_ins = [&](MyVector<Tint> const &x, T const &norm) -> void {
    int k = UniversalScalarConversion<int, T>(norm);
    by_norm[k].push_back(x);
  };
  computeLevel_GramMat_f<T, Tint>(G, UniversalScalarConversion<T, int>(N), f_ins, os);
  return by_norm;
}

/*
  The coefficients r_L(0), ..., r_L(N) of the theta series of degree 1, by
  the enumeration of the vectors of norm at most N, counted without being
  stored.
 */
template <typename T, typename Tint>
std::vector<Tint> ThetaSeries(MyMatrix<T> const &G, int N, std::ostream &os) {
  std::vector<Tint> coeff(N + 1, Tint(0));
  coeff[0] = Tint(1);
  if (N < 1) {
    return coeff;
  }
  auto f_ins = [&]([[maybe_unused]] MyVector<Tint> const &x,
                   T const &norm) -> void {
    int k = UniversalScalarConversion<int, T>(norm);
#ifdef SANITY_CHECK_THETA_SERIES
    MyVector<T> x_T = UniversalVectorConversion<T, Tint>(x);
    if (x_T.dot(G * x_T) != norm || k < 1 || k > N) {
      std::cerr << "THETA: a vector of norm " << norm
                << " is not of the norm given or out of the range [1, " << N
                << "]\n";
      throw TerminalException{1};
    }
#endif
    // x and -x
    coeff[k] += Tint(2);
  };
  computeLevel_GramMat_f<T, Tint>(G, UniversalScalarConversion<T, int>(N), f_ins, os);
  return coeff;
}

// The coefficient r_L(T) of the theta series of degree 2 at T = [[a, b], [b, c]].
template <typename Tint> struct ThetaDegreeTwoCoefficient {
  int a;
  int b;
  int c;
  Tint count;
};

/*
  The coefficients of degree 2 at the reduced T with c <= N, in the order of
  (a, c, b). A pair (x, y) of Gram matrix T, a, c > 0, has x of norm a and
  y of norm c, both listed up to sign: each listed pair (x, y) gives the
  four pairs (+-x, +-y), of inner products b and -b, so the count at b >= 0
  is 2 times the listed pairs of inner product b plus 2 times those of -b
  (the two coincide at b = 0). At a = 0, x = 0 and r_L(T) = r_L(c).
 */
template <typename T, typename Tint>
std::vector<ThetaDegreeTwoCoefficient<Tint>>
ThetaSeriesDegreeTwo(MyMatrix<T> const &G, int N, std::ostream &os) {
  std::vector<std::vector<MyVector<Tint>>> by_norm =
      ThetaVectorsByNorm<T, Tint>(G, N, os);
  MyMatrix<Tint> G_int = UniversalMatrixConversion<Tint, T>(G);
  std::vector<ThetaDegreeTwoCoefficient<Tint>> res;
  res.push_back({0, 0, 0, Tint(1)});
  for (int c = 1; c <= N; c++) {
    res.push_back({0, 0, c, Tint(2) * Tint(by_norm[c].size())});
  }
  for (int a = 1; a <= N; a++) {
    for (int c = a; c <= N; c++) {
      // the listed pairs by their inner product b, |2 b| <= a
      std::unordered_map<int, Tint> by_b;
      for (auto const &x : by_norm[a]) {
        MyVector<Tint> Gx = G_int * x;
        for (auto const &y : by_norm[c]) {
          Tint b_T = Gx.dot(y);
          if (Tint(2) * T_abs(b_T) <= Tint(a)) {
            by_b[UniversalScalarConversion<int, Tint>(b_T)] += Tint(1);
          }
        }
      }
      for (int b = 0; 2 * b <= a; b++) {
        // y = +-x only when a = c and x.y = +-a, excluded by |2 b| <= a
        res.push_back({a, b, c, Tint(2) * (by_b[b] + by_b[-b])});
      }
    }
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_THETASERIES_H_
// clang-format on
