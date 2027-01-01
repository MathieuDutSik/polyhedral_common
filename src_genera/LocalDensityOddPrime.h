// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALDENSITYODDPRIME_H_
#define SRC_GENERA_LOCALDENSITYODDPRIME_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "Basic_functions.h"
#include <algorithm>
#include <unordered_map>
#include <vector>
// clang-format on

/*
  The local densities alpha_P(S, T) at a non-dyadic prime P of a number
  field, for S and T diagonal: the reduction formula and the unit chain of
  LocalDensityBadPrimes.h, written over the residue field F_q of P. The
  formulas only involve q = N(P) and the square classes of the units in
  F_q (O_P^* / O_P^{*2} = F_q^* / F_q^{*2} for P odd), so one code serves
  Z_p (q = p, the Legendre symbol) and the completions O_P of a number
  field (LocalDensityField.h). An entry is pi^val u, given by val and the
  square class sign = +1 or -1 of u; the form is Q(x) = sum_i d_i x_i^2,
  that of T / 2 for an even T (2 a unit at P).

  The quadratic character of -1 in F_q is (-1)^{(q - 1) / 2}, so every
  Legendre symbol of a product reduces to the product of the classes,
  and the hyperbolic plane is <1> + <-1>.
 */

struct OddSquareClass {
  int val;
  int sign;
};

template <typename T> struct OddResidueField {
  // q = N(P), as an exact value of T
  T q;
  // the square class of -1 in F_q
  int sign_m1;
};

template <typename T, typename Tint>
OddResidueField<T> MakeOddResidueField(Tint const &q) {
  return {UniversalScalarConversion<T, Tint>(q),
          (ResInt(q, Tint(4)) == 1) ? 1 : -1};
}

// The square class of (-1)^k x for the square class x.
template <typename T>
int SignedSquareClass(int k, int x, OddResidueField<T> const &F) {
  return (k % 2 == 0) ? x : x * F.sign_m1;
}

// #{x in F_q^r : Q(x) = c} for a non-degenerate quadratic form Q of rank r
// whose determinant has the square class d, c = 0 (c_zero) or a unit of
// class c_sign (Lidl-Niederreiter, Theorems 6.26 and 6.27).
template <typename T>
T QuadraticFormValueCountSq(int r, int d, bool c_zero, int c_sign,
                            OddResidueField<T> const &F) {
  if (r == 0) {
    return c_zero ? T(1) : T(0);
  }
  T base = MyPowSigned(F.q, r - 1);
  if (r % 2 == 0) {
    int eta = SignedSquareClass(r / 2, d, F);
    T nu = c_zero ? F.q - T(1) : T(-1);
    return base + nu * MyPowSigned(F.q, r / 2 - 1) *
                      UniversalScalarConversion<T, int>(eta);
  }
  if (c_zero) {
    return base;
  }
  int eta = SignedSquareClass((r - 1) / 2, c_sign * d, F);
  return base + MyPowSigned(F.q, (r - 1) / 2) *
                    UniversalScalarConversion<T, int>(eta);
}

// A level pi^e T_e of a diagonal form: the rank of T_e and the square
// class of its determinant.
struct OddLevel {
  int rank = 0;
  int sign = 1;
};

// The levels of the diagonal D, by valuation.
inline std::unordered_map<int, OddLevel>
OddLevelsOfDiagonal(std::vector<OddSquareClass> const &D) {
  std::unordered_map<int, OddLevel> levels;
  for (auto const &c : D) {
    OddLevel &lv = levels[c.val];
    lv.rank++;
    lv.sign *= c.sign;
  }
  return levels;
}

/*
  alpha_P(a, T) for T = T_0 + pi T_1 + pi^2 T_2 + ... diagonal, given by
  its levels, a = pi^v u:
      alpha(u, T) = #{T_0 = u} / q^{r-1},
      alpha(pi a', T) = (#{T_0 = 0} - 1) / q^{r-1} + q^{1-r} alpha(a', T'),
  with T' = pi T_0 + T_1 + pi T_2 + ...
 */
template <typename T>
T RankOneDensityOddLevelsSq(std::unordered_map<int, OddLevel> const &levels, int v,
                            int u, OddResidueField<T> const &F) {
  int r0 = 0;
  int d0 = 1;
  auto iter = levels.find(0);
  if (iter != levels.end()) {
    r0 = iter->second.rank;
    d0 = iter->second.sign;
  }
  if (v == 0) {
    if (r0 == 0) {
      return T(0);
    }
    return QuadraticFormValueCountSq<T>(r0, d0, false, u, F) /
           MyPowSigned(F.q, r0 - 1);
  }
  T c0(0);
  if (r0 > 0) {
    c0 = (QuadraticFormValueCountSq<T>(r0, d0, true, 1, F) - T(1)) /
         MyPowSigned(F.q, r0 - 1);
  }
  std::unordered_map<int, OddLevel> next;
  for (auto const &[e, level] : levels) {
    OddLevel &lv = next[(e == 0) ? 1 : e - 1];
    lv.rank += level.rank;
    lv.sign *= level.sign;
  }
  return c0 + MyPowSigned(F.q, 1 - r0) *
                  RankOneDensityOddLevelsSq<T>(next, v - 1, u, F);
}

// alpha_P(a, D) for the diagonal D.
template <typename T>
T RankOneDensityOddSq(std::vector<OddSquareClass> const &D,
                      OddSquareClass const &a, OddResidueField<T> const &F) {
  return RankOneDensityOddLevelsSq<T>(OddLevelsOfDiagonal(D), a.val, a.sign,
                                      F);
}

/*
  The number of totally isotropic subspaces of dimension w of a
  non-degenerate quadratic space of dimension r over F_q whose determinant
  has the square class det:
    r = 2m+1:  prod_{i<w} (q^{2(m-i)} - 1) / (q^{i+1} - 1),
    r = 2m:    prod_{i<w} (q^{m-i} - eps)(q^{m-i-1} + eps) / (q^{i+1} - 1),
               eps the class of (-1)^m det, +1 for the split space.
 */
template <typename T>
T IsotropicSubspaceCountSq(int r, int det, int w, OddResidueField<T> const &F) {
  if (w == 0) {
    return T(1);
  }
  if (2 * w > r) {
    return T(0);
  }
  T res(1);
  if (r % 2 == 1) {
    int m = (r - 1) / 2;
    for (int i = 0; i < w; i++) {
      res *= MyPowSigned(F.q, 2 * (m - i)) - T(1);
      res /= MyPowSigned(F.q, i + 1) - T(1);
    }
    return res;
  }
  int m = r / 2;
  int eps = SignedSquareClass(m, det, F);
  T eps_T = UniversalScalarConversion<T, int>(eps);
  for (int i = 0; i < w; i++) {
    res *= (MyPowSigned(F.q, m - i) - eps_T) *
           (MyPowSigned(F.q, m - i - 1) + eps_T);
    res /= MyPowSigned(F.q, i + 1) - T(1);
  }
  return res;
}

template <typename T>
T DensityOddDiagonalSq(std::vector<OddSquareClass> const &Sigma,
                       std::vector<OddSquareClass> const &Cdiag,
                       OddResidueField<T> const &F);

/*
  alpha_P(Sigma, C) for Sigma = diag(s_1, ..., s_j) with every s_i divisible
  by pi, C = C_0 + pi C_1 diagonal, C_0 unimodular of rank r: the reduction
  formula, the sum over
  the totally isotropic subspaces W of C_0 / pi C_0 of the representations
  of Sigma / pi by G'_w = H^w + pi C_0'' + C_1, turned around by the Mobius
  inversion on the lattice of subspaces, with d = n j - j(j+1)/2:
      M_{w'} -> q^{(n - r + w') j - d} alpha(Sigma / pi, G'_{w'}).
 */
template <typename T>
T DensityOddNonUnitsSq(std::vector<OddSquareClass> const &Sigma,
                       std::vector<OddSquareClass> const &Cdiag,
                       OddResidueField<T> const &F) {
  int j = UniversalScalarConversion<int, size_t>(Sigma.size());
  int n = UniversalScalarConversion<int, size_t>(Cdiag.size());
  int d = n * j - j * (j + 1) / 2;
  std::vector<OddSquareClass> C1;
  int r = 0;
  int det0 = 1;
  for (auto const &c : Cdiag) {
    if (c.val == 0) {
      r++;
      det0 *= c.sign;
    } else {
      C1.push_back({c.val - 1, c.sign});
    }
  }
  std::vector<OddSquareClass> SigmaRed;
  for (auto const &s : Sigma) {
    SigmaRed.push_back({s.val - 1, s.sign});
  }
  int w_max = std::min(j, r / 2);
  std::vector<T> I(w_max + 1);
  for (int w = 0; w <= w_max; w++) {
    I[w] = IsotropicSubspaceCountSq<T>(r, det0, w, F);
  }
  T total(0);
  for (int wp = 0; wp <= w_max; wp++) {
    if (I[wp] == 0) {
      continue;
    }
    T coef(0);
    for (int w = wp; w <= w_max; w++) {
      int t = w - wp;
      T mu = MyPowSigned(F.q, t * (t - 1) / 2);
      if (t % 2 == 1) {
        mu = -mu;
      }
      coef += I[w] * mu * GaussianBinomial(w, wp, F.q);
    }
    if (coef == 0) {
      continue;
    }
    // G'_{wp} = H^{wp} + pi C_0'' + C_1, H = <1> + <-1>
    std::vector<OddSquareClass> G;
    for (int i = 0; i < wp; i++) {
      G.push_back({0, 1});
      G.push_back({0, F.sign_m1});
    }
    int r2 = r - 2 * wp;
    if (r2 > 0) {
      // det C_0'' = (-1)^{wp} det C_0
      for (int i = 0; i < r2 - 1; i++) {
        G.push_back({1, 1});
      }
      G.push_back({1, SignedSquareClass(wp, det0, F)});
    }
    G.insert(G.end(), C1.begin(), C1.end());
    T beta = MyPowSigned(F.q, (n - r + wp) * j - d) *
             DensityOddDiagonalSq<T>(SigmaRed, G, F);
    total += coef * beta;
  }
  return total;
}

/*
  alpha_P(Sigma, C) for diagonal Sigma and C, any number of non-unit
  entries: the unit entries of Sigma by the unit chain (a vector of unit
  norm splits off, and by Witt cancellation the unimodular component loses
  one dimension, its determinant divided by the norm), the others by the
  reduction formula.
 */
template <typename T>
T DensityOddDiagonalSq(std::vector<OddSquareClass> const &Sigma,
                       std::vector<OddSquareClass> const &Cdiag,
                       OddResidueField<T> const &F) {
  std::vector<OddSquareClass> nonunits;
  std::vector<OddSquareClass> D = Cdiag;
  T alpha(1);
  for (auto const &s : Sigma) {
    if (s.val != 0) {
      nonunits.push_back(s);
      continue;
    }
    alpha *= RankOneDensityOddSq<T>(D, s, F);
    if (alpha == 0) {
      return alpha;
    }
    std::vector<OddSquareClass> uni, rest;
    for (auto const &c : D) {
      if (c.val == 0) {
        uni.push_back(c);
      } else {
        rest.push_back(c);
      }
    }
    if (uni.size() < 2) {
      D = rest;
      continue;
    }
    int prod = 1;
    for (auto const &c : uni) {
      prod *= c.sign;
    }
    std::vector<OddSquareClass> keep(uni.begin(), uni.end() - 2);
    int prod_keep = 1;
    for (auto const &c : keep) {
      prod_keep *= c.sign;
    }
    keep.push_back({0, prod * s.sign * prod_keep});
    D = keep;
    D.insert(D.end(), rest.begin(), rest.end());
  }
  if (nonunits.empty()) {
    return alpha;
  }
  if (nonunits.size() == 1) {
    return alpha * RankOneDensityOddSq<T>(D, nonunits[0], F);
  }
  return alpha * DensityOddNonUnitsSq<T>(nonunits, D, F);
}

// clang-format off
#endif  // SRC_GENERA_LOCALDENSITYODDPRIME_H_
// clang-format on
