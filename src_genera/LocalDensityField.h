// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALDENSITYFIELD_H_
#define SRC_GENERA_LOCALDENSITYFIELD_H_

// clang-format off
#include "LocalDensityOddPrime.h"
#include "LocalDensityBadPrimes.h"
#include "LocalJordan.h"
#include "CheckedArithmetic.h"
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_LOCAL_DENSITY_FIELD
#endif

/*
  The local densities alpha_P(S, T) at a non-dyadic prime P of a number
  field K = Q(theta), for S and T Gram matrices over K (entries on the
  powers of theta) of free O_P-lattices, Q(x) = x^t T x / 2 as over Z
  (2 is a unit at P). The arithmetic at P is that of PrimeIdealLocal
  (PrimeDecomposition.h) with theta as the local generator, so Z_p[theta]
  must be maximal at P (Dedekind's criterion): P = (p, g(theta)) for the
  factors g of the minimal polynomial f of theta modulo p, in the order of
  FactorModQWithMultiplicity. The Jordan splitting of T / 2 at P
  (LocalJordan.h) has pieces of rank one, pi^s u, and the density is
  DensityOddDiagonalSq (LocalDensityOddPrime.h) on their valuations and
  the square classes of u in the residue field F_q, q = N(P).

  Under SANITY_CHECK_LOCAL_DENSITY_FIELD, over K = Q the value is compared
  with that of the Z code (DensityOddDiagonal of LocalDensityBadPrimes.h,
  its own Jordan splitting JordanDiagonalOdd).

  FieldBruteForceDensity counts at an inert prime, as an oracle for tiny
  cases: O_K / p^k = (Z / p^k)[x] / (f).
 */

// The factors of f modulo the odd prime p, (g, e).
template <typename Tint>
std::vector<std::pair<PolyQ, int>> FieldPrimeFactors(PolyZ<Tint> const &f,
                                                     Tint const &p) {
  T_small_prime p_u = UniversalScalarConversion<T_small_prime, Tint>(p);
  return FactorModQWithMultiplicity(PolyReduceSigned(f, p_u));
}

// The prime of the factor i of f modulo p, nothing when Z_p[theta] is not
// maximal at it.
template <typename T>
std::optional<PrimeIdealLocal<T>>
FieldOddPrime(NumberField<T> const &K,
              std::vector<std::pair<PolyQ, int>> const &fac, size_t i,
              typename underlying_z_ring<T>::ring_type const &p) {
  auto const &[g, e] = fac[i];
  if (!DedekindMaximalAt(K.Phi, fac, g, e, p)) {
    return {};
  }
  LocalGenerator<T> lg;
  lg.f = K.Phi;
  lg.conj = K.conj;
  return MakePrimeIdealLocal(lg, g, e, p);
}

// The pieces pi^s u of the Jordan splitting of G / 2 at P, as (s, class
// of u).
template <typename T>
std::vector<OddSquareClass> FieldOddSquareClasses(SmallGram<T> G,
                                                  PrimeIdealLocal<T> &P) {
  for (auto &row : G) {
    for (auto &x : row) {
      x = x * (T(1) / T(2));
    }
  }
  std::vector<OddSquareClass> res;
  for (auto const &C : LocalJordanSplit(G, P, JordanForm::Quadratic)) {
    for (auto const &piece : C.pieces) {
#ifdef SANITY_CHECK_LOCAL_DENSITY_FIELD
      if (piece.size() != 1) {
        std::cerr << "LDFIELD: a piece of rank " << piece.size()
                  << " at an odd prime\n";
        throw TerminalException{1};
      }
#endif
      FqElt u = LocalResidue(LocalShift(piece[0][0], C.s, P), P);
      res.push_back({C.s, FqQuadraticCharacter(P.F, u)});
    }
  }
  return res;
}

// alpha_P(S, T) at the odd prime P.
template <typename T>
T FieldOddDensity(SmallGram<T> const &S, SmallGram<T> const &Tg,
                  PrimeIdealLocal<T> &P) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  T val = DensityOddDiagonalSq<T>(FieldOddSquareClasses(S, P),
                                  FieldOddSquareClasses(Tg, P),
                                  MakeOddResidueField<T, Tint>(P.qf));
#ifdef SANITY_CHECK_LOCAL_DENSITY_FIELD
  if (P.K.deg == 1) {
    auto to_q = [](SmallGram<T> const &G) -> MyMatrix<T> {
      int n = static_cast<int>(G.size());
      MyMatrix<T> M(n, n);
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
          M(i, j) = G[i][j][0];
        }
      }
      return M;
    };
    BadPrimeDensityCache<T, Tint> cache;
    T val_z = DensityOddDiagonal<T, Tint>(
        OddDiagonalClasses<T, Tint>(to_q(S), P.ell),
        OddDiagonalClasses<T, Tint>(to_q(Tg), P.ell), P.ell, cache);
    if (val_z != val) {
      std::cerr << "LDFIELD: over Q the density " << val
                << " differs from that of the Z code " << val_z << "\n";
      throw TerminalException{1};
    }
  }
#endif
  return val;
}

/*
  alpha_P(S, T) by exhaustive counting modulo p^k at an inert prime P = (p)
  (f irreducible modulo p, Z_p[theta] = O_P), for tiny cases only: the
  value at level k, nothing unless it equals the value at k - 1, when p
  is not inert, when an entry is not p-integral or when the count would
  exceed max_count (at most 2^31) matrices. The count is #{X in (O / p^k)^{n x m} : X^t T X = S mod p^k}
  divided by q^{k (n m - m (m + 1) / 2)}, q = p^deg.
 */
template <typename T>
std::optional<T> FieldBruteForceDensity(SmallGram<T> const &S,
                                        SmallGram<T> const &Tg,
                                        NumberField<T> const &K,
                                        typename underlying_z_ring<T>::ring_type const &p,
                                        int k, int64_t max_count) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  int d = K.deg;
  std::vector<std::pair<PolyQ, int>> fac = FieldPrimeFactors(K.Phi, p);
  if (fac.size() != 1 || fac[0].second != 1) {
    return {};
  }
  int n = static_cast<int>(Tg.size());
  int m = static_cast<int>(S.size());
  int64_t p_s = UniversalScalarConversion<int64_t, Tint>(p);
  auto count_at = [&](int kk) -> std::optional<T> {
    int64_t pk = CheckedPow<int64_t>(p_s, kk);
    int64_t n_elt = CheckedPow<int64_t>(pk, d);
    // n_elt^(n m) matrices, at most max_count (so p^k < 2^31 below)
    int64_t total = 1;
    for (int i = 0; i < n * m; i++) {
      if (total > max_count / n_elt) {
        return {};
      }
      total *= n_elt;
    }
    Tint pk_T = UniversalScalarConversion<Tint, int64_t>(pk);
    // f modulo p^k, monic
    std::vector<int64_t> fr(d + 1);
    for (int a = 0; a <= d; a++) {
      fr[a] = UniversalScalarConversion<int64_t, Tint>(ResInt(K.Phi[a], pk_T));
    }
    auto reduce_elt = [&](ElemE<T> const &x) -> std::optional<std::vector<int64_t>> {
      std::vector<int64_t> res(d);
      for (int a = 0; a < d; a++) {
        Tint num = GetNumerator_z(x[a]);
        Tint den = GetDenominator_z(x[a]);
        if (ResInt(den, p) == 0) {
          return {};
        }
        Tint v = ResInt(Tint(ResInt(num, pk_T) * mod_inv(ResInt(den, pk_T), pk_T)), pk_T);
        res[a] = UniversalScalarConversion<int64_t, Tint>(v);
      }
      return res;
    };
    auto reduce_gram = [&](SmallGram<T> const &G)
        -> std::optional<std::vector<std::vector<int64_t>>> {
      std::vector<std::vector<int64_t>> res;
      for (auto const &row : G) {
        for (auto const &x : row) {
          std::optional<std::vector<int64_t>> r = reduce_elt(x);
          if (!r) {
            return {};
          }
          res.push_back(*r);
        }
      }
      return res;
    };
    std::optional<std::vector<std::vector<int64_t>>> Tr = reduce_gram(Tg);
    std::optional<std::vector<std::vector<int64_t>>> Sr = reduce_gram(S);
    if (!Tr || !Sr) {
      return {};
    }
    // the product in (Z / p^k)[x] / (f), the entries below p^k < 2^31
    auto mul = [&](std::vector<int64_t> const &x,
                   std::vector<int64_t> const &y) -> std::vector<int64_t> {
      std::vector<int64_t> z(2 * d - 1, 0);
      for (int a = 0; a < d; a++) {
        for (int b = 0; b < d; b++) {
          z[a + b] = (z[a + b] + x[a] * y[b]) % pk;
        }
      }
      for (int c = 2 * d - 2; c >= d; c--) {
        int64_t t = z[c];
        z[c] = 0;
        for (int a = 0; a < d; a++) {
          z[c - d + a] = ((z[c - d + a] - t * fr[a]) % pk + pk) % pk;
        }
      }
      z.resize(d);
      return z;
    };
    std::vector<std::vector<int64_t>> X(n * m, std::vector<int64_t>(d));
    int64_t cnt = 0;
    for (int64_t idx = 0; idx < total; idx++) {
      int64_t w = idx;
      for (int i = 0; i < n * m; i++) {
        int64_t e_idx = w % n_elt;
        w /= n_elt;
        for (int a = 0; a < d; a++) {
          X[i][a] = e_idx % pk;
          e_idx /= pk;
        }
      }
      bool ok = true;
      for (int a = 0; a < m && ok; a++) {
        for (int b = a; b < m && ok; b++) {
          std::vector<int64_t> val(d, 0);
          for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
              std::vector<int64_t> t =
                  mul(mul(X[i * m + a], (*Tr)[i * n + j]), X[j * m + b]);
              for (int c = 0; c < d; c++) {
                val[c] = (val[c] + t[c]) % pk;
              }
            }
          }
          if (val != (*Sr)[a * m + b]) {
            ok = false;
          }
        }
      }
      if (ok) {
        cnt++;
      }
    }
    T q_T = MyPowSigned(UniversalScalarConversion<T, Tint>(p), d);
    return UniversalScalarConversion<T, int64_t>(cnt) /
           MyPowSigned(q_T, kk * (n * m - m * (m + 1) / 2));
  };
  std::optional<T> v1 = count_at(k - 1);
  std::optional<T> v2 = count_at(k);
  if (!v1 || !v2 || *v1 != *v2) {
    return {};
  }
  return v2;
}

// clang-format off
#endif  // SRC_GENERA_LOCALDENSITYFIELD_H_
// clang-format on
