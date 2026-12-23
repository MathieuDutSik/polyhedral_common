// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALDENSITYFIELD_H_
#define SRC_GENERA_LOCALDENSITYFIELD_H_

// clang-format off
#include "LocalDensityOddPrime.h"
#include "LocalDensityBadPrimes.h"
#include "LocalJordan.h"
#include "CheckedArithmetic.h"
#include <map>
#include <optional>
#include <type_traits>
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

  At a dyadic prime, and at any prime as a check of the formula,
  FieldCountingDensity counts modulo 2^c in O_P = Z_2[x] / (F_P), F_P the
  factor of f of P over Z_2 (HenselPrimeFactor of PrimeDecomposition.h),
  the level c raised until two consecutive levels agree.

  FieldBruteForceDensity counts at a prime alone over p, as an oracle for
  tiny cases: O_K / p^k = (Z / p^k)[x] / (f).
 */

// The factors of f modulo the prime p, (g, e).
template <typename Tint>
std::vector<std::pair<PolyQ, int>> FieldPrimeFactors(PolyZ<Tint> const &f,
                                                     Tint const &p) {
  T_small_prime p_u = UniversalScalarConversion<T_small_prime, Tint>(p);
  return FactorModQWithMultiplicity(PolyReduceSigned(f, p_u));
}

// The prime of the factor i of f modulo p (any p), nothing when Z_p[theta]
// is not maximal at it.
template <typename T>
std::optional<PrimeIdealLocal<T>>
FieldPrime(NumberField<T> const &K,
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
  The residue ring O_P / ell^c = (Z / ell^c)[x] / (F), F the factor of the
  prime P over ell (HenselPrimeFactor), of degree d_P = e f, Z_ell[theta]
  maximal at P: the elements are their d_P coefficients modulo ell^c,
  encoded as integers in [0, ell^{c d_P}) (base ell^c). The residues are
  below 2^31, so that a product of two fits in int64_t.
 */
struct FieldResidueRing {
  int64_t mod;
  int dP;
  std::vector<int64_t> F;
  int64_t n_elt;
  std::vector<int64_t> decode(int64_t idx) const {
    std::vector<int64_t> x(dP);
    for (int a = 0; a < dP; a++) {
      x[a] = idx % mod;
      idx /= mod;
    }
    return x;
  }
  int64_t encode(std::vector<int64_t> const &x) const {
    int64_t idx = 0;
    for (int a = dP; a-- > 0;) {
      idx = idx * mod + x[a];
    }
    return idx;
  }
  std::vector<int64_t> add(std::vector<int64_t> x,
                           std::vector<int64_t> const &y) const {
    for (int a = 0; a < dP; a++) {
      x[a] = (x[a] + y[a]) % mod;
    }
    return x;
  }
  // the arithmetic on the codes, d_P at most MAX_DP
  static constexpr int MAX_DP = 32;
  int64_t add_code(int64_t x, int64_t y) const {
    if (dP == 1) {
      int64_t z = x + y;
      return (z >= mod) ? z - mod : z;
    }
    int64_t res = 0, pw = 1;
    for (int a = 0; a < dP; a++) {
      int64_t z = x % mod + y % mod;
      x /= mod;
      y /= mod;
      res += pw * ((z >= mod) ? z - mod : z);
      pw *= mod;
    }
    return res;
  }
  // the multiplication table, when there are at most 2^12 elements (64 MB)
  std::vector<int32_t> mul_table;
  void build_mul_table() {
    if (n_elt > 4096) {
      return;
    }
    std::vector<int32_t> tab(n_elt * n_elt);
    for (int64_t x = 0; x < n_elt; x++) {
      for (int64_t y = x; y < n_elt; y++) {
        int32_t z = static_cast<int32_t>(mul_code_direct(x, y));
        tab[x * n_elt + y] = z;
        tab[y * n_elt + x] = z;
      }
    }
    mul_table = std::move(tab);
  }
  int64_t mul_code(int64_t x, int64_t y) const {
    if (!mul_table.empty()) {
      return mul_table[x * n_elt + y];
    }
    return mul_code_direct(x, y);
  }
  int64_t mul_code_direct(int64_t x, int64_t y) const {
    if (dP == 1) {
      return (x * y) % mod;
    }
    int64_t xa[MAX_DP], ya[MAX_DP], z[2 * MAX_DP];
    for (int a = 0; a < dP; a++) {
      xa[a] = x % mod;
      x /= mod;
      ya[a] = y % mod;
      y /= mod;
    }
    for (int a = 0; a < 2 * dP - 1; a++) {
      z[a] = 0;
    }
    for (int a = 0; a < dP; a++) {
      if (xa[a] != 0) {
        for (int b = 0; b < dP; b++) {
          z[a + b] = (z[a + b] + xa[a] * ya[b]) % mod;
        }
      }
    }
    for (int c = 2 * dP - 2; c >= dP; c--) {
      int64_t t = z[c];
      if (t != 0) {
        for (int a = 0; a < dP; a++) {
          z[c - dP + a] = ((z[c - dP + a] - t * F[a]) % mod + mod) % mod;
        }
      }
    }
    int64_t res = 0;
    for (int a = dP; a-- > 0;) {
      res = res * mod + z[a];
    }
    return res;
  }
  std::vector<int64_t> mul(std::vector<int64_t> const &x,
                           std::vector<int64_t> const &y) const {
    std::vector<int64_t> z(2 * dP - 1, 0);
    for (int a = 0; a < dP; a++) {
      for (int b = 0; b < dP; b++) {
        z[a + b] = (z[a + b] + x[a] * y[b]) % mod;
      }
    }
    for (int c = 2 * dP - 2; c >= dP; c--) {
      int64_t t = z[c];
      z[c] = 0;
      for (int a = 0; a < dP; a++) {
        z[c - dP + a] = ((z[c - dP + a] - t * F[a]) % mod + mod) % mod;
      }
    }
    z.resize(dP);
    return z;
  }
};

/*
  The image in O_P / ell^c of the elements of K = Q(theta), from F modulo
  ell^{c + k_max}, k_max the largest valuation at ell of a denominator:
  x = y / (ell^k d'), y in Z[theta], is y modulo F and ell^{c+k}, divided
  by ell^k (exactly, x being P-integral) and by d'. Nothing for an x that
  is not P-integral.
 */
template <typename T> struct FieldResidueMap {
  using Tint = typename underlying_z_ring<T>::ring_type;
  FieldResidueRing R;
  Tint ell;
  int c;
  int k_max;
  PolyZ<Tint> F_hi;
  std::optional<std::vector<int64_t>> operator()(ElemE<T> const &x) const {
    auto [y, dd] = ClearDenominators(x);
    int k = IntegerValuation(dd, ell);
#ifdef SANITY_CHECK_LOCAL_DENSITY_FIELD
    if (k > k_max) {
      std::cerr << "LDFIELD: a denominator beyond the precision of F\n";
      throw TerminalException{1};
    }
#endif
    Tint ek = MyPow<Tint>(ell, k);
    Tint mod_c = UniversalScalarConversion<Tint, int64_t>(R.mod);
    PolyZ<Tint> red = PolyZReduce(y, F_hi, Tint(ek * mod_c));
    Tint dinv = mod_inv(ResInt(QuoInt(dd, ek), mod_c), mod_c);
    std::vector<int64_t> res(R.dP);
    for (int a = 0; a < R.dP; a++) {
      if (ResInt(red[a], ek) != 0) {
        return {};
      }
      Tint v = ResInt(Tint(QuoInt(red[a], ek) * dinv), mod_c);
      res[a] = UniversalScalarConversion<int64_t, Tint>(v);
    }
    return res;
  }
};

// The value of a count as a rational.
template <typename T, typename Tc> T FieldCountValue(Tc const &x) {
  if constexpr (std::is_same_v<Tc, unsigned __int128>) {
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    uint64_t lo = static_cast<uint64_t>(x);
    T two32 = UniversalScalarConversion<T, int64_t>(static_cast<int64_t>(1) << 32);
    auto of_u64 = [&](uint64_t u) -> T {
      return UniversalScalarConversion<T, int64_t>(static_cast<int64_t>(u >> 32)) * two32 +
             UniversalScalarConversion<T, int64_t>(static_cast<int64_t>(u & 0xffffffffULL));
    };
    return of_u64(hi) * two32 * two32 + of_u64(lo);
  } else {
    return UniversalScalarConversion<T, Tc>(x);
  }
}

/*
  The count at one level of FieldCountingDensity, the elements of O_P /
  ell^c as codes (FieldResidueRing): the states are the m (m + 1) / 2
  values, the distribution of each piece (its half diagonal and its
  entries) is listed on (O_P / ell^c)^{r x m} and convolved, the counts in
  Tc. Nothing beyond budget operations.
 */
template <typename Tc>
std::optional<Tc>
FieldCountAtLevel(FieldResidueRing const &R, int m,
                  std::vector<std::pair<std::vector<int64_t>,
                                        std::vector<std::vector<int64_t>>>> const &pieces,
                  std::vector<int64_t> const &target, int64_t budget) {
  int64_t n_elt = R.n_elt;
  int M = m * (m + 1) / 2;
  int64_t n_state = 1;
  for (int a = 0; a < M; a++) {
    n_state *= n_elt;
  }
  auto add_state = [&](int64_t s1, int64_t s2) -> int64_t {
    if (M == 1) {
      return R.add_code(s1, s2);
    }
    int64_t res = 0, pw = 1;
    for (int a = 0; a < M; a++) {
      res += pw * R.add_code(s1 % n_elt, s2 % n_elt);
      s1 /= n_elt;
      s2 /= n_elt;
      pw *= n_elt;
    }
    return res;
  };
  auto count_of = [](int64_t x) -> Tc {
    if constexpr (std::is_same_v<Tc, unsigned __int128>) {
      return static_cast<unsigned __int128>(x);
    } else {
      return UniversalScalarConversion<Tc, int64_t>(x);
    }
  };
  std::vector<Tc> dist(n_state, Tc(0));
  std::vector<int64_t> support{0};
  dist[0] = Tc(1);
  std::vector<int64_t> hist(n_state, 0);
  std::vector<int64_t> vals(M);
  for (auto const &[half, full] : pieces) {
    int r = static_cast<int>(half.size());
    int64_t n_y = 1;
    for (int a = 0; a < r * m; a++) {
      if (n_y > budget / n_elt) {
        return {};
      }
      n_y *= n_elt;
    }
    std::fill(hist.begin(), hist.end(), 0);
    std::vector<int64_t> Y(r * m, 0);
    for (int64_t idx = 0; idx < n_y; idx++) {
      int pos = 0;
      for (int ii = 0; ii < m; ii++) {
        // Q(y) = sum_a half_a y_a^2 + sum_{a < b} T_ab y_a y_b
        int64_t q = 0;
        for (int a = 0; a < r; a++) {
          int64_t ya = Y[a * m + ii];
          q = R.add_code(q, R.mul_code(half[a], R.mul_code(ya, ya)));
          for (int b = a + 1; b < r; b++) {
            q = R.add_code(q, R.mul_code(full[a][b], R.mul_code(ya, Y[b * m + ii])));
          }
        }
        vals[pos++] = q;
      }
      for (int ii = 0; ii < m; ii++) {
        for (int jj = ii + 1; jj < m; jj++) {
          int64_t bv = 0;
          for (int a = 0; a < r; a++) {
            for (int b = 0; b < r; b++) {
              bv = R.add_code(bv, R.mul_code(full[a][b],
                                             R.mul_code(Y[a * m + ii], Y[b * m + jj])));
            }
          }
          vals[pos++] = bv;
        }
      }
      int64_t st = 0, pw = 1;
      for (int a = 0; a < M; a++) {
        st += pw * vals[a];
        pw *= n_elt;
      }
      hist[st]++;
      // the next Y
      for (int a = 0; a < r * m; a++) {
        if (++Y[a] < n_elt) {
          break;
        }
        Y[a] = 0;
      }
    }
    std::vector<int64_t> h_supp;
    for (int64_t st = 0; st < n_state; st++) {
      if (hist[st] != 0) {
        h_supp.push_back(st);
      }
    }
    if (static_cast<int64_t>(support.size()) >
        budget / static_cast<int64_t>(h_supp.size())) {
      return {};
    }
    std::vector<Tc> next(n_state, Tc(0));
    for (int64_t s1 : support) {
      Tc const &c1 = dist[s1];
      for (int64_t s2 : h_supp) {
        next[add_state(s1, s2)] += c1 * count_of(hist[s2]);
      }
    }
    dist = std::move(next);
    support.clear();
    for (int64_t st = 0; st < n_state; st++) {
      if (dist[st] != 0) {
        support.push_back(st);
      }
    }
  }
  int64_t st = 0, pw = 1;
  for (int a = 0; a < M; a++) {
    st += pw * target[a];
    pw *= n_elt;
  }
  return dist[st];
}

/*
  alpha_P(S, T) by counting modulo ell^c at any prime P of K over ell with
  Z_ell[theta] maximal at P, dyadic or not: the definition of the density
  with Q(x) = x^t T x / 2,
      #{X in (O_P / ell^c)^{n x m} : Q(X e_i) = S_ii / 2, x_i^t T x_j = S_ij}
  divided by ell^{c d_P (n m - m (m + 1) / 2)}, T and S even at P (their
  diagonal in 2 O_P; at an odd P any T and S). The values of X modulo ell^c
  determine Q(X e_i) and the X e_i^t T X e_j modulo ell^c. T is split at P
  (LocalJordanSplit, pieces of rank one and two), and the distribution of
  the values of the pieces on (O_P / ell^c)^{r x m} is convolved, the
  states being the m (m + 1) / 2 values in O_P / ell^c. The level c is
  raised, from a start beyond the Jordan scales of S and T and 4, until two
  consecutive levels give the same density (checked, not proven, as for
  RankOneDensityCounting over Z). Nothing when T or S is not even at P,
  when a level would cost more than budget operations or have more than
  2^22 states.
 */
template <typename T>
std::optional<T> FieldCountingDensity(SmallGram<T> const &S, SmallGram<T> const &Tg,
                                      PrimeIdealLocal<T> &P,
                                      std::vector<std::pair<PolyQ, int>> const &fac,
                                      size_t i_fac, int64_t budget) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  NumberField<T> const &K = P.K;
  Tint const &ell = P.ell;
  int e = P.e;
  int dP = e * P.f_res;
  int n = static_cast<int>(Tg.size());
  int m = static_cast<int>(S.size());
  int M = m * (m + 1) / 2;
  std::vector<LocalJordanComponent<T>> comps =
      LocalJordanSplit(Tg, P, JordanForm::Quadratic);
  std::vector<SmallGram<T>> pieces;
  int vT = 0;
  for (auto const &C : comps) {
    vT = std::max(vT, C.s);
    for (auto const &piece : C.pieces) {
      pieces.push_back(piece);
    }
  }
#ifdef SANITY_CHECK_LOCAL_DENSITY_FIELD
  {
    // the splitting is a change of basis over O_P: the same valuation of
    // the determinant
    int v_pieces = 0;
    for (auto const &piece : pieces) {
      v_pieces += LocalVal(JordanPieceDet(piece, K), P);
    }
    SmallGram<T> Tm = Tg;
    int nn = static_cast<int>(Tm.size());
    ElemE<T> det = EZetaPower(0, K);
    // Gaussian elimination over K
    for (int a = 0; a < nn; a++) {
      int piv = -1;
      for (int b = a; b < nn; b++) {
        if (!Tm[b][a].is_zero()) {
          piv = b;
          break;
        }
      }
      if (piv < 0) {
        std::cerr << "LDFIELD: a degenerate T\n";
        throw TerminalException{1};
      }
      if (piv != a) {
        std::swap(Tm[a], Tm[piv]);
        det = -det;
      }
      det = EMul(det, Tm[a][a], K);
      ElemE<T> inv = EInv(Tm[a][a], K);
      for (int b = a + 1; b < nn; b++) {
        ElemE<T> f = EMul(Tm[b][a], inv, K);
        for (int cc = a; cc < nn; cc++) {
          Tm[b][cc] -= EMul(f, Tm[a][cc], K);
        }
      }
    }
    if (LocalVal(det, P) != v_pieces) {
      std::cerr << "LDFIELD: the Jordan splitting changed the determinant "
                << "valuation\n";
      throw TerminalException{1};
    }
  }
#endif
  // the largest scale of a Jordan splitting of S, its largest elementary
  // divisor: not that of an entry, S = [[2, 1], [1, (1 + p^6) / 2]] has
  // unit entries and the elementary divisors 1 and p^6, and a start below
  // it can see two equal levels before the density is stable
  int vS = 0;
  for (auto const &C : LocalJordanSplit(S, P, JordanForm::Quadratic)) {
    vS = std::max(vS, C.s);
  }
  int k_max = 0;
  auto note_den = [&](ElemE<T> const &x) -> void {
    k_max = std::max(k_max, IntegerValuation(ClearDenominators(x).second, ell));
  };
  for (auto const &row : S) {
    for (auto const &x : row) {
      note_den(x);
      note_den(x * (T(1) / T(2)));
    }
  }
  for (auto const &piece : pieces) {
    for (auto const &row : piece) {
      for (auto const &x : row) {
        note_den(x);
        note_den(x * (T(1) / T(2)));
      }
    }
  }
  int v2 = (ell == 2) ? e : 0;
  int k0 = vS + vT + 2 + 2 * v2;
  int c = (k0 + e - 1) / e;
  int64_t ell_s = UniversalScalarConversion<int64_t, Tint>(ell);
  T ell_T = UniversalScalarConversion<T, Tint>(ell);
  auto density_at = [&](int cc) -> std::optional<T> {
    FieldResidueMap<T> phi;
    phi.ell = ell;
    phi.c = cc;
    phi.k_max = k_max;
    phi.F_hi = HenselPrimeFactor(K.Phi, fac, i_fac, ell, cc + k_max);
    FieldResidueRing &R = phi.R;
    R.dP = dP;
    // the number of elements and of states, within the budget
    int64_t n_elt = 1;
    for (int a = 0; a < cc * dP; a++) {
      if (n_elt > budget / ell_s) {
        return {};
      }
      n_elt *= ell_s;
    }
    R.mod = CheckedPow<int64_t>(ell_s, cc);
    R.n_elt = n_elt;
    Tint mod_c = UniversalScalarConversion<Tint, int64_t>(R.mod);
    R.F.resize(dP);
    for (int a = 0; a < dP; a++) {
      R.F[a] = UniversalScalarConversion<int64_t, Tint>(ResInt(phi.F_hi[a], mod_c));
    }
    // the dense arrays of the states, at most 2^22 of them
    int64_t n_state = 1;
    int64_t const max_state = int64_t(1) << 22;
    for (int a = 0; a < M; a++) {
      if (n_state > max_state / n_elt) {
        return {};
      }
      n_state *= n_elt;
    }
    if (dP > FieldResidueRing::MAX_DP) {
      return {};
    }
    R.build_mul_table();
    auto code_of = [&](ElemE<T> const &x) -> std::optional<int64_t> {
      std::optional<std::vector<int64_t>> v = phi(x);
      if (!v) {
        return {};
      }
      return R.encode(*v);
    };
    // the target: S_ii / 2, then S_ij for i < j
    std::vector<int64_t> tgt;
    for (int a = 0; a < m; a++) {
      std::optional<int64_t> v = code_of(S[a][a] * (T(1) / T(2)));
      if (!v) {
        return {};
      }
      tgt.push_back(*v);
    }
    for (int a = 0; a < m; a++) {
      for (int b = a + 1; b < m; b++) {
        std::optional<int64_t> v = code_of(S[a][b]);
        if (!v) {
          return {};
        }
        tgt.push_back(*v);
      }
    }
    // the pieces: the half diagonal and the entries
    std::vector<std::pair<std::vector<int64_t>, std::vector<std::vector<int64_t>>>>
        l_piece;
    for (auto const &piece : pieces) {
      int r = static_cast<int>(piece.size());
      std::vector<int64_t> half(r);
      std::vector<std::vector<int64_t>> full(r, std::vector<int64_t>(r));
      for (int a = 0; a < r; a++) {
        std::optional<int64_t> h = code_of(piece[a][a] * (T(1) / T(2)));
        if (!h) {
          return {};
        }
        half[a] = *h;
        for (int b = 0; b < r; b++) {
          std::optional<int64_t> v = code_of(piece[a][b]);
          if (!v) {
            return {};
          }
          full[a][b] = *v;
        }
      }
      l_piece.push_back({half, full});
    }
    // the counts in unsigned __int128 while the number of matrices X,
    // n_elt^{n m}, is below 2^126, else in Tint
    bool fits = true;
    {
      unsigned __int128 total = 1;
      for (int a = 0; a < n * m && fits; a++) {
        if (total > (static_cast<unsigned __int128>(1) << 126) /
                        static_cast<unsigned __int128>(n_elt)) {
          fits = false;
          break;
        }
        total *= static_cast<unsigned __int128>(n_elt);
      }
    }
    std::optional<T> cnt;
    if (fits) {
      std::optional<unsigned __int128> v =
          FieldCountAtLevel<unsigned __int128>(R, m, l_piece, tgt, budget);
      if (v) {
        cnt = FieldCountValue<T, unsigned __int128>(*v);
      }
    } else {
      std::optional<Tint> v = FieldCountAtLevel<Tint>(R, m, l_piece, tgt, budget);
      if (v) {
        cnt = FieldCountValue<T, Tint>(*v);
      }
    }
    if (!cnt) {
      return {};
    }
    T val = *cnt / MyPowSigned(ell_T, cc * dP * (n * m - M));
#ifdef DEBUG_LOCAL_DENSITY_FIELD
    std::cerr << "LDFIELD: level c=" << cc << " n_elt=" << n_elt
              << " density=" << val << "\n";
#endif
    return val;
  };
  std::optional<T> prev = density_at(c);
  if (!prev) {
    return {};
  }
  while (true) {
    c++;
    std::optional<T> next = density_at(c);
    if (!next) {
      return {};
    }
    if (*next == *prev) {
      return next;
    }
    prev = next;
  }
}

/*
  alpha_P(S, T) by exhaustive counting modulo p^k at the prime P when it
  is the only prime over p (inert or totally ramified, f = g^e modulo p)
  and Z_p[theta] = O_P, so that O_K / p^k = (Z / p^k)[x] / (f), for tiny
  cases only: independent of HenselPrimeFactor and of the Jordan
  splitting. The value at level k, nothing unless it equals the value at
  k - 1, when P is not alone over p or Z_p[theta] not maximal, when an entry is not p-integral or when the count would
  exceed max_count (at most 2^30) matrices. The count is #{X in (O /
  p^k)^{n x m} : X^t T X = S}, modulo p^k off the diagonal and 2 p^k on it
  (Q(x) = x^t T x / 2 modulo p^k, T and S even at p = 2), divided by
  q^{k (n m - m (m + 1) / 2)}, q = p^deg.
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
  if (fac.size() != 1 ||
      !DedekindMaximalAt(K.Phi, fac, fac[0].first, fac[0].second, p)) {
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
    // the arithmetic modulo pk2 = 2 p^k at p = 2, where the diagonal of
    // X^t T X is compared modulo 2^{k+1} (Q(x) = x^t T x / 2 modulo 2^k, T
    // even), and modulo p^k otherwise
    int64_t pk2 = (p_s == 2) ? 2 * pk : pk;
    Tint pk_T = UniversalScalarConversion<Tint, int64_t>(pk2);
    // f modulo pk2, monic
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
    // the product in (Z / pk2)[x] / (f), the entries below pk2 <= 2^31
    auto mul = [&](std::vector<int64_t> const &x,
                   std::vector<int64_t> const &y) -> std::vector<int64_t> {
      std::vector<int64_t> z(2 * d - 1, 0);
      for (int a = 0; a < d; a++) {
        for (int b = 0; b < d; b++) {
          z[a + b] = (z[a + b] + x[a] * y[b]) % pk2;
        }
      }
      for (int c = 2 * d - 2; c >= d; c--) {
        int64_t t = z[c];
        z[c] = 0;
        for (int a = 0; a < d; a++) {
          z[c - d + a] = ((z[c - d + a] - t * fr[a]) % pk2 + pk2) % pk2;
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
                val[c] = (val[c] + t[c]) % pk2;
              }
            }
          }
          for (int c = 0; c < d; c++) {
            int64_t mod = (a == b) ? pk2 : pk;
            if ((val[c] - (*Sr)[a * m + b][c]) % mod != 0) {
              ok = false;
            }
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
