// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSLOCALIMAGE_H_
#define SRC_GENERA_MASSLOCALIMAGE_H_

// clang-format off
#include "CheckedArithmetic.h"
#include "ResidueArithmeticLegacy.h"
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include "GroupNeighborModP.h"
#include "MAT_MatrixModPrime.h"
#include "MAT_Matrix.h"
#include "MAT_MatrixInt.h"
#include "MatrixUtilities.h"
#include "factorizations.h"
#include "ResidueModInteger.h"
#include "ResidueQuotient.h"
#include <algorithm>
#include <cstdint>
#include <functional>
#include <optional>
#include <set>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <limits>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
#endif

#ifdef DEBUG
# define DEBUG_MULTIPLICITY_LOCAL_FACTOR
#endif

/*
  The images of the local orthogonal groups modulo p^c, for the local
  factors of the masses (MassMultiplicityLocalFactor.h, MassGlue.h,
  MassQuaternionic.h): the solutions lifted level by level, the Howell
  forms, the generators and the orders of the images. The method, for a
  component V_rho = W (x) U of a finite group G with End_G(V_rho) = Q:

  X = L cap (l (x) U) is the multiplicity lattice, N = Z[G] X subset
  L_rho. The centralizer C_rho = O(U) commutes with G, so the stabilizer
  of L_rho in C_rho(Q_p) fixes X_p = L_p cap (l (x) U) and N_p, and

      [O(X_p) : Stab(L_p)] = |O(X_p) . (L_p / N_p)|,

  the orbit of L_p / N_p in the finite p-group N_p^# / N_p. At p not
  dividing |G| the order Z_p[G] is maximal, L_p = N_p and the factor is 1.

  O(X_p) acts on N_p^# / N_p through X / p^c X, p^c the exponent of
  N_p^# / N_p: if g' = g mod p^c then (g' - g) N^# subset p^{-c} (g' - g) N
  subset N. The image of O(X_p) in GL(X / p^c X) is found from the Newton
  step g -> g - (1/2) A^{-1} g^{-T} E, E = g^T A g - A, which leaves an
  error (1/4) E g^{-1} A^{-1} g^{-T} E: if v_p(E) = k > e + 2t (p^e A^{-1}
  integral, t = v_p(2)), there is an isometry h = g mod p^{k-e-t}. So the
  image modulo p^c is the set of the solutions g of g^T A g = A modulo
  p^c that lift to solutions modulo p^K, K = max(c + e + t, e + 2t + 1).
  The solutions are lifted level by level, g -> g + p^j Delta, Delta
  solving the linear system Delta^T A g + g^T A Delta = -E / p^j modulo p.

  On V_rho the element g of O(X_p) acts as 1 (x) g; in the basis
  {gamma_a x_i} of V_rho (gamma_a in G with gamma_a x_1 a basis of the
  W-side, x_i a basis of X) it is block diagonal.

  References:
  - J. A. Howell, Spans in the module (Z_m)^s, Linear Multilinear Algebra 19
    (1986), 67-77. (the Howell normal form)
 */

/*
  The method of the images of the local orthogonal groups (and of the local
  centralizers on the glue modules):
  - Generators: the pi-adic listing over a center K, then the certified
    generators (LocalOrthogonalImageGenerators), then the bounds of
    MultiplicityLocalFactor, and the listings only when these fail;
  - Listing: the image listed (LocalOrthogonalImage, LocalStabilizerImage,
    the listing of LocalImagePiAdic) within the bounds below, the
    generators and the pi-adic chain skipped;
  - Bounds: the bounds of MultiplicityLocalFactor first (LocalReflections,
    ModuleSubgroupOrbitSize), then the listing.
  The three give the same mass when they complete; Generators is the
  fastest, the other two are the fallbacks of the large cases, which the CI
  runs on small ones.
 */
enum class LocalImageMethod { Generators, Listing, Bounds };

struct MultiplicityFactorBounds {
  LocalImageMethod method = LocalImageMethod::Generators;
  size_t max_solution = 2000000;
  // the order of the p-part of N^# / N, which only enters an encoding of
  // its elements (the orbits are of the subgroup L / N, spanned)
  size_t max_module = size_t(1) << 62;
  // the nodes of the backtrack of the solutions modulo p
  size_t max_node = 5000000;
  // the coordinate vectors modulo p listed by LocalStabilizerImage at its
  // first level (ten times max_solution: most of them are not solutions)
  size_t max_listing = 20000000;
  // the lifts tried for one vector of a layer that does not lift, in the
  // search of the liftable subspace of the layer (p^{codim V} of them);
  // also the elements of a layer enumerated by LocalImagePiAdic
  size_t max_layer_tries = 100000;
  // the rows over F_P listed at the first level of LocalImagePiAdic
  // (MassAbelianQuadratic.h), and the nodes of that listing
  size_t max_row_listing = 50000000;
  // the nodes of the backtrack of the pi-adic stabilizer chain of
  // LocalImagePiAdic
  size_t max_node_pi_adic = 5000000;
};

/*
  The lifts modulo p^{j+1} of a solution g modulo p^j, j >= 1, are the
  g + p^j Delta for the Delta modulo p of an affine space of F_p^n
  (AffineSolutionsModP of MAT_MatrixModPrime.h, the one solver of affine
  systems over F_p of src_genera).
 */

// The transpose of X (any shape).
inline ModRowsI64 ModRowsTransposeI64(ModRowsI64 const &X) {
  size_t n_col = X.empty() ? 0 : X[0].size();
  ModRowsI64 Z(n_col, std::vector<int64_t>(X.size()));
  for (size_t a = 0; a < X.size(); a++) {
    for (size_t b = 0; b < n_col; b++) {
      Z[b][a] = X[a][b];
    }
  }
  return Z;
}

// The entries of X reduced into [0, M).
inline ModRowsI64 ModRowsReduceI64(ModRowsI64 X, int64_t M) {
  for (auto &row : X) {
    for (auto &x : row) {
      x = ResModI64(x, M);
    }
  }
  return X;
}

/*
  The inverse modulo p^k (k >= 1, p^k < 2^63) of the square matrix g: modulo
  p by Gauss, then the Newton steps X <- X (2 - g X), the precision doubling
  up to k. Nothing when g is singular modulo p.
 */
inline std::optional<ModRowsI64> InverseModPrimePowerI64(ModRowsI64 const &g,
                                                         int64_t p, int k) {
  size_t m = g.size();
  int const m_i = UniversalScalarConversion<int, size_t>(m);
  T_residue const pu = ResModulusI64(p);
  ModMatrix aug = ZeroMatrix<T_residue>(m_i, 2 * m_i);
  aug.leftCols(m_i) = ModMatrixOfSignedRowsI64(g, m, pu);
  for (int a = 0; a < m_i; a++) {
    aug(a, m_i + a) = 1;
  }
  // [g | 1] has rank m: g is invertible exactly when the pivots are the
  // first m columns
  RowSpaceModP rs = ComputeRowSpaceModP(std::move(aug), pu);
  if (m > 0 && rs.pivots[m - 1] != m - 1) {
    return {};
  }
  ModRowsI64 X = SignedRowsOfModMatrix(rs.basis.rightCols(m_i));
  int prec = 1;
  while (prec < k) {
    prec = std::min(2 * prec, k);
    int64_t M = CheckedPow<int64_t>(p, prec);
    ModRowsI64 gX = ModRowsProductI64(g, X, M);
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        gX[a][b] = ResModI64(((a == b) ? 2 : 0) - gX[a][b], M);
      }
    }
    X = ModRowsProductI64(X, gX, M);
  }
  return X;
}

/*
  The level K to which the solutions modulo p^c must lift to come from an
  isometry of X_p, p^e A^{-1} integral (the Lemma of the head comment):
  K = max(c + e + t, e + 2t + 1), t = v_p(2).
 */
inline int LocalImageLiftLevel(int64_t p, int c, int e) {
  int t = (p == 2) ? 1 : 0;
  return std::max(c + e + t, e + 2 * t + 1);
}

// The error of a solution g modulo p^j: A g and E / p^j modulo p, E = g^T
// A g - A computed exactly over the integers of the representatives.
struct LiftError {
  std::vector<std::vector<__int128>> Ag;
  std::vector<std::vector<int64_t>> Ered;
};

inline LiftError ComputeLiftError(ModRowsI64 const &g, ModRowsI64 const &A,
                                  int64_t p, int64_t pj) {
  size_t m = A.size();
  int64_t pj1 = CheckedMul<int64_t>(pj, p);
  std::vector<std::vector<__int128>> Ag(m, std::vector<__int128>(m, 0));
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      __int128 s = 0;
      for (size_t c = 0; c < m; c++) {
        s += static_cast<__int128>(A[a][c]) * g[c][b];
      }
      Ag[a][b] = s;
    }
  }
  std::vector<std::vector<int64_t>> Ered(m, std::vector<int64_t>(m));
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      __int128 s = 0;
      for (size_t c = 0; c < m; c++) {
        s += static_cast<__int128>(g[c][a]) * Ag[c][b];
      }
      s -= A[a][b];
      __int128 r = s % pj1;
      if (r < 0) {
        r += pj1;
      }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
      if (r % pj != 0) {
        std::cerr << "MULT_FACTOR: g is not a solution modulo p^j\n";
        throw TerminalException{1};
      }
#endif
      // r / pj is in [0, p)
      Ered[a][b] = ResModInt128I64(r / pj, p);
    }
  }
  return {std::move(Ag), std::move(Ered)};
}

// -E / p^j modulo p for the a <= b, the right-hand side of the system of
// the lifts
inline ModVector LiftRhsOfError(LiftError const &err, int64_t p) {
  T_residue const pu = ResModulusI64(p);
  PrimeField const F_pu{pu};
  size_t m = err.Ered.size();
  ModVector rhs;
  for (size_t a = 0; a < m; a++) {
    for (size_t b = a; b < m; b++) {
      rhs.push_back(ENeg(ResModSigned(err.Ered[a][b], pu), F_pu));
    }
  }
  return rhs;
}

// the linear system of the lifts of g from p^j to p^{j+1}: coef Delta =
// rhs modulo p, the equations indexed by a <= b, the m^2 unknowns by
// c m + a for Delta(c, a)
struct LiftSystem {
  ModMatrix coef;
  ModVector rhs;
};

inline LiftSystem MakeLiftSystem(ModRowsI64 const &g, ModRowsI64 const &A, int64_t p,
                                 int64_t pj) {
  T_residue const pu = ResModulusI64(p);
  PrimeField const F_pu{pu};
  size_t m = A.size();
  int const m_i = UniversalScalarConversion<int, size_t>(m);
  LiftError err = ComputeLiftError(g, A, p, pj);
  // the linear system over the m^2 entries of Delta, equations a <= b:
  // sum_c Delta(c, a) (A g)(c, b) + (A g)(c, a) Delta(c, b) = -E(a,b)/p^j
  ModMatrix coef = ZeroMatrix<T_residue>(m_i * (m_i + 1) / 2, m_i * m_i);
  int row = 0;
  for (int a = 0; a < m_i; a++) {
    for (int b = a; b < m_i; b++) {
      for (int c = 0; c < m_i; c++) {
        size_t const c_s = UniversalScalarConversion<size_t, int>(c);
        size_t const a_s = UniversalScalarConversion<size_t, int>(a);
        size_t const b_s = UniversalScalarConversion<size_t, int>(b);
        T_residue const x = UniversalScalarConversion<T_residue, int64_t>(
            ResModInt128I64(err.Ag[c_s][b_s], p));
        coef(row, c * m_i + a) = EAdd(coef(row, c * m_i + a), x, F_pu);
        T_residue const y = UniversalScalarConversion<T_residue, int64_t>(
            ResModInt128I64(err.Ag[c_s][a_s], p));
        coef(row, c * m_i + b) = EAdd(coef(row, c * m_i + b), y, F_pu);
      }
      row++;
    }
  }
  return LiftSystem{std::move(coef), LiftRhsOfError(err, p)};
}

// The right-hand side of the system of MakeLiftSystem alone (its matrix
// depends on g modulo p only, so a search that changes g by p^j Delta
// needs only this)
inline ModVector LiftRhs(ModRowsI64 const &g, ModRowsI64 const &A, int64_t p,
                         int64_t pj) {
  return LiftRhsOfError(ComputeLiftError(g, A, p, pj), p);
}

inline std::optional<AffineSpaceModP> LiftAffine(ModRowsI64 const &g,
                                                 ModRowsI64 const &A, int64_t p,
                                                 int64_t pj) {
  LiftSystem sys = MakeLiftSystem(g, A, p, pj);
  return AffineSolutionsModP(sys.coef, sys.rhs, ResModulusI64(p));
}

// the element g + p^j Delta, Delta = part + sum_i coef_i ker_i
inline ModRowsI64 LiftAffineElement(ModRowsI64 const &g, AffineSpaceModP const &sp,
                                    ModVector const &coef, int64_t p,
                                    int64_t pj) {
  size_t m = g.size();
  int64_t pj1 = CheckedMul<int64_t>(pj, p);
  std::vector<int64_t> x =
      SignedOfModVector(AffineSpacePointModP(sp, coef, ResModulusI64(p)));
  ModRowsI64 g2 = g;
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      // g < p^j and x < p, so that the sum is below p^{j+1}
      g2[a][b] = ResModI64(g[a][b] + pj * x[a * m + b], pj1);
    }
  }
  return g2;
}

inline std::vector<ModRowsI64> LiftSolutions(ModRowsI64 const &g, ModRowsI64 const &A,
                                             int64_t p, int64_t pj) {
  std::optional<AffineSpaceModP> sp = LiftAffine(g, A, p, pj);
  if (!sp) {
    return {};
  }
  T_residue const pu = ResModulusI64(p);
  size_t const dim = AffineSpaceDimModP(*sp);
  // p^dim lifts, an error beyond size_t
  size_t const n_sol = CheckedPow<size_t>(
      UniversalScalarConversion<size_t, int64_t>(p),
      UniversalScalarConversion<int, size_t>(dim));
  std::vector<ModRowsI64> res;
  res.reserve(n_sol);
  ModVector coef(dim, 0);
  do {
    res.push_back(LiftAffineElement(g, *sp, coef, p, pj));
  } while (NextCoefficientsModP(coef, pu));
  return res;
}

// The solutions modulo p of g^T A g = A with g invertible, column by column.
inline std::optional<std::vector<ModRowsI64>>
SolutionsModP(ModRowsI64 const &A, int64_t p, size_t max_solution,
              size_t max_node) {
  size_t m = A.size();
  T_residue const pu = ResModulusI64(p);
  std::vector<std::vector<int64_t>> vects;
  size_t n_vect = CheckedPow<size_t>(UniversalScalarConversion<size_t, int64_t>(p),
                                     UniversalScalarConversion<int, size_t>(m));
  for (size_t u = 0; u < n_vect; u++) {
    vects.push_back(SignedOfModVector(DigitsModP(u, m, pu)));
  }
  auto bil = [&](std::vector<int64_t> const &x,
                 std::vector<int64_t> const &y) -> int64_t {
    int64_t s = 0;
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        s = ResModI64(s + ResMulI64(ResMulI64(x[a], ResModI64(A[a][b], p), p), y[b], p), p);
      }
    }
    return s;
  };
  std::vector<ModRowsI64> res;
  std::vector<std::vector<int64_t>> cols(m);
  bool overflow = false;
  size_t n_node = 0;
  std::function<void(size_t)> rec = [&](size_t j) -> void {
    if (overflow) {
      return;
    }

    if (j == m) {
      ModRowsI64 g(m, std::vector<int64_t>(m));
      for (size_t a = 0; a < m; a++) {
        for (size_t b = 0; b < m; b++) {
          g[a][b] = cols[b][a];
        }
      }
      if (RankModPrimeI64(g, p) == m) {
        res.push_back(g);
        if (res.size() > max_solution) {
          overflow = true;
        }
      }
      return;
    }
    for (auto const &v : vects) {
      // the budget counts the candidate columns tried
      if (++n_node > max_node) {
        overflow = true;
        return;
      }
      bool ok = true;
      for (size_t i = 0; i <= j && ok; i++) {
        std::vector<int64_t> const &w = (i == j) ? v : cols[i];
        if (bil(w, v) != ResModI64(A[i][j], p)) {
          ok = false;
        }
      }
      if (ok) {
        cols[j] = v;
        rec(j + 1);
      }
    }
  };
  rec(0);
  if (overflow) {
    return {};
  }
  return res;
}

/*
  The searches of the image of O(X_p) modulo p^c (X with p^e A^{-1}
  integral) only see A and the solutions modulo p^{K+1}, K as below; the
  modulus, or nothing beyond 2^62. Exact data (a Gram matrix, a basis of
  the commutant, Tint) is given to them as residues modulo this modulus,
  so that it never has to fit in 64 bits. The prime is a Tint, converted
  (checked) to the machine integer of the residues here.
 */
template <typename Tint>
std::optional<int64_t> LocalImageModulus(Tint const &p_T, int c, int e) {
  int64_t const p = ResToSigned(UniversalScalarConversion<T_small_prime, Tint>(p_T));
  int K = LocalImageLiftLevel(p, c, e);
  int64_t M = 1;
  for (int i = 0; i <= K; i++) {
    if (M > (int64_t(1) << 62) / p) {
      return {};
    }
    M *= p;
  }
  return M;
}

/*
  The searches below keep the residues modulo p^K in machine integers and
  form g A g^T exactly in __int128: this holds when (m + 1)^2 max|A|
  p^{2K} stays below 2^120, tested exactly (the product is formed in 128
  bits and stopped as soon as it reaches the bound). Beyond that they
  return nothing (the factor is then not computed), rather than overflow.
 */
inline bool ResiduesFitInt128(ModRowsI64 const &A, int64_t p, int K) {
  unsigned __int128 const bound = static_cast<unsigned __int128>(1) << 120;
  uint64_t mx = 1;
  for (auto const &row : A) {
    for (int64_t x : row) {
      // |x|, with -(x + 1) >= 0 for x < 0 (no overflow at INT64_MIN)
      uint64_t ax = (x >= 0) ? UniversalScalarConversion<uint64_t, int64_t>(x)
                             : UniversalScalarConversion<uint64_t, int64_t>(-(x + 1)) + 1;
      mx = std::max(mx, ax);
    }
  }
  unsigned __int128 v = mx;
  // v <- v f, false when the product reaches the bound
  auto mul = [&](uint64_t f) -> bool {
    if (v > bound / f) {
      return false;
    }
    v *= f;
    return v < bound;
  };
  uint64_t m1 = UniversalScalarConversion<uint64_t, size_t>(A.size()) + 1;
  if (!mul(m1) || !mul(m1)) {
    return false;
  }
  for (int i = 0; i < 2 * K; i++) {
    if (!mul(UniversalScalarConversion<uint64_t, int64_t>(p))) {
      return false;
    }
  }
  return true;
}

/*
  The image of O(X_p) in GL_m(Z / p^c), X with Gram matrix A (integral);
  nothing beyond the bounds. The prime is a Tint, converted (checked) to
  the machine integer of the residues here.
 */
template <typename Tint>
std::optional<std::vector<ModRowsI64>>
LocalOrthogonalImage(ModRowsI64 const &A_in, Tint const &p_T, int c, int e,
                     MultiplicityFactorBounds const &bounds) {
  int64_t const p = ResToSigned(UniversalScalarConversion<T_small_prime, Tint>(p_T));
  int K = LocalImageLiftLevel(p, c, e);
  // A is only read modulo p^{j+1}, j < c: centered modulo p^{K+1}
  std::optional<int64_t> optM = LocalImageModulus(p_T, c, e);
  if (!optM) {
    return {};
  }
  ModRowsI64 A = A_in;
  for (auto &row : A) {
    for (auto &x : row) {
      x = CenteredModP(x, *optM);
    }
  }
  if (!ResiduesFitInt128(A, p, K)) {
    return {};
  }
  std::optional<std::vector<ModRowsI64>> opt =
      SolutionsModP(A, p, bounds.max_solution, bounds.max_node);
  if (!opt) {
    return {};
  }
  std::vector<ModRowsI64> level = *opt;
  int64_t pj = p;
  for (int j = 1; j < c; j++) {
    std::vector<ModRowsI64> next;
    for (auto const &g : level) {
      std::vector<ModRowsI64> lifts = LiftSolutions(g, A, p, pj);
      next.insert(next.end(), lifts.begin(), lifts.end());
      if (next.size() > bounds.max_solution) {
        return {};
      }
    }
    level = std::move(next);
    pj = CheckedMul<int64_t>(pj, p);
  }
  // keep those that lift to level K
  std::function<bool(ModRowsI64 const &, int, int64_t)> liftable =
      [&](ModRowsI64 const &g, int j, int64_t pj_loc) -> bool {
    if (j >= K) {
      return true;
    }
    std::vector<ModRowsI64> lifts = LiftSolutions(g, A, p, pj_loc);
    for (auto const &g2 : lifts) {
      if (liftable(g2, j + 1, CheckedMul<int64_t>(pj_loc, p))) {
        return true;
      }
    }
    return false;
  };
  std::vector<ModRowsI64> res;
  for (auto const &g : level) {
    if (liftable(g, c, pj)) {
      res.push_back(g);
    }
  }
  return res;
}

#ifdef SANITY_CHECK_HOWELL_FORM_EXTENSIVE
template <typename Tint>
ModRowsI64 HowellFormPrimePower(ModRowsI64 rows, Tint const &p_T, int C);

/*
  The check of a Howell form H of the subgroup generated by rows, when
  (p^C)^r is small enough to list the subgroups: H spans the same subgroup
  as rows, the order read from the pivots (p^{C - v} for a pivot p^v) is
  the order of that subgroup, and the form of H is H (the form depends on
  the subgroup only).
 */
inline void HowellFormCheck(ModRowsI64 const &rows, ModRowsI64 const &H,
                            int64_t p, int C) {
  static thread_local bool in_check = false;
  if (in_check || rows.empty()) {
    return;
  }
  int64_t N = CheckedPow<int64_t>(p, C);
  size_t r = rows[0].size();
  // the subgroups are listed when N^r <= max_listed
  size_t const max_listed = 20000;
  size_t sz = 1;
  for (size_t i = 0; i < r; i++) {
    if (sz > max_listed / UniversalScalarConversion<size_t, int64_t>(N)) {
      return;
    }
    sz *= UniversalScalarConversion<size_t, int64_t>(N);
  }
  std::cerr << "HOWELL: SANITY_CHECK_HOWELL_FORM_EXTENSIVE, p=" << p
            << " C=" << C << " r=" << r << "\n";
  auto span = [&](ModRowsI64 const &gens) -> std::set<std::vector<int64_t>> {
    std::set<std::vector<int64_t>> seen{std::vector<int64_t>(r, 0)};
    std::vector<std::vector<int64_t>> queue{std::vector<int64_t>(r, 0)};
    while (!queue.empty()) {
      std::vector<int64_t> x = queue.back();
      queue.pop_back();
      for (auto const &g : gens) {
        std::vector<int64_t> y(r);
        for (size_t a = 0; a < r; a++) {
          y[a] = (x[a] + g[a]) % N;
        }
        if (seen.insert(y).second) {
          queue.push_back(y);
        }
      }
    }
    return seen;
  };
  std::set<std::vector<int64_t>> S = span(rows);
  if (span(H) != S) {
    std::cerr << "HOWELL: the form does not span the subgroup\n";
    throw TerminalException{1};
  }
  // the subgroup is listed, so its order, and every factor, fits
  size_t ord = 1;
  for (auto const &row : H) {
    for (size_t a = 0; a < r; a++) {
      if (row[a] != 0) {
        int v = IntegerValuation(row[a], p);
        ord *= CheckedPow<size_t>(UniversalScalarConversion<size_t, int64_t>(p), C - v);
        break;
      }
    }
  }
  if (ord != S.size()) {
    std::cerr << "HOWELL: the order " << ord << " of the pivots is not "
              << S.size() << "\n";
    throw TerminalException{1};
  }
  in_check = true;
  ModRowsI64 H2 = HowellFormPrimePower(H, p, C);
  in_check = false;
  if (H2 != H) {
    std::cerr << "HOWELL: the form of the form differs\n";
    throw TerminalException{1};
  }
  std::cerr << "HOWELL: SANITY_CHECK_HOWELL_FORM_EXTENSIVE, done\n";
}
#endif

/*
  The Howell normal form of the subgroup of (Z / p^C)^r generated by the
  rows, p^C < 2^62: an echelon form whose pivots are powers p^v of p (in
  increasing columns), with the saturation rows p^{C-v} (pivot row) added
  as they arise, so that the rows with zeros in the first j columns span
  the part of the subgroup with zeros there, and the entries above a pivot
  p^v reduced into [0, p^v). Two generating sets give the same form exactly
  when they generate the same subgroup. The prime is a Tint, converted
  (checked) to the machine integer of the residues here.
 */
template <typename Tint>
ModRowsI64 HowellFormPrimePower(ModRowsI64 rows, Tint const &p_T, int C) {
  int64_t const p = ResToSigned(UniversalScalarConversion<T_small_prime, Tint>(p_T));
#ifdef SANITY_CHECK_HOWELL_FORM_EXTENSIVE
  ModRowsI64 const rows_in = rows;
#endif
  int64_t N = CheckedPow<int64_t>(p, C);
  auto mulmod = [&](int64_t x, int64_t y) -> int64_t {
    return ResMulI64(x, y, N);
  };
  auto inv_mod = [&](int64_t a) -> int64_t { return ResInvI64(a, N); };
  auto val = [&](int64_t x) -> int {
    if (x == 0) {
      return C;
    }
    return IntegerValuation(x, p);
  };
  size_t r = rows.empty() ? 0 : rows[0].size();
  for (auto &row : rows) {
    for (auto &x : row) {
      x = ResInt(x, N);
    }
  }
  ModRowsI64 W = rows;
  ModRowsI64 R;
  std::vector<size_t> piv_col;
  std::vector<int> piv_val;
  for (size_t j = 0; j < r; j++) {
    // the row of least valuation in column j
    int vmin = C;
    size_t imin = 0;
    for (size_t i = 0; i < W.size(); i++) {
      int v = val(W[i][j]);
      if (v < vmin) {
        vmin = v;
        imin = i;
      }
    }
    if (vmin == C) {
      continue;
    }
    std::vector<int64_t> pr = W[imin];
    W.erase(W.begin() + UniversalScalarConversion<std::ptrdiff_t, size_t>(imin));
    int64_t pv = CheckedPow<int64_t>(p, vmin);
    // pivot p^vmin
    int64_t u = pr[j] / pv;
    int64_t ui = inv_mod(u);
    for (auto &x : pr) {
      x = mulmod(x, ui);
    }
    for (auto &row : W) {
      if (row[j] == 0) {
        continue;
      }
      int64_t q = row[j] / pv;
      for (size_t b = 0; b < r; b++) {
        row[b] = ResInt(row[b] - mulmod(q, pr[b]), N);
      }
    }
    // the saturation row p^{C - vmin} pr, zero in column j
    int64_t sat = N / pv;
    std::vector<int64_t> srow(r);
    bool nonzero = false;
    for (size_t b = 0; b < r; b++) {
      srow[b] = mulmod(sat, pr[b]);
      if (srow[b] != 0) {
        nonzero = true;
      }
    }
    if (nonzero) {
      W.push_back(srow);
    }
    R.push_back(pr);
    piv_col.push_back(j);
    piv_val.push_back(vmin);
  }
  // the entries above the pivots in [0, p^v)
  for (size_t i = 0; i < R.size(); i++) {
    size_t j = piv_col[i];
    int64_t pv = CheckedPow<int64_t>(p, piv_val[i]);
    for (size_t k = 0; k < i; k++) {
      int64_t q = R[k][j] / pv;
      if (q != 0) {
        for (size_t b = 0; b < r; b++) {
          R[k][b] = ResInt(R[k][b] - mulmod(q, R[i][b]), N);
        }
      }
    }
  }
#ifdef SANITY_CHECK_HOWELL_FORM_EXTENSIVE
  HowellFormCheck(rows_in, R, p, C);
#endif
  return R;
}

// The order of an image found by LocalOrthogonalImageGeneratorsCore: the
// product of the orbit lengths of the stabilizer chain modulo p times
// p^layer_exp, the layers G_j / G_{j+1}
struct LocalImageOrder {
  std::vector<size_t> orbits;
  size_t layer_exp = 0;
};

template <typename Tint>
Tint LocalImageOrderValue(LocalImageOrder const &o, Tint const &p_T) {
  Tint v(1);
  for (size_t x : o.orbits) {
    v *= UniversalScalarConversion<Tint, size_t>(x);
  }
  // layer_exp is a sum of ranks of Lie lattices, at most c m^2
  v *= MyPow<Tint>(p_T, UniversalScalarConversion<int, size_t>(o.layer_exp));
  return v;
}

// the precision W of the Newton steps: p^W < 2^61, so that the products
// of residues fit in 128 bits; the prime is a Tint, converted (checked) to
// the machine integer of the residues
template <typename Tint> int MultiplicityNewtonPrecision(Tint const &p_T) {
  int64_t const p = ResToSigned(UniversalScalarConversion<T_small_prime, Tint>(p_T));
  int W = 1;
  int64_t pw = p;
  while (pw <= (int64_t(1) << 61) / p) {
    pw *= p;
    W++;
  }
  return W;
}

/*
  Whether the precision W carries the Newton steps of
  LocalOrthogonalImageGeneratorsCore to an isometry modulo p^c from any
  solution it is started from: modulo p^k, k >= e + 2t + 1 (lift_path, the
  worst case being j = 1). With the error E = g^T A g - A of valuation v, a
  step leaves an error of valuation at least 2v - e - 2t, so w = v - e - 2t
  doubles from w >= 1, and each step costs e + t digits of the precision.
  The schedule of the steps of newton, at that worst rate.
 */
/*
  The precision W that LocalOrthogonalImageGeneratorsCore requires besides
  the Newton schedule (MultiplicityNewtonPrecisionSuffices). A and Be are
  known modulo p^W only, and the search reads:
  - E = g^T A g - A modulo p^k for k <= max(c + e + t, e + 2t + 1) + 1
    (extend, up to the target of lift_path for j <= c, and one more level
    for the residual);
  - the pairings modulo p^{l+1} of the Jordan levels l <= e (p^e A^{-1}
    integral), in radical_ok and the conditions;
  - the first Newton step, from W to W - e - t > c + e + t.
  As c >= 1, all of them are at most c + 2e + 2t + 2. The value returned,
  c + 4e + 2t + 4, keeps 2e + 2 further digits: a margin of the first
  version, on which the computations were validated, and which bounds the
  sizes of the __int128 products of ComputeLiftError (residues modulo p^W
  times p^{2k}) further from 2^127. A precision bound, not an error: below
  it the generators are not searched and the callers use the listing.
 */
inline int MultiplicityPrecisionRequired(int c, int e, int t) {
  return c + 4 * e + 2 * t + 4;
}

inline bool MultiplicityNewtonPrecisionSuffices(int W, int c, int e, int t) {
  int v = e + 2 * t + 1;
  int prec = W;
  while (v < c + e + t) {
    if (prec - e - t <= c + e + t) {
      return false;
    }
    prec -= e + t;
    v = 2 * v - e - 2 * t;
  }
  return true;
}

/*
  A Jordan basis of the symmetric A modulo p^W, by congruence: the columns
  of P, with P^T A P block diagonal, blocks p^l U with U unimodular, of
  size 1 (and 2 at p = 2 when an off-diagonal entry has the least
  valuation), and the level l of each column, nondecreasing. In that basis
  the lattice X^(i) = {x : A x = 0 mod p^i} is spanned modulo p by the
  columns of level >= i, which lie in it exactly. The precision decreases
  by the levels met, far above what the search uses.
 */
struct JordanBasisModP {
  ModRowsI64 P;
  std::vector<int> levels;
};

inline JordanBasisModP JordanBasisModPW(ModRowsI64 const &A, int64_t p, int W) {
  size_t m = A.size();
  int64_t pW = CheckedPow<int64_t>(p, W);
  auto mulmod = [&](int64_t x, int64_t y) -> int64_t {
    return ResMulI64(x, y, pW);
  };
  auto inv_mod = [&](int64_t a) -> int64_t { return ResInvI64(a, pW); };
  auto val = [&](int64_t x) -> int {
    x = ResModI64(x, pW);
    if (x == 0) {
      return W;
    }
    return IntegerValuation(x, p);
  };
  ModRowsI64 M(m, std::vector<int64_t>(m));
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      M[a][b] = ResModI64(A[a][b], pW);
    }
  }
  ModRowsI64 P(m, std::vector<int64_t>(m, 0));
  for (size_t a = 0; a < m; a++) {
    P[a][a] = 1;
  }
  // column b += f column a, and the same on the rows (a congruence)
  auto add = [&](size_t b, size_t a, int64_t f) -> void {
    if (f == 0) {
      return;
    }
    for (size_t u = 0; u < m; u++) {
      M[u][b] = ResModI64(M[u][b] + mulmod(f, M[u][a]), pW);
    }
    for (size_t u = 0; u < m; u++) {
      M[b][u] = ResModI64(M[b][u] + mulmod(f, M[a][u]), pW);
    }
    for (size_t u = 0; u < m; u++) {
      P[u][b] = ResModI64(P[u][b] + mulmod(f, P[u][a]), pW);
    }
  };
  auto swap_idx = [&](size_t a, size_t b) -> void {
    if (a == b) {
      return;
    }
    std::swap(M[a], M[b]);
    for (size_t u = 0; u < m; u++) {
      std::swap(M[u][a], M[u][b]);
      std::swap(P[u][a], P[u][b]);
    }
  };
  std::vector<int> levels(m, 0);
  size_t start = 0;
  while (start < m) {
    int vmin = W + 1;
    size_t ia = start, ib = start;
    for (size_t a = start; a < m; a++) {
      for (size_t b = start; b < m; b++) {
        int v = val(M[a][b]);
        if (v < vmin) {
          vmin = v;
          ia = a;
          ib = b;
        }
      }
    }
    if (vmin >= W) {
      // the rest is zero to the precision: level W
      for (size_t a = start; a < m; a++) {
        levels[a] = W;
      }
      break;
    }
    size_t diag = m;
    for (size_t a = start; a < m && diag == m; a++) {
      if (val(M[a][a]) == vmin) {
        diag = a;
      }
    }
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
    std::cerr << "JORDAN: start " << start << " vmin " << vmin << " ia " << ia
              << " ib " << ib << " diag " << diag << "\n";
#endif
    if (diag == m && p != 2) {
      // x_a + x_b: the diagonal entry M_aa + 2 M_ab + M_bb has valuation vmin
      add(ia, ib, 1);
      diag = ia;
    }
    int64_t pv = CheckedPow<int64_t>(p, vmin);
    if (diag != m) {
      swap_idx(diag, start);
      int64_t u0 = M[start][start] / pv;
      int64_t iu = inv_mod(u0);
      for (size_t b = start + 1; b < m; b++) {
        if (M[start][b] == 0) {
          continue;
        }
        int64_t q = M[start][b] / pv;
        add(b, start, ResModI64(-mulmod(q, iu), pW));
      }
      levels[start] = vmin;
      start++;
      continue;
    }
    // p = 2, a 2 x 2 block on (ia, ib): [[x, y], [y, z]] / 2^vmin is
    // [[0, 1], [1, 0]] modulo 2
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
    if (ia == ib) {
      std::cerr << "JORDAN: no pivot found\n";
      throw TerminalException{1};
    }
#endif
    swap_idx(ia, start);
    if (ib == start) {
      ib = ia;
    }
    swap_idx(ib, start + 1);
    int64_t x = M[start][start] / pv, y = M[start][start + 1] / pv,
            z = M[start + 1][start + 1] / pv;
    int64_t det = ResModI64(mulmod(x, z) - mulmod(y, y), pW);
    int64_t idet = inv_mod(det);
    for (size_t c = start + 2; c < m; c++) {
      int64_t r1 = M[start][c] / pv, r2 = M[start + 1][c] / pv;
      if (r1 == 0 && r2 == 0) {
        continue;
      }
      // (f1, f2) = -B^{-1} (r1, r2), B^{-1} = [[z, -y], [-y, x]] / det
      int64_t f1 = ResModI64(-mulmod(idet, ResModI64(mulmod(z, r1) - mulmod(y, r2), pW)), pW);
      int64_t f2 = ResModI64(-mulmod(idet, ResModI64(mulmod(x, r2) - mulmod(y, r1), pW)), pW);
      add(c, start, f1);
      add(c, start + 1, f2);
    }
    levels[start] = vmin;
    levels[start + 1] = vmin;
    start += 2;
  }
  // P^T A P is the matrix reduced
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      __int128 sacc = 0;
      for (size_t k = 0; k < m; k++) {
        for (size_t l = 0; l < m; l++) {
          sacc = (sacc + static_cast<__int128>(P[k][a]) * ResModI64(A[k][l], pW) % pW * P[l][b]) % pW;
        }
      }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
      if (ResModInt128I64(sacc, pW) != M[a][b]) {
        std::cerr << "JORDAN: P^T A P differs from the reduced matrix at " << a
                  << "," << b << "\n";
        throw TerminalException{1};
      }
#endif
    }
  }
  return {std::move(P), std::move(levels)};
}

/*
  The integral Lie lattice of the local centralizer, on the columns:

      u = {Y in Lambda : Y^T A + A Y = 0},

  Lambda the Z-span of comm (the integral commutant, saturated in M_m(Z)),
  or all of M_m(Z) when comm is empty. u is saturated in M_m(Z) (the
  condition is linear over Q and Lambda is saturated), so a Z-basis of u is
  a Z_p-basis of u (x) Z_p whose reduction modulo p is independent.

  Its use (LocalOrthogonalImageGenerators): the Cayley transform Y -> (1 +
  Y)(1 - Y)^{-1} maps p^j u onto the congruence subgroup Gamma(p^j) = {g in
  U(X_p) : g = 1 mod p^j} for p odd and j >= 1, and 2^{j-1} u onto
  Gamma(2^j) for j >= 2 (for g in Gamma(p^j), Y = (g - 1)(g + 1)^{-1} is
  integral, divisible by p^j, resp. 2^{j-1}, skew-adjoint and in Lambda).
  The elements of the image modulo p^c congruent to 1 modulo p^j are the
  images of Gamma(p^j), j < c, so the layer G_j / G_{j+1} is {1 + p^j Y0 :
  Y0 in u} modulo p^{j+1}, of order p^{rank u}, generated by the Cayley
  transforms of p^j Y_i, resp. 2^{j-1} Y_i, Y_i a Z-basis of u: linear
  algebra, without lifting, for every e.
 */
template <typename T, typename Tint>
std::vector<MyMatrix<Tint>>
IntegralLieLatticeColumns(MyMatrix<T> const &A,
                          std::vector<MyMatrix<Tint>> const &comm) {
  int m = A.rows();
  std::vector<MyMatrix<Tint>> B = comm;
  if (B.empty()) {
    for (int a = 0; a < m; a++) {
      for (int b = 0; b < m; b++) {
        MyMatrix<Tint> E = ZeroMatrix<Tint>(m, m);
        E(a, b) = Tint(1);
        B.push_back(E);
      }
    }
  }
  // A made integral: the condition is homogeneous
  T den = MatrixDenominator(A);
  MyMatrix<Tint> Ai = UniversalMatrixConversion<Tint, T>(A * den);
  int nb = UniversalScalarConversion<int, size_t>(B.size());
  MyMatrix<Tint> Eq(nb, m * m);
  for (int i = 0; i < nb; i++) {
    MyMatrix<Tint> Z = B[i].transpose() * Ai + Ai * B[i];
    for (int a = 0; a < m; a++) {
      for (int b = 0; b < m; b++) {
        Eq(i, a * m + b) = Z(a, b);
      }
    }
  }
  // the coefficient vectors x with x Eq = 0
  MyMatrix<Tint> K = NullspaceIntTrMat(Eq.transpose());
  std::vector<MyMatrix<Tint>> res;
  for (int r = 0; r < K.rows(); r++) {
    MyMatrix<Tint> Y = ZeroMatrix<Tint>(m, m);
    for (int i = 0; i < nb; i++) {
      if (K(r, i) != Tint(0)) {
        MyMatrix<Tint> term = B[i] * K(r, i);
        Y += term;
      }
    }
    res.push_back(Y);
  }
  return res;
}

/*
  A matrix of M-integral rationals as residues modulo M (ResModOfRational,
  in [0, M) by construction), as rows, or on the columns (the transpose)
  for the actions given to LocalOrthogonalImageGenerators.
 */
template <typename T, typename Tint>
ModRowsI64 ResidueRowsOfRational(MyMatrix<std::type_identity_t<T>> const &Y,
                                 T_residue M,
                                 bool on_columns) {
  int nr = on_columns ? Y.cols() : Y.rows();
  int nc = on_columns ? Y.rows() : Y.cols();
  ModRowsI64 R(nr, std::vector<int64_t>(nc));
  for (int a = 0; a < nr; a++) {
    for (int b = 0; b < nc; b++) {
      T const &x = on_columns ? Y(b, a) : Y(a, b);
      R[a][b] = ResToSigned(ResModOfRational<T, Tint>(x, M));
    }
  }
  return R;
}

// Integer matrices as residues modulo M, for the Lie lattice given to
// LocalOrthogonalImageGenerators.
template <typename Tint>
std::vector<ModRowsI64> ResidueMatrices(std::vector<MyMatrix<Tint>> const &l,
                                    int64_t M) {
  std::vector<ModRowsI64> res;
  for (auto const &Y : l) {
    ModRowsI64 R(Y.rows(), std::vector<int64_t>(Y.cols()));
    for (int a = 0; a < Y.rows(); a++) {
      for (int b = 0; b < Y.cols(); b++) {
        R[a][b] = order_residue(Y(a, b), M);
      }
    }
    res.push_back(R);
  }
  return res;
}

/*
  The generators of the layers G_j / G_{j+1}, j0 <= j < c, by the Cayley
  transforms of the Lie lattice (IntegralLieLatticeColumns), j0 = 1 for p
  odd and 2 for p = 2, modulo p^c, on the columns; the exponents of the
  layers are added to layer_exp.
 */
inline std::vector<ModRowsI64> CayleyLayerGenerators(std::vector<ModRowsI64> const &Lie,
                                                 int64_t p, int c,
                                                 size_t &layer_exp) {
  std::vector<ModRowsI64> res;
  T_small_prime const pu = ResModulusI64(p);
  int64_t pc = ResToSigned(ResiduePrimePower(pu, c));
  int j0 = (p == 2) ? 2 : 1;
  for (int j = j0; j < c; j++) {
    int64_t scale = ResToSigned(ResiduePrimePower(pu, (p == 2) ? j - 1 : j));
    for (auto const &Y0 : Lie) {
      size_t m = Y0.size();
      ModRowsI64 Y(m, std::vector<int64_t>(m));
      for (size_t a = 0; a < m; a++) {
        for (size_t b = 0; b < m; b++) {
          Y[a][b] = ResMulI64(ResModI64(Y0[a][b], pc), ResModI64(scale, pc), pc);
        }
      }
      // (1 - Y)^{-1} = sum_{k < c} Y^k, Y being divisible by p
      ModRowsI64 Id(m, std::vector<int64_t>(m, 0));
      for (size_t a = 0; a < m; a++) {
        Id[a][a] = ResModI64(1, pc);
      }
      ModRowsI64 inv = Id, pw = Id;
      for (int k = 1; k < c; k++) {
        pw = ModRowsProductI64(pw, Y, pc);
        for (size_t a = 0; a < m; a++) {
          for (size_t b = 0; b < m; b++) {
            inv[a][b] = ResAddI64(inv[a][b], pw[a][b], pc);
          }
        }
      }
      ModRowsI64 onePlus = Id;
      for (size_t a = 0; a < m; a++) {
        for (size_t b = 0; b < m; b++) {
          onePlus[a][b] = ResAddI64(onePlus[a][b], Y[a][b], pc);
        }
      }
      res.push_back(ModRowsProductI64(onePlus, inv, pc));
    }
    layer_exp += Lie.size();
  }
  return res;
}

/*
  Generators of the image G of O(X_p) in GL_m(Z / p^c) (columns: g^T A g =
  A), complete by construction and without listing G, which grows like
  p^{m(m-1)/2}:

  - G_1 = G mod p by its stabilizer chain on the basis e_0, ..., e_{m-1}.
    From the last level up, the orbit of e_i under the elements found so
    far is closed, and for each admissible image y of e_i (B(e_k, y) =
    A_{k i} for k < i, B(y, y) = A_{i i}) outside it, an element fixing
    e_0, ..., e_{i-1} with e_i -> y is searched: the further columns one
    at a time on their affine spaces, the matrix invertible, and a lift to
    p^K (Lemma: then it comes from an isometry). Once the orbit holds every
    y with such an element, the elements found generate the stabilizer H
    of e_0, ..., e_{i-1} in G_1, as they contain the stabilizer of e_i and
    move e_i over its whole H-orbit.
  - The layers G_j / G_{j+1}, 1 <= j < c, of the elements congruent to 1
    modulo p^j: F_p-spaces of the Delta with 1 + p^j Delta lifting to p^K,
    given by a basis of the solutions when its elements all lift (the
    liftable ones form a subspace V), else from the basis vectors that
    lift and, for each that does not, a lifting sum with a list of
    vectors independent modulo V (at most p^{codim V} tries each).

  An element of G congruent to a solution g modulo p^j is found from a
  solution modulo p^k, k = max(j + e + t, e + 2t + 1), extending g (an
  affine system at each level, a single one for p odd and e <= 1) and the
  Newton steps of the Lemma, Be = p^e A^{-1} being given modulo p^W, W as
  large as 64-bit products allow; g mod p is in G_1 exactly when such a
  solution exists.

  The lifts modulo p^c of these elements generate G (by the filtration
  G_1 = G mod p, G_j / G_{j+1}), and |G| is the product of the orbit
  lengths and of the orders of the layers (order). Nothing
  beyond the bounds.
 */
inline std::optional<std::vector<ModRowsI64>> LocalOrthogonalImageGeneratorsCore(
    ModRowsI64 const &A, ModRowsI64 const &Be, std::vector<ModRowsI64> const &Om,
    std::vector<ModRowsI64> const &Lam, std::vector<ModRowsI64> const &Bil, int64_t p,
    int c, int e, std::vector<int> const &levels, int layer_max,
    MultiplicityFactorBounds const &bounds, LocalImageOrder &order) {
  size_t m = A.size();
  int t = (p == 2) ? 1 : 0;
  T_residue const pu = ResModulusI64(p);
  PrimeField const F_pu{pu};
  size_t const p_sz = UniversalScalarConversion<size_t, int64_t>(p);
  // the points of F_p^m are encoded in a size_t; the orbits are kept in a
  // table of all the points when there are at most 2^24 of them, else in a
  // hash set (the orbits of the image are then expected to be small)
  size_t n_pts = 1;
  bool small_space = true;
  for (size_t i = 0; i < m; i++) {
    if (n_pts > std::numeric_limits<size_t>::max() / 2 / p_sz) {
      return {};
    }
    n_pts *= p_sz;
    if (n_pts > (size_t(1) << 24)) {
      small_space = false;
    }
  }
  int64_t pc = CheckedPow<int64_t>(p, c);
  ModRowsI64 Ap(m, std::vector<int64_t>(m));
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      Ap[a][b] = ResModI64(A[a][b], p);
    }
  }
  auto bil = [&](std::vector<int64_t> const &x,
                 std::vector<int64_t> const &y) -> int64_t {
    int64_t s = 0;
    for (size_t a = 0; a < m; a++) {
      if (x[a] != 0) {
        for (size_t b = 0; b < m; b++) {
          s = ResModI64(s + ResMulI64(ResMulI64(x[a], Ap[a][b], p), y[b], p), p);
        }
      }
    }
    return s;
  };
  size_t n_node = 0;
  bool over = false;
  int W = MultiplicityNewtonPrecision(p);
  // beyond the precision of the 64-bit residues: not computed here, the
  // callers fall back on the listing (LocalStabilizerImage)
  if (W < MultiplicityPrecisionRequired(c, e, t) ||
      !MultiplicityNewtonPrecisionSuffices(W, c, e, t)) {
    return {};
  }
  auto pow_p = [&](int k) -> int64_t { return CheckedPow<int64_t>(p, k); };
  // g^T A g - A modulo M
  auto error_mod = [&](ModRowsI64 const &g, int64_t M) -> ModRowsI64 {
    ModRowsI64 E = ModRowsProductI64(ModRowsTransposeI64(g),
                                     ModRowsProductI64(A, g, M), M);
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        E[a][b] = ResModI64(E[a][b] - A[a][b], M);
      }
    }
    return E;
  };
  // the valuation of g^T A g - A, up to k
  auto error_val = [&](ModRowsI64 const &g, int k) -> int {
    ModRowsI64 E = error_mod(g, pow_p(k));
    int v = k;
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        int64_t x = E[a][b];
        int vx = (x == 0) ? k : std::min(k, IntegerValuation(x, p));
        v = std::min(v, vx);
      }
    }
    return v;
  };
  // Newton (Lemma): from a solution modulo p^k, k > e + 2t, to an
  // isometry known modulo p^c, the steps g -> g - (1/2) A^{-1} g^{-T} E,
  // A^{-1} = Be / p^e, the precision of the representatives decreasing by
  // e + t at each step. The loop ends by its own conditions: g is a
  // solution modulo p^k, k >= e + 2t + 1 (lift_path), and a step takes an
  // error of valuation v >= e + 2t + 1 to one of valuation >= 2v - e - 2t
  // >= v + 1, so v increases strictly while staying at most prec <= W:
  // after at most W steps v >= c + e + t, or the precision is exhausted.
  auto newton = [&](ModRowsI64 g) -> std::optional<ModRowsI64> {
    int prec = W;
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
    int v_prev = -1;
#endif
    while (true) {
      int v = error_val(g, prec);
      if (v >= c + e + t) {
        return ModRowsReduceI64(g, pc);
      }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
      if (v <= v_prev || v < e + 2 * t + 1) {
        std::cerr << "MULT_FACTOR: the Newton step did not raise the valuation "
                  << v_prev << " -> " << v << "\n";
        throw TerminalException{1};
      }
      v_prev = v;
#endif
      if (prec - e - t <= c + e + t) {
        return {};
      }
      int64_t M = pow_p(prec);
      std::optional<ModRowsI64> gi = InverseModPrimePowerI64(g, p, prec);
      if (!gi) {
        return {};
      }
      ModRowsI64 E = error_mod(g, M);
      ModRowsI64 F = ModRowsProductI64(
          Be, ModRowsProductI64(ModRowsTransposeI64(*gi), E, M), M);
      // F / p^e (/ 2 when p = 2) holds modulo p^{prec - e - t}
      int64_t div = pow_p(e + t);
      int nprec = prec - e - t;
      int64_t NM = pow_p(nprec);
      int64_t inv2 = (p == 2) ? 1 : ResInvI64(2, NM);
      for (size_t a = 0; a < m; a++) {
        for (size_t b = 0; b < m; b++) {
          int64_t x = F[a][b];
          if (x % div != 0) {
            return {};
          }
          x = (x / div) % NM;
          x = ResMulI64(x, inv2, NM);
          g[a][b] = ResModI64(g[a][b] - x, NM);
        }
      }
      prec = nprec;
    }
  };
  // With a commutant Lam (a center K), the lifts g + p^j Delta keep Delta
  // in Lam mod p: the system of MakeLiftSystem restricted to the
  // coordinates of Lam, its solutions written back as matrices.
  size_t d_lam = Lam.size();
  int const d_lam_i = UniversalScalarConversion<int, size_t>(d_lam);
  int const mm_i = UniversalScalarConversion<int, size_t>(m * m);
  // m^2 x d_lam, the vec of the Lam_lambda modulo p
  ModMatrix Mlam = ZeroMatrix<T_residue>(mm_i, d_lam_i);
  for (size_t l = 0; l < d_lam; l++) {
    for (size_t a2 = 0; a2 < m; a2++) {
      for (size_t b2 = 0; b2 < m; b2++) {
        Mlam(UniversalScalarConversion<int, size_t>(a2 * m + b2),
             UniversalScalarConversion<int, size_t>(l)) =
            ResModSigned(Lam[l][a2][b2], pu);
      }
    }
  }
  ModMatrix const MlamT = Mlam.transpose();
  auto restrict_coef = [&](ModMatrix const &coef) -> ModMatrix {
    if (d_lam == 0) {
      return coef;
    }
    return ModMatrixProduct(coef, Mlam, pu);
  };
  auto lift_aff = [&](ModRowsI64 const &g,
                      int64_t pjl) -> std::optional<AffineSpaceModP> {
    if (d_lam == 0) {
      return LiftAffine(g, A, p, pjl);
    }
    LiftSystem sys = MakeLiftSystem(g, A, p, pjl);
    std::optional<AffineSpaceModP> sl =
        AffineSolutionsModP(restrict_coef(sys.coef), sys.rhs, pu);
    if (!sl) {
      return {};
    }
    // back to the matrices: the coordinates dv give Mlam dv
    AffineSpaceModP res;
    ModMatrix part_row(1, d_lam_i);
    for (int l = 0; l < d_lam_i; l++) {
      part_row(0, l) = sl->part[UniversalScalarConversion<size_t, int>(l)];
    }
    res.part = FlattenModMatrix(ModMatrixProduct(part_row, MlamT, pu));
    res.ker = ModMatrixProduct(sl->ker, MlamT, pu);
    return res;
  };
  // the element of Lam congruent modulo p^k to g, which is in Lam mod p^k:
  // the coordinates from d_lam rows of Mlam independent modulo p, solved
  // modulo p^k, then the combination of the Lam_lambda modulo p^W
  std::vector<size_t> lam_rows;
  if (d_lam > 0) {
    ModMatrix test(0, d_lam_i);
    for (size_t v = 0; v < m * m && lam_rows.size() < d_lam; v++) {
      ModMatrix test2(test.rows() + 1, d_lam_i);
      test2.topRows(test.rows()) = test;
      test2.row(test.rows()) = Mlam.row(UniversalScalarConversion<int, size_t>(v));
      if (RankModPrime(test2, pu) == lam_rows.size() + 1) {
        lam_rows.push_back(v);
        test = test2;
      }
    }
    if (lam_rows.size() != d_lam) {
      return {};
    }
  }
  int64_t pWfull = pow_p(W);
  // the inverse modulo p^k of the matrix S of the chosen rows of Lam,
  // computed once for each k (project is called at every node)
  std::unordered_map<int, ModRowsI64> sinv_cache;
  auto lam_sinv = [&](int k) -> ModRowsI64 const & {
    auto iter = sinv_cache.find(k);
    if (iter != sinv_cache.end()) {
      return iter->second;
    }
    int64_t M = pow_p(k);
    // S: the d x d matrix of the chosen rows, its inverse modulo p^k
    ModRowsI64 S(d_lam, std::vector<int64_t>(d_lam));
    for (size_t r2 = 0; r2 < d_lam; r2++) {
      size_t v = lam_rows[r2];
      for (size_t l = 0; l < d_lam; l++) {
        S[r2][l] = ResModI64(Lam[l][v / m][v % m], M);
      }
    }
    // S is invertible modulo p, its rows being independent (lam_rows)
    std::optional<ModRowsI64> Sinv = InverseModPrimePowerI64(S, p, k);
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
    if (!Sinv) {
      std::cerr << "MULT_FACTOR: the rows of Lam chosen are dependent\n";
      throw TerminalException{1};
    }
#endif
    return sinv_cache.emplace(k, std::move(*Sinv)).first->second;
  };
  auto project = [&](ModRowsI64 const &g, int k) -> ModRowsI64 {
    if (d_lam == 0) {
      return g;
    }
    int64_t M = pow_p(k);
    ModRowsI64 const &Sinv = lam_sinv(k);
    std::vector<int64_t> coefs(d_lam, 0);
    for (size_t l = 0; l < d_lam; l++) {
      for (size_t r2 = 0; r2 < d_lam; r2++) {
        size_t v = lam_rows[r2];
        coefs[l] = (coefs[l] + ResMulI64(Sinv[l][r2], ResModI64(g[v / m][v % m], M), M)) % M;
      }
    }
    ModRowsI64 h(m, std::vector<int64_t>(m, 0));
    for (size_t l = 0; l < d_lam; l++) {
      for (size_t a2 = 0; a2 < m; a2++) {
        for (size_t b2 = 0; b2 < m; b2++) {
          h[a2][b2] = (h[a2][b2] + ResMulI64(coefs[l], ResModI64(Lam[l][a2][b2], pWfull), pWfull)) % pWfull;
        }
      }
    }
    return h;
  };
  // a solution modulo p^target extending the solution g modulo p^j, the
  // first found by a depth-first search over the affine spaces
  std::function<std::optional<ModRowsI64>(ModRowsI64 const &, int, int64_t, int)>
      extend = [&](ModRowsI64 const &g, int j, int64_t pjl,
                   int target) -> std::optional<ModRowsI64> {
    if (j >= target) {
      return g;
    }
    if (over || ++n_node > bounds.max_node) {
      over = true;
      return {};
    }
    // with a commutant, g in Lam modulo p^{j+1} (it is modulo p^j), so that
    // the lifts g + p^j Delta, Delta in Lam, are in Lam modulo p^{j+1}
    ModRowsI64 gl = (d_lam > 0) ? ModRowsReduceI64(project(g, j), CheckedMul<int64_t>(pjl, p)) : g;
    std::optional<AffineSpaceModP> sp = lift_aff(gl, pjl);
    if (!sp) {
      return {};
    }
    size_t dim = AffineSpaceDimModP(*sp);
    // The next level is solvable for g' = g + p^j Delta exactly when the
    // residual r = L rhs vanishes, L the left kernel of its (restricted)
    // matrix, which depends on g modulo p only. r is of degree <= 2 in
    // Delta, and affine for j >= 2: rhs = E(g')/p^{j+1} with g' = g + p^j
    // Delta has the quadratic part p^{j-1} Delta^T A Delta, and r does not
    // depend on the representative of g' modulo p^{j+2}. For j = 1 it is
    // checked on the pairs of basis vectors (and the doubles for p odd).
    // When r is affine the good Delta are an affine subspace, found by
    // solving, and the search runs on it only; otherwise every Delta is
    // tried.
    std::optional<AffineSpaceModP> good;
    if (j + 1 < target && dim > 0) {
      int64_t pj1 = CheckedMul<int64_t>(pjl, p);
      // the lift g + p^j Delta, in Lam modulo p^{j+2} with a commutant
      auto next_point = [&](ModVector const &cf0) -> ModRowsI64 {
        ModRowsI64 g2 = LiftAffineElement(gl, *sp, cf0, p, pjl);
        return (d_lam > 0) ? ModRowsReduceI64(project(g2, j + 1), CheckedMul<int64_t>(pj1, p)) : g2;
      };
      LiftSystem sys0 = MakeLiftSystem(next_point(ModVector(dim, 0)), A, p, pj1);
      // L: a basis of the left kernel of the (restricted) matrix
      ModMatrix L = LeftNullspaceModP(restrict_coef(sys0.coef), pu);
      size_t const n_res = UniversalScalarConversion<size_t, Eigen::Index>(L.rows());
      auto residual = [&](ModVector const &cf0) -> ModVector {
        ModVector rv = LiftRhs(next_point(cf0), A, p, pj1);
        ModVector r(n_res, 0);
        for (int k2 = 0; k2 < L.rows(); k2++) {
          T_residue acc = 0;
          for (size_t a = 0; a < rv.size(); a++) {
            acc = EAdd(acc, EMul(L(k2, UniversalScalarConversion<int, size_t>(a)), rv[a], F_pu), F_pu);
          }
          r[UniversalScalarConversion<size_t, int>(k2)] = acc;
        }
        return r;
      };
      ModVector r0 = residual(ModVector(dim, 0));
      std::vector<ModVector> ri(dim);
      for (size_t i = 0; i < dim; i++) {
        ModVector ci(dim, 0);
        ci[i] = 1;
        ri[i] = residual(ci);
      }
      bool affine_r = true;
      // the residual is affine at j >= 2, so that only j < 2 is tested
      bool check_pairs = (j < 2);
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE
      if (j >= 2) {
        std::cerr << "MULT_FACTOR: SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_"
                     "EXTENSIVE, testing that the residual is affine at j="
                  << j << "\n";
        check_pairs = true;
      }
#endif
      for (size_t i = 0; i < dim && affine_r && check_pairs; i++) {
        for (size_t k2 = i; k2 < dim && affine_r; k2++) {
          if (k2 == i && p == 2) {
            continue;
          }
          ModVector ci(dim, 0);
          ci[i] = EAdd(ci[i], T_residue(1), F_pu);
          ci[k2] = EAdd(ci[k2], T_residue(1), F_pu);
          ModVector rik = residual(ci);
          for (size_t a = 0; a < n_res; a++) {
            // rik - ri - rk + r0
            T_residue d = ESub(ESub(rik[a], ri[i][a], F_pu), ri[k2][a], F_pu);
            if (EAdd(d, r0[a], F_pu) != 0) {
              affine_r = false;
            }
          }
        }
      }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE
      if (j >= 2) {
        if (!affine_r) {
          std::cerr << "MULT_FACTOR: the residual is not affine at j=" << j
                    << "\n";
          throw TerminalException{1};
        }
        std::cerr << "MULT_FACTOR: SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_"
                     "EXTENSIVE, done\n";
      }
#endif
      if (affine_r) {
        // sum_i c_i (r_i - r_0) = -r_0
        int const n_res_i = UniversalScalarConversion<int, size_t>(n_res);
        ModMatrix coef_r(n_res_i, UniversalScalarConversion<int, size_t>(dim));
        ModVector rhs_r(n_res);
        for (size_t a = 0; a < n_res; a++) {
          int const a_i = UniversalScalarConversion<int, size_t>(a);
          for (size_t i = 0; i < dim; i++) {
            coef_r(a_i, UniversalScalarConversion<int, size_t>(i)) =
                ESub(ri[i][a], r0[a], F_pu);
          }
          rhs_r[a] = ENeg(r0[a], F_pu);
        }
        good = AffineSolutionsModP(coef_r, rhs_r, pu);
        if (!good) {
          return {};
        }
      }
    }
    // the coefficients in the space of Delta from those in the good space
    auto to_coef = [&](ModVector const &u) -> ModVector {
      if (!good) {
        return u;
      }
      return AffineSpacePointModP(*good, u, pu);
    };
    size_t dim_s = good ? AffineSpaceDimModP(*good) : dim;
    ModVector coef(dim_s, 0);
    while (!over) {
      std::optional<ModRowsI64> r = extend(
          LiftAffineElement(gl, *sp, to_coef(coef), p, pjl), j + 1, CheckedMul<int64_t>(pjl, p),
          target);
      if (r) {
        return r;
      }
      if (!NextCoefficientsModP(coef, pu)) {
        return {};
      }
    }
    return {};
  };
  // the element of G (modulo p^c) congruent to the solution g modulo p^j,
  // when there is one: a solution modulo p^k, k = max(j + e + t, e + 2t +
  // 1), extending g, then Newton
  auto lift_path = [&](ModRowsI64 const &g, int j,
                       int64_t pjl) -> std::optional<ModRowsI64> {
    int target = LocalImageLiftLevel(p, j, e);
    std::optional<ModRowsI64> sol = extend(g, j, pjl, target);
    if (!sol) {
      return {};
    }
    std::optional<ModRowsI64> h = newton(project(*sol, target));
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
    if (!h) {
      std::cerr << "MULT_FACTOR: Newton did not converge\n";
      throw TerminalException{1};
    }
#endif
    return h;
  };
  // an element of G_1 with the given first columns, lifted: the further
  // columns searched one at a time
  std::vector<std::vector<int64_t>> cols(m);
  // The levels (a Jordan basis, JordanBasisModPW): column j lies in
  // X^(l_j) = {x : A x = 0 mod p^{l_j}}, and so does the image y of e_j:
  // zero coordinates on the columns of lower level. The image differs from
  // its representative (coordinates in [0, p) on the columns of level >=
  // l_j) by p z, z in X^(l_j - 1) (not X^(l_j): the coordinates on the
  // lower columns are divisible by p, not zero), so the representatives
  // fix B(y, y) modulo p^{l_j + 1} (modulo 4 at level 0 when p = 2) and
  // B(y_k, y) modulo p^{l + 1} only when l_k = l_j = l; between different
  // levels nothing beyond the conditions modulo p.
  // k <= W + 1 (the levels are at most W), so p^k < 2^61 p < 2^122
  auto ppow = [&](int k) -> __int128 { return MyPow<__int128>(p, k); };
  auto pair_mod = [&](std::vector<int64_t> const &u,
                      std::vector<int64_t> const &w, __int128 M) -> __int128 {
    __int128 sacc = 0;
    for (size_t a = 0; a < m; a++) {
      if (u[a] != 0) {
        for (size_t b = 0; b < m; b++) {
          if (w[b] == 0) {
            continue;
          }
          sacc = (sacc + static_cast<__int128>(u[a]) * (A[a][b] % M) % M * w[b]) % M;
        }
      }
    }
    return ((sacc % M) + M) % M;
  };
  auto modM = [&](int64_t x, __int128 M) -> __int128 {
    __int128 r = static_cast<__int128>(x) % M;
    return (r < 0) ? r + M : r;
  };
  auto radical_ok = [&](std::vector<int64_t> const &x, size_t i) -> bool {
    int li = levels[i];
    if (li == 0) {
      return true;
    }
    for (size_t a = 0; a < m; a++) {
      if (levels[a] < li && x[a] != 0) {
        return false;
      }
    }
    __int128 Md = ppow(li + 1);
    if (pair_mod(x, x, Md) != modM(A[i][i], Md)) {
      return false;
    }
    for (size_t k = 0; k < i; k++) {
      if (levels[k] != li) {
        continue;
      }
      if (pair_mod(x, cols[k], Md) != modM(A[k][i], Md)) {
        return false;
      }
    }
    return true;
  };
  // p = 2: B(y, y) modulo 4 depends only on y modulo 2 (B(y + 2z, y + 2z)
  // = B(y, y) + 4 (B(y, z) + B(z, z))), so the image y of e_j has B(y, y)
  // = A_jj modulo 4, which the bilinear conditions modulo 2 miss on an
  // even lattice
  auto diag4_ok = [&](std::vector<int64_t> const &y, size_t j) -> bool {
    if (p != 2) {
      return true;
    }
    __int128 sacc = 0;
    for (size_t a = 0; a < m; a++) {
      if (y[a] != 0) {
        for (size_t b = 0; b < m; b++) {
          if (y[b] != 0) {
            sacc += A[a][b];
          }
        }
      }
    }
    __int128 d = (sacc - A[j][j]) % 4;
    return d == 0;
  };
  // With an action Om of O_K (a center K): the image of e_j is forced when
  // e_j is in the span modulo p of the w e_k, k < j, w in Om; otherwise the
  // conditions B(w y_k, y) = B(w e_k, e_j) for all k < j and w, and B(w y,
  // y) = B(w e_j, e_j) for all w.
  size_t n_om = Om.size();
  std::vector<std::vector<std::vector<int64_t>>> Omc(n_om);
  for (size_t w = 0; w < n_om; w++) {
    Omc[w].assign(m, std::vector<int64_t>(m));
    for (size_t a2 = 0; a2 < m; a2++) {
      for (size_t b2 = 0; b2 < m; b2++) {
        Omc[w][a2][b2] = ResModI64(Om[w][a2][b2], p);
      }
    }
  }
  // further integral bilinear forms N preserved by the group (the
  // B(w x, y) for w in the trace dual of the order acting): the conditions
  // y_k^T N y = N_kj modulo p, sharper than those of Om where the order is
  // ramified
  std::vector<ModRowsI64> Bilp;
  for (auto const &N : Bil) {
    ModRowsI64 Np(m, std::vector<int64_t>(m));
    for (size_t a2 = 0; a2 < m; a2++) {
      for (size_t b2 = 0; b2 < m; b2++) {
        Np[a2][b2] = ResModI64(N[a2][b2], p);
      }
    }
    Bilp.push_back(Np);
  }
  auto om_apply = [&](size_t w, std::vector<int64_t> const &x) -> std::vector<int64_t> {
    std::vector<int64_t> y(m, 0);
    for (size_t a2 = 0; a2 < m; a2++) {
      for (size_t b2 = 0; b2 < m; b2++) {
        y[a2] = ResModI64(y[a2] + ResMulI64(Omc[w][a2][b2], x[b2], p), p);
      }
    }
    return y;
  };
  // w e_k, the action w = n_om being the identity
  struct ActedBasisVector {
    size_t k;
    size_t w;
  };
  // a term coef * (w e_k) of a combination
  struct ForcedTerm {
    size_t k;
    size_t w;
    int64_t coef;
  };
  // forced[j]: the coefficients (k, w, coefficient) of e_j
  std::vector<bool> forced(m, false);
  std::vector<std::vector<ForcedTerm>> forced_combo(m);
  if (n_om > 0) {
    std::vector<ActedBasisVector> labels;
    ModRowsI64 span;
    for (size_t j = 0; j < m; j++) {
      std::vector<int64_t> ej(m, 0);
      ej[j] = 1;
      if (!span.empty()) {
        // solve sum c_r span_r = e_j: the particular solution, zero on
        // the free unknowns
        ModMatrix const spanT =
            ModMatrixOfSignedRowsI64(span, m, pu).transpose();
        std::optional<AffineSpaceModP> sol =
            AffineSolutionsModP(spanT, ModVectorOfSignedI64(ej, pu), pu);
        if (sol) {
          forced[j] = true;
          for (size_t r2 = 0; r2 < span.size(); r2++) {
            if (sol->part[r2] != 0) {
              ActedBasisVector const &lb = labels[r2];
              forced_combo[j].push_back(
                  {lb.k, lb.w, ResToSigned(sol->part[r2])});
            }
          }
        }
      }
      // e_j itself (label n_om), and the w e_j
      span.push_back(ej);
      labels.push_back({j, n_om});
      for (size_t w = 0; w < n_om; w++) {
        span.push_back(om_apply(w, ej));
        labels.push_back({j, w});
      }
    }
  }
  // B(w e_k, e_j) modulo p
  auto om_entry = [&](size_t w, size_t k, size_t j) -> int64_t {
    int64_t sacc = 0;
    for (size_t a2 = 0; a2 < m; a2++) {
      sacc = ResModI64(sacc + ResMulI64(Omc[w][a2][k], Ap[a2][j], p), p);
    }
    return sacc;
  };
  // the conditions on the image y of e_j beyond B(y, y) and B(y_k, y)
  auto om_ok = [&](std::vector<int64_t> const &y, size_t j) -> bool {
    for (size_t w = 0; w < n_om; w++) {
      if (bil(om_apply(w, y), y) != om_entry(w, j, j)) {
        return false;
      }
    }

    for (auto const &N : Bilp) {
      int64_t sacc = 0;
      for (size_t a = 0; a < m; a++) {
        if (y[a] != 0) {
          for (size_t b = 0; b < m; b++) {
            sacc = ResModI64(sacc + ResMulI64(ResMulI64(y[a], N[a][b], p), y[b], p), p);
          }
        }
      }
      if (sacc != N[j][j]) {
        return false;
      }
    }
    return true;
  };
  // the rows vec(Lam_l) modulo p, independent (lam_rows): g modulo p is in
  // Lam modulo p when adding vec(g) keeps the rank. Commuting with Om
  // modulo p is weaker when Om modulo p spans less than the order it
  // generates over Z_p does.
  auto in_lam = [&](ModRowsI64 const &g) -> bool {
    if (d_lam == 0) {
      return true;
    }
    ModMatrix test(d_lam_i + 1, mm_i);
    test.topRows(d_lam_i) = MlamT;
    for (size_t a2 = 0; a2 < m; a2++) {
      for (size_t b2 = 0; b2 < m; b2++) {
        test(d_lam_i, UniversalScalarConversion<int, size_t>(a2 * m + b2)) =
            ResModSigned(g[a2][b2], pu);
      }
    }
    return RankModPrime(test, pu) == d_lam;
  };
  // the full check of a candidate modulo p: isometry, invertible,
  // commuting with Om and in Lam
  auto full_ok = [&](ModRowsI64 const &g) -> bool {
    if (!in_lam(g)) {
      return false;
    }
    for (size_t a2 = 0; a2 < m; a2++) {
      for (size_t b2 = 0; b2 < m; b2++) {
        std::vector<int64_t> ca(m), cb(m);
        for (size_t u = 0; u < m; u++) {
          ca[u] = g[u][a2];
          cb[u] = g[u][b2];
        }
        if (bil(ca, cb) != Ap[a2][b2]) {
          return false;
        }
      }
    }
    for (size_t w = 0; w < n_om; w++) {
      for (size_t a2 = 0; a2 < m; a2++) {
        for (size_t b2 = 0; b2 < m; b2++) {
          int64_t x1 = 0, x2 = 0;
          for (size_t u = 0; u < m; u++) {
            x1 = ResModI64(x1 + ResMulI64(g[a2][u], Omc[w][u][b2], p), p);
            x2 = ResModI64(x2 + ResMulI64(Omc[w][a2][u], g[u][b2], p), p);
          }
          if (x1 != x2) {
            return false;
          }
        }
      }
    }
    return RankModPrimeI64(g, p) == m;
  };
  // f(x) for the x of the affine space with Q(x) = Q(e_j) for the quadratic
  // forms Q of the conditions on the image of e_j: B(x, x), B(w x, x) for w
  // in Om and x^T N x for N in Bil (those of om_ok), until f is true, in the
  // order of NextCoefficientsModP. Going from one point to the next adds
  // the kernel vector k_i of each digit i that changes (a digit that wraps
  // from p - 1 to 0 adds k_i once more, p k_i being 0), and Q(x + k_i) =
  // Q(x) + x^T S k_i + Q(k_i), S = M + M^T for Q(x) = x^T M x, so that the
  // values are updated in O(m) per form and vector instead of being
  // computed again in O(m^2). The plain products stay below 2^63 for p <
  // 2^24 and m < 2^14 (sums of m products below p^2); otherwise the point
  // is computed again for every vector.
  bool const incremental = p < (int64_t(1) << 24) && m < (size_t(1) << 14);
  // the matrices M of the forms: A, then Om_w^T A, then the N of Bil
  std::vector<ModRowsI64> quad_forms{Ap};
  for (size_t w = 0; w < n_om; w++) {
    ModRowsI64 Mw(m, std::vector<int64_t>(m, 0));
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        int64_t sacc = 0;
        for (size_t u = 0; u < m; u++) {
          sacc = ResModI64(sacc + ResMulI64(Omc[w][u][a], Ap[u][b], p), p);
        }
        Mw[a][b] = sacc;
      }
    }
    quad_forms.push_back(Mw);
  }
  for (auto const &N : Bilp) {
    quad_forms.push_back(N);
  }
  size_t const n_form = quad_forms.size();
  // S = M + M^T modulo p
  std::vector<ModRowsI64> sym_forms(n_form, ModRowsI64(m, std::vector<int64_t>(m)));
  for (size_t f2 = 0; f2 < n_form; f2++) {
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        sym_forms[f2][a][b] = (quad_forms[f2][a][b] + quad_forms[f2][b][a]) % p;
      }
    }
  }
  auto for_each_vector =
      [&](AffineSpaceModP const &sp, size_t j,
          std::function<bool(std::vector<int64_t> const &)> const &f) -> void {
    size_t const dim = AffineSpaceDimModP(sp);
    ModVector coef(dim, 0);
    if (!incremental) {
      while (!over) {
        std::vector<int64_t> x =
            SignedOfModVector(AffineSpacePointModP(sp, coef, pu));
        if (bil(x, x) == Ap[j][j] && f(x)) {
          return;
        }
        if (!NextCoefficientsModP(coef, pu)) {
          return;
        }
      }
      return;
    }
    auto value = [&](ModRowsI64 const &M, std::vector<int64_t> const &v) -> int64_t {
      int64_t res = 0;
      for (size_t a = 0; a < m; a++) {
        if (v[a] != 0) {
          int64_t sacc = 0;
          for (size_t b = 0; b < m; b++) {
            sacc += M[a][b] * v[b];
          }
          res = (res + (sacc % p) * v[a]) % p;
        }
      }
      return res;
    };
    auto times = [&](ModRowsI64 const &M, std::vector<int64_t> const &v) -> std::vector<int64_t> {
      std::vector<int64_t> w(m, 0);
      for (size_t a = 0; a < m; a++) {
        int64_t sacc = 0;
        for (size_t b = 0; b < m; b++) {
          sacc += M[a][b] * v[b];
        }
        w[a] = sacc % p;
      }
      return w;
    };
    std::vector<std::vector<int64_t>> ker(dim);
    // Sk[i][f2] = S_f2 k_i, qk[i][f2] = Q_f2(k_i)
    std::vector<std::vector<std::vector<int64_t>>> Sk(dim);
    std::vector<std::vector<int64_t>> qk(dim, std::vector<int64_t>(n_form));
    for (size_t i = 0; i < dim; i++) {
      ker[i].resize(m);
      for (size_t a = 0; a < m; a++) {
        ker[i][a] = ResToSigned(sp.ker(UniversalScalarConversion<int, size_t>(i),
                                       UniversalScalarConversion<int, size_t>(a)) % pu);
      }
      for (size_t f2 = 0; f2 < n_form; f2++) {
        Sk[i].push_back(times(sym_forms[f2], ker[i]));
        qk[i][f2] = value(quad_forms[f2], ker[i]);
      }
    }
    std::vector<int64_t> target(n_form), qx(n_form);
    std::vector<int64_t> x = SignedOfModVector(sp.part);
    for (size_t f2 = 0; f2 < n_form; f2++) {
      target[f2] = quad_forms[f2][j][j];
      qx[f2] = value(quad_forms[f2], x);
    }
    auto add_kernel = [&](size_t i) -> void {
      for (size_t f2 = 0; f2 < n_form; f2++) {
        int64_t sacc = 0;
        for (size_t a = 0; a < m; a++) {
          sacc += x[a] * Sk[i][f2][a];
        }
        qx[f2] = (qx[f2] + sacc % p + qk[i][f2]) % p;
      }
      for (size_t a = 0; a < m; a++) {
        x[a] += ker[i][a];
        if (x[a] >= p) {
          x[a] -= p;
        }
      }
    };
    while (!over) {
      if (qx == target) {
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
        if (bil(x, x) != Ap[j][j] || !om_ok(x, j)) {
          std::cerr << "MULT_FACTOR: the forms updated along the enumeration "
                       "are not those of the point\n";
          throw TerminalException{1};
        }
#endif
        if (f(x)) {
          return;
        }
      }
      // the odometer of NextCoefficientsModP
      size_t i = 0;
      while (i < dim) {
        add_kernel(i);
        if (coef[i] + 1 < pu) {
          coef[i]++;
          break;
        }
        coef[i] = 0;
        i++;
      }
      if (i == dim) {
        return;
      }
    }
  };
  // the affine conditions on the image of e_j given the columns k < j
  auto conditions = [&](size_t j, std::vector<std::vector<int64_t>> &fixed,
                        std::vector<int64_t> &rhs) -> void {
    fixed.clear();
    rhs.clear();
    // the linear form x -> u^T N x modulo p
    auto form = [&](std::vector<int64_t> const &u,
                    ModRowsI64 const &N) -> std::vector<int64_t> {
      std::vector<int64_t> row(m, 0);
      for (size_t a = 0; a < m; a++) {
        if (u[a] != 0) {
          for (size_t b = 0; b < m; b++) {
            row[b] = ResModI64(row[b] + ResMulI64(u[a], N[a][b], p), p);
          }
        }
      }
      return row;
    };
    int lj = levels[j];
    // the columns of lower level: zero coordinates
    for (size_t a = 0; a < m; a++) {
      if (levels[a] < lj) {
        std::vector<int64_t> row(m, 0);
        row[a] = 1;
        fixed.push_back(row);
        rhs.push_back(0);
      }
    }
    // the linear form y -> B(u, y) / p^M modulo p on the coordinates of
    // level >= l_j, and b / p^M, u in X^(M) or M <= l_j
    auto level_form = [&](std::vector<int64_t> const &u, int M,
                          int64_t bval) -> void {
      __int128 Mk = ppow(M + 1);
      __int128 pM = ppow(M);
      std::vector<int64_t> row(m, 0);
      for (size_t b = 0; b < m; b++) {
        if (levels[b] < lj) {
          continue;
        }
        __int128 sacc = 0;
        for (size_t a = 0; a < m; a++) {
          if (u[a] != 0) {
            sacc = (sacc + static_cast<__int128>(u[a]) * modM(A[a][b], Mk)) % Mk;
          }
        }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
        if (sacc % pM != 0) {
          std::cerr << "MULT_FACTOR: a pairing is not divisible by its level, p="
                    << p << " j=" << j << " b=" << b << " M=" << M << " levels";
          for (int l : levels) {
            std::cerr << " " << l;
          }
          std::cerr << " u =";
          for (auto v : u) {
            std::cerr << " " << v;
          }
          std::cerr << " A row b mod p^(M+1):";
          for (size_t a = 0; a < m; a++) {
            std::cerr << " " << CheckedInt64OfInt128(modM(A[a][b], Mk));
          }
          std::cerr << "\n";
          throw TerminalException{1};
        }
#endif
        row[b] = ResModInt128I64(sacc / pM, p);
      }
      __int128 bm = modM(bval, Mk);
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
      if (bm % pM != 0) {
        std::cerr << "MULT_FACTOR: an entry of A is not divisible by its level\n";
        throw TerminalException{1};
      }
#endif
      fixed.push_back(row);
      rhs.push_back(ResModInt128I64(bm / pM, p));
    };
    for (size_t k = 0; k < j; k++) {
      if (lj > 0 && levels[k] == lj) {
        // B(y_k, y) / p^l modulo p, both of level l
        level_form(cols[k], lj, A[k][j]);
      } else {
        fixed.push_back(form(cols[k], Ap));
        rhs.push_back(Ap[k][j]);
      }
      for (size_t w = 0; w < n_om; w++) {
        fixed.push_back(form(om_apply(w, cols[k]), Ap));
        rhs.push_back(om_entry(w, k, j));
      }
      for (auto const &N : Bilp) {
        fixed.push_back(form(cols[k], N));
        rhs.push_back(N[k][j]);
        // and x^T N y_k = N_jk, N need not be symmetric
        std::vector<int64_t> row(m, 0);
        for (size_t a = 0; a < m; a++) {
          for (size_t b = 0; b < m; b++) {
            row[a] = ResModI64(row[a] + ResMulI64(N[a][b], cols[k][b], p), p);
          }
        }
        fixed.push_back(row);
        rhs.push_back(N[j][k]);
      }
    }
  };
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
  // the rejections of the search, for the trace
  size_t n_full_fail = 0, n_lift_fail = 0, n_dual_fail = 0;
  size_t n_forced_rad = 0, n_forced_diag = 0, n_forced_dep = 0;
#endif
  // g^T A g = A is g Be g^T = Be, Be = p^e A^{-1}: modulo p for g modulo
  // p, and on the diagonal modulo 4 when p = 2 (as for diag4_ok). When A
  // is singular modulo p (e >= 1) this is not implied by the conditions on
  // the columns, and it rejects at once most of the solutions modulo p
  // that do not lift.
  int64_t mod_dual = (p == 2) ? 4 : p;
  auto dual_ok = [&](ModRowsI64 const &g) -> bool {
    if (e == 0) {
      return true;
    }
    for (size_t a = 0; a < m; a++) {
      for (size_t b = a; b < m; b++) {
        // modulo mod_dual, a multiple of the modulus md of the test
        int64_t sacc = 0;
        for (size_t u = 0; u < m; u++) {
          if (g[a][u] != 0) {
            for (size_t v = 0; v < m; v++) {
              if (g[b][v] != 0) {
                int64_t term = ResMulI64(ResMulI64(g[a][u], Be[u][v], mod_dual),
                                         g[b][v], mod_dual);
                sacc = ResAddI64(sacc, term, mod_dual);
              }
            }
          }
        }
        int64_t md = (a == b) ? mod_dual : p;
        if (ResModI64(sacc, md) != ResModI64(Be[a][b], md)) {
          return false;
        }
      }
    }
    return true;
  };
  // the columns 0, ..., j independent modulo p: g is invertible, and a
  // forced column (an image of the w y_k) can make them dependent, which
  // is better seen at once than after the further columns
  auto independent = [&](size_t j) -> bool {
    ModRowsI64 Mc(cols.begin(), cols.begin() + j + 1);
    return RankModPrimeI64(Mc, p) == j + 1;
  };
  std::function<std::optional<ModRowsI64>(size_t)> complete =
      [&](size_t j) -> std::optional<ModRowsI64> {
    if (j == m) {
      ModRowsI64 g(m, std::vector<int64_t>(m));
      for (size_t a = 0; a < m; a++) {
        for (size_t b = 0; b < m; b++) {
          g[a][b] = cols[b][a];
        }
      }
      if (!full_ok(g)) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
        n_full_fail++;
#endif
        return {};
      }
      if (!dual_ok(g)) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
        n_dual_fail++;
#endif
        return {};
      }
      std::optional<ModRowsI64> lg = lift_path(g, 1, p);
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      if (!lg) {
        n_lift_fail++;
      }
#endif
      return lg;
    }
    if (forced[j]) {
      std::vector<int64_t> y(m, 0);
      for (auto const &[k, w, cf] : forced_combo[j]) {
        std::vector<int64_t> v = (w == n_om) ? cols[k] : om_apply(w, cols[k]);
        for (size_t a2 = 0; a2 < m; a2++) {
          y[a2] = ResModI64(y[a2] + ResMulI64(cf, v[a2], p), p);
        }
      }
      if (!radical_ok(y, j)) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
        if (n_forced_rad < 3) {
          std::cerr << "MULT_FACTOR: forced column " << j << " level "
                    << levels[j] << " y =";
          for (auto v : y) {
            std::cerr << " " << v;
          }
          std::cerr << " | cols:";
          for (size_t k = 0; k < j; k++) {
            std::cerr << " [";
            for (auto v : cols[k]) {
              std::cerr << v;
            }
            std::cerr << "]";
          }
          std::cerr << "\n";
        }
        n_forced_rad++;
#endif
        return {};
      }
      if (!diag4_ok(y, j)) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
        n_forced_diag++;
#endif
        return {};
      }
      cols[j] = y;
      if (!independent(j)) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
        n_forced_dep++;
#endif
        return {};
      }
      return complete(j + 1);
    }
    std::vector<std::vector<int64_t>> fixed;
    std::vector<int64_t> rhs;
    conditions(j, fixed, rhs);
    std::optional<AffineSpaceModP> sp = AffineSolutionsModP(
        ModMatrixOfSignedRowsI64(fixed, m, pu), ModVectorOfSignedI64(rhs, pu), pu);
    if (!sp) {
      return {};
    }
    std::optional<ModRowsI64> res;
    for_each_vector(*sp, j, [&](std::vector<int64_t> const &x) -> bool {
      if (++n_node > bounds.max_node) {
        over = true;
        return true;
      }
      if (!radical_ok(x, j) || !diag4_ok(x, j) || !om_ok(x, j)) {
        return false;
      }
      cols[j] = x;
      if (!independent(j)) {
        return false;
      }
      res = complete(j + 1);
      return res.has_value();
    });
    return res;
  };
  auto encode = [&](std::vector<int64_t> const &x) -> size_t {
    size_t idx = 0;
    for (size_t a = m; a-- > 0;) {
      idx = idx * p_sz + UniversalScalarConversion<size_t, int64_t>(x[a]);
    }
    return idx;
  };
  auto apply = [&](ModRowsI64 const &g,
                   std::vector<int64_t> const &x) -> std::vector<int64_t> {
    std::vector<int64_t> y(m, 0);
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        y[a] = ResModI64(y[a] + ResMulI64(ResModI64(g[a][b], p), x[b], p), p);
      }
    }
    return y;
  };
  std::vector<ModRowsI64> gens1;
  std::vector<ModRowsI64> gens;
  LocalImageOrder ord;
  for (size_t i = m; i-- > 0;) {
    std::vector<int64_t> ei(m, 0);
    ei[i] = 1;
    // the orbit of e_i under gens1
    std::vector<char> in_orbit_tab(small_space ? n_pts : 0, 0);
    std::unordered_set<size_t> in_orbit_set;
    auto orbit_has = [&](size_t idx) -> bool {
      return small_space ? (in_orbit_tab[idx] != 0) : (in_orbit_set.count(idx) > 0);
    };
    auto orbit_add = [&](size_t idx) -> void {
      if (small_space) {
        in_orbit_tab[idx] = 1;
      } else {
        in_orbit_set.insert(idx);
      }
    };
    // the orbit, closed incrementally: from e_i under all of gens1 at
    // first, then for a new generator g its images of the orbit points and
    // the closure of the new points under all of gens1
    std::vector<std::vector<int64_t>> orbit_pts;
    auto bfs = [&](std::vector<std::vector<int64_t>> queue) -> void {
      while (!queue.empty()) {
        std::vector<int64_t> x = queue.back();
        queue.pop_back();
        for (auto const &g : gens1) {
          std::vector<int64_t> y = apply(g, x);
          size_t iy = encode(y);
          if (!orbit_has(iy)) {
            orbit_add(iy);
            orbit_pts.push_back(y);
            queue.push_back(y);
          }
        }
      }
    };
    auto close_init = [&]() -> size_t {
      orbit_add(encode(ei));
      orbit_pts.push_back(ei);
      bfs({ei});
      return orbit_pts.size();
    };
    auto close_new = [&](ModRowsI64 const &g) -> size_t {
      std::vector<std::vector<int64_t>> queue;
      size_t n0 = orbit_pts.size();
      for (size_t i0 = 0; i0 < n0; i0++) {
        std::vector<int64_t> y = apply(g, orbit_pts[i0]);
        size_t iy = encode(y);
        if (!orbit_has(iy)) {
          orbit_add(iy);
          orbit_pts.push_back(y);
          queue.push_back(y);
        }
      }
      bfs(queue);
      return orbit_pts.size();
    };
    size_t orbit_len = close_init();
    if (forced[i]) {
      // fixing e_0, ..., e_{i-1}, the K-linear maps fix e_i
      continue;
    }
    std::vector<std::vector<int64_t>> idcols(i);
    for (size_t k = 0; k < i; k++) {
      std::vector<int64_t> ek(m, 0);
      ek[k] = 1;
      idcols[k] = ek;
      cols[k] = ek;
    }
    std::vector<std::vector<int64_t>> fixed;
    std::vector<int64_t> rhs;
    conditions(i, fixed, rhs);
    std::optional<AffineSpaceModP> sp = AffineSolutionsModP(
        ModMatrixOfSignedRowsI64(fixed, m, pu), ModVectorOfSignedI64(rhs, pu), pu);
    if (!sp) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      std::cerr << "MULT_FACTOR: generators stop: no admissible image of e_i, n_node=" << n_node << "\n";
#endif
      return {};
    }
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
    size_t n_cand = 0, n_fail = 0;
    size_t node0 = n_node;
#endif
    for_each_vector(*sp, i, [&](std::vector<int64_t> const &y) -> bool {
      if (!radical_ok(y, i) || !diag4_ok(y, i) || !om_ok(y, i)) {
        return false;
      }
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      n_cand++;
#endif
      if (orbit_has(encode(y))) {
        return false;
      }
      for (size_t k = 0; k < i; k++) {
        cols[k] = idcols[k];
      }
      cols[i] = y;
      if (!independent(i)) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
        n_fail++;
#endif
        return false;
      }
      std::optional<ModRowsI64> g = complete(i + 1);
      if (over) {
        return true;
      }
      if (g) {
        ModRowsI64 g1 = *g;
        for (auto &row : g1) {
          for (auto &x : row) {
            x = ResModI64(x, p);
          }
        }
        gens1.push_back(g1);
        gens.push_back(*g);
        orbit_len = close_new(g1);
      }
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      if (!g) {
        n_fail++;
      }
#endif
      return false;
    });
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
    std::cerr << "MULT_FACTOR: level " << i << " candidates " << n_cand
              << " failed " << n_fail << " orbit " << orbit_len << " nodes "
              << n_node - node0 << " full_fail " << n_full_fail
              << " dual_fail " << n_dual_fail << " lift_fail " << n_lift_fail
              << " forced rad/diag/dep " << n_forced_rad << "/" << n_forced_diag
              << "/" << n_forced_dep << "\n";
#endif
    if (over) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      std::cerr << "MULT_FACTOR: generators stop: budget at level 1, n_node=" << n_node << "\n";
#endif
      return {};
    }
    ord.orbits.push_back(orbit_len);
  }
  // the layers below layer_max (the others by the Cayley transforms of
  // the Lie lattice, in LocalOrthogonalImageGenerators)
  ModRowsI64 Id(m, std::vector<int64_t>(m, 0));
  for (size_t a = 0; a < m; a++) {
    Id[a][a] = 1;
  }
  int64_t pj = p;
  for (int j = 1; j < std::min(c, layer_max); j++) {
    std::optional<AffineSpaceModP> sp = lift_aff(Id, pj);
    if (!sp) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      std::cerr << "MULT_FACTOR: generators stop: no layer, n_node=" << n_node << "\n";
#endif
      return {};
    }
    // the basis vectors of the layer that lift, and those that do not
    std::vector<ModRowsI64> lifts;
    std::vector<size_t> lifted, failed;
    size_t const dim_sp = AffineSpaceDimModP(*sp);
    for (size_t i0 = 0; i0 < dim_sp; i0++) {
      ModVector coef(dim_sp, 0);
      coef[i0] = 1;
      ModRowsI64 g = LiftAffineElement(Id, *sp, coef, p, pj);
      std::optional<ModRowsI64> lf = lift_path(g, j + 1, CheckedMul<int64_t>(pj, p));
      if (over) {
        return {};
      }
      if (lf) {
        lifts.push_back(*lf);
        lifted.push_back(i0);
      } else {
        failed.push_back(i0);
      }
    }
    bool all = failed.empty();
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
    std::cerr << "MULT_FACTOR: layer " << j << " dim " << dim_sp
              << " lifted " << lifted.size() << " failed " << failed.size()
              << "\n";
#endif
    if (all) {
      gens.insert(gens.end(), lifts.begin(), lifts.end());
      ord.layer_exp += dim_sp;
    } else {
      // the liftable subspace V contains the basis vectors that lift. The
      // failed ones f are taken in turn with a list T of failed vectors
      // independent modulo V: when some f + sum_t a_t t lifts it is a new
      // element of V, otherwise f is independent of T modulo V and joins
      // it. Then W = V + span(T) with T independent modulo V, so V is
      // spanned by the elements found, at the cost of at most |failed|
      // p^{codim V} lifts.
      size_t dim = dim_sp;
      ModMatrix liftable_coefs;
      std::vector<ModRowsI64> liftable_elts = lifts;
      for (size_t i0 : lifted) {
        ModVector coef(dim, 0);
        coef[i0] = 1;
        AppendModRow(liftable_coefs, coef);
      }
      std::vector<ModVector> reps;
      for (size_t i0 : failed) {
        size_t n_el = 1;
        for (size_t i = 0; i < reps.size(); i++) {
          n_el *= p_sz;
          if (n_el > bounds.max_layer_tries) {
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
            std::cerr << "MULT_FACTOR: generators stop: layer too large, n_node=" << n_node << "\n";
#endif
            return {};
          }
        }
        bool in_v = false;
        for (size_t s2 = 0; s2 < n_el && !in_v; s2++) {
          ModVector coef(dim, 0);
          coef[i0] = 1;
          ModVector const a = DigitsModP(s2, reps.size(), pu);
          for (size_t i = 0; i < reps.size(); i++) {
            for (size_t v = 0; v < dim; v++) {
              coef[v] = EAdd(coef[v], EMul(a[i], reps[i][v], F_pu), F_pu);
            }
          }
          if (s2 == 0) {
            // f itself is known not to lift
            continue;
          }
          ModRowsI64 g = LiftAffineElement(Id, *sp, coef, p, pj);
          std::optional<ModRowsI64> lf = lift_path(g, j + 1, CheckedMul<int64_t>(pj, p));
          if (over) {
            return {};
          }
          if (lf) {
            AppendModRow(liftable_coefs, coef);
            liftable_elts.push_back(*lf);
            in_v = true;
          }
        }
        if (!in_v) {
          ModVector coef(dim, 0);
          coef[i0] = 1;
          reps.push_back(coef);
        }
      }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
      if (RankModPrime(liftable_coefs, pu) !=
          UniversalScalarConversion<size_t, Eigen::Index>(liftable_coefs.rows())) {
        std::cerr << "MULT_FACTOR: the layer elements found are dependent\n";
        throw TerminalException{1};
      }
#endif
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      std::cerr << "MULT_FACTOR: layer " << j << " codimension "
                << reps.size() << "\n";
#endif
      gens.insert(gens.end(), liftable_elts.begin(), liftable_elts.end());
      ord.layer_exp += UniversalScalarConversion<size_t, Eigen::Index>(liftable_coefs.rows());
    }
    pj = CheckedMul<int64_t>(pj, p);
  }
  order = ord;
  return gens;
}

/*
  LocalOrthogonalImageGeneratorsCore in a Jordan basis when e >= 1
  (JordanBasisModPW, P of determinant prime to p): the search runs on A' =
  P^T A P with the levels of the columns (the images of the columns of
  level l stay in X^(l), and their pairings are known modulo higher powers
  of p), and the generators g' come back as P g' P^{-1}. For e = 0 the
  standard basis, all of level 0. Om (the
  action of a Z-basis of O_K, a center K) and Lam (a Z-basis of the
  integral commutant of O_K) are empty when End_G = Q; Bil are further
  integral bilinear forms preserved by the group (N -> P^T N P here),
  imposed modulo p on the columns; all the matrices act on the columns of
  coordinates.
 */
#ifdef SANITY_CHECK_LOCAL_IMAGE_EXTENSIVE
template <typename Tint>
std::optional<std::vector<ModRowsI64>>
LocalStabilizerImage(ModRowsI64 const &A_in, std::vector<ModRowsI64> const &basis_in,
                     Tint const &p_T, int c, int e,
                     MultiplicityFactorBounds const &bounds);

/*
  The order of the image from the certified generators (orbits and layer)
  against the listing of LocalStabilizerImage, an independent enumeration,
  on the commutant Lam (columns; all the matrices when empty), for the
  forms of rank at most 4 whose image has at most 20000 elements, and as
  long as the listing takes at most 20000 nodes (beyond, the case is not
  checked: the listing would be long).
 */
inline void LocalImageCheck(ModRowsI64 const &A,
                            std::vector<ModRowsI64> const &Lam, int64_t p,
                            int c, int e, LocalImageOrder const &ord) {
  size_t m = A.size();
  size_t const max_listed = 20000;
  // the listing is for the small cases only: rank at most 4, order at most
  // max_listed (every factor is at least 1, so the product stops as soon as
  // it exceeds max_listed, before it can overflow)
  if (m > 4) {
    return;
  }
  unsigned __int128 n_gen = 1;
  for (size_t x : ord.orbits) {
    n_gen *= x;
    if (n_gen > max_listed) {
      return;
    }
  }
  for (size_t i = 0; i < ord.layer_exp; i++) {
    n_gen *= UniversalScalarConversion<uint64_t, int64_t>(p);
    if (n_gen > max_listed) {
      return;
    }
  }
  std::cerr << "MULT: SANITY_CHECK_LOCAL_IMAGE_EXTENSIVE, p=" << p
            << " c=" << c << " e=" << e << " m=" << m << "\n";
  std::vector<ModRowsI64> basis;
  if (Lam.empty()) {
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        ModRowsI64 E(m, std::vector<int64_t>(m, 0));
        E[a][b] = 1;
        basis.push_back(E);
      }
    }
  } else {
    for (auto const &X : Lam) {
      basis.push_back(ModRowsTransposeI64(X));
    }
  }
  // the listing within small bounds too, given up (and not checked) beyond
  MultiplicityFactorBounds small;
  small.max_node = max_listed;
  small.max_solution = 2 * max_listed;
  small.max_listing = 20 * max_listed;
  std::optional<std::vector<ModRowsI64>> list =
      LocalStabilizerImage(A, basis, p, c, e, small);
  if (list) {
    if (n_gen != static_cast<unsigned __int128>(list->size())) {
      std::cerr << "MULT: the certified generators give an image of another "
                   "order than the listing, "
                << list->size() << " elements\n";
      throw TerminalException{1};
    }
  }
  std::cerr << "MULT: SANITY_CHECK_LOCAL_IMAGE_EXTENSIVE, done\n";
}
#endif

/*
  Lie: a Z-basis of the integral Lie lattice u (IntegralLieLatticeColumns)
  as residues modulo p^W, on the columns. The layers G_j / G_{j+1} are
  those of its Cayley transforms (CayleyLayerGenerators), for j >= 1 at p
  odd and j >= 2 at p = 2, and the search only builds G mod p (and the
  first layer at p = 2).
 */
inline std::optional<std::vector<ModRowsI64>> LocalOrthogonalImageGeneratorsSearch(
    ModRowsI64 const &A, ModRowsI64 const &Be, std::vector<ModRowsI64> const &Om,
    std::vector<ModRowsI64> const &Lam, std::vector<ModRowsI64> const &Bil, int64_t p,
    int c, int e, int layer_max, MultiplicityFactorBounds const &bounds,
    LocalImageOrder &order);

template <typename Tint>
std::optional<std::vector<ModRowsI64>>
LocalOrthogonalImageGenerators(ModRowsI64 const &A, ModRowsI64 const &Be,
                               std::vector<ModRowsI64> const &Om,
                               std::vector<ModRowsI64> const &Lam,
                               std::vector<ModRowsI64> const &Bil,
                               std::vector<ModRowsI64> const &Lie,
                               Tint const &p_T, int c, int e,
                               MultiplicityFactorBounds const &bounds,
                               LocalImageOrder &order) {
  int64_t const p = ResToSigned(UniversalScalarConversion<T_small_prime, Tint>(p_T));
  int layer_max = (p == 2) ? 2 : 1;
  LocalImageOrder ord;
  std::optional<std::vector<ModRowsI64>> gens = LocalOrthogonalImageGeneratorsSearch(
      A, Be, Om, Lam, Bil, p, c, e, layer_max, bounds, ord);
  if (!gens) {
    return {};
  }
  std::vector<ModRowsI64> layer = CayleyLayerGenerators(Lie, p, c, ord.layer_exp);
  gens->insert(gens->end(), layer.begin(), layer.end());
#ifdef SANITY_CHECK_LOCAL_IMAGE_EXTENSIVE
  LocalImageCheck(A, Lam, p, c, e, ord);
#endif
  order = ord;
  return gens;
}

inline std::optional<std::vector<ModRowsI64>> LocalOrthogonalImageGeneratorsSearch(
    ModRowsI64 const &A, ModRowsI64 const &Be, std::vector<ModRowsI64> const &Om,
    std::vector<ModRowsI64> const &Lam, std::vector<ModRowsI64> const &Bil, int64_t p,
    int c, int e, int layer_max, MultiplicityFactorBounds const &bounds,
    LocalImageOrder &order) {
  size_t m = A.size();
  if (e == 0) {
    return LocalOrthogonalImageGeneratorsCore(A, Be, Om, Lam, Bil, p, c, e,
                                              std::vector<int>(m, 0), layer_max,
                                              bounds, order);
  }
  // a Jordan basis and the levels of its columns
  int W = MultiplicityNewtonPrecision(p);
  int64_t pW = CheckedPow<int64_t>(p, W);
  auto [P, levels] = JordanBasisModPW(A, p, W);
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
  std::cerr << "MULT_FACTOR: Jordan levels";
  for (int l : levels) {
    std::cerr << " " << l;
  }
  std::cerr << "\n";
#endif
  // P^{-1} modulo p^W, P being invertible modulo p
  std::optional<ModRowsI64> optPinv = InverseModPrimePowerI64(P, p, W);
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
  if (!optPinv) {
    std::cerr << "MULT_FACTOR: the Jordan basis is singular modulo p\n";
    throw TerminalException{1};
  }
#endif
  ModRowsI64 const &Pinv = *optPinv;
  // A' = P^T A P and Be' = P^{-1} Be P^{-T} modulo p^W: the search uses A
  // modulo p^W only, and A may be given as residues modulo p^W, for which
  // the exact product does not fit in 64 bits
  ModRowsI64 A2(m, std::vector<int64_t>(m, 0));
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      __int128 sacc = 0;
      for (size_t k = 0; k < m; k++) {
        if (P[k][a] != 0) {
          for (size_t l = 0; l < m; l++) {
            // reduced after each product: the entries of P (a Jordan basis)
            // are residues modulo p^W, and three of them overflow 128 bits
            __int128 t1 = static_cast<__int128>(P[k][a]) * ResModI64(A[k][l], pW) % pW;
            sacc = (sacc + t1 * P[l][b]) % pW;
          }
        }
      }
      A2[a][b] = ResModInt128I64(sacc, pW);
    }
  }
  ModRowsI64 Be2 = ModRowsProductI64(ModRowsProductI64(Pinv, Be, pW),
                                     ModRowsTransposeI64(Pinv), pW);
  // the levels: A'_ab divisible by p^{max(l_a, l_b)}
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      // the levels are at most W, and p^W fits
      int64_t pl = CheckedPow<int64_t>(p, std::max(levels[a], levels[b]));
      if (ResModI64(A2[a][b], pW) % pl != 0) {
        std::cerr << "MULT_FACTOR: the Jordan basis does not have the levels "
                     "given, p=" << p << " a=" << a << " b=" << b << " levels";
        for (int l : levels) {
          std::cerr << " " << l;
        }
        std::cerr << "\nA mod p^3 =";
        for (size_t u = 0; u < m; u++) {
          for (size_t v = 0; v < m; v++) {
            std::cerr << " " << ResModI64(A[u][v], p * p * p);
          }
          std::cerr << " |";
        }
        std::cerr << "\nA' mod p^3 =";
        for (size_t u = 0; u < m; u++) {
          for (size_t v = 0; v < m; v++) {
            std::cerr << " " << ResModI64(A2[u][v], p * p * p);
          }
          std::cerr << " |";
        }
        std::cerr << "\n";
        throw TerminalException{1};
      }
    }
  }
#endif
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
  std::cerr << "MULT_FACTOR: A' modulo p^3:";
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      std::cerr << " " << ResModI64(A2[a][b], p * p * p);
    }
    std::cerr << " |";
  }
  std::cerr << "\n";
#endif
  // the action of O_K and the commutant in the new basis: P^{-1} X P
  auto conj = [&](ModRowsI64 const &X) -> ModRowsI64 {
    return ModRowsProductI64(ModRowsProductI64(Pinv, X, pW), P, pW);
  };
  std::vector<ModRowsI64> Om2, Lam2;
  for (auto const &X : Om) {
    Om2.push_back(conj(X));
  }
  for (auto const &X : Lam) {
    Lam2.push_back(conj(X));
  }
  // the bilinear forms: x = P x', so N -> P^T N P
  std::vector<ModRowsI64> Bil2;
  ModRowsI64 PT = ModRowsTransposeI64(P);
  for (auto const &N : Bil) {
    Bil2.push_back(ModRowsProductI64(ModRowsProductI64(PT, N, pW), P, pW));
  }
  std::optional<std::vector<ModRowsI64>> gens =
      LocalOrthogonalImageGeneratorsCore(A2, Be2, Om2, Lam2, Bil2, p, c, e,
                                         levels, layer_max, bounds, order);
  if (!gens) {
    return {};
  }
  int64_t pc = CheckedPow<int64_t>(p, c);
  std::vector<ModRowsI64> res;
  for (auto const &g : *gens) {
    res.push_back(ModRowsProductI64(ModRowsProductI64(P, g, pc), Pinv, pc));
  }
  return res;
}

/*
  The image modulo p^c of the stabilizer {g in Lambda (x) Z_p : g A g^T =
  A} (rows convention), Lambda the Z-span of the m x m integer matrices of
  basis: the centralizer of a group acting on a lattice of Gram matrix A,
  when Lambda is its commutant. The Newton step g -> g - (1/2) E g^{-T}
  A^{-1}, E = g A g^T - A, stays in the commutant when g does, since the
  group preserves A and E; so Lemma (multfactor) holds within Lambda, and
  the image is the set of the solutions modulo p^c in Lambda that lift to
  solutions modulo p^K, lifted level by level by Delta in Lambda / p
  Lambda. Nothing beyond the bounds. The prime is a Tint, converted
  (checked) to the machine integer of the residues here.
 */
template <typename Tint>
std::optional<std::vector<ModRowsI64>>
LocalStabilizerImage(ModRowsI64 const &A_in, std::vector<ModRowsI64> const &basis_in,
                     Tint const &p_T, int c, int e,
                     MultiplicityFactorBounds const &bounds) {
  int64_t const p = ResToSigned(UniversalScalarConversion<T_small_prime, Tint>(p_T));
  T_residue const pu = ResModulusI64(p);
  size_t const p_sz = UniversalScalarConversion<size_t, int64_t>(p);
  // A and the basis of Lambda, exact or modulo p^{K+1}: a solution is kept
  // by its coordinates in the basis, so that it stays in Lambda (the
  // entrywise reduction of an element of Lambda need not be in Lambda, and
  // the lifts g + p^j Delta, Delta in Lambda, would miss the isometries)
  size_t m = A_in.size();
  size_t dim = basis_in.size();
  int K = LocalImageLiftLevel(p, c, e);
  /*
    E = g A g^T - A is only read modulo p^{j+1}, j < c <= K: A, the basis
    and g are taken modulo M = p^{K+1} (centered), so that their size does
    not depend on the exact data, and the guard below bounds the products
    m^2 |g|^2 |A| with |g| <= M / 2.
   */
  std::optional<int64_t> optM = LocalImageModulus(p_T, c, e);
  if (!optM) {
    return {};
  }
  int64_t const M = *optM;
  ModRowsI64 A(m, std::vector<int64_t>(m));
  for (size_t a = 0; a < m; a++) {
    for (size_t b = 0; b < m; b++) {
      A[a][b] = CenteredModP(A_in[a][b], M);
    }
  }
  std::vector<ModRowsI64> basis = basis_in;
  for (auto &B : basis) {
    for (auto &row : B) {
      for (auto &x : row) {
        x = CenteredModP(x, M);
      }
    }
  }
  if (!ResiduesFitInt128(A, p, K + 1)) {
    return {};
  }
  using Coord = std::vector<int64_t>;
  auto matrix_of = [&](Coord const &x) -> std::vector<std::vector<__int128>> {
    std::vector<std::vector<__int128>> g(m, std::vector<__int128>(m, 0));
    for (size_t i = 0; i < dim; i++) {
      if (x[i] != 0) {
        for (size_t a = 0; a < m; a++) {
          for (size_t b = 0; b < m; b++) {
            g[a][b] = (g[a][b] + static_cast<__int128>(x[i]) * basis[i][a][b]) % M;
          }
        }
      }
    }
    for (auto &row : g) {
      for (auto &v : row) {
        if (v > M / 2) {
          v -= M;
        } else if (v < -(M / 2)) {
          v += M;
        }
      }
    }
    return g;
  };
  // E = g A g^T - A, exactly for these representatives (so modulo M)
  auto error = [&](std::vector<std::vector<__int128>> const &g)
      -> std::vector<std::vector<__int128>> {
    std::vector<std::vector<__int128>> gA(m, std::vector<__int128>(m, 0));
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        __int128 sum = 0;
        for (size_t u = 0; u < m; u++) {
          sum += g[a][u] * A[u][b];
        }
        gA[a][b] = sum;
      }
    }
    std::vector<std::vector<__int128>> E(m, std::vector<__int128>(m, 0));
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        __int128 sum = 0;
        for (size_t u = 0; u < m; u++) {
          sum += gA[a][u] * g[b][u];
        }
        E[a][b] = sum - A[a][b];
      }
    }
    return E;
  };
  auto mod_p = [&](__int128 v) -> int64_t {
    return ResModInt128I64(v, p);
  };
  // level 1: all x in {0, ..., p-1}^dim
  size_t n_x = 1;
  for (size_t i = 0; i < dim; i++) {
    n_x *= p_sz;
    if (n_x > bounds.max_listing) {
      return {};
    }
  }
  std::vector<Coord> level;
  for (size_t u = 0; u < n_x; u++) {
    Coord x = SignedOfModVector(DigitsModP(u, dim, pu));
    std::vector<std::vector<__int128>> g = matrix_of(x);
    std::vector<std::vector<__int128>> E = error(g);
    bool ok = true;
    for (size_t a = 0; a < m && ok; a++) {
      for (size_t b = 0; b < m && ok; b++) {
        if (E[a][b] % p != 0) {
          ok = false;
        }
      }
    }
    if (!ok) {
      continue;
    }
    ModRowsI64 gp(m, std::vector<int64_t>(m));
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        gp[a][b] = mod_p(g[a][b]);
      }
    }
    if (RankModPrimeI64(gp, p) == m) {
      level.push_back(x);
      if (level.size() > bounds.max_solution) {
        return {};
      }
    }
  }
  // the lifts x + p^j y, y modulo p solving the linear system
  auto lifts = [&](Coord const &x, int64_t pj) -> std::vector<Coord> {
    int64_t pj1 = CheckedMul<int64_t>(pj, p);
    std::vector<std::vector<__int128>> g = matrix_of(x);
    std::vector<std::vector<__int128>> E = error(g);
    std::vector<std::vector<int64_t>> gA(m, std::vector<int64_t>(m, 0));
    for (size_t a = 0; a < m; a++) {
      for (size_t b = 0; b < m; b++) {
        __int128 sum = 0;
        for (size_t u = 0; u < m; u++) {
          sum += g[a][u] * A[u][b];
        }
        gA[a][b] = mod_p(sum);
      }
    }
    ModRowsI64 coef;
    std::vector<int64_t> rhs;
    for (size_t a = 0; a < m; a++) {
      for (size_t b = a; b < m; b++) {
        std::vector<int64_t> row(dim, 0);
        for (size_t i = 0; i < dim; i++) {
          // (Delta A g^T + g A Delta^T)(a, b), A symmetric
          int64_t v = 0;
          for (size_t u = 0; u < m; u++) {
            v = ResAddI64(v, ResMulI64(mod_p(basis[i][a][u]), gA[b][u], p), p);
            v = ResAddI64(v, ResMulI64(gA[a][u], mod_p(basis[i][b][u]), p), p);
          }
          row[i] = ResModI64(v, p);
        }
        __int128 r = E[a][b] % pj1;
        if (r < 0) {
          r += pj1;
        }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
        if (r % pj != 0) {
          std::cerr << "MULT_FACTOR: not a solution modulo p^j\n";
          throw TerminalException{1};
        }
#endif
        coef.push_back(row);
        // r / pj is in [0, p)
        rhs.push_back(ResModI64(-ResModInt128I64(r / pj, p), p));
      }
    }
    std::optional<AffineSpaceModP> sp = AffineSolutionsModP(
        ModMatrixOfSignedRowsI64(coef, dim, pu), ModVectorOfSignedI64(rhs, pu), pu);
    if (!sp) {
      return {};
    }
    size_t n_sol = CheckedPow<size_t>(p_sz, UniversalScalarConversion<int, size_t>(AffineSpaceDimModP(*sp)));
    std::vector<Coord> res;
    for (size_t u = 0; u < n_sol; u++) {
      Coord y = SignedOfModVector(
          AffineSpacePointModP(*sp, DigitsModP(u, AffineSpaceDimModP(*sp), pu), pu));
      Coord x2 = x;
      for (size_t i = 0; i < dim; i++) {
        x2[i] = x[i] + pj * y[i];
      }
      res.push_back(x2);
    }
    return res;
  };
  int64_t pj = p;
  for (int j = 1; j < c; j++) {
    std::vector<Coord> next;
    for (auto const &x : level) {
      std::vector<Coord> l = lifts(x, pj);
      next.insert(next.end(), l.begin(), l.end());
      if (next.size() > bounds.max_solution) {
        return {};
      }
    }
    level = std::move(next);
    pj = CheckedMul<int64_t>(pj, p);
  }
  std::function<bool(Coord const &, int, int64_t)> liftable =
      [&](Coord const &x, int j, int64_t pj_loc) -> bool {
    if (j >= K) {
      return true;
    }
    for (auto const &x2 : lifts(x, pj_loc)) {
      if (liftable(x2, j + 1, CheckedMul<int64_t>(pj_loc, p))) {
        return true;
      }
    }
    return false;
  };
  std::vector<ModRowsI64> res;
  for (auto const &x : level) {
    if (liftable(x, std::max(c, 1), pj)) {
      std::vector<std::vector<__int128>> g = matrix_of(x);
      ModRowsI64 gm(m, std::vector<int64_t>(m));
      for (size_t a = 0; a < m; a++) {
        for (size_t b = 0; b < m; b++) {
          gm[a][b] = CheckedInt64OfInt128(g[a][b]);
        }
      }
      res.push_back(gm);
    }
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_MASSLOCALIMAGE_H_
// clang-format on
