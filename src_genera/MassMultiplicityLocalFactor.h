// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSMULTIPLICITYLOCALFACTOR_H_
#define SRC_GENERA_MASSMULTIPLICITYLOCALFACTOR_H_

// clang-format off
#include "MassGlue.h"
#include "MatrixUtilities.h"
#include "ResidueModInteger.h"
#include <algorithm>
#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <vector>
// clang-format on

// the place where the search of a local factor gives up, in the traces
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
# define MULT_FACTOR_FAIL(tag) \
  std::cerr << "MULT_FACTOR: gives up at check " << (tag) << "\n"
#else
# define MULT_FACTOR_FAIL(tag)
#endif

/*
  The local factor of the mass of a component at the primes dividing |G|,
  prod_p [O(X_p) : Stab(L_p)] for the multiplicity lattice X
  (MultiplicityLocalFactor), from the images of the local orthogonal
  groups (MassLocalImage.h) acting on the glue modules (MassGlue.h).

  References:
  - J. A. Howell, Spans in the module (Z_m)^s, Linear Multilinear Algebra 19
    (1986), 67-77. (the Howell normal form)
 */
/*
  The bounds of the two attempts of the orbit bounds (bounds_factor
  below): the size of the p-part of D(N) whose equivariant isometries are
  listed and the order of their group. The first, small, comes before the
  image searches, the second, larger, after them when they are beyond
  their own bounds. Bounds on the time only: beyond them the bounds give
  nothing and the factor is left to the searches, or not found.
 */
constexpr size_t MULT_FACTOR_BOUNDS_MAX_DN_FIRST = size_t(1) << 12;
constexpr size_t MULT_FACTOR_BOUNDS_MAX_GROUP_FIRST = 100000;
constexpr size_t MULT_FACTOR_BOUNDS_MAX_DN_SECOND = size_t(1) << 17;
constexpr size_t MULT_FACTOR_BOUNDS_MAX_GROUP_SECOND = 2000000;
// the number of Cayley transforms and of reflections tried for the lower
// group of the bounds (a larger group only sharpens the lower bound)
constexpr size_t MULT_FACTOR_N_CAYLEY = 16;
constexpr size_t MULT_FACTOR_N_REFLECTIONS = 24;

/*
  The product over the primes of [O(X_p) : Stab(L_p)].
  A: the Gram matrix of L; Xb: a basis of X (rows, coordinates of L); E: a
  basis of L_rho = L cap V_rho; elts: the elements of G (on the rows);
  OmegaX: a Z-basis of the order acting on X (O_K, or an order of a
  quaternion algebra D when quaternionic: the pi-adic search, which needs
  a commutative O_K, is then skipped, and the forms B(w x, y), w in the
  trace dual, are imposed in the search). Nothing when the bounds are
  exceeded.
 */
template <typename T, typename Tint>
std::optional<T> MultiplicityLocalFactor(MyMatrix<T> const &A,
                                         MyMatrix<T> const &Xb,
                                         MyMatrix<T> const &E,
                                         std::vector<MyMatrix<T>> const &elts,
                                         std::vector<MyMatrix<T>> const &ListP,
                                         std::vector<MyMatrix<T>> const &OmegaX,
                                         std::vector<MyMatrix<T>> const &ListCentral,
                                         bool quaternionic,
                                         MultiplicityFactorBounds const &bounds,
                                         [[maybe_unused]] std::ostream &os) {
  int m = Xb.rows();
  int k = E.rows();
  int n = A.cols();
  /*
    X spans an End_G-submodule F of V_rho, a simple End_G-module, so that m
    divides k, the greedy choice below finds k / m translates gamma F in
    direct sum spanning V_rho, Z[G] X has rank k and N^# / N is finite
    (Lemma lem:multstructure of the paper). The checks are of that.
  */
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
  if (k % m != 0) {
    std::cerr << "MULT_FACTOR: the rank of X does not divide that of the "
                 "component\n";
    throw TerminalException{1};
  }
#endif
  int w = k / m;
  // the gamma_a with the gamma_a X in direct sum (V_rho = W (x)_K U and
  // X in l (x) U, l a line of W over the center K)
  std::vector<size_t> ListGamma;
  {
    MyMatrix<T> rows(0, n);
    for (size_t ig = 0; ig < elts.size() && UniversalScalarConversion<int, size_t>(ListGamma.size()) < w; ig++) {
      MyMatrix<T> test(rows.rows() + m, n);
      test.topRows(rows.rows()) = rows;
      test.bottomRows(m) = Xb * elts[ig];
      if (RankMat(test) == test.rows()) {
        rows = test;
        ListGamma.push_back(ig);
      }
    }
  }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
  if (UniversalScalarConversion<int, size_t>(ListGamma.size()) != w) {
    std::cerr << "MULT_FACTOR: only " << ListGamma.size() << " of the " << w
              << " translates of X found in direct sum\n";
    throw TerminalException{1};
  }
#endif
  // the basis B_V = {gamma_a x_i}, index a * m + i
  MyMatrix<T> BV(k, n);
  for (int a = 0; a < w; a++) {
    BV.middleRows(a * m, m) = Xb * elts[ListGamma[a]];
  }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
  if (RankMat(BV) != k) {
    std::cerr << "MULT_FACTOR: the translates of X do not span the "
                 "component\n";
    throw TerminalException{1};
  }
#endif
  // coordinates in B_V of vectors of V_rho
  auto coords = [&](MyMatrix<T> const &M) -> MyMatrix<T> {
    // M = C BV, C = M BV^T (BV BV^T)^{-1}
    MyMatrix<T> BB = BV * BV.transpose();
    return M * BV.transpose() * Inverse(BB);
  };
  // N = Z[G] X
  MyMatrix<T> Ngen(UniversalScalarConversion<int, size_t>(elts.size()) * m, n);
  for (size_t ig = 0; ig < elts.size(); ig++) {
    Ngen.middleRows(UniversalScalarConversion<int, size_t>(ig) * m, m) = Xb * elts[ig];
  }
  MyMatrix<Tint> Ngen_i = UniversalMatrixConversion<Tint, T>(Ngen);
  MyMatrix<T> Nb = UniversalMatrixConversion<T, Tint>(GetZbasis(Ngen_i));
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
  if (Nb.rows() != k) {
    std::cerr << "MULT_FACTOR: Z[G] X has rank " << Nb.rows() << " instead of "
              << k << "\n";
    throw TerminalException{1};
  }
#endif
  MyMatrix<T> GramN = Nb * A * Nb.transpose();
  MyMatrix<T> Nsharp = Inverse(GramN) * Nb;
  MyMatrix<T> N_c = coords(Nb);
  MyMatrix<T> Ns_c = coords(Nsharp);
  MyMatrix<T> L_c = coords(E);
  // N in the coordinates of N^#: R = Nb Nsharp^{-1}, integral
  MyMatrix<T> Rm = N_c * Inverse(Ns_c);
  MyMatrix<Tint> R_i = UniversalMatrixConversion<Tint, T>(Rm);
  ResultSmithNormalForm<Tint> snf = SmithNormalForm(R_i);
  MyMatrix<Tint> Dm = snf.ROW * R_i * snf.COL;
  MyMatrix<T> COL_T = UniversalMatrixConversion<T, Tint>(snf.COL);
  // f = COL^{-1} Nsharp: the coordinates of x in N^# are x_F COL
  MyMatrix<T> F_c = Inverse(COL_T) * Ns_c;
  MyMatrix<T> F_inv = Inverse(F_c);
  // the index [L_rho : N]
  T index = T_abs(DeterminantMat(MyMatrix<T>(N_c * Inverse(L_c))));
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
  os << "MULT_FACTOR: [L_rho : N] = " << index << ", multiplicity " << m
     << "\n";
#endif
  T factor(1);
  if (index == T(1)) {
    return factor;
  }
  std::vector<Tint> primes =
      PrimeDivisors(UniversalScalarConversion<Tint, T>(index));
  MyMatrix<T> GramX = Xb * A * Xb.transpose();
  MyMatrix<T> GramXinv = Inverse(GramX);
  // X with the action of O_K (the K-linear maps: the Cayley transforms and
  // the stabilizers commute with it), and its integral commutant, computed
  // at the first prime that needs it
  IsometryComponent<T> compX =
      BuildIsometryComponent<T, Tint>(A, Xb, IdentityMat<T>(A.rows()), 1);
  compX.extra_sigma = OmegaX;
  std::optional<std::vector<MyMatrix<Tint>>> commX;
  auto integral_commutant_X = [&]() -> std::vector<MyMatrix<Tint>> const & {
    if (!commX) {
      commX = IntegralCommutant<T, Tint>(compX);
    }
    return *commX;
  };
  for (auto const &p : primes) {
    // the prime of the residues of the p-part of N^# / N below; the
    // searches (MassLocalImage.h, MassGlue.h) take p and convert it
    T_small_prime const p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
    // the p-part of N^# / N: coordinates i with p | d_i, orders p^{v_i}
    std::vector<int> ListIdx;
    std::vector<int64_t> ListOrd;
    std::vector<int> ListExp;
    int c = 0;
    for (int i = 0; i < k; i++) {
      T d = T_abs(UniversalScalarConversion<T, Tint>(Dm(i, i)));
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR
      if (d == T(0)) {
        std::cerr << "MULT_FACTOR: N^# / N is infinite\n";
        throw TerminalException{1};
      }
#endif
      int v = RationalValuation(d, p);
      if (v > 0) {
        ListIdx.push_back(i);
        ListOrd.push_back(ResToSigned(ResiduePrimePower(p_s, v)));
        ListExp.push_back(v);
        c = std::max(c, v);
      }
    }
    size_t r = ListIdx.size();
    // a vector of V_rho (B_V coordinates, p-integral in N^#) to its class
    auto residue = [&](MyVector<T> const &x) -> std::vector<int64_t> {
      MyVector<T> y = F_inv.transpose() * x;
      std::vector<int64_t> res(r);
      for (size_t s = 0; s < r; s++) {
        T val = y(ListIdx[s]);
        // p-integral: numerator times the inverse of the denominator
        int64_t o = ListOrd[s];
        res[s] = ResMulI64(order_residue(GetNumerator_z(val), o),
                        ResInvI64(order_residue(GetDenominator_z(val), o), o), o);
      }
      return res;
    };
#if defined(SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE) || defined(DEBUG_MULTIPLICITY_LOCAL_FACTOR)
    // |N^#/N|_p, saturated: only the element lists of the sanity check
    // need it to fit (the orbit itself is on Howell forms)
    size_t q_size = 1;
    bool q_fits = true;
    for (auto o : ListOrd) {
      size_t uo = UniversalScalarConversion<size_t, int64_t>(o);
      if (uo != 0 && q_size > bounds.max_module / uo) {
        q_fits = false;
        q_size = bounds.max_module;
      } else {
        q_size *= uo;
      }
    }
#endif
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE
    auto encode = [&](std::vector<int64_t> const &x) -> size_t {
      size_t idx = 0;
      for (size_t s = r; s-- > 0;) {
        idx = idx * UniversalScalarConversion<size_t, int64_t>(ListOrd[s]) + UniversalScalarConversion<size_t, int64_t>(x[s]);
      }
      return idx;
    };
    // the subgroup generated by vectors, as the sorted set of its elements
    auto span = [&](std::vector<std::vector<int64_t>> const &gens)
        -> std::vector<size_t> {
      std::set<size_t> seen;
      std::vector<std::vector<int64_t>> queue{std::vector<int64_t>(r, 0)};
      seen.insert(0);
      while (!queue.empty()) {
        std::vector<int64_t> x = queue.back();
        queue.pop_back();
        for (auto const &g : gens) {
          std::vector<int64_t> y(r);
          for (size_t s = 0; s < r; s++) {
            y[s] = (x[s] + g[s]) % ListOrd[s];
          }
          if (seen.insert(encode(y)).second) {
            queue.push_back(y);
          }
        }
      }
      return std::vector<size_t>(seen.begin(), seen.end());
    };
#endif
    // L / N
    std::vector<std::vector<int64_t>> Lgens;
    for (int i = 0; i < k; i++) {
      Lgens.push_back(residue(GetMatrixRow(L_c, i)));
    }
    /*
      The bounds first: the orbit of L/N under elements of the image (-1
      and Cayley transforms of O(X_p), acting by 1 (x) g) is at most the
      factor, and the orbit under all the G-equivariant isometries of the
      p-part of D(N), which contain the image, at least. When they agree
      that is the factor, without the search of the solutions.
     */
    auto bounds_factor = [&](size_t max_dn,
                             size_t max_group) -> std::optional<size_t> {
      IsometryComponent<T> compN =
          BuildIsometryComponent<T, Tint>(A, Nb, ListP[0], 1);
      compN.d = 0;
      MyMatrix<T> GramNinv = Inverse(GramN);
      for (size_t i = 1; i < ListP.size(); i++) {
        compN.extra_sigma.push_back(Nb * ListP[i] * A * Nb.transpose() *
                                    GramNinv);
      }
      for (auto const &Zc : ListCentral) {
        compN.extra_sigma.push_back(Nb * Zc * A * Nb.transpose() * GramNinv);
      }
      PrimaryQuadModule MN = BuildPrimaryQuadModule(compN, p);
      std::optional<std::vector<ModuleAut>> upper =
          EquivariantModuleIsometries(MN, max_dn, max_group);
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      if (!upper) {
        os << "MULT_FACTOR: p=" << p << " the equivariant isometries of the "
           << "p-part of D(N), of exponent " << MN.N << " and order "
           << MN.size() << ", exceed the bound\n";
      }
#endif
      if (upper) {
        std::vector<MyVector<T>> gensMN = PrimaryModuleGenerators(compN, MN);
        MyMatrix<T> NbInv_c = Inverse(N_c);
        std::vector<ModuleElt> LgensMN;
        for (int i = 0; i < k; i++) {
          MyVector<T> x = NbInv_c.transpose() * GetMatrixRow(L_c, i);
          LgensMN.push_back(ModuleCoordinates(MN, compN, x));
        }
        // 1 (x) h on N, h on X (rows convention), as a matrix in N coords
        auto on_N = [&](MyMatrix<Tint> const &h) -> MyMatrix<Tint> {
          MyMatrix<T> h_T = UniversalMatrixConversion<T, Tint>(h);
          MyMatrix<T> img(k, k);
          for (int r = 0; r < k; r++) {
            for (int a = 0; a < w; a++) {
              for (int j = 0; j < m; j++) {
                T sum(0);
                for (int i = 0; i < m; i++) {
                  sum += N_c(r, a * m + i) * h_T(i, j);
                }
                img(r, a * m + j) = sum;
              }
            }
          }
          return UniversalMatrixConversion<Tint, T>(MyMatrix<T>(img * NbInv_c));
        };
        // the Cayley transforms commute with O_K when it acts on X (compX)
        std::vector<ModuleAut> lower{ModuleActionOfIsometry(
            compN, MN, gensMN, MyMatrix<Tint>(-IdentityMat<Tint>(k)))};
        int cN = ModuleExponentValuation(MN);
        for (auto const &h : CayleyLocalElements<T, Tint>(compX, p, cN,
                                                          MULT_FACTOR_N_CAYLEY)) {
          lower.push_back(ModuleActionOfIsometry(compN, MN, gensMN, on_N(h)));
        }
        if (OmegaX.empty()) {
          for (auto const &h : LocalReflections<T, Tint>(
                   GramX, p, cN, MULT_FACTOR_N_REFLECTIONS)) {
            lower.push_back(ModuleActionOfIsometry(compN, MN, gensMN, on_N(h)));
          }
        }
        std::optional<size_t> orb_low = ModuleSubgroupOrbitSize(
            MN, LgensMN, lower, bounds.max_module);
        std::optional<size_t> orb_up = ModuleSubgroupOrbitSize(
            MN, LgensMN, *upper, bounds.max_module);
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
        os << "MULT_FACTOR: p=" << p << " bounds: orbit under the lower "
           << "group " << (orb_low ? std::to_string(*orb_low) : std::string("-1"))
           << ", under the upper " << (orb_up ? std::to_string(*orb_up) : std::string("-1"))
           << "\n";
#endif
        if (orb_low && orb_up && *orb_low == *orb_up) {
          return *orb_low;
        }
      }
      return {};
    };
    // with a center K other than Q the search over the primes of K over
    // p, pi-adically, first: it is exact and the fastest
    std::optional<std::vector<ModRowsI64>> opt;
    bool rows_convention = !OmegaX.empty() && !quaternionic;
    bool const search = bounds.method == LocalImageMethod::Generators;
    // the pi-adic image: by its stabilizer chain, or listed (Listing)
    if (bounds.method != LocalImageMethod::Bounds && !OmegaX.empty() &&
        !quaternionic) {
      opt = LocalImagePiAdic(GramX, OmegaX, p, c, bounds);
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      os << "MULT_FACTOR: p=" << p << " pi-adic image "
         << (opt ? std::to_string(opt->size()) : std::string("-1")) << " elements\n";
#endif
    }
    // the image of O(X_p) modulo p^c
    int e = 0;
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < m; j++) {
        if (GramXinv(i, j) != T(0)) {
          T den = GetDenominator(GramXinv(i, j));
          e = std::max(e, RationalValuation(den, p));
        }
      }
    }
    // the precision p^W of the generators and p^e A^{-1} modulo p^W, for
    // the Newton steps
    struct NewtonData {
      T_residue pW_r;
      ModRowsI64 Be;
    };
    auto newton_data = [&]() -> NewtonData {
      Tint pW = MyPow<Tint>(p, MultiplicityNewtonPrecision(p));
      T pe = MyPow<T>(UniversalScalarConversion<T, Tint>(p), e);
      T_residue pW_r = UniversalScalarConversion<T_small_prime, Tint>(pW);
      return {pW_r, ResidueRowsOfRational<T, Tint>(MyMatrix<T>(GramXinv * pe),
                                                   pW_r, false)};
    };
    // O_K, the K-linear maps and the Lie lattice of the K-linear
    // skew-adjoint maps, residues modulo p^W on the columns
    struct KLinearData {
      std::vector<ModRowsI64> Om, Lam, Lie;
    };
    auto k_linear_data = [&](T_residue pW_r) -> KLinearData {
      auto to_cols = [&](MyMatrix<T> const &Y) -> ModRowsI64 {
        // residues modulo p^W, which is all the generators read
        return ResidueRowsOfRational<T, Tint>(Y, pW_r, true);
      };
      KLinearData kd;
      for (auto const &W2 : OmegaX) {
        kd.Om.push_back(to_cols(W2));
      }
      std::vector<MyMatrix<Tint>> CommCols;
      for (auto const &Y : integral_commutant_X()) {
        kd.Lam.push_back(to_cols(UniversalMatrixConversion<T, Tint>(Y)));
        CommCols.push_back(MyMatrix<Tint>(Y.transpose()));
      }
      kd.Lie = ResidueMatrices(IntegralLieLatticeColumns<T, Tint>(GramX, CommCols),
                               pW_r);
      return kd;
    };
    // the K-linear endomorphisms of X as residues modulo the modulus of the
    // listing
    auto listing_basis = [&](int64_t listing_mod) -> std::vector<ModRowsI64> {
      std::vector<ModRowsI64> basis;
      for (auto const &Y : integral_commutant_X()) {
        ModRowsI64 Ym(m, std::vector<int64_t>(m));
        for (int i = 0; i < m; i++) {
          for (int j = 0; j < m; j++) {
            Ym[i][j] = CenteredResidueOfInteger(Y(i, j), listing_mod);
          }
        }
        basis.push_back(Ym);
      }
      return basis;
    };
    // exact (the generators read it modulo p^W, the listings modulo
    // p^{K+1}); the conversion throws beyond 64 bits
    ModRowsI64 A_mod = MatrixToRows<int64_t>(GramX);
    // which construction gave the image (for the sanity checks)
    bool gens_over_Q = false, gens_over_K = false;
    (void)gens_over_Q;
    (void)gens_over_K;
    // End_G = Q: generators of the image, complete by construction, with
    // p^e A^{-1} modulo p^W for the Newton steps
    if (search && !opt && OmegaX.empty()) {
      NewtonData nd = newton_data();
      LocalImageOrder order;
      std::vector<ModRowsI64> Lie = ResidueMatrices(
          IntegralLieLatticeColumns<T, Tint>(GramX, {}), nd.pW_r);
      opt = LocalOrthogonalImageGenerators(A_mod, nd.Be, {}, {}, {}, Lie, p, c,
                                           e, bounds, order);
      gens_over_Q = opt.has_value();
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      os << "MULT_FACTOR: p=" << p << " generators of the image "
         << (opt ? std::to_string(opt->size()) : std::string("-1")) << ", |image|="
         << LocalImageOrderValue<Tint>(order, p) << "\n";
#endif
    }
    // a center K beyond the pi-adic search: the same generators within the
    // integral commutant of O_K (K-linear maps), on the columns
    if (search && !opt && !OmegaX.empty()) {
      NewtonData nd = newton_data();
      T_residue pW_r = nd.pW_r;
      KLinearData kd = k_linear_data(pW_r);
      // for a quaternion order, the forms B(w x, y) = x W GramX y^T, w in
      // the trace dual (the integral points of their span), as residues
      // modulo p^W
      std::vector<ModRowsI64> Forms;
      if (quaternionic) {
        std::vector<MyMatrix<T>> Ls;
        for (auto const &W2 : OmegaX) {
          Ls.push_back(MyMatrix<T>(W2 * GramX));
        }
        for (auto const &N : MatrixSpanIntegralPoints(Ls, m)) {
          Forms.push_back(ResidueRowsOfRational<T, Tint>(N, pW_r, false));
        }
      }
      LocalImageOrder order;
      opt = LocalOrthogonalImageGenerators(A_mod, nd.Be, kd.Om, kd.Lam, Forms,
                                           kd.Lie, p, c, e, bounds, order);
      if (opt) {
        rows_convention = false;
        gens_over_K = true;
      }
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      os << "MULT_FACTOR: p=" << p << " c=" << c << " e=" << e
         << " K-linear generators of the image "
         << (opt ? std::to_string(opt->size()) : std::string("-1")) << ", |image|="
         << LocalImageOrderValue<Tint>(order, p) << "\n";
#endif
    }
    if (!opt && bounds.method != LocalImageMethod::Listing) {
      if (std::optional<size_t> fb =
              bounds_factor(MULT_FACTOR_BOUNDS_MAX_DN_FIRST,
                            MULT_FACTOR_BOUNDS_MAX_GROUP_FIRST)) {
        factor *= UniversalScalarConversion<T, size_t>(*fb);
        continue;
      }
    }
    if (opt) {
      // found above
    } else if (OmegaX.empty()) {
      opt = LocalOrthogonalImage(A_mod, p, c, e, bounds);
    } else {
      // the K-linear endomorphisms of X, exact
      std::optional<int64_t> listing_mod = LocalImageModulus(p, c, e);
      if (listing_mod) {
        opt = LocalStabilizerImage(A_mod, listing_basis(*listing_mod), p, c, e,
                                   bounds);
      }
    }
    if (!opt) {
      // the search is beyond its bounds: the bounds again, with the p-part
      // of D(N) allowed to be larger
      if (std::optional<size_t> fb =
              bounds_factor(MULT_FACTOR_BOUNDS_MAX_DN_SECOND,
                            MULT_FACTOR_BOUNDS_MAX_GROUP_SECOND)) {
        factor *= UniversalScalarConversion<T, size_t>(*fb);
        continue;
      }
      MULT_FACTOR_FAIL(2128);
      return {};
    }
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE
    std::cerr << "MULT_FACTOR: SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE, "
                 "comparing the generators of the local image with the "
                 "pi-adic image and the listed image (p=" << p << ")\n";
    // the K-linear generators over Z_p against the pi-adic image (rows,
    // a list or generators): the generated groups must agree
    if (opt && !gens_over_K && rows_convention && !OmegaX.empty()) {
      NewtonData nd = newton_data();
      KLinearData kd = k_linear_data(nd.pW_r);
      LocalImageOrder order_k;
      std::optional<std::vector<ModRowsI64>> kg = LocalOrthogonalImageGenerators(
          A_mod, nd.Be, kd.Om, kd.Lam, {}, kd.Lie, p, c, e, bounds, order_k);
      if (kg) {
        int64_t pcl = ResToSigned(ResiduePrimePower(p_s, c));
        auto closure_of = [&](std::vector<ModRowsI64> const &gens, bool transpose,
                              size_t cap) -> std::set<ModRowsI64> {
          ModRowsI64 Idm(m, std::vector<int64_t>(m, 0));
          for (int i = 0; i < m; i++) {
            Idm[i][i] = 1;
          }
          std::vector<ModRowsI64> gs;
          for (auto const &g : gens) {
            ModRowsI64 h(m, std::vector<int64_t>(m));
            for (int i = 0; i < m; i++) {
              for (int j = 0; j < m; j++) {
                h[i][j] = ResModI64(transpose ? g[j][i] : g[i][j], pcl);
              }
            }
            gs.push_back(h);
          }
          std::set<ModRowsI64> cl{Idm};
          std::vector<ModRowsI64> queue{Idm};
          while (!queue.empty() && cl.size() <= cap) {
            ModRowsI64 x = queue.back();
            queue.pop_back();
            for (auto const &g : gs) {
              ModRowsI64 y(m, std::vector<int64_t>(m, 0));
              for (int a = 0; a < m; a++) {
                for (int k2 = 0; k2 < m; k2++) {
                  for (int b = 0; b < m; b++) {
                    y[a][b] = ResAddI64(y[a][b], ResMulI64(x[a][k2], g[k2][b], pcl), pcl);
                  }
                }
              }
              if (cl.insert(y).second) {
                queue.push_back(y);
              }
            }
          }
          return cl;
        };
        // when the pi-adic result is the list of the image: the K-linear
        // generators are in it and their group, of the order given by the
        // chain, has its order; else the closures are compared
        std::set<ModRowsI64> listed_set;
        for (auto const &g : *opt) {
          ModRowsI64 h(m, std::vector<int64_t>(m));
          for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
              h[i][j] = ResModI64(g[j][i], pcl);
            }
          }
          listed_set.insert(h);
        }
        bool all_in = true;
        for (auto const &g : *kg) {
          ModRowsI64 h = g;
          for (auto &row : h) {
            for (auto &x : row) {
              x = ResModI64(x, pcl);
            }
          }
          if (listed_set.count(h) == 0) {
            all_in = false;
          }
        }
        if (all_in &&
            LocalImageOrderValue<Tint>(order_k, p) ==
                UniversalScalarConversion<Tint, size_t>(listed_set.size())) {
# ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
          os << "MULT_FACTOR: SANITY: the K-linear generators lie in the "
             << "pi-adic image, of the same order " << listed_set.size()
             << " (p=" << p << ")\n";
# endif
        } else {
          // the closure of the pi-adic image, capped (a check only: 2 10^6
          // matrices are a few GB); a closure stopped at the cap is not the
          // group, and is not compared. The order of the group of the
          // K-linear generators is known: beyond the cap nothing is listed
          size_t const max_closure = 2000000;
          bool too_large = LocalImageOrderValue<Tint>(order_k, p) >
                           UniversalScalarConversion<Tint, size_t>(max_closure);
          std::set<ModRowsI64> c2;
          if (!too_large) {
            c2 = closure_of(*opt, true, max_closure);
            too_large = c2.size() > max_closure;
          }
          if (too_large) {
            std::cerr << "MULT_FACTOR: "
                         "SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE, "
                         "the image has more than " << max_closure
                      << " elements, not compared (p=" << p << ")\n";
          } else if (std::set<ModRowsI64> c1 = closure_of(*kg, false, c2.size());
                     c1 != c2) {
            std::cerr << "MULT_FACTOR: SANITY: the K-linear generators give "
                      << c1.size() << " elements, the pi-adic image "
                      << c2.size() << " (p=" << p << ")\n";
            throw TerminalException{1};
          }
# ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
          if (!too_large) {
            os << "MULT_FACTOR: SANITY: the K-linear generators give the "
               << c2.size() << " elements of the pi-adic image (p=" << p
               << ")\n";
          }
# endif
        }
      }
    }
    // the group generated by the generators is the image listed by the old
    // searches, when these fit in their bounds (on the columns)
    if (gens_over_Q || gens_over_K) {
      std::optional<std::vector<ModRowsI64>> listed;
      if (gens_over_Q) {
        listed = LocalOrthogonalImage(A_mod, p, c, e, bounds);
      } else {
        std::optional<int64_t> listing_mod = LocalImageModulus(p, c, e);
        if (listing_mod) {
          listed = LocalStabilizerImage(A_mod, listing_basis(*listing_mod), p,
                                        c, e, bounds);
        }
        if (listed) {
          // rows to columns
          for (auto &g : *listed) {
            ModRowsI64 h(m, std::vector<int64_t>(m));
            for (int i = 0; i < m; i++) {
              for (int j = 0; j < m; j++) {
                h[i][j] = g[j][i];
              }
            }
            g = h;
          }
        }
      }
      if (listed) {
        int64_t pcl = ResToSigned(ResiduePrimePower(p_s, c));
        std::set<ModRowsI64> listed_set;
        for (auto const &g : *listed) {
          ModRowsI64 h = g;
          for (auto &row : h) {
            for (auto &x : row) {
              x = ResModI64(x, pcl);
            }
          }
          listed_set.insert(h);
        }
        ModRowsI64 Idm(m, std::vector<int64_t>(m, 0));
        for (int i = 0; i < m; i++) {
          Idm[i][i] = 1;
        }
        std::set<ModRowsI64> closure{Idm};
        std::vector<ModRowsI64> queue{Idm};
        while (!queue.empty() && closure.size() <= listed_set.size()) {
          ModRowsI64 x = queue.back();
          queue.pop_back();
          for (auto const &g : *opt) {
            ModRowsI64 y(m, std::vector<int64_t>(m, 0));
            for (int a = 0; a < m; a++) {
              for (int k2 = 0; k2 < m; k2++) {
                for (int b = 0; b < m; b++) {
                  y[a][b] = ResAddI64(y[a][b], ResMulI64(x[a][k2], ResModI64(g[k2][b], pcl), pcl), pcl);
                }
              }
            }
            if (closure.insert(y).second) {
              queue.push_back(y);
            }
          }
        }
        if (closure != listed_set) {
          std::cerr << "MULT_FACTOR: SANITY: the generators give "
                    << closure.size() << " elements, the list has "
                    << listed_set.size() << " (p=" << p << ")\n";
          throw TerminalException{1};
        }
# ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
        os << "MULT_FACTOR: SANITY: the generators give the "
           << listed_set.size() << " elements of the list (p=" << p << ")\n";
# endif
      }
    }
    std::cerr << "MULT_FACTOR: SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE, "
                 "done\n";
#endif
    // the action of an element on the generators f_s of the p-part: the
    // rows f_s (B_V coordinates) moved by 1 (x) g
    auto act_gens = [&](ModRowsI64 const &g) -> std::vector<std::vector<int64_t>> {
      std::vector<std::vector<int64_t>> res;
      for (size_t s = 0; s < r; s++) {
        MyVector<T> f = GetMatrixRow(F_c, ListIdx[s]);
        MyVector<T> img = ZeroVector<T>(k);
        for (int a = 0; a < w; a++) {
          for (int i = 0; i < m; i++) {
            T x = f(a * m + i);
            if (x == T(0)) {
              continue;
            }
            for (int j = 0; j < m; j++) {
              // rows convention: x_i -> sum_j g(j, i) x_j, g acting on the
              // columns of coordinates of X
              int64_t gij = rows_convention ? g[i][j] : g[j][i];
              img(a * m + j) += x * UniversalScalarConversion<T, int64_t>(gij);
            }
          }
        }
        res.push_back(residue(img));
      }
      return res;
    };
    std::vector<std::vector<std::vector<int64_t>>> ListAct;
    for (auto const &g : *opt) {
      ListAct.push_back(act_gens(g));
    }
    auto apply = [&](std::vector<std::vector<int64_t>> const &act,
                     std::vector<int64_t> const &x) -> std::vector<int64_t> {
      std::vector<int64_t> y(r, 0);
      for (size_t s = 0; s < r; s++) {
        if (x[s] != 0) {
          for (size_t u = 0; u < r; u++) {
            y[u] = ResAddI64(y[u], ResMulI64(x[s], act[s][u], ListOrd[u]), ListOrd[u]);
          }
        }
      }
      return y;
    };
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE
    auto decode = [&](size_t idx) -> std::vector<int64_t> {
      std::vector<int64_t> x(r);
      for (size_t s = 0; s < r; s++) {
        size_t const o_s = UniversalScalarConversion<size_t, int64_t>(ListOrd[s]);
        x[s] = UniversalScalarConversion<int64_t, size_t>(idx % o_s);
        idx /= o_s;
      }
      return x;
    };
#endif
    // the orbit of L/N, each subgroup by its Howell normal form in (Z /
    // p^C)^r, coordinate s scaled by p^{C - a_s} (ListOrd[s] = p^{a_s},
    // a_s = ListExp[s]), C = c the largest a_s
    std::vector<int> const &aexp = ListExp;
    int Cexp = c;
    // the subgroups live in (Z / p^C)^r: p^C is the modulus, and x p^{C -
    // a_s} < p^C for x < p^{a_s}
    int64_t pC = ResToSigned(ResiduePrimePower(p_s, Cexp));
    auto powp = [&](int k) -> int64_t {
      return ResToSigned(ResiduePrimePower(p_s, k));
    };
    auto canon = [&](std::vector<std::vector<int64_t>> const &gens_orig)
        -> ModRowsI64 {
      ModRowsI64 sc;
      for (auto const &x : gens_orig) {
        std::vector<int64_t> y(r);
        for (size_t s2 = 0; s2 < r; s2++) {
          y[s2] = ResMulI64(x[s2], powp(Cexp - aexp[s2]), pC);
        }
        sc.push_back(y);
      }
      return HowellFormPrimePower(sc, p, Cexp);
    };
    auto unscale = [&](std::vector<int64_t> const &y) -> std::vector<int64_t> {
      std::vector<int64_t> x(r);
      for (size_t s2 = 0; s2 < r; s2++) {
        x[s2] = (y[s2] / powp(Cexp - aexp[s2])) % ListOrd[s2];
      }
      return x;
    };
    ModRowsI64 L0c = canon(Lgens);
    std::set<ModRowsI64> orbit{L0c};
    std::vector<ModRowsI64> queue{L0c};
    while (!queue.empty()) {
      ModRowsI64 H = queue.back();
      queue.pop_back();
      for (auto const &act : ListAct) {
        std::vector<std::vector<int64_t>> img;
        for (auto const &row : H) {
          img.push_back(apply(act, unscale(row)));
        }
        ModRowsI64 Hc = canon(img);
        if (orbit.insert(Hc).second) {
          queue.push_back(Hc);
        }
      }
    }
#if defined(SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE) || defined(DEBUG_MULTIPLICITY_LOCAL_FACTOR)
    // |L/N| from the form: the product of the p^{C - v} of the pivots
    Tint sizeL(1);
    for (auto const &row : L0c) {
      for (size_t s2 = 0; s2 < r; s2++) {
        if (row[s2] != 0) {
          int v = ResValuation(UniversalScalarConversion<T_residue, int64_t>(row[s2]), p_s, Cexp);
          sizeL *= MyPow<Tint>(p, Cexp - v);
          break;
        }
      }
    }
#endif
#ifdef SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE
    std::cerr << "MULT_FACTOR: SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE, "
                 "comparing the orbit of L/N on Howell forms with the orbit "
                 "on element lists\n";
    // the orbit on the sorted element lists, when L/N is small
    size_t const max_list = 200000;
    if (q_fits && sizeL <= UniversalScalarConversion<Tint, size_t>(max_list)) {
      std::vector<size_t> L0 = span(Lgens);
      std::set<std::vector<size_t>> orbit_old{L0};
      std::vector<std::vector<size_t>> queue_old{L0};
      while (!queue_old.empty()) {
        std::vector<size_t> H = queue_old.back();
        queue_old.pop_back();
        for (auto const &act : ListAct) {
          std::vector<size_t> img;
          for (size_t idx : H) {
            img.push_back(encode(apply(act, decode(idx))));
          }
          std::sort(img.begin(), img.end());
          if (orbit_old.insert(img).second) {
            queue_old.push_back(img);
          }
        }
      }
      if (orbit_old.size() != orbit.size() ||
          UniversalScalarConversion<Tint, size_t>(L0.size()) != sizeL) {
        std::cerr << "MULT_FACTOR: SANITY: the Howell orbit " << orbit.size()
                  << " (|L/N| " << sizeL << ") against "
                  << orbit_old.size() << " (|L/N| " << L0.size() << ")\n";
        throw TerminalException{1};
      }
# ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
      os << "MULT_FACTOR: SANITY: the Howell orbit agrees, " << orbit.size()
         << "\n";
# endif
    }
    std::cerr << "MULT_FACTOR: SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE, "
                 "done\n";
#endif
#ifdef DEBUG_MULTIPLICITY_LOCAL_FACTOR
    os << "MULT_FACTOR: p=" << p << " c=" << c << " e=" << e
       << " |image of O(X_p)|=" << opt->size() << " |N^#/N|_p"
       << (q_fits ? "=" : ">=") << q_size
       << " |L/N|_p=" << sizeL << " orbit=" << orbit.size() << "\n";
#endif
    factor *= UniversalScalarConversion<T, size_t>(orbit.size());
  }
  return factor;
}

// clang-format off
#endif  // SRC_GENERA_MASSMULTIPLICITYLOCALFACTOR_H_
// clang-format on
