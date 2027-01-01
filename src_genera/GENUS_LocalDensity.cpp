// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#ifdef ENABLE_FLINT_SUPPORT
# include "NumberTheoryFlint.h"
#endif
#include "LocalDensity.h"
#include "MatrixUtilities.h"
#include "parsing.h"
#include "Mass.h"
#include "LocalDensityOverlattice.h"
#include "LocalDensityField.h"
#include "factorizations.h"
#include "RootEmbeddings.h"
#include "Arithmetic_dispatch_types.h"
#include "RootEmbeddings_parsing.h"
#include <fstream>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
// clang-format on

/*
  Exact evaluation of the pieces of Siegel's representation formula, one
  task per piece. The input file is a count followed by that many records;
  the output is a GAP list (return [ ... ];) with one value per record.

    bernoulli               record: k          value: B_k (B_1 = -1/2)
    generalized_bernoulli   record: k D        value: B_{k, chi_D}
    euler_value             record: n m detS detT p
                            value: the good-prime density at p, from its
                                   Euler factors
    generic_part            record: n m detS detT
                            value: alpha_oo times all good primes,
                                   without the constant c = 2
    siegel_series           record: p m S (m*m entries, S even)
                            value: the coefficients [c_0, c_1, ...] of
                                   Katsurada's polynomial F_p(S/2, X)
    alpha_unimodular        record: p k xi_T m S
                            value: alpha_p(S, T) for T unimodular at p of
                                   rank 2k and character xi_T at p
    rank_one_density        record: p n T a      (T even, n*n entries)
                            value: alpha_p(a, T), Q(x) = x^t T x / 2
    unit_chain              record: p n T m S    (p odd)
                            value: alpha_p(S, T), or fail when S has two
                                   or more non-unit entries at p
    counting                record: p n T m S    (p odd)
                            value: alpha_p(S, T) by counting on all of S at
                                   once (no unit chain), or fail beyond the
                                   counting budget
    reduction               record: p n T m S    (p odd)
                            value: alpha_p(S, T) by the unit chain and the
                                   reduction formula
    overlattice             record: p n T m S
                            value: alpha_p(S, T) by the gluing of T with
                                   the negated non-unimodular part into a
                                   unimodular lattice, or fail when that
                                   lattice would have odd rank
    brute_force             record: p k n T m S  (tiny cases only)
                            value: alpha_p(S, T) by exhaustive counting at
                                   the levels k - 1 and k, or fail when
                                   they differ
    mass_ratio              record: n T m S      (n even, m < n, T and S
                                                  even, positive definite)
                            value: M_S / mass of the genus of T
    root_embedding          record: R T          (ADE type names, e.g.
                                                  A1+A2+E6, 0 for none)
                            value: r(R, T), the number of isometric
                                   embeddings of the root lattice R in T
    root_free_mass          record: n T          (T even, n even)
                            value: [mass, x_0, [[type, x_type], ...]], the
                                   mass of the genus, that of its
                                   root-free lattices and the non-zero
                                   masses by type of root system
    two_adic_symbol         record: n T          (T even)
                            value: [raw, canonical, modular], the 2-adic
                                   symbol of one Jordan splitting
                                   (determinants mod 8), the canonical
                                   symbol, and the canonical symbol again
                                   from the modular splitting (empty when
                                   it would overflow)
    genus_mass              record: n T          (T even, positive)
                            value: the mass of the genus of T
    full_rank_mass          record: n T S        (S of rank n, T and S
                                                  even, positive definite)
                            value: M_S itself (not divided by the mass):
                                   the number of even overlattices of S in
                                   the genus of T
    field_density           record: d c_0 ... c_d p i n T m S
                            value: alpha_P(S, T) over the number field
                                   K = Q(theta), f = c_0 + ... + c_d x^d
                                   (monic, irreducible over Q, an input
                                   error otherwise) the minimal polynomial
                                   of theta,
                                   at the prime P = (p, g_i(theta)), g_i the
                                   factor i (from 0) of f modulo p; T and S
                                   given by d matrices each (n*n and m*m
                                   entries, T = sum_k theta^k T_k),
                                   non-degenerate, integral at P and even
                                   at a dyadic P (an input error otherwise)
                                   (LocalDensityField.h); at an odd P by the
                                   formula, at a dyadic P by counting (as
                                   field_counting); fail when Z_p[theta] is
                                   not maximal at P, or at a dyadic P when
                                   the counting is beyond its budget
    field_counting          record: d c_0 ... c_d p i n T m S
                            value: alpha_P(S, T) by counting modulo p^c in
                                   O_P, at any prime, c raised until two
                                   levels agree; fail as field_density
    field_brute_force       record: d c_0 ... c_d p k n T m S
                            value: alpha_P(S, T) at the prime P alone
                                   over p (inert or totally ramified,
                                   Z_p[theta] maximal) by exhaustive
                                   counting at the levels k - 1 and k (tiny
                                   cases only), or fail when they differ,
                                   when P is not alone over p or the count
                                   is beyond 2^24 matrices
 */

// The budgets of the field countings, beyond which a record gives fail: the
// operations of one level of field_density / field_counting
// (FieldCountingDensity), and the matrices listed by field_brute_force
// (FieldBruteForceDensity, the 2^24 of the task list above).
constexpr int64_t FIELD_COUNTING_BUDGET = int64_t(1) << 26;
constexpr int64_t FIELD_BRUTE_FORCE_MAX_COUNT = int64_t(1) << 24;

template <typename T> MyMatrix<T> ReadSquareMatrixEntries(std::istream &is, int m) {
  MyMatrix<T> S(m, m);
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < m; j++) {
      is >> S(i, j);
    }
  }
  return S;
}

/*
  The Gram matrices T and S of mass_ratio and full_rank_mass: those of even
  positive definite lattices, which the local densities by the Siegel
  series of Katsurada need (an odd S at the prime 2 gave a negative power
  of X and a crash).
 */
template <typename T>
void CheckEvenPositiveGram(MyMatrix<T> const &M, std::string const &name,
                           std::string const &task, std::string const &FileIn) {
  if (!IsSymmetricMatrix(M) || !IsEvenIntegralGram(M) ||
      !IsPositiveDefinite(M, std::cerr)) {
    std::cerr << "GENUS_LocalDensity: " << task << ", the Gram matrix " << name
              << " is not symmetric, even, integral and positive definite in "
              << FileIn << "\n";
    throw TerminalException{1};
  }
}

// A Gram matrix over K = Q(theta), given by deg matrices of n*n entries,
// G = sum_k theta^k G_k; the input must be symmetric and non-degenerate.
template <typename T>
FieldGram<T> ReadFieldGram(std::istream &is, int n, NumberField<T> const &K,
                           std::string const &FileIn) {
  int d = K.deg;
  if (n < 1) {
    std::cerr << "GENUS_LocalDensity: a Gram matrix over the field of "
              << "dimension " << n << " in " << FileIn << "\n";
    throw TerminalException{1};
  }
  FieldGram<T> G(n, K);
  for (int k = 0; k < d; k++) {
    MyMatrix<T> M = ReadSquareMatrixEntries<T>(is, n);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        G(i, j)[k] = M(i, j);
      }
    }
  }
  // the determinant of the regular representation, N_{K/Q}(det G)
  MyMatrix<T> R(n * d, n * d);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if (!EEqual(G(i, j), G(j, i), K)) {
        std::cerr << "GENUS_LocalDensity: a Gram matrix over the field is "
                  << "not symmetric in " << FileIn << "\n";
        throw TerminalException{1};
      }
      R.block(i * d, j * d, d, d) = EMulMatrix(G(i, j), K);
    }
  }
  if (DeterminantMat(R) == 0) {
    std::cerr << "GENUS_LocalDensity: a Gram matrix over the field is "
              << "degenerate in " << FileIn << "\n";
    throw TerminalException{1};
  }
  return G;
}

// The density alpha_P(S, T) is that of lattices: the entries of T and S
// are P-integral, and at a dyadic P their diagonal is in 2 O_P (T and S
// even, Q(x) = x^t T x / 2 integral).
template <typename T>
void CheckFieldGramAtPrime(FieldGram<T> const &G, PrimeIdealLocal<T> &P,
                           std::string const &name, std::string const &FileIn) {
  bool dyadic = (P.ell == 2);
  for (size_t i = 0; i < G.n; i++) {
    for (size_t j = 0; j < G.n; j++) {
      if (EIsZero(G(i, j), P.K)) {
        continue;
      }
      int v = LocalVal(G(i, j), P);
      if (v < 0) {
        std::cerr << "GENUS_LocalDensity: the Gram matrix " << name
                  << " is not integral at the prime over " << P.ell << " in "
                  << FileIn << "\n";
        throw TerminalException{1};
      }
      if (dyadic && i == j && v < P.e) {
        std::cerr << "GENUS_LocalDensity: the Gram matrix " << name
                  << " is not even at the dyadic prime in " << FileIn << "\n";
        throw TerminalException{1};
      }
    }
  }
}

// A field K and a prime p.
template <typename T, typename Tint> struct FieldAndPrime {
  NumberField<T> K;
  Tint p;
};

// The field of a record: d c_0 ... c_d, f monic and irreducible over Q,
// then the prime p.
template <typename T, typename Tint>
FieldAndPrime<T, Tint> ReadFieldAndPrime(std::istream &is,
                                         std::string const &FileIn) {
  int d;
  is >> d;
  if (d < 1) {
    std::cerr << "GENUS_LocalDensity: a field of degree " << d << " in "
              << FileIn << "\n";
    throw TerminalException{1};
  }
  PolyZ<Tint> f(d + 1);
  for (int k = 0; k <= d; k++) {
    std::string c;
    is >> c;
    f[k] = ParseCheckedScalar<Tint>(c, "a coefficient of the field polynomial");
  }
  if (f[d] != 1) {
    std::cerr << "GENUS_LocalDensity: the polynomial of the field is not "
              << "monic in " << FileIn << "\n";
    throw TerminalException{1};
  }
  if (!IsIrreducibleOverQ<T, Tint>(f)) {
    std::cerr << "GENUS_LocalDensity: the polynomial of the field is not "
              << "irreducible over Q in " << FileIn << "\n";
    throw TerminalException{1};
  }
  Tint p;
  is >> p;
  // the residue arithmetic modulo p is in machine integers (ResToSigned),
  // checked first since IsPrime divides up to the square root
  Tint p_max = UniversalScalarConversion<Tint, int64_t>(
      std::numeric_limits<int64_t>::max());
  if (p > p_max) {
    std::cerr << "GENUS_LocalDensity: the number " << p << " in " << FileIn
              << " is above 2^63, the field densities at such a prime "
              << "are not done\n";
    throw TerminalException{1};
  }
  if (p < 2 || !IsPrime(p)) {
    std::cerr << "GENUS_LocalDensity: " << p << " is not a prime in "
              << FileIn << "\n";
    throw TerminalException{1};
  }
  return {NumberFieldOfPolynomial<T>(f), p};
}

template <typename T> std::string PolynomialToGAP(UnivariatePolynomial<T> const &P) {
  std::ostringstream oss;
  oss << "[";
  for (size_t i = 0; i < P.coeff.size(); i++) {
    oss << (i > 0 ? ", " : "") << P.coeff[i];
  }
  oss << "]";
  return oss.str();
}

template <typename T, typename Tint>
void ProcessTask(std::string const &task, std::string const &FileIn,
                 std::ostream &os) {
  std::ifstream is(FileIn);
  if (!is.good()) {
    std::cerr << "GENUS_LocalDensity: cannot read " << FileIn << "\n";
    throw TerminalException{1};
  }
  size_t n_rec;
  is >> n_rec;
  // each value is written as soon as it is computed, so that a long run
  // that stops keeps what it has done
  size_t n_written = 0;
  auto emit = [&](std::string const &val) -> void {
    os << (n_written == 0 ? "return [" : ",\n") << val;
    os.flush();
    n_written++;
  };
  LocalDensityCache<T, Tint> cache;
  std::unordered_map<std::vector<T>, GenusDensityDataFull<T, Tint>> genus_data;
  FullRankOverlatticeCache<T, Tint> full_rank_cache;
  RootEmbeddingCache<Tint> root_cache;
  std::optional<RootMassSystem<Tint>> root_system;
  RootFreeMassCaches<T, Tint> root_free_caches;
  auto push = [&](T const &val) -> void {
    std::ostringstream oss;
    oss << val;
    emit(oss.str());
  };
  for (size_t i_rec = 0; i_rec < n_rec; i_rec++) {
    if (task == "bernoulli") {
      int k;
      is >> k;
      push(BernoulliNumbers<T>(k)[k]);
    } else if (task == "generalized_bernoulli") {
      int k;
      std::string D_s;
      is >> k >> D_s;
      push(GeneralizedBernoulli<T, Tint>(k, ParseCheckedScalar<Tint>(D_s, "the discriminant D")));
    } else if (task == "euler_value") {
      int n, m;
      Tint detS, detT;
      Tint p;
      is >> n >> m >> detS >> detT >> p;
      push(EulerValueAtPrime<T, Tint>(
          GoodPrimeEulerTerms<Tint>(n, m, detS, detT), p));
    } else if (task == "generic_part") {
      int n, m;
      Tint detS, detT;
      is >> n >> m >> detS >> detT;
      if (n - m < 1) {
        std::cerr << "GENUS_LocalDensity: generic_part needs n - m >= 1, got n="
                  << n << " m=" << m << "\n";
        throw TerminalException{1};
      }
      push(GenericDensityPart<T, Tint>(n, m, detS, detT));
    } else if (task == "siegel_series") {
      Tint p;
      int m;
      is >> p >> m;
      MyMatrix<T> S = ReadSquareMatrixEntries<T>(is, m);
      emit(
          PolynomialToGAP(SiegelSeriesPolynomial<T, Tint>(S, p, cache.siegel)));
    } else if (task == "rank_one_density") {
      Tint p;
      T a;
      int n;
      is >> p >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      is >> a;
      SiegelJordanBlocks<Tint> q = SiegelJordanBlocksOf<T, Tint>(Tg / T(2), p);
      push(RankOneDensity<T, Tint>(q, PadicFromRational<T, Tint>(a, p), cache.bad));
    } else if (task == "unit_chain") {
      Tint p;
      int n, m;
      is >> p >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      is >> m;
      MyMatrix<T> S = ReadSquareMatrixEntries<T>(is, m);
      std::optional<T> opt = UnitChainDensity<T, Tint>(
          S, OddDiagonalClasses<T, Tint>(Tg, p), p, cache.bad);
      if (opt) {
        push(*opt);
      } else {
        emit("fail");
      }
    } else if (task == "counting") {
      Tint p;
      int n, m;
      is >> p >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      is >> m;
      MyMatrix<T> S = ReadSquareMatrixEntries<T>(is, m);
      std::optional<T> opt = CountingDensity<T, Tint>(
          OddDiagonalClasses<T, Tint>(S, p), OddDiagonalClasses<T, Tint>(Tg, p),
          p, cache.bad);
      if (opt) {
        push(*opt);
      } else {
        emit("fail");
      }
    } else if (task == "reduction") {
      Tint p;
      int n, m;
      is >> p >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      is >> m;
      MyMatrix<T> S = ReadSquareMatrixEntries<T>(is, m);
      push(DensityOddDiagonal<T, Tint>(OddDiagonalClasses<T, Tint>(S, p),
                                 OddDiagonalClasses<T, Tint>(Tg, p), p,
                                 cache.bad));
    } else if (task == "overlattice") {
      Tint p;
      int n, m;
      is >> p >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      is >> m;
      MyMatrix<T> S = ReadSquareMatrixEntries<T>(is, m);
      std::optional<T> opt =
          OverlatticeDensity<T, Tint>(S, Tg, p, cache.siegel);
      if (opt) {
        push(*opt);
      } else {
        emit("fail");
      }
    } else if (task == "brute_force") {
      Tint p;
      int k, n, m;
      is >> p >> k >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      is >> m;
      MyMatrix<T> S = ReadSquareMatrixEntries<T>(is, m);
      std::optional<T> opt = BruteForceDensity<T, Tint>(S, Tg, p, k);
      if (opt) {
        push(*opt);
      } else {
        emit("fail");
      }
    } else if (task == "mass_ratio") {
      int n, m;
      is >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      is >> m;
      MyMatrix<T> S = ReadSquareMatrixEntries<T>(is, m);
      CheckEvenPositiveGram(Tg, "T", task, FileIn);
      CheckEvenPositiveGram(S, "S", task, FileIn);
      if (n - m < 1) {
        std::cerr << "GENUS_LocalDensity: mass_ratio needs n - m >= 1, got n="
                  << n << " m=" << m << "\n";
        throw TerminalException{1};
      }
      // the genus data is computed once per distinct T, as a sweep over the
      // root lattices of one genus would
      std::vector<T> key(Tg.data(), Tg.data() + n * n);
      auto iter = genus_data.find(key);
      if (iter == genus_data.end()) {
        iter = genus_data
                   .emplace(key, ComputeGenusDensityDataFull<T, Tint>(
                                     Tg, cache.siegel))
                   .first;
      }
      push(MassRatioFromDensitiesFull<T, Tint>(S, iter->second, cache));
    } else if (task == "root_embedding") {
      std::string nameR, nameT;
      is >> nameR >> nameT;
      Tint val = RootEmbeddingNumber<Tint>(ParseAdeType(nameR),
                                           ParseAdeType(nameT), root_cache);
      std::ostringstream oss;
      oss << val;
      emit(oss.str());
    } else if (task == "root_free_mass") {
      int n;
      is >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      if (!root_system || root_system->max_rank < n) {
        root_system = BuildRootMassSystem<Tint>(n, root_cache);
      }
      RootFreeMassResult<T> res =
          ComputeRootFreeMass<T, Tint>(Tg, *root_system, root_free_caches);
      std::ostringstream oss;
      oss << "[" << res.mass << ", " << res.x0 << ", [";
      bool first = true;
      for (size_t i = 0; i < res.x.size(); i++) {
        if (res.x[i] != 0) {
          if (!first) {
            oss << ", ";
          }
          first = false;
          oss << "[\"" << AdeTypeName(root_system->types[i]) << "\", "
              << res.x[i] << "]";
        }
      }
      oss << "]]";
      emit(oss.str());
    } else if (task == "two_adic_symbol") {
      int n;
      is >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      auto to_gap = [](std::vector<TwoAdicComponent> const &sym) {
        std::ostringstream oss;
        oss << "[";
        for (size_t i = 0; i < sym.size(); i++) {
          if (i > 0) {
            oss << ", ";
          }
          oss << "[" << sym[i].scale << ", " << sym[i].rank << ", "
              << sym[i].sign << ", " << sym[i].type << ", " << sym[i].oddity
              << "]";
        }
        oss << "]";
        return oss.str();
      };
      std::vector<TwoAdicComponent> raw = TwoAdicSymbolRaw<T, Tint>(Tg);
      int v_det = RationalValuation(DeterminantMat(Tg), 2);
      std::optional<std::vector<int>> key =
          LocalSymbolKeyModular(UniversalMatrixConversion<Tint, T>(Tg), Tint(2), v_det);
      std::vector<TwoAdicComponent> modular;
      if (key) {
        for (size_t i = 0; i + 4 < key->size(); i += 5) {
          modular.push_back({(*key)[i], (*key)[i + 1], (*key)[i + 2],
                             (*key)[i + 3], (*key)[i + 4]});
        }
      }
      emit("[" + to_gap(raw) + ", " + to_gap(CanonicalTwoAdicReduction(raw)) +
           ", " + to_gap(modular) + "]");
    } else if (task == "genus_mass") {
      int n;
      is >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      push(GenusMass<T, Tint>(Tg));
    } else if (task == "full_rank_mass") {
      int n;
      is >> n;
      MyMatrix<T> Tg = ReadSquareMatrixEntries<T>(is, n);
      MyMatrix<T> S = ReadSquareMatrixEntries<T>(is, n);
      CheckEvenPositiveGram(Tg, "T", task, FileIn);
      CheckEvenPositiveGram(S, "S", task, FileIn);
      push(FullRankRepresentationMass<T, Tint>(S, Tg, full_rank_cache));
    } else if (task == "field_density" || task == "field_counting") {
      auto [K, p] = ReadFieldAndPrime<T, Tint>(is, FileIn);
      size_t i_fac;
      int n, m;
      is >> i_fac >> n;
      FieldGram<T> Tg = ReadFieldGram<T>(is, n, K, FileIn);
      is >> m;
      FieldGram<T> S = ReadFieldGram<T>(is, m, K, FileIn);
      std::vector<PolyQFactor> fac = FieldPrimeFactors(K.Phi, p);
      if (i_fac >= fac.size()) {
        std::cerr << "GENUS_LocalDensity: there are " << fac.size()
                  << " primes over " << p << ", not " << i_fac + 1 << "\n";
        throw TerminalException{1};
      }
      std::optional<PrimeIdealLocal<T>> P = FieldPrime(K, fac, i_fac, p);
      std::optional<T> val;
      if (P) {
        CheckFieldGramAtPrime(Tg, *P, "T", FileIn);
        CheckFieldGramAtPrime(S, *P, "S", FileIn);
        if (p != 2 && task == "field_density") {
          val = FieldOddDensity(S, Tg, *P);
        } else {
          val = FieldCountingDensity(S, Tg, *P, fac, i_fac, FIELD_COUNTING_BUDGET);
        }
      }
      if (val) {
        push(*val);
      } else {
        emit("fail");
      }
    } else if (task == "field_brute_force") {
      auto [K, p] = ReadFieldAndPrime<T, Tint>(is, FileIn);
      int k, n, m;
      is >> k >> n;
      if (k < 1) {
        std::cerr << "GENUS_LocalDensity: field_brute_force needs k >= 1\n";
        throw TerminalException{1};
      }
      FieldGram<T> Tg = ReadFieldGram<T>(is, n, K, FileIn);
      is >> m;
      FieldGram<T> S = ReadFieldGram<T>(is, m, K, FileIn);
      std::vector<PolyQFactor> fac = FieldPrimeFactors(K.Phi, p);
      if (fac.size() == 1) {
        std::optional<PrimeIdealLocal<T>> P = FieldPrime(K, fac, 0, p);
        if (P) {
          CheckFieldGramAtPrime(Tg, *P, "T", FileIn);
          CheckFieldGramAtPrime(S, *P, "S", FileIn);
        }
      }
      std::optional<T> opt =
          FieldBruteForceDensity(S, Tg, K, p, k, FIELD_BRUTE_FORCE_MAX_COUNT);
      if (opt) {
        push(*opt);
      } else {
        emit("fail");
      }
    } else if (task == "alpha_unimodular") {
      Tint p;
      int k, xi_T, m;
      is >> p >> k >> xi_T >> m;
      MyMatrix<T> S = ReadSquareMatrixEntries<T>(is, m);
      push(AlphaUnimodularTarget<T, Tint>(S, p, k, xi_T, cache.siegel));
    } else {
      std::cerr << "GENUS_LocalDensity: unknown task " << task << "\n";
      throw TerminalException{1};
    }
    if (!is.good() && !is.eof()) {
      std::cerr << "GENUS_LocalDensity: malformed record " << i_rec
                << " in " << FileIn << "\n";
      throw TerminalException{1};
    }
  }
  if (n_written == 0) {
    os << "return [";
  }
  os << "];\n";
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string task;
    std::string FileIn;
    auto make_dispatch = [&](std::ostream &os) -> ArithmeticDispatch {
      ArithmeticDispatch dispatch;
      add_rational_integer_arithmetics_by_library<false>(
          dispatch, [&]<typename T, typename Tint>() -> void {
            ProcessTask<T, Tint>(task, FileIn, os);
          });
      return dispatch;
    };
    if (argc != 5) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "GENUS_LocalDensity [arith] [task] [FileIn] [FileOut]\n";
      std::cerr << "\n";
      std::cerr << "arith values:\n";
      make_dispatch(std::cerr).print_descriptions(std::cerr);
      std::cerr << "\n";
      std::cerr << "task values (FileIn: a count, then that many records):\n";
      std::cerr << "  bernoulli              records: k\n";
      std::cerr << "  generalized_bernoulli  records: k D\n";
      std::cerr << "  euler_value            records: n m detS detT p\n";
      std::cerr << "  generic_part           records: n m detS detT\n";
      std::cerr << "  siegel_series          records: p m S (m*m entries)\n";
      std::cerr << "  alpha_unimodular       records: p k xi_T m S\n";
      std::cerr << "  rank_one_density       records: p n T a\n";
      std::cerr << "  unit_chain             records: p n T m S\n";
      std::cerr << "  counting               records: p n T m S\n";
      std::cerr << "  reduction              records: p n T m S\n";
      std::cerr << "  overlattice            records: p n T m S\n";
      std::cerr << "  brute_force            records: p k n T m S\n";
      std::cerr << "  mass_ratio             records: n T m S\n";
      std::cerr << "  root_embedding         records: R T\n";
      std::cerr << "  root_free_mass         records: n T\n";
      std::cerr << "  two_adic_symbol        records: n T\n";
      std::cerr << "  genus_mass             records: n T\n";
      std::cerr << "  full_rank_mass         records: n T S\n";
      std::cerr << "  field_density          records: d c_0 ... c_d p i n T m S\n";
      std::cerr << "  field_counting         records: d c_0 ... c_d p i n T m S\n";
      std::cerr << "  field_brute_force      records: d c_0 ... c_d p k n T m S\n";
      std::cerr << "FileOut: a GAP list, or stdout / stderr\n";
      return -1;
    }
    std::string arith = argv[1];
    task = argv[2];
    FileIn = argv[3];
    std::string FileOut = argv[4];
    auto f = [&](std::ostream &os) -> void {
      make_dispatch(os).run(arith);
    };
    FILE_PrintStderrStdoutFile(FileOut, f);
    std::cerr << "Normal termination of GENUS_LocalDensity\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_LocalDensity\n";
    exit(e.eVal);
  }
  runtime(time);
}
