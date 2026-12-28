// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANENUMERATION_H_
#define SRC_GENERA_HERMITIANENUMERATION_H_

// clang-format off
#include "PrimeSets.h"
#include "GenusEnumeration.h"
#include "HermitianGenusSeed.h"
#include "MassAbelianHermitian.h"
#include "CyclotomicArithmetic.h"
#include "ScalarAbelianField.h"
#include "LatticeStabEquiCan.h"
#include "ClassicLLL.h"
#include "Namelist.h"
#include "ScalarNumberField_parsing.h"
#include <algorithm>
#include <functional>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_HERMITIAN_ENUMERATION
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_HERMITIAN_ENUMERATION
#endif

/*
  The enumeration of a genus of positive definite lattices over the order
  O_E of a number field with an involution (NumberFieldOrder.h): Hermitian
  lattices over a CM field, quadratic lattices over a totally real field.
  The seed is that of HermitianGenusSeed.h or a lattice given as input, the
  neighbors are those of OrderLatticeNeighbor.h, and the enumeration is the
  engine of the Z-lattices, GenusEnumeration.h, on the lattices over O_E
  (GenusOrderData there), with its schedules, its Hecke bookkeeping and
  its random walk (OrderEnumOptions).

  A class is kept by a canonical basis: the canonical form of the pair
  (G, G Omega^T) of the trace form and the multiplication by theta (an
  E-linear map preserving Tr h preserves h), on the LLL-reduced lattice. Its
  automorphism group is that of the same pair, the unitary group U(L) (the
  orthogonal group for the identity), whose order enters the mass sum
  1 / |U(L)|.

  A class is expanded at a prime P of O_E where it is unimodular: one
  neighbor computation per orbit of U(L) on the lines of L / C L, the
  automorphisms being O_E-linear so that they preserve C L. The neighbor
  primes are the primes of E above the rational primes where the seed is
  unimodular, by increasing norm N(P) (NeighborPrimeSchedule). The neighbor
  graphs of several primes connect the genus when their classes generate
  the relevant quotient of the class group, which the mass certifies: the
  enumeration is complete exactly when the sum of the 1 / |U(L)| reaches
  the mass of the genus.

  References:
  - M. Kneser, Klassenzahlen definiter quadratischer Formen, Arch. Math. 8
    (1957), 241-250. (the neighbor method)
  - A. Schiemann, Classification of Hermitian forms with the neighbour method,
    J. Symbolic Comput. 26 (1998), 487-508. (the Hermitian neighbors)
  - A. K. Lenstra, H. W. Lenstra and L. Lovász, Factoring polynomials with
    rational coefficients, Math. Ann. 261 (1982), 515-534. (the LLL reduction)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language, ISSAC
    2017, 157-164. (the choice of the neighbor primes)
 */

/*
  The abelian CM field E fixed by H in Q(zeta_n) as Q(theta): theta =
  Tr_{Q(zeta_n)/E}(beta) for beta = zeta^k (then zeta + zeta^k, ...) taken
  when its conjugates, the sigma_c(theta) for the cosets c of H, are
  distinct; its minimal polynomial is prod_c (x - sigma_c(theta)), computed
  in Q(zeta_n), and its conjugate sigma_{-1}(theta) is written on the powers
  of theta. With this field the mass of the genus is exact
  (HermitianMassAbelianLattice of MassAbelianHermitian.h).
 */
template <typename T>
NumberField<T> NumberFieldOfAbelianCM(AbelianField const &F) {
  int64_t n = F.n;
  NumberField<T> Z = NumberFieldCyclotomic<T>(n);
  // the coset representatives of H in (Z/n)^*
  std::vector<int64_t> reps;
  std::set<int64_t> covered;
  for (int64_t c = 1; c < std::max<int64_t>(n, 2); c++) {
    if (std::gcd(c, n) != 1 || covered.count(c % n)) {
      continue;
    }
    reps.push_back(c);
    for (int64_t h : F.H) {
      covered.insert((c * h) % n);
    }
  }
  int deg = UniversalScalarConversion<int, size_t>(reps.size());
  // sigma_c(Tr(beta)) for beta = sum_k b_k zeta^k
  auto conjugate = [&](std::vector<int64_t> const &beta, int64_t c) -> ElemE<T> {
    ElemE<T> x = EZero(Z);
    for (int64_t h : F.H) {
      for (size_t k = 0; k < beta.size(); k++) {
        if (beta[k] != 0) {
          x = EAdd(x, EScale(UniversalScalarConversion<T, int64_t>(beta[k]), EZetaPower(UniversalScalarConversion<int64_t, size_t>(k) * c * h, Z), Z), Z);
        }
      }
    }
    return x;
  };
  for (int64_t trial = 1; trial < 4 * n + 4; trial++) {
    std::vector<int64_t> beta(n, 0);
    if (trial < n) {
      beta[trial] = 1;
    } else {
      beta[1] = 1;
      beta[(trial % (n - 1)) + 1] += 1 + trial / n;
    }
    std::vector<ElemE<T>> l_conj;
    for (int64_t c : reps) {
      l_conj.push_back(conjugate(beta, c));
    }
    bool distinct = true;
    for (int i = 0; i < deg && distinct; i++) {
      for (int j = i + 1; j < deg && distinct; j++) {
        distinct = !EEqual(l_conj[i], l_conj[j], Z);
      }
    }
    if (!distinct) {
      continue;
    }
    // prod_c (x - theta_c), coefficients in Q(zeta_n)
    std::vector<ElemE<T>> poly{EOne(Z)};
    for (auto const &tc : l_conj) {
      std::vector<ElemE<T>> next(poly.size() + 1, EZero(Z));
      for (size_t k = 0; k < poly.size(); k++) {
        next[k + 1] = EAdd(next[k + 1], poly[k], Z);
        next[k] = ESub(next[k], EMul(poly[k], tc, Z), Z);
      }
      poly = next;
    }
    PolyZ<typename NumberField<T>::Tint> Phi;
    for (auto const &c : poly) {
#ifdef SANITY_CHECK_HERMITIAN_ENUMERATION
      for (int k = 1; k < Z.deg; k++) {
        if (c[k] != 0) {
          std::cerr << "HERMENUM: the minimal polynomial is not rational\n";
          throw TerminalException{1};
        }
      }
      if (!IsInteger(c[0])) {
        std::cerr << "HERMENUM: the minimal polynomial is not integral\n";
        throw TerminalException{1};
      }
#endif
      Phi.push_back(UniversalScalarConversion<typename NumberField<T>::Tint, T>(c[0]));
    }
    // sigma_{-1}(theta) on the powers of theta
    ElemE<T> theta = l_conj[0];
    MyMatrix<T> Pow(deg, Z.deg);
    ElemE<T> pw = EOne(Z);
    for (int k = 0; k < deg; k++) {
      for (int j = 0; j < Z.deg; j++) {
        Pow(k, j) = pw[j];
      }
      pw = EMul(pw, theta, Z);
    }
    ElemE<T> cth = conjugate(beta, n - 1);
    MyVector<T> v(Z.deg);
    for (int j = 0; j < Z.deg; j++) {
      v(j) = cth[j];
    }
    std::optional<MyVector<T>> sol = SolutionMat(Pow, v);
#ifdef SANITY_CHECK_HERMITIAN_ENUMERATION
    if (!sol) {
      std::cerr << "HERMENUM: the conjugate is not in Q(theta)\n";
      throw TerminalException{1};
    }
#endif
    ElemE<T> conj(deg, T(0));
    for (int k = 0; k < deg; k++) {
      conj[k] = (*sol)(k);
    }
    return NumberFieldOfPolynomial<T>(Phi, conj);
  }
#ifdef SANITY_CHECK_HERMITIAN_ENUMERATION
  std::cerr << "HERMENUM: no generator of the fixed field found\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

/*
  The field of a namelist block (GENUS_HermitianEnumerate,
  GENUS_HermitianGenera): AbelianConductor and AbelianGenerators, or
  FieldPolynomial and FieldConjugate. The error message, for the program to
  report, when the input is not valid.
 */
template <typename T> struct HermFieldInput {
  NumberField<T> K;
  std::optional<AbelianField> opt_F;
};

template <typename T>
std::optional<HermFieldInput<T>> HermFieldFromBlock(SingleBlock const &B,
                                                    std::string &error) {
  HermFieldInput<T> res;
  int conductor = B.get_int("AbelianConductor");
  if (conductor > 0) {
    std::vector<int64_t> gens;
    for (int g : B.get_list_int("AbelianGenerators")) {
      gens.push_back(g);
    }
    std::optional<std::string> field_error =
        AbelianCMFieldError(conductor, gens);
    if (field_error) {
      error = "AbelianConductor and AbelianGenerators: " + *field_error;
      return {};
    }
    res.opt_F = MakeAbelianCMField(conductor, gens);
    res.K = NumberFieldOfAbelianCM<T>(*res.opt_F);
    return res;
  }
  std::vector<std::string> l_poly;
  for (int c : B.get_list_int("FieldPolynomial")) {
    l_poly.push_back(std::to_string(c));
  }
  std::vector<std::string> l_conj = B.get_list_string("FieldConjugate");
  // the degree d: d + 1 coefficients of the polynomial, d of the conjugate
  if (l_poly.size() < 2 || l_conj.size() + 1 != l_poly.size()) {
    error = "the field is given by AbelianConductor or by FieldPolynomial "
            "and FieldConjugate (" + std::to_string(l_poly.size()) +
            " and " + std::to_string(l_conj.size()) + " coefficients)";
    return {};
  }
  res.K = ParseNumberField<T>(l_poly, l_conj, "FieldPolynomial and FieldConjugate");
  return res;
}

/*
  The method of an enumeration over an order (GENUS_HermitianEnumerate,
  GENUS_QuadraticEnumerate): the schedule (iterate, random_walk or
  out_prime at the first neighbor prime), the order of the expansions, the
  Hecke bookkeeping, the random walk and the time limit of
  GenusEnumeration.h, and the largest rational prime under the neighbor
  primes. The defaults are the former enumeration of this header: every
  class expanded at each prime in turn, by increasing norm.
 */
template <typename Tint> struct OrderEnumOptions {
  Tint max_prime = Tint(100);
  NeighborStrategy strategy = NeighborStrategy::Iterate;
  GenusOrderOptions order{GenusExpansionOrder::Creation, 1, 1};
  bool hecke = false;
  GenusRandomWalkOptions<Tint> rw;
  int max_runtime_second = 0;
};

// The METHOD block of the programs enumerating over an order, read by
// ReadOrderEnumOptions.
inline SingleBlock OrderEnumMethodBlock() {
  std::map<std::string, std::string> ListIntValues_doc;
  std::map<std::string, std::string> ListStringValues_doc;
  std::map<std::string, std::string> ListBoolValues_doc;
  ListIntValues_doc["max_prime"] = "Default: 100\n\
The largest rational prime under the neighbor primes";
  ListStringValues_doc["strategy"] = "Default: iterate\n\
iterate: every class expanded at each neighbor prime in turn, by\n\
increasing norm; random_walk: random neighbors at the first neighbor prime\n\
before the full expansions (GenusEnumeration.h); out_prime: the first\n\
neighbor prime only";
  ListStringValues_doc["order"] = "Default: creation\n\
The order of the expansions at a prime: creation, deficit, aut or mixed\n\
(GenusExpansionOrder of GenusEnumeration.h); deficit and mixed switch the\n\
Hecke bookkeeping on, which is not done at a split prime";
  ListBoolValues_doc["hecke"] = "Default: F\n\
The Hecke bookkeeping: the expansions whose neighbors are all known are\n\
skipped (not at a split prime)";
  ListIntValues_doc["seed"] = "Default: 1\n\
The seed of the random walk";
  ListIntValues_doc["max_runtime_second"] = "Default: 0\n\
The time limit in seconds, 0 for none: the classes found then are the\n\
result, not complete";
  SingleBlock BlockMETHOD;
  BlockMETHOD.setListIntValues_doc(ListIntValues_doc);
  BlockMETHOD.setListStringValues_doc(ListStringValues_doc);
  BlockMETHOD.setListBoolValues_doc(ListBoolValues_doc);
  return BlockMETHOD;
}

// The options of OrderEnumMethodBlock, or nothing with the reason in error
// (an input to report).
template <typename Tint>
std::optional<OrderEnumOptions<Tint>>
ReadOrderEnumOptions(SingleBlock const &B, std::string &error) {
  OrderEnumOptions<Tint> opt;
  opt.max_prime = UniversalScalarConversion<Tint, int>(B.get_int("max_prime"));
  std::string strat = B.get_string("strategy");
  if (strat == "iterate") {
    opt.strategy = NeighborStrategy::Iterate;
  } else if (strat == "random_walk") {
    opt.strategy = NeighborStrategy::RandomWalk;
  } else if (strat == "out_prime") {
    opt.strategy = NeighborStrategy::OutPrime;
  } else {
    error = "the strategy " + strat + " is not iterate, random_walk or out_prime";
    return {};
  }
  std::string order = B.get_string("order");
  if (order == "creation") {
    opt.order.order = GenusExpansionOrder::Creation;
  } else if (order == "deficit") {
    opt.order.order = GenusExpansionOrder::Deficit;
  } else if (order == "aut") {
    opt.order.order = GenusExpansionOrder::Aut;
  } else if (order == "mixed") {
    opt.order.order = GenusExpansionOrder::Mixed;
  } else {
    error = "the order " + order + " is not creation, deficit, aut or mixed";
    return {};
  }
  opt.hecke = B.get_bool("hecke");
  int seed = B.get_int("seed");
  int max_runtime = B.get_int("max_runtime_second");
  if (seed < 0 || max_runtime < 0) {
    error = "seed and max_runtime_second must be nonnegative";
    return {};
  }
  opt.rw.seed = UniversalScalarConversion<uint64_t, int>(seed);
  opt.max_runtime_second = max_runtime;
  return opt;
}

template <typename T, typename Tint> struct HermEnumClass {
  // the canonical basis, rows in the coordinates of the ambient space
  MyMatrix<T> basis;
  mpz_class aut_order;
  // the generators of U(L) on the coordinates of basis
  std::vector<MyMatrix<Tint>> l_gen;
};

template <typename T, typename Tint> struct HermEnumResult {
  std::vector<HermEnumClass<T, Tint>> l_class;
  T mass;
  std::optional<T> target_mass;
  bool complete = false;
  std::vector<Tint> primes_used;
  bool stopped_by_runtime = false;
};

/*
  The enumeration of the genus of the seed by the engine of
  GenusEnumeration.h on the lattices over ord (GenusOrderData). Without a
  target mass the enumeration is not complete: it goes on to the last
  neighbor prime under max_prime.
 */
template <typename T, typename Tint, typename Tgroup>
HermEnumResult<T, Tint>
HermitianEnumeration(NumberFieldOrder<T, Tint> const &ord,
                     HermSeed<T, Tint> const &seed,
                     std::optional<T> const &target_mass,
                     OrderEnumOptions<Tint> const &opt, std::ostream &os) {
  using TintGroup = typename Tgroup::Tint;
  using Tmass = typename GenusEnumerationResult<T, Tint, Tgroup>::Tmass;
  RealifiedRing<T, Tint> const &ring = seed.ring;
  GenusOrderData<T, Tint> od(ord, ring, seed.basis, opt.max_prime);
#ifdef SANITY_CHECK_HERMITIAN_ENUMERATION
  // The primes of the determinant, where the neighbors at the other primes
  // do not change the lattice: every class has the local symbols of the
  // seed there, and so at the dyadic primes of a quadratic lattice, where
  // no neighbors are taken. A neighbor has the local symbols of its lattice
  // at the primes above its ell.
  OrderLattice<T, Tint> L_seed = OrderLatticeOfBasis(ord, ring, seed.basis);
  std::vector<std::vector<PrimeIdeal<Tint>>> l_bad_prime;
  for (Tint const &ell : OddPrimeDivisors(T_abs(DeterminantMat(L_seed.G)))) {
    l_bad_prime.push_back(PrimeIdealsAbove(ord, ell));
  }
  {
    std::vector<PrimeIdeal<Tint>> l_two = PrimeIdealsAbove(ord, Tint(2));
    if (l_two[0].type == PrimeIdealType::Trivial) {
      l_bad_prime.push_back(l_two);
    }
  }
  od.f_check_class = [&](OrderLattice<T, Tint> const &L_new) -> void {
    for (auto const &l_prime : l_bad_prime) {
      if (!HermSameLocalSymbolsAbove(L_seed, L_new, l_prime)) {
        std::cerr << "HERMENUM: a class has not the local symbols of the "
                     "seed at the primes above "
                  << l_prime[0].ell << "\n";
        throw TerminalException{1};
      }
    }
  };
  od.f_check_neighbor = [&](OrderLattice<T, Tint> const &L,
                            OrderLattice<T, Tint> const &Ln,
                            std::vector<PrimeIdeal<Tint>> const &l_prime) -> void {
    if (!HermSameLocalSymbolsAbove(L, Ln, l_prime)) {
      std::cerr << "HERMENUM: a neighbor at a prime above " << l_prime[0].ell
                << " is not in the genus\n";
      throw TerminalException{1};
    }
  };
#endif
  Tmass total_mass(0);
  if (target_mass) {
    total_mass = UniversalScalarConversion<Tmass, T>(*target_mass);
  }
  GenusMethods methods;
  int n = seed.basis.rows();
  GenusEnumerationState<T, Tint, Tgroup> state(n, methods, total_mass,
                                               opt.hecke, opt.order, os);
  state.order_data = std::ref(od);
  state.max_runtime_second = opt.max_runtime_second;
  state.stop.use_mass = target_mass.has_value();
  state.result.use_mass = target_mass.has_value();
  (void)state.insert_basis(seed.basis);
  if (opt.strategy == NeighborStrategy::OutPrime) {
    std::optional<Tint> opt_ell = od.schedule.ell_of(0);
    if (opt_ell) {
      GenusEnumerationOutPrime(state, *opt_ell);
    }
  } else if (opt.strategy == NeighborStrategy::RandomWalk) {
    GenusEnumerationRandomWalk(state, opt.rw);
  } else {
#ifdef SANITY_CHECK_HERMITIAN_ENUMERATION
    if (opt.strategy != NeighborStrategy::Iterate) {
      std::cerr << "HERMENUM: the strategy is not out_prime, iterate or "
                   "random_walk\n";
      throw TerminalException{1};
    }
#endif
    GenusEnumerationIterate(state);
  }
  GenusEnumerationResult<T, Tint, Tgroup> const &gres = state.result;
  HermEnumResult<T, Tint> res;
  for (size_t i = 0; i < gres.ListBasis.size(); i++) {
    HermEnumClass<T, Tint> cl;
    cl.basis = gres.ListBasis[i];
    cl.aut_order = UniversalScalarConversion<mpz_class, TintGroup>(gres.ListAutOrder[i]);
    cl.l_gen = state.ListAutInfo[i].ListGenMat;
    res.l_class.push_back(std::move(cl));
  }
  res.mass = UniversalScalarConversion<T, Tmass>(gres.accumulated_mass);
  res.target_mass = target_mass;
  res.complete = target_mass.has_value() && state.is_mass_closed();
  res.primes_used = gres.ListPrimeUsed;
  res.stopped_by_runtime = gres.stopped_by_runtime;
#ifdef DEBUG_HERMITIAN_ENUMERATION
  os << "HERMENUM: " << res.l_class.size() << " classes, mass " << res.mass
     << ", " << gres.n_neighbor_full << " neighbors, "
     << gres.n_expansion_skipped << " expansions skipped\n";
#endif
  return res;
}

/*
  The classes of an enumeration in the CPP format, the input of
  GENUS_MPI_AlgebraicModularForms (Ring = Hermitian or Quadratic): deg, the
  coefficients of the polynomial of theta, those of its image by the
  involution; m and the deg matrices h_k (h = sum_k theta^k h_k); the
  number of classes and their bases (n x n, rows in the ambient space).
 */
template <typename T, typename Tint>
void WriteOrderClassesCPP(std::ostream &os, NumberField<T> const &K,
                          std::vector<MyMatrix<T>> const &h,
                          HermEnumResult<T, Tint> const &res) {
  os << K.deg << "\n";
  for (size_t k = 0; k < K.Phi.size(); k++) {
    os << (k > 0 ? " " : "") << K.Phi[k];
  }
  os << "\n";
  for (int k = 0; k < K.deg; k++) {
    os << (k > 0 ? " " : "") << K.conj.theta_image[k];
  }
  os << "\n" << h[0].rows() << "\n";
  for (auto const &hk : h) {
    WriteMatrix(os, hk);
  }
  os << res.l_class.size() << "\n";
  for (auto const &cl : res.l_class) {
    WriteMatrix(os, cl.basis);
  }
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANENUMERATION_H_
// clang-format on
