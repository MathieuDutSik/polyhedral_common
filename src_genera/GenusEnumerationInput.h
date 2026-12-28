// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_GENUSENUMERATIONINPUT_H_
#define SRC_GENERA_GENUSENUMERATIONINPUT_H_

// clang-format off
#include "GenusEnumeration.h"
#include "GenusEnumeration_parsing.h"
#include "GenusSymbol_parsing.h"
#include "LocalDensity.h"
#include "MassGenus.h"
#include "GenusEnumerationOdd.h"
#include "GenusSymbol.h"
#include "GenusSpinor.h"
#include <optional>
#include <string>
#include <vector>
// clang-format on

/*
  The input of an enumeration, shared by GENUS_Enumerate and
  GENUS_MPI_Enumerate: the genus from its symbol, a seed built from it,
  the mass, the spinor genera of the enumerated genus and, from them, the
  prime of out_prime and the jump primes of two_plus_jumps. Every step is
  deterministic, so all the processes of the MPI program compute the same
  input.

  References:
  - J. H. Conway and N. J. A. Sloane, Sphere Packings, Lattices and Groups,
    3rd ed., Grundlehren 290, Springer, 1999. (Chapter 15, Sections 7.7-7.8:
    the existence and the genus symbol; Section 9: the spinor genera)
  - J. H. Conway and N. J. A. Sloane, Low-dimensional lattices. IV. The mass
    formula, Proc. Roy. Soc. London Ser. A 419 (1988), 259-286. (the mass)
  - M. Kneser, Klassenzahlen definiter quadratischer Formen, Arch. Math. 8
    (1957), 241-250. (the neighbours)
  - M. Kneser, Klassenzahlen indefiniter quadratischer Formen in drei oder
    mehr Veränderlichen, Arch. Math. 7 (1956), 323-332. (the spinor genera)
 */
template <typename T, typename Tint, typename Tgroup>
struct GenusEnumerationInput {
  using Tmass = typename GenusEnumerationResult<T, Tint, Tgroup>::Tmass;
  GenusSpec<Tint> spec;
  std::string symbol;
  std::vector<MyMatrix<T>> ListSeed;
  Tmass TotalMass;
  Tint prime;
  bool even;
  // the number of spinor genera of the enumerated genus, known in rank >= 3
  std::optional<size_t> n_spinor_genera;
  // out_prime with prime = 0 and several spinor genera: whether a prime
  // connecting them was found and taken
  std::optional<bool> out_prime_connects;
  std::string OutFormat;
  std::string OutFile;
  int max_runtime_second;
};

/*
  The bounds of the searches of ReadGenusEnumerationInput among the odd
  primes. For out_prime, a prime connecting the spinor genera: when none is
  below the bound, the enumeration with one seed and one prime is reported
  incomplete. For the jump primes, primes whose classes Delta(l) generate
  the group of the spinor genera: every class is that of a positive
  density of primes, so the bound is only a safety net, far beyond the
  primes at which a genus can be enumerated.
 */
int const GENUS_CONNECTING_PRIME_SEARCH_BOUND = 1000;
int const GENUS_JUMP_PRIME_SEARCH_BOUND = 100000;

// The output formats of WriteGenusEnumerationResult.
inline bool IsGenusEnumerationOutFormat(std::string const &OutFormat) {
  return OutFormat == "GAP" || OutFormat == "CPP" || OutFormat == "Summary";
}

template <typename T, typename Tint, typename Tgroup>
GenusEnumerationInput<T, Tint, Tgroup>
ReadGenusEnumerationInput(FullNamelist const &eFull, std::ostream &os) {
  SingleBlock const &BlockDATA = eFull.get_block("DATA");
  SingleBlock const &BlockSYSTEM = eFull.get_block("SYSTEM");
  std::string GenusSymbolStr = BlockDATA.get_string("GenusSymbol");
  std::string OutFormat = BlockSYSTEM.get_string("OutFormat");
  std::string OutFile = BlockSYSTEM.get_string("OutFile");
  int max_runtime_second = BlockSYSTEM.get_int("max_runtime_second");
  if (!IsGenusEnumerationOutFormat(OutFormat)) {
    std::cerr << "GENUS_Enumerate: OutFormat = " << OutFormat
              << " is not GAP, CPP or Summary\n";
    throw TerminalException{1};
  }
  GenusSpec<Tint> spec = ReadGenusSpec<Tint>(eFull);
  // The input is the genus, as a symbol (GenusSymbol.h); a lattice is
  // turned into its symbol by GENUS_GetGenusFromLattice. The seed is built
  // from the symbol, in mpq_class / mpz_class whatever T is.
  if (GenusSymbolStr == "unset") {
    std::cerr << "GENUS_Enumerate: GenusSymbol is needed (GENUS_"
                 "GetGenusFromLattice gives the symbol of a lattice)\n";
    throw TerminalException{1};
  }
  GenusSymbol<mpz_class> symbol = ParseGenusSymbol<mpz_class>(GenusSymbolStr);
  if (symbol.n_minus > 0) {
    std::cerr << "GENUS_Enumerate: the genus " << GenusSymbolStr
              << " is not positive definite, only those are enumerated\n";
    throw TerminalException{1};
  }
  MyMatrix<mpq_class> Seed =
      GenusSymbolRepresentative<mpq_class, mpz_class>(symbol, os);
  std::vector<MyMatrix<T>> ListSeed{UniversalMatrixConversion<T, mpq_class>(Seed)};
  // A sum of 1 / |Aut(L)|, so a fraction over the type the groups count
  // with, which has nothing to do with the type of the Gram matrices.
  using Tmass = typename GenusEnumerationResult<T, Tint, Tgroup>::Tmass;
  int rank = symbol.rank;
  T det = DeterminantMat(ListSeed[0]);
  // Even genera are enumerated directly; odd ones through the genus of the
  // even sublattices (GenusEnumerationOdd.h).
  bool even = symbol.even;
  // The mass, computed from the first seed by the mass formula of Conway
  // and Sloane (MassGenus.h); the enumeration stops when sum 1/|Aut|
  // reaches it, and that equality certifies completeness. Tmass is
  // mpq_class, the type GenusMass computes in. The genus of an odd L has the
  // classes, automorphism groups and mass of the genus of L(2), which is
  // even.
  MyMatrix<mpq_class> GramMass =
      UniversalMatrixConversion<mpq_class, T>(ListSeed[0]);
  if (!even) {
    GramMass *= mpq_class(2);
  }
  Tmass TotalMass = GenusMass<mpq_class, mpz_class>(GramMass);
  // The spinor genera of the enumerated genus (GenusSpinor.h). For odd
  // seeds the enumerated genus is that of the even sublattices, of
  // determinant 4 det. The rank must be at least 3 for Kneser's theorem.
  T det_enum = even ? det : T(4) * det;
  auto divides_det = [&](Tint const &l) -> bool {
    return ResInt(det_enum, UniversalScalarConversion<T, Tint>(l)) == T(0);
  };
  // the spinor genera are computed in mpz_class
  auto to_mpz = [](Tint const &l) -> mpz_class {
    return UniversalScalarConversion<mpz_class, Tint>(l);
  };
  std::optional<SpinorGenusData<mpz_class>> spinor;
  if (rank >= 3) {
    MyMatrix<mpq_class> G_enum = UniversalMatrixConversion<mpq_class, T>(
        even ? ListSeed[0] : EvenSublatticeGram<T, Tint>(ListSeed[0]));
    spinor = GenusSpinorData<mpq_class, mpz_class>(
        GenusSymbolOfGram<mpq_class, mpz_class>(G_enum), G_enum);
  }
  Tint prime = spec.prime;
  // Below rank 3 no single prime is known to connect the genus: the
  // p-neighbors of a binary lattice L are in the classes [L] [P]^2 and
  // [L] [P]^-2, P a prime over p of the order of discriminant -det, so an
  // inert p gives no neighbor at all and a split one reaches the whole
  // genus only if [P]^2 generates it (the binary genus of determinant 31,
  // whose 2 classes are not 3-neighbors, 3 being inert). The prime left to
  // the program is then the iterate schedule, which brings in primes until
  // the mass closes; it does since the [P]^2 of all the primes generate the
  // squares of the class group.
  if (spec.strategy == NeighborStrategy::OutPrime && prime == Tint(0) &&
      !spinor) {
    spec.strategy = NeighborStrategy::Iterate;
  }
  std::optional<bool> out_prime_connects;
  if (spec.strategy == NeighborStrategy::OutPrime && prime == Tint(0)) {
    prime = ChooseNeighborPrime<T, Tint>(det_enum);
    // When there are several spinor genera, the l-neighbour graph of the
    // genus is connected only for some primes l: the smallest odd one is
    // taken, if there is one, so that a single seed suffices.
    if (spinor && spinor->n_spinor_genera() > 1) {
      std::optional<Tint> connected;
      Tint const bound = UniversalScalarConversion<Tint, int>(
          GENUS_CONNECTING_PRIME_SEARCH_BOUND);
      for (Tint l(3); l < bound && !connected;
           l = NextPrimeAfter(l)) {
        if (!divides_det(l) && spinor->neighbor_components(to_mpz(l)) == 1) {
          connected = l;
        }
      }
      if (connected) {
        prime = *connected;
      }
      out_prime_connects = connected.has_value();
    }
  }
  if (!spec.stop.use_mass && !spinor) {
    std::cerr << "GENUS_Enumerate: use_mass = F needs a rank of at least 3, "
                 "below it no primes are known to connect the genus\n";
    throw TerminalException{1};
  }
  if (!spec.stop.use_mass && spec.strategy == NeighborStrategy::OutPrime) {
    // The prime connects the genus if it does not divide det and connects
    // the spinor genera (GenusSpinor.h, for l odd; at 2, one spinor genus).
    bool connects = !divides_det(prime) &&
                    (prime == Tint(2)
                         ? spinor->n_spinor_genera() == 1
                         : spinor->neighbor_components(to_mpz(prime)) == 1);
    if (connects) {
      spec.stop.connecting_primes = {prime};
    }
  }
  if (spec.strategy == NeighborStrategy::TwoPlusJumps ||
      (!spec.stop.use_mass && spec.strategy != NeighborStrategy::OutPrime)) {
    // The jump primes: the smallest odd primes not dividing det whose
    // classes Delta(l) generate the group A of the spinor genera modulo the
    // improper kernel, chosen greedily (the independent sets form a
    // matroid, so this minimizes the largest one). Their neighbour graphs
    // together connect the genus whatever the 2-neighbour graph does. Below
    // rank 3, the smallest odd prime not dividing det.
    std::vector<Tint> jump_primes;
    if (spinor) {
      SpinorSubspace span = spinor->kernel();
      Tint const bound =
          UniversalScalarConversion<Tint, int>(GENUS_JUMP_PRIME_SEARCH_BOUND);
      for (Tint l(3); span.rank() < spinor->A.dim() && l < bound;
           l = NextPrimeAfter(l)) {
        if (!divides_det(l) &&
            span.insert(SpinorDelta(spinor->A, to_mpz(l)))) {
          jump_primes.push_back(l);
        }
      }
    }
    // With one spinor genus (or below rank 3) any prime not dividing 2 det
    // connects the genus: the smallest one, needed when 2 divides det since
    // nothing is known of the 2-neighbour graph then.
    if (jump_primes.empty()) {
      Tint l(3);
      while (divides_det(l)) {
        l = NextPrimeAfter(l);
      }
      jump_primes.push_back(l);
    }
    spec.rw.jump_primes = jump_primes;
    // For an odd det and one spinor genus, 2 connects the genus, and all
    // these strategies start by it.
    if (spinor && spinor->n_spinor_genera() == 1 &&
        !divides_det(Tint(2))) {
      spec.stop.connecting_primes = {Tint(2)};
    } else {
      spec.stop.connecting_primes = jump_primes;
    }
  }
  if (spec.strategy == NeighborStrategy::RandomWalk &&
      spec.rw.walk_prime_max > Tint(2) &&
      GenusWalkPrimes<T, Tint>(det_enum, spec.rw).empty()) {
    std::cerr << "GENUS_Enumerate: no prime of [" << spec.rw.walk_prime_min
              << ", " << spec.rw.walk_prime_max
              << "] for the random walk does not divide 2 det\n";
    throw TerminalException{1};
  }
  GenusEnumerationInput<T, Tint, Tgroup> input;
  input.spec = spec;
  input.symbol = GenusSymbolString(symbol);
  input.ListSeed = ListSeed;
  input.TotalMass = TotalMass;
  input.prime = prime;
  input.even = even;
  if (spinor) {
    input.n_spinor_genera = spinor->n_spinor_genera();
  }
  input.out_prime_connects = out_prime_connects;
  input.OutFormat = OutFormat;
  input.OutFile = OutFile;
  input.max_runtime_second = max_runtime_second;
  return input;
}

// What the input gives the enumeration: the seed, the mass, the spinor
// genera and the primes chosen from them.
template <typename T, typename Tint, typename Tgroup>
void WriteGenusEnumerationInput(
    std::ostream &os, GenusEnumerationInput<T, Tint, Tgroup> const &input) {
  os << "GENUS_Enumerate: the seed built from the genus symbol "
     << input.symbol << " is\n";
  WriteMatrix(os, input.ListSeed[0]);
  if (!input.even) {
    os << "GENUS_Enumerate: the genus is odd, it is enumerated through the "
          "genus of the even sublattices\n";
  }
  os << "GENUS_Enumerate: the mass of the genus is " << input.TotalMass
     << "\n";
  if (input.n_spinor_genera) {
    os << "GENUS_Enumerate: " << *input.n_spinor_genera
       << " spinor genera in the enumerated genus\n";
  }
  if (input.out_prime_connects) {
    if (*input.out_prime_connects) {
      os << "GENUS_Enumerate: the prime " << input.prime
         << " connects them, it is used\n";
    } else {
      os << "GENUS_Enumerate: no single prime connects them, use "
            "two_plus_jumps, iterate or random_walk\n";
    }
  }
  if (!input.spec.rw.jump_primes.empty()) {
    os << "GENUS_Enumerate: the jump primes are";
    for (Tint const &l : input.spec.rw.jump_primes) {
      os << " " << l;
    }
    os << "\n";
  }
}

// clang-format off
#endif  // SRC_GENERA_GENUSENUMERATIONINPUT_H_
// clang-format on
