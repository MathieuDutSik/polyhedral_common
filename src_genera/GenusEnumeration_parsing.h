// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_GENUSENUMERATION_PARSING_H_
#define SRC_GENERA_GENUSENUMERATION_PARSING_H_

// clang-format off
#include "GenusEnumeration.h"
#include "parsing.h"
#include <string>
// clang-format on

/*
  The parsing of the input of an enumeration (GenusEnumeration.h): the
  namelist and the mass file.
 */

/*
  The method part of the namelist. The genus itself is not described: the
  p-neighbor construction preserves it, and the seeds are checked against
  each other (same rank, same determinant) by GENUS_Enumerate.
 */
template <typename Tint>
GenusSpec<Tint> ReadGenusSpec(FullNamelist const &eFull) {
  SingleBlock const &BlockMETHOD = eFull.get_block("METHOD");
  SingleBlock const &BlockRW = eFull.get_block("RANDOM_WALK");
  GenusSpec<Tint> spec;
  spec.prime =
      UniversalScalarConversion<Tint, int>(BlockMETHOD.get_int("prime"));
  if (spec.prime != Tint(0) && !IsPrime(spec.prime)) {
    std::cerr << "GENUS: prime = " << spec.prime << " is neither 0 nor a prime\n";
    throw TerminalException{1};
  }
  std::string strat = BlockMETHOD.get_string("strategy");
  if (strat == "out_prime") {
    spec.strategy = NeighborStrategy::OutPrime;
  } else if (strat == "iterate") {
    spec.strategy = NeighborStrategy::Iterate;
  } else if (strat == "random_walk") {
    spec.strategy = NeighborStrategy::RandomWalk;
  } else if (strat == "two_plus_jumps") {
    spec.strategy = NeighborStrategy::TwoPlusJumps;
  } else {
    std::cerr << "GENUS: unrecognized strategy \"" << strat
              << "\". Allowed: two_plus_jumps, out_prime, iterate, "
                 "random_walk\n";
    throw TerminalException{1};
  }
  int jump_draws = BlockMETHOD.get_int("jump_draws");
  if (jump_draws <= 0) {
    std::cerr << "GENUS: jump_draws must be positive\n";
    throw TerminalException{1};
  }
  spec.rw.jump_draws = UniversalScalarConversion<size_t, int>(jump_draws);
  std::string recognition = BlockMETHOD.get_string("recognition");
  if (recognition == "canonical") {
    spec.methods.recognition = GenusRecognition::Canonical;
  } else if (recognition == "isomorphism") {
    spec.methods.recognition = GenusRecognition::Isomorphism;
  } else if (recognition == "invariant") {
    spec.methods.recognition = GenusRecognition::Invariant;
  } else {
    std::cerr << "GENUS: unrecognized recognition \"" << recognition
              << "\". Allowed: canonical, isomorphism, invariant\n";
    throw TerminalException{1};
  }
  std::string bucket = BlockMETHOD.get_string("isomorphism_bucket");
  if (bucket == "shortest_family") {
    spec.methods.bucket_bv = false;
  } else if (bucket == "bv") {
    spec.methods.bucket_bv = true;
  } else {
    std::cerr << "GENUS: unrecognized isomorphism_bucket \"" << bucket
              << "\". Allowed: shortest_family, bv\n";
    throw TerminalException{1};
  }
  spec.methods.bv.function =
      ParseBVFunction(BlockMETHOD.get_string("bv_function"));
  spec.methods.bv.modulus = BlockMETHOD.get_int("bv_modulus");
  int bv_min = BlockMETHOD.get_int("bv_min_vectors");
  int bv_max = BlockMETHOD.get_int("bv_max_vectors");
  if (bv_min < 0 || bv_max <= 0) {
    std::cerr << "GENUS: bv_min_vectors must be nonnegative and "
                 "bv_max_vectors positive\n";
    throw TerminalException{1};
  }
  spec.methods.bv.min_vectors = UniversalScalarConversion<size_t, int>(bv_min);
  spec.methods.bv.max_vectors = UniversalScalarConversion<size_t, int>(bv_max);
  spec.methods.canonical = ParseLatticeMethodChoice(
      BlockMETHOD.get_string("canonical_method"));
  spec.methods.isomorphism = ParseLatticeMethodChoice(
      BlockMETHOD.get_string("isomorphism_method"));
  spec.methods.automorphism = ParseLatticeMethodChoice(
      BlockMETHOD.get_string("automorphism_method"));
  spec.methods.orbit_random_generators =
      BlockMETHOD.get_int("orbit_random_generators");
  if (spec.methods.orbit_random_generators < 0) {
    std::cerr << "GENUS: orbit_random_generators must be nonnegative\n";
    throw TerminalException{1};
  }
  spec.hecke = BlockMETHOD.get_bool("hecke");
  spec.stop.use_mass = BlockMETHOD.get_bool("use_mass");
  if (!spec.stop.use_mass &&
      spec.methods.recognition == GenusRecognition::Invariant) {
    // two classes of the same invariant would go unnoticed
    std::cerr << "GENUS: use_mass = F is not possible with recognition "
                 "invariant, whose result only the mass certifies\n";
    throw TerminalException{1};
  }
  std::string order = BlockMETHOD.get_string("order");
  if (order == "creation") {
    spec.order.order = GenusExpansionOrder::Creation;
  } else if (order == "deficit") {
    spec.order.order = GenusExpansionOrder::Deficit;
  } else if (order == "aut") {
    spec.order.order = GenusExpansionOrder::Aut;
  } else if (order == "mixed") {
    spec.order.order = GenusExpansionOrder::Mixed;
  } else {
    std::cerr << "GENUS: unrecognized order \"" << order
              << "\". Allowed: creation, deficit, aut, mixed\n";
    throw TerminalException{1};
  }
  spec.order.mixed_deficit = BlockMETHOD.get_int("mixed_deficit");
  spec.order.mixed_aut = BlockMETHOD.get_int("mixed_aut");
  if (spec.order.mixed_deficit < 0 || spec.order.mixed_aut < 0 ||
      spec.order.mixed_deficit + spec.order.mixed_aut == 0) {
    std::cerr << "GENUS: mixed_deficit and mixed_aut must be nonnegative, "
              << "not both zero\n";
    throw TerminalException{1};
  }
  int seed = BlockRW.get_int("seed");
  int failed_draws_factor = BlockRW.get_int("failed_draws_factor");
  if (seed < 0 || failed_draws_factor < 0) {
    std::cerr << "GENUS: seed and failed_draws_factor must be nonnegative\n";
    throw TerminalException{1};
  }
  spec.rw.seed = UniversalScalarConversion<uint64_t, int>(seed);
  spec.rw.hits_factor = BlockRW.get_double("hits_factor");
  spec.rw.failed_draws_factor =
      UniversalScalarConversion<size_t, int>(failed_draws_factor);
  spec.rw.walk_prime_min =
      UniversalScalarConversion<Tint, int>(BlockRW.get_int("walk_prime_min"));
  spec.rw.walk_prime_max =
      UniversalScalarConversion<Tint, int>(BlockRW.get_int("walk_prime_max"));
  return spec;
}

// The mass, as "num den" or as a single integer. A fraction, so it is read
// over the field and not over the ring the Gram matrices live in.
template <typename Tmass> Tmass ReadMassFile(std::string const &file_name) {
  if (!FILE_IsExistingFile(file_name)) {
    std::cerr << "GENUS: the file " << file_name << " does not exist\n";
    throw TerminalException{1};
  }
  std::ifstream is(file_name);
  Tmass num, den;
  if (!(is >> num)) {
    std::cerr << "GENUS: failed to read the mass from " << file_name << "\n";
    throw TerminalException{1};
  }
  if (!(is >> den)) {
    den = Tmass(1);
  }
  if (den == Tmass(0)) {
    std::cerr << "GENUS: the denominator of the mass is zero in " << file_name
              << "\n";
    throw TerminalException{1};
  }
  return num / den;
}

// clang-format off
#endif  // SRC_GENERA_GENUSENUMERATION_PARSING_H_
// clang-format on
