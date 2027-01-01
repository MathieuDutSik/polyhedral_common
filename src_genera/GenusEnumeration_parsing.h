// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_GENUSENUMERATION_PARSING_H_
#define SRC_GENERA_GENUSENUMERATION_PARSING_H_

// clang-format off
#include "GenusEnumeration.h"
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <type_traits>
// clang-format on

/*
  The parsing of the input of an enumeration (GenusEnumeration.h): the
  namelist and the mass file.
 */

/*
  The values of the string options, by their names in the namelists:
  nothing for another name, which the caller reports with the names it
  accepts (ReadGenusSpec, ReadOrderEnumOptions of HermitianEnumeration.h).
 */
inline std::optional<NeighborStrategy> ParseNeighborStrategy(std::string const &s) {
  if (s == "out_prime") {
    return NeighborStrategy::OutPrime;
  }
  if (s == "iterate") {
    return NeighborStrategy::Iterate;
  }
  if (s == "random_walk") {
    return NeighborStrategy::RandomWalk;
  }
  if (s == "two_plus_jumps") {
    return NeighborStrategy::TwoPlusJumps;
  }
  return {};
}

inline std::optional<GenusRecognition> ParseGenusRecognition(std::string const &s) {
  if (s == "canonical") {
    return GenusRecognition::Canonical;
  }
  if (s == "isomorphism") {
    return GenusRecognition::Isomorphism;
  }
  if (s == "invariant") {
    return GenusRecognition::Invariant;
  }
  return {};
}

inline std::optional<IsomorphismBucket> ParseIsomorphismBucket(std::string const &s) {
  if (s == "shortest_family") {
    return IsomorphismBucket::ShortestFamily;
  }
  if (s == "bv") {
    return IsomorphismBucket::BV;
  }
  return {};
}

inline std::optional<GenusExpansionOrder> ParseGenusExpansionOrder(std::string const &s) {
  if (s == "creation") {
    return GenusExpansionOrder::Creation;
  }
  if (s == "deficit") {
    return GenusExpansionOrder::Deficit;
  }
  if (s == "aut") {
    return GenusExpansionOrder::Aut;
  }
  if (s == "mixed") {
    return GenusExpansionOrder::Mixed;
  }
  return {};
}

// The string option name of the block B, parsed by f (one of the above):
// an error naming the allowed values when f does not recognize it.
template <typename F>
typename std::invoke_result_t<F, std::string const &>::value_type
ReadNamedOption(SingleBlock const &B, std::string const &name, F f,
                std::string const &allowed) {
  std::string value = B.get_string(name);
  std::optional<typename std::invoke_result_t<F, std::string const &>::value_type>
      res = f(value);
  if (!res) {
    std::cerr << "GENUS: unrecognized " << name << " \"" << value
              << "\". Allowed: " << allowed << "\n";
    throw TerminalException{1};
  }
  return *res;
}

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
  spec.strategy =
      ReadNamedOption(BlockMETHOD, "strategy", ParseNeighborStrategy,
                      "two_plus_jumps, out_prime, iterate, random_walk");
  int jump_draws = BlockMETHOD.get_int("jump_draws");
  if (jump_draws <= 0) {
    std::cerr << "GENUS: jump_draws must be positive\n";
    throw TerminalException{1};
  }
  spec.rw.jump_draws = UniversalScalarConversion<size_t, int>(jump_draws);
  spec.methods.recognition =
      ReadNamedOption(BlockMETHOD, "recognition", ParseGenusRecognition,
                      "canonical, isomorphism, invariant");
  spec.methods.bucket =
      ReadNamedOption(BlockMETHOD, "isomorphism_bucket",
                      ParseIsomorphismBucket, "shortest_family, bv");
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
  spec.order.order =
      ReadNamedOption(BlockMETHOD, "order", ParseGenusExpansionOrder,
                      "creation, deficit, aut, mixed");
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

/*
  The mass, the only word of the file: a rational "num/den" or an integer,
  positive. It is read over the field Tmass, not over the ring the Gram
  matrices live in.
 */
template <typename Tmass> Tmass ReadMassFile(std::string const &file_name) {
  if (!FILE_IsExistingFile(file_name)) {
    std::cerr << "GENUS: the file " << file_name << " does not exist\n";
    throw TerminalException{1};
  }
  std::ifstream is(file_name);
  std::string word, extra;
  if (!(is >> word) || (is >> extra)) {
    std::cerr << "GENUS: the file " << file_name
              << " should contain the mass, one rational num/den\n";
    throw TerminalException{1};
  }
  size_t pos_slash = word.find('/');
  if (pos_slash != std::string::npos &&
      ParseScalar<Tmass>(word.substr(pos_slash + 1)) == Tmass(0)) {
    std::cerr << "GENUS: the denominator of the mass is zero in " << file_name
              << "\n";
    throw TerminalException{1};
  }
  std::istringstream iss(word);
  Tmass mass;
  if (!(iss >> mass) || !(iss >> std::ws).eof()) {
    std::cerr << "GENUS: the mass " << word << " of " << file_name
              << " is not a rational\n";
    throw TerminalException{1};
  }
  CanonicalizeAfterRead(mass);
  if (mass <= Tmass(0)) {
    std::cerr << "GENUS: the mass " << mass << " of " << file_name
              << " is not positive\n";
    throw TerminalException{1};
  }
  return mass;
}

// clang-format off
#endif  // SRC_GENERA_GENUSENUMERATION_PARSING_H_
// clang-format on
