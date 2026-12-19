// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_GENUSENUMERATIONGROUP_PARSING_H_
#define SRC_GENERA_GENUSENUMERATIONGROUP_PARSING_H_

// clang-format off
#include "GenusEnumerationGroup.h"
#include "parsing.h"
#include <optional>
#include <string>
// clang-format on

/*
  The parsing of the options of the enumeration of pairs
  (GenusEnumerationGroup.h).
 */

inline ClassRecognition ParseClassRecognition(std::string const &s) {
  if (s == "canonical") {
    return ClassRecognition::Canonical;
  }
  if (s == "isomorphism") {
    return ClassRecognition::Isomorphism;
  }
  if (s == "auto") {
    return ClassRecognition::Auto;
  }
  std::cerr << "GENUS_GROUP: recognition=" << s
            << " is not canonical, isomorphism or auto\n";
  throw TerminalException{1};
}

/*
  The options recognition=, canonical_method=, isomorphism_method= and
  automorphism_method=, anywhere on the command line, removed from argv.
 */
inline PairMethods ExtractPairMethodsOptions(int &argc, char *argv[]) {
  PairMethods res = DefaultPairMethods();
  int j = 0;
  for (int i = 0; i < argc; i++) {
    std::string a = argv[i];
    auto value = [&](std::string const &key) -> std::optional<std::string> {
      if (a.rfind(key, 0) == 0) {
        return a.substr(key.size());
      }
      return {};
    };
    if (auto v = value("recognition=")) {
      res.recognition = ParseClassRecognition(*v);
    } else if (auto v = value("canonical_method=")) {
      res.canonical = ParseLatticeMethodChoice(*v);
    } else if (auto v = value("isomorphism_method=")) {
      res.isomorphism = ParseLatticeMethodChoice(*v);
    } else if (auto v = value("automorphism_method=")) {
      res.automorphism = ParseLatticeMethodChoice(*v);
    } else {
      argv[j++] = argv[i];
    }
  }
  argc = j;
  // a pair is a tuple of several forms in general
  for (LatticeMethodChoice const &c :
       {res.canonical, res.isomorphism, res.automorphism}) {
    if (!LatticeMethodAppliesToMultipleForms(c.method)) {
      std::cerr << "GENUS_GROUP: the method " << NameLatticeMethodChoice(c)
                << " reads the first form only, it does not apply to pairs\n";
      throw TerminalException{1};
    }
  }
  if (res.isomorphism.family == InvariantFamilyKind::DiagonalBound) {
    std::cerr << "GENUS_GROUP: the diagonal_bound family depends on the basis, "
                 "it cannot be used for isometry tests\n";
    throw TerminalException{1};
  }
  if (!LatticeMethodGivesCanonicalForm(res.canonical.method)) {
    std::cerr << "GENUS_GROUP: canonical_method="
              << NameLatticeMethodChoice(res.canonical)
              << " gives no canonical form\n";
    throw TerminalException{1};
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_GENUSENUMERATIONGROUP_PARSING_H_
// clang-format on
