// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_ROOTEMBEDDINGS_PARSING_H_
#define SRC_GENERA_ROOTEMBEDDINGS_PARSING_H_

// clang-format off
#include "RootEmbeddings.h"
#include "parsing.h"
#include <string>
// clang-format on

/*
  The parsing of an ADE type (RootEmbeddings.h).
 */

inline AdeType ParseAdeType(std::string const &name) {
  AdeType t;
  if (name == "0") {
    return t;
  }
  size_t pos = 0;
  while (pos < name.size()) {
    size_t next = name.find('+', pos);
    if (next == std::string::npos) {
      next = name.size();
    }
    std::string comp = name.substr(pos, next - pos);
    // a letter, then the rank in decimal digits (at most 4)
    bool digits = comp.size() >= 2 && comp.size() <= 5;
    for (size_t i = 1; digits && i < comp.size(); i++) {
      digits = comp[i] >= '0' && comp[i] <= '9';
    }
    if (!digits) {
      std::cerr << "ROOT: invalid ADE component " << comp << " in " << name
                << "\n";
      throw TerminalException{1};
    }
    char letter = comp[0];
    int r = ParseCheckedScalar<int>(comp.substr(1), "the rank of the ADE component " + comp);
    bool valid = (letter == 'A' && r >= 1) || (letter == 'D' && r >= 4) ||
                 (letter == 'E' && r >= 6 && r <= 8);
    if (!valid) {
      std::cerr << "ROOT: invalid ADE component " << comp << "\n";
      throw TerminalException{1};
    }
    t.push_back({letter, r});
    pos = next + 1;
  }
  return AdeCanonical(t);
}

// clang-format off
#endif  // SRC_GENERA_ROOTEMBEDDINGS_PARSING_H_
// clang-format on
