// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENUSSEED_PARSING_H_
#define SRC_GENERA_HERMITIANGENUSSEED_PARSING_H_

// clang-format off
#include "LocalSymbol.h"
#include "parsing.h"
#include <string>
#include <vector>
// clang-format on

/*
  The parsing of a Hermitian genus symbol (HermitianGenusSeed.h).
 */

/*
  The parsed symbol: for each prime, ell, the element named (theta
  coordinates, empty for ell alone) and the local symbol.
 */
template <typename T, typename Tint> struct HermSymbolInput {
  int m;
  std::vector<Tint> l_ell;
  std::vector<std::vector<T>> l_elt;
  std::vector<LocalSymbol> l_sym;
};

template <typename T, typename Tint>
HermSymbolInput<T, Tint> ParseHermSymbol(std::string const &str) {
  HermSymbolInput<T, Tint> res;
  std::vector<std::string> parts = STRING_Split(str, ";");
  if (parts.empty()) {
    std::cerr << "HERMSEED: empty symbol\n";
    throw TerminalException{1};
  }
  std::string head = TrimWhitespace(parts[0]);
  if (head.substr(0, 2) != "m=") {
    std::cerr << "HERMSEED: the symbol must start with m=<rank>\n";
    throw TerminalException{1};
  }
  res.m = ParseScalar<int>(head.substr(2));
  if (res.m < 1) {
    std::cerr << "HERMSEED: the rank of the symbol " << str
              << " must be positive\n";
    throw TerminalException{1};
  }
  for (size_t i = 1; i < parts.size(); i++) {
    std::string part = TrimWhitespace(parts[i]);
    if (part.empty()) {
      continue;
    }
    // the prime name ends at the ':' following its closing parenthesis
    size_t pos_close = part[0] == '(' ? part.find(')') : 0;
    size_t pos_colon = pos_close == std::string::npos
                           ? std::string::npos
                           : part.find(':', pos_close);
    if (pos_colon == std::string::npos) {
      std::cerr << "HERMSEED: the part " << part
                << " is not <prime>: <blocks>\n";
      throw TerminalException{1};
    }
    std::string name = TrimWhitespace(part.substr(0, pos_colon));
    std::string blocks = TrimWhitespace(part.substr(pos_colon + 1));
    std::vector<T> elt;
    Tint ell;
    if (name[0] == '(') {
      size_t pos_comma = name.find(',');
      ell = ParseScalar<Tint>(name.substr(1, pos_comma - 1));
      size_t a = name.find('['), b = name.find(']');
      if (pos_comma == std::string::npos || a == std::string::npos ||
          b == std::string::npos || b < a) {
        std::cerr << "HERMSEED: the prime " << name
                  << " is not (ell,[c_0,...,c_{d-1}])\n";
        throw TerminalException{1};
      }
      for (auto &c : STRING_Split(name.substr(a + 1, b - a - 1), ",")) {
        elt.push_back(ParseScalar<T>(TrimWhitespace(c)));
      }
    } else {
      ell = ParseScalar<Tint>(name);
    }
    LocalSymbol sym;
    size_t pos = 0;
    while ((pos = blocks.find('(', pos)) != std::string::npos) {
      size_t end = blocks.find(')', pos);
      if (end == std::string::npos) {
        std::cerr << "HERMSEED: a block of " << blocks << " is not closed\n";
        throw TerminalException{1};
      }
      std::vector<std::string> f =
          STRING_Split(blocks.substr(pos + 1, end - pos - 1), ",");
      if (f.size() != 3 && f.size() != 4) {
        std::cerr << "HERMSEED: a block is (s,r,+) or (s,r,-), with the "
                     "norm valuation (s,r,+,n) at a dyadic ramified prime\n";
        throw TerminalException{1};
      }
      std::string sign = TrimWhitespace(f[2]);
      if (sign != "+" && sign != "-") {
        std::cerr << "HERMSEED: the class of a block is + or -, not " << sign
                  << "\n";
        throw TerminalException{1};
      }
      sym.blocks.push_back({ParseScalar<int>(TrimWhitespace(f[0])),
                            ParseScalar<int>(TrimWhitespace(f[1])),
                            sign == "+" ? 1 : -1});
      if (f.size() == 4) {
        sym.norms.push_back(ParseScalar<int>(TrimWhitespace(f[3])));
      }
      pos = end + 1;
    }
    // the norm valuations are given for every block or for none
    if (!sym.norms.empty() && sym.norms.size() != sym.blocks.size()) {
      std::cerr << "HERMSEED: the blocks " << blocks
                << " have the norm valuation for some blocks only\n";
      throw TerminalException{1};
    }
    res.l_ell.push_back(ell);
    res.l_elt.push_back(elt);
    res.l_sym.push_back(sym);
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANGENUSSEED_PARSING_H_
// clang-format on
