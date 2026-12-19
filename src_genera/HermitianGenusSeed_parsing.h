// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENUSSEED_PARSING_H_
#define SRC_GENERA_HERMITIANGENUSSEED_PARSING_H_

// clang-format off
#include "HermitianGenus.h"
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
  std::vector<HermLocalSymbol> l_sym;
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
  for (size_t i = 1; i < parts.size(); i++) {
    std::string part = TrimWhitespace(parts[i]);
    if (part.empty()) {
      continue;
    }
    // the prime name ends at the ':' following its closing parenthesis
    size_t pos_colon = part.find(':', part[0] == '(' ? part.find(')') : 0);
    std::string name = TrimWhitespace(part.substr(0, pos_colon));
    std::string blocks = TrimWhitespace(part.substr(pos_colon + 1));
    std::vector<T> elt;
    Tint ell;
    if (name[0] == '(') {
      size_t pos_comma = name.find(',');
      ell = ParseScalar<Tint>(name.substr(1, pos_comma - 1));
      size_t a = name.find('['), b = name.find(']');
      for (auto &c : STRING_Split(name.substr(a + 1, b - a - 1), ",")) {
        elt.push_back(ParseScalar<T>(TrimWhitespace(c)));
      }
    } else {
      ell = ParseScalar<Tint>(name);
    }
    HermLocalSymbol sym;
    size_t pos = 0;
    while ((pos = blocks.find('(', pos)) != std::string::npos) {
      size_t end = blocks.find(')', pos);
      std::vector<std::string> f =
          STRING_Split(blocks.substr(pos + 1, end - pos - 1), ",");
      if (f.size() != 3 && f.size() != 4) {
        std::cerr << "HERMSEED: a block is (s,r,+) or (s,r,-), with the "
                     "norm valuation (s,r,+,n) at a dyadic ramified prime\n";
        throw TerminalException{1};
      }
      std::string sign = TrimWhitespace(f[2]);
      sym.blocks.push_back({ParseScalar<int>(TrimWhitespace(f[0])),
                            ParseScalar<int>(TrimWhitespace(f[1])),
                            sign == "+" ? 1 : -1});
      if (f.size() == 4) {
        sym.norms.push_back(ParseScalar<int>(TrimWhitespace(f[3])));
      }
      pos = end + 1;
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
