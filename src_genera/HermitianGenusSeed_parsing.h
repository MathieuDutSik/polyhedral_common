// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_HERMITIANGENUSSEED_PARSING_H_
#define SRC_GENERA_HERMITIANGENUSSEED_PARSING_H_

// clang-format off
#include "LocalSymbol.h"
#include "parsing.h"
#include <optional>
#include <string>
#include <vector>
// clang-format on

/*
  The parsing of a Hermitian genus symbol (HermitianGenusSeed.h). An
  incorrect symbol is an input error: the functions return nothing with
  the reason in error, for the program to report.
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

/*
  The symbol m=<rank>; <prime>: <blocks>; ..., a prime being ell or
  (ell,[c_0,...,c_{d-1}]) and a block (s,r,+), (s,r,-) or, with the norm
  valuation, (s,r,+,n). Nothing, with the reason in error, when str is not
  of that form.
 */
template <typename T, typename Tint>
std::optional<HermSymbolInput<T, Tint>> ParseHermSymbol(std::string const &str,
                                                        std::string &error) {
  HermSymbolInput<T, Tint> res;
  std::vector<std::string> parts = STRING_Split(str, ";");
  if (parts.empty()) {
    error = "the symbol " + str + " is empty";
    return {};
  }
  std::string head = TrimWhitespace(parts[0]);
  if (head.substr(0, 2) != "m=") {
    error = "the symbol " + str + " must start with m=<rank>";
    return {};
  }
  std::optional<int> opt_m = TryParseCheckedScalar<int>(head.substr(2));
  if (!opt_m || *opt_m < 1) {
    error = "the rank of the symbol " + str + " is not a positive integer";
    return {};
  }
  res.m = *opt_m;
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
      error = "the part " + part + " is not <prime>: <blocks>";
      return {};
    }
    std::string name = TrimWhitespace(part.substr(0, pos_colon));
    std::string blocks = TrimWhitespace(part.substr(pos_colon + 1));
    if (name.empty()) {
      error = "the part " + part + " has no prime";
      return {};
    }
    std::vector<T> elt;
    std::optional<Tint> opt_ell;
    if (name[0] == '(') {
      size_t pos_comma = name.find(',');
      size_t a = name.find('['), b = name.find(']');
      if (pos_comma == std::string::npos || a == std::string::npos ||
          b == std::string::npos || b < a) {
        error = "the prime " + name + " is not (ell,[c_0,...,c_{d-1}])";
        return {};
      }
      opt_ell = TryParseCheckedScalar<Tint>(name.substr(1, pos_comma - 1));
      for (auto &c : STRING_Split(name.substr(a + 1, b - a - 1), ",")) {
        std::optional<T> opt_c = TryParseCheckedScalar<T>(c);
        if (!opt_c) {
          error = "the coordinate " + c + " of the prime " + name +
                  " is not a rational";
          return {};
        }
        elt.push_back(*opt_c);
      }
    } else {
      opt_ell = TryParseCheckedScalar<Tint>(name);
    }
    if (!opt_ell) {
      error = "the prime " + name + " does not start with an integer";
      return {};
    }
    LocalSymbol sym;
    size_t pos = 0;
    while (true) {
      // between the blocks and after the last one, only spaces and commas
      size_t open = blocks.find('(', pos);
      size_t stop = (open == std::string::npos) ? blocks.size() : open;
      if (blocks.substr(pos, stop - pos).find_first_not_of(" \t,") !=
          std::string::npos) {
        error = "the blocks " + blocks + " of the prime " + name +
                " have a text outside the blocks (s,r,+)";
        return {};
      }
      if (open == std::string::npos) {
        break;
      }
      pos = open;
      size_t end = blocks.find(')', pos);
      if (end == std::string::npos) {
        error = "a block of " + blocks + " is not closed";
        return {};
      }
      std::vector<std::string> f =
          STRING_Split(blocks.substr(pos + 1, end - pos - 1), ",");
      if (f.size() != 3 && f.size() != 4) {
        error = "a block is (s,r,+) or (s,r,-), with the norm valuation "
                "(s,r,+,n) at a dyadic ramified prime, not " +
                blocks.substr(pos, end - pos + 1);
        return {};
      }
      std::string sign = TrimWhitespace(f[2]);
      if (sign != "+" && sign != "-") {
        error = "the class of a block is + or -, not " + sign;
        return {};
      }
      std::optional<int> opt_s = TryParseCheckedScalar<int>(f[0]);
      std::optional<int> opt_r = TryParseCheckedScalar<int>(f[1]);
      if (!opt_s || !opt_r || *opt_r < 1) {
        error = "the block " + blocks.substr(pos, end - pos + 1) +
                " has not an integer scale and a positive rank";
        return {};
      }
      sym.blocks.push_back({*opt_s, *opt_r, sign == "+" ? 1 : -1});
      if (f.size() == 4) {
        std::optional<int> opt_n = TryParseCheckedScalar<int>(f[3]);
        if (!opt_n) {
          error = "the norm valuation of the block " +
                  blocks.substr(pos, end - pos + 1) + " is not an integer";
          return {};
        }
        sym.norms.push_back(*opt_n);
      }
      pos = end + 1;
    }
    if (sym.blocks.empty()) {
      error = "the prime " + name + " has no block (s,r,+)";
      return {};
    }
    // the norm valuations are given for every block or for none
    if (!sym.norms.empty() && sym.norms.size() != sym.blocks.size()) {
      error = "the blocks " + blocks +
              " have the norm valuation for some blocks only";
      return {};
    }
    res.l_ell.push_back(*opt_ell);
    res.l_elt.push_back(elt);
    res.l_sym.push_back(sym);
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_HERMITIANGENUSSEED_PARSING_H_
// clang-format on
