// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_GENUSSYMBOL_PARSING_H_
#define SRC_GENERA_GENUSSYMBOL_PARSING_H_

// clang-format off
#include "GenusSymbol.h"
#include "parsing.h"
#include <algorithm>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>
// clang-format on

/*
  The parsing of a genus symbol (GenusSymbol.h).
 */

// A rank, a sign or an oddity written in decimal, with at most 9 digits.
inline std::optional<int> ParseSymbolInteger(std::string const &str) {
  size_t const max_digit = 9;
  size_t start = (!str.empty() && (str[0] == '-' || str[0] == '+')) ? 1 : 0;
  size_t n_digit = str.size() - start;
  if (n_digit == 0 || n_digit > max_digit) {
    return {};
  }
  for (size_t i = start; i < str.size(); i++) {
    if (str[i] < '0' || str[i] > '9') {
      return {};
    }
  }
  return std::stoi(str);
}

// A component {q}^{n} as read: q = p^k, the rank |n| and the sign of n.
template <typename Tint> struct ParsedSymbolComponent {
  Tint p;
  int k;
  int rank;
  int sign;
};

/*
  The genus of the symbol. A symbol that cannot be read, or that no positive
  definite lattice has, ends with a message and a TerminalException. The
  conditions of existence are those of Conway-Sloane, Chapter 15, Section
  7.7, Theorem 11: every local symbol exists, their signs match the determinant, and the
  oddity formula holds.
 */
template <typename Tint>
GenusSymbol<Tint> ParseGenusSymbol(std::string const &input) {
  std::string str;
  for (char c : input) {
    if (c != ' ' && c != '\t' && c != '\n') {
      str += c;
    }
  }
  // the optional prefix rank.n_plus.det.level.
  std::vector<std::string> fields;
  {
    size_t start = 0;
    while (true) {
      size_t pos = str.find('.', start);
      if (pos == std::string::npos) {
        fields.push_back(str.substr(start));
        break;
      }
      fields.push_back(str.substr(start, pos - start));
      start = pos + 1;
    }
  }
  std::optional<int> prefix_rank, prefix_nplus;
  std::optional<Tint> prefix_det;
  auto is_number = [](std::string const &x) -> bool {
    return !x.empty() && x.find_first_not_of("0123456789") == std::string::npos;
  };
  if (fields.size() == 5 && is_number(fields[2])) {
    std::optional<int> opt_rank = ParseSymbolInteger(fields[0]);
    std::optional<int> opt_nplus = ParseSymbolInteger(fields[1]);
    if (!opt_rank || !opt_nplus) {
      std::cerr << "GSYM: cannot read the prefix of " << input << "\n";
      throw TerminalException{1};
    }
    prefix_rank = *opt_rank;
    prefix_nplus = *opt_nplus;
    prefix_det = ParseCheckedScalar<Tint>(fields[2], "the determinant of " + input);
    str = fields[4];
  } else if (fields.size() != 1) {
    std::cerr << "GSYM: the genus symbol " << input
              << " is neither a symbol nor rank.n_plus.det.level.symbol\n";
    throw TerminalException{1};
  }
  size_t pos = 0;
  auto fail = [&](std::string const &what) -> void {
    std::cerr << "GSYM: cannot parse the genus symbol " << input << ": "
              << what << " at position " << pos << "\n";
    throw TerminalException{1};
  };
  GenusSymbol<Tint> s;
  if (str.compare(0, 2, "II") == 0) {
    s.even = true;
    pos = 2;
  } else if (str.compare(0, 1, "I") == 0) {
    s.even = false;
    pos = 1;
  } else {
    fail("no I or II prefix");
  }
  // an item, braced or not: digits with a sign, or the letters II
  auto read_item = [&]() -> std::string {
    std::string item;
    if (pos < str.size() && str[pos] == '{') {
      size_t end = str.find('}', pos);
      if (end == std::string::npos) {
        fail("an unclosed brace");
      }
      item = str.substr(pos + 1, end - pos - 1);
      pos = end + 1;
    } else {
      while (pos < str.size() &&
             (isdigit(str[pos]) || str[pos] == '-' || str[pos] == '+' ||
              str[pos] == 'I')) {
        item += str[pos];
        pos++;
      }
    }
    if (item.empty()) {
      fail("an empty item");
    }
    return item;
  };
  auto read_integer = [&](std::string const &item) -> int {
    std::optional<int> opt = ParseSymbolInteger(item);
    if (!opt) {
      fail("not an integer: " + item);
    }
    return *opt;
  };
  // (scale exponent, rank, sign, type, oddity), oddity -1 when unknown
  std::vector<TwoAdicComponent> comps2;
  std::map<Tint, std::vector<LocalJordanBlock>> comps_odd;
  // reads {q}^{n}
  auto read_component = [&]() -> ParsedSymbolComponent<Tint> {
    std::string item_q = read_item();
    for (char c : item_q) {
      if (c < '0' || c > '9') {
        fail("not a scale: " + item_q);
      }
    }
    Tint q = ParseCheckedScalar<Tint>(item_q, "a scale of " + input);
    if (pos >= str.size() || str[pos] != '^') {
      fail("a missing ^");
    }
    pos++;
    int e = read_integer(read_item());
    // 1 is the scale 2^0
    Tint p(2);
    int k = 0;
    if (q != 1) {
      std::optional<std::pair<Tint, size_t>> opt = PrimePowerDecomposition(q);
      if (!opt) {
        fail("a scale that is not a prime power");
      }
      p = opt->first;
      k = UniversalScalarConversion<int, size_t>(opt->second);
    }
    return {p, k, std::abs(e), (e < 0) ? -1 : 1};
  };
  while (pos < str.size()) {
    if (str[pos] == '[') {
      pos++;
      std::vector<TwoAdicComponent> compart;
      while (pos < str.size() && str[pos] != ']') {
        auto [p, k, r, sign] = read_component();
        if (p != 2) {
          fail("an odd prime in a compartment");
        }
        if (r == 0) {
          fail("a component of rank 0 in a compartment");
        }
        if (!compart.empty() && k != compart.back().scale + 1) {
          fail("a compartment whose scales are not consecutive");
        }
        compart.push_back({k, r, sign, 1, 0});
      }
      if (pos >= str.size()) {
        fail("an unclosed compartment");
      }
      if (compart.empty()) {
        fail("an empty compartment");
      }
      pos++;
      if (pos >= str.size() || str[pos] != '_') {
        fail("a compartment without its oddity");
      }
      pos++;
      int t = read_integer(read_item());
      compart[0].oddity = UniversalScalarConversion<int, T_residue>(ResModSigned(t, 8));
      comps2.insert(comps2.end(), compart.begin(), compart.end());
      continue;
    }
    auto [p, k, r, sign] = read_component();
    if (p == 2) {
      if (pos >= str.size() || str[pos] != '_') {
        fail("a 2-adic component without its type");
      }
      pos++;
      std::string sub = read_item();
      if (sub == "II") {
        comps2.push_back({k, r, sign, 0, 0});
      } else {
        int t = UniversalScalarConversion<int, T_residue>(
            ResModSigned(read_integer(sub), 8));
        comps2.push_back({k, r, sign, 1, t});
      }
    } else {
      if (pos < str.size() && str[pos] == '_') {
        fail("a subscript on an odd prime");
      }
      comps_odd[p].push_back({k, r, sign});
    }
  }
  // the 2-adic components, by scale; those of rank 0 are dropped
  std::sort(comps2.begin(), comps2.end(),
            [](auto const &a, auto const &b) { return a.scale < b.scale; });
  std::vector<TwoAdicComponent> raw2;
  int rank = 0;
  for (auto const &c : comps2) {
    if (!raw2.empty() && raw2.back().scale == c.scale) {
      fail("two 2-adic components of the same scale");
    }
    if (c.rank > 0) {
      raw2.push_back(c);
      rank += c.rank;
    }
  }
  if (rank == 0) {
    fail("no 2-adic component");
  }
  s.rank = rank;
  if (prefix_rank && *prefix_rank != rank) {
    std::cerr << "GSYM: the 2-adic components of " << input << " have rank "
              << rank << ", not " << *prefix_rank << "\n";
    throw TerminalException{1};
  }
  if (prefix_nplus) {
    if (*prefix_nplus < 0 || *prefix_nplus > rank) {
      std::cerr << "GSYM: the genus " << input << " has n_plus="
                << *prefix_nplus << ", not in [0, " << rank << "]\n";
      throw TerminalException{1};
    }
    s.n_minus = rank - *prefix_nplus;
  }
  for (auto const &c : raw2) {
    if (c.type == 0 && c.rank % 2 != 0) {
      fail("an even 2-adic component of odd rank");
    }
  }
  bool has_odd_unimodular =
      !raw2.empty() && raw2[0].scale == 0 && raw2[0].type == 1;
  if (s.even == has_odd_unimodular) {
    std::cerr << "GSYM: in " << input
              << ", the prefix I / II does not match the type of the "
                 "unimodular 2-adic component\n";
    throw TerminalException{1};
  }
  s.sym2 = CanonicalTwoAdicReduction(raw2);
  if (!TwoAdicSymbolExists(s.sym2)) {
    std::cerr << "GSYM: no 2-adic lattice has the 2-adic components of "
              << input << "\n";
    throw TerminalException{1};
  }
  // the determinant, from the components (the canonical reduction keeps
  // the scales and the ranks)
  Tint det;
  {
    GenusSymbol<Tint> s_all = s;
    s_all.sym_odd = comps_odd;
    det = GenusSymbolDeterminant(s_all);
  }
  if (prefix_det && *prefix_det != det) {
    std::cerr << "GSYM: the components of " << input << " have determinant "
              << det << ", not " << *prefix_det << "\n";
    throw TerminalException{1};
  }
  // the sign of the 2-adic symbol is that of the determinant
  {
    int sign = LocalDeterminantSign(det, Tint(2));
    int prod = 1;
    for (auto const &c : raw2) {
      prod *= c.sign;
    }
    if (prod != sign) {
      std::cerr << "GSYM: the 2-adic signs of " << input
                << " do not match the determinant " << det << "\n";
      throw TerminalException{1};
    }
  }
  // the odd primes, with their unimodular components
  for (auto &[p, comps] : comps_odd) {
    std::sort(comps.begin(), comps.end());
    int sign_det = LocalSignedDeterminantSign(det, s.n_minus, p);
    int prod = 1, r_other = 0;
    bool has_unimodular = false;
    std::vector<LocalJordanBlock> kept;
    for (size_t i = 0; i < comps.size(); i++) {
      if (i > 0 && comps[i].scale == comps[i - 1].scale) {
        fail("two components of the same scale");
      }
      if (comps[i].scale == 0) {
        has_unimodular = true;
      } else {
        r_other += comps[i].rank;
      }
      prod *= comps[i].det;
      if (comps[i].rank > 0) {
        kept.push_back(comps[i]);
      }
    }
    if (r_other > rank) {
      std::cerr << "GSYM: the components at " << p << " of " << input
                << " have a rank above " << rank << "\n";
      throw TerminalException{1};
    }
    if (!has_unimodular) {
      int r0 = rank - r_other;
      if (r0 > 0) {
        kept.insert(kept.begin(), {0, r0, prod * sign_det});
      } else if (prod != sign_det) {
        std::cerr << "GSYM: the signs at " << p << " of " << input
                  << " do not match the determinant\n";
        throw TerminalException{1};
      }
    } else {
      int r_total = 0;
      for (auto const &c : kept) {
        r_total += c.rank;
      }
      if (r_total != rank || prod != sign_det) {
        std::cerr << "GSYM: the components at " << p << " of " << input
                  << " do not match the rank and the determinant\n";
        throw TerminalException{1};
      }
    }
    if (kept.size() > 1 || (kept.size() == 1 && kept[0].scale > 0)) {
      s.sym_odd[p] = kept;
    }
  }
  if (!GenusSymbolOddityFormula(s)) {
    std::cerr << "GSYM: no lattice of signature (" << s.rank - s.n_minus
              << "," << s.n_minus << ") has the symbol " << input
              << ", the oddity formula fails\n";
    throw TerminalException{1};
  }
  return s;
}

// clang-format off
#endif  // SRC_GENERA_GENUSSYMBOL_PARSING_H_
// clang-format on
