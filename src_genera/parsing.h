// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_PARSING_H_
#define SRC_GENERA_PARSING_H_

// clang-format off
#include "Basic_string.h"
#include "MAT_Matrix.h"
#include <charconv>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <system_error>
#include <type_traits>
#include <vector>
// clang-format on

/*
  General parsing utilities of src_genera: the tokens of a description file
  and a reader of them, the trimming of strings. Each header X.h whose input
  is read from text has its parsing code in X_parsing.h.
 */

// s without its leading and trailing spaces, tabs and newlines.
inline std::string TrimWhitespace(std::string const &s) {
  size_t a = s.find_first_not_of(" \t\n");
  if (a == std::string::npos) {
    return "";
  }
  size_t b = s.find_last_not_of(" \t\n");
  return s.substr(a, b - a + 1);
}

/*
  The value of type T written by the whole text s (a command-line argument,
  an entry of a list), or nothing when s is not such a value. A machine
  integer type is read by std::from_chars, which fails on a value out of
  its range (a negative value for an unsigned type), the other types
  (mpz_class, mpq_class, ...) by their operator>>, which must consume all
  of s.
 */
template <typename T>
std::optional<T> TryParseCheckedScalar(std::string const &s) {
  std::string t = TrimWhitespace(s);
  if (t.empty()) {
    return {};
  }
  T val{};
  if constexpr (std::is_integral_v<T>) {
    char const *first = t.data();
    char const *last = first + t.size();
    // std::from_chars does not accept a leading +
    if (*first == '+') {
      first++;
    }
    std::from_chars_result res = std::from_chars(first, last, val);
    if (res.ec != std::errc() || res.ptr != last) {
      return {};
    }
  } else {
    std::istringstream is(t);
    if (!(is >> val) || is.peek() != EOF) {
      return {};
    }
    CanonicalizeAfterRead(val);
  }
  return val;
}

/*
  The value of type T written by s as TryParseCheckedScalar reads it, what
  naming it in the message. Ends with a TerminalException when s is not
  such a value, unlike std::stoi (std::invalid_argument) and ParseScalar
  (no check).
 */
template <typename T>
T ParseCheckedScalar(std::string const &s, std::string const &what) {
  std::optional<T> val = TryParseCheckedScalar<T>(s);
  if (!val) {
    std::cerr << "PARSING: " << what << " = \"" << s
              << "\" is not a valid value (or is out of range)\n";
    throw TerminalException{1};
  }
  return *val;
}

/*
  The tokens of a description file, the comments (from # to the end of
  the line) removed.
 */
inline std::vector<std::string> read_description_tokens(std::string const &file) {
  std::ifstream is(file);
  if (!is.good()) {
    std::cerr << "PARSING: the description file " << file << " cannot be read\n";
    throw TerminalException{1};
  }
  std::vector<std::string> l_tok;
  std::string line;
  while (std::getline(is, line)) {
    size_t pos = line.find('#');
    if (pos != std::string::npos) {
      line = line.substr(0, pos);
    }
    std::istringstream iss(line);
    std::string tok;
    while (iss >> tok) {
      l_tok.push_back(tok);
    }
  }
  return l_tok;
}

template <typename Tint> struct DescriptionTokenReader {
  std::vector<std::string> l_tok;
  size_t pos = 0;
  bool at_end() const { return pos >= l_tok.size(); }
  std::string next() {
    if (pos >= l_tok.size()) {
      std::cerr << "PARSING: the description file ends too early\n";
      throw TerminalException{1};
    }
    return l_tok[pos++];
  }
  void expect(std::string const &key) {
    std::string tok = next();
    if (tok != key) {
      std::cerr << "PARSING: expected " << key
                << " in the description file, found " << tok << "\n";
      throw TerminalException{1};
    }
  }
  int next_int() {
    return ParseCheckedScalar<int>(next(), "an integer of the description file");
  }
  MyMatrix<Tint> next_matrix() {
    int n_row = next_int();
    int n_col = next_int();
    MyMatrix<Tint> M(n_row, n_col);
    for (int i = 0; i < n_row; i++) {
      for (int j = 0; j < n_col; j++) {
        M(i, j) = ParseCheckedScalar<Tint>(
            next(), "a matrix entry of the description file");
      }
    }
    return M;
  }
};

// clang-format off
#endif  // SRC_GENERA_PARSING_H_
// clang-format on
