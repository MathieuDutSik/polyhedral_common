// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_PARSING_H_
#define SRC_GENERA_PARSING_H_

// clang-format off
#include "Basic_string.h"
#include "MAT_Matrix.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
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
  int next_int() { return ParseScalar<int>(next()); }
  MyMatrix<Tint> next_matrix() {
    int n_row = next_int();
    int n_col = next_int();
    MyMatrix<Tint> M(n_row, n_col);
    for (int i = 0; i < n_row; i++) {
      for (int j = 0; j < n_col; j++) {
        M(i, j) = ParseScalar<Tint>(next());
      }
    }
    return M;
  }
};

// clang-format off
#endif  // SRC_GENERA_PARSING_H_
// clang-format on
