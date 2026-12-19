// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_ISOMETRYGLUEFACTORS_PARSING_H_
#define SRC_GENERA_ISOMETRYGLUEFACTORS_PARSING_H_

// clang-format off
#include "IsometryGlueFactors.h"
#include "parsing.h"
#include <string>
#include <vector>
// clang-format on

/*
  The parsing of the isometry factors of a spec file (IsometryGlueFactors.h).
 */

/*
  A factor from one line of a spec file, for a group of n_gen generators:
      orth s_1 ... s_k r
      file <path> e_1 ... e_k   (e_1 = 1 by default when k = 1)
      irrep <path> c
      herm d b e_1 ... e_k
 */
template <typename T>
IsometryFactor<T> ParseIsometryFactor(std::string const &line, int n_gen) {
  std::istringstream ls(line);
  std::string kind;
  ls >> kind;
  if (kind == "orth") {
    std::vector<int> signs(n_gen);
    int rank = 0;
    for (auto &s : signs) {
      if (!(ls >> s)) {
        std::cerr << "ISOM_FACTORS: bad line: " << line << "\n";
        throw TerminalException{1};
      }
    }
    if (!(ls >> rank)) {
      std::cerr << "ISOM_FACTORS: bad line: " << line << "\n";
      throw TerminalException{1};
    }
    return MakeOrthFactor<T>(signs, rank);
  }
  if (kind == "herm") {
    int64_t d = 0;
    int b = 0;
    std::vector<int64_t> powers(n_gen, 1);
    if (!(ls >> d >> b)) {
      std::cerr << "ISOM_FACTORS: bad line: " << line << "\n";
      throw TerminalException{1};
    }
    for (int j = 0; j < n_gen; j++) {
      if (!(ls >> powers[j])) {
        std::cerr << "ISOM_FACTORS: bad line: " << line << "\n";
        throw TerminalException{1};
      }
    }
    return MakeHermFactor<T>(d, b, powers);
  }
  if (kind == "irrep") {
    std::string path;
    int c = 0;
    if (!(ls >> path >> c)) {
      std::cerr << "ISOM_FACTORS: bad line: " << line << "\n";
      throw TerminalException{1};
    }
    return MakeIrrepFactor<T>(path, c, n_gen);
  }
  if (kind != "file") {
    std::cerr << "ISOM_FACTORS: unknown kind " << kind << "\n";
    throw TerminalException{1};
  }
  std::string path;
  if (!(ls >> path)) {
    std::cerr << "ISOM_FACTORS: bad line: " << line << "\n";
    throw TerminalException{1};
  }
  std::vector<int64_t> powers(n_gen, 1);
  for (int j = 0; j < n_gen; j++) {
    if (!(ls >> powers[j]) && n_gen > 1) {
      std::cerr << "ISOM_FACTORS: bad line: " << line << "\n";
      throw TerminalException{1};
    }
  }
  return MakeFileFactor<T>(path, powers);
}

// One generator unless stated by a first line "group k".
template <typename T>
IsometryFactor<T> ParseIsometryFactor(std::string const &line) {
  return ParseIsometryFactor<T>(line, 1);
}

// The factors of a spec file, one per line, # for the comments, a first
// line "group k" for a group of k generators.
template <typename T>
std::vector<IsometryFactor<T>> ReadIsometryFactors(std::string const &file) {
  std::ifstream is(file);
  if (!is) {
    std::cerr << "ISOM_FACTORS: cannot open " << file << "\n";
    throw TerminalException{1};
  }
  std::vector<IsometryFactor<T>> res;
  std::string line;
  int n_gen = 1;
  while (std::getline(is, line)) {
    std::istringstream ls(line);
    std::string kind;
    if (!(ls >> kind) || kind[0] == '#') {
      continue;
    }
    if (kind == "group") {
      if (!res.empty() || !(ls >> n_gen) || n_gen < 1) {
        std::cerr << "ISOM_FACTORS: bad group line: " << line << "\n";
        throw TerminalException{1};
      }
      continue;
    }
    res.push_back(ParseIsometryFactor<T>(line, n_gen));
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_ISOMETRYGLUEFACTORS_PARSING_H_
// clang-format on
