// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_ISOMETRYGLUEFACTORS_PARSING_H_
#define SRC_GENERA_ISOMETRYGLUEFACTORS_PARSING_H_

// clang-format off
#include "IsometryGlueFactors.h"
#include "parsing.h"
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

/*
  The parsing of the isometry factors of a spec file (IsometryGlueFactors.h):
  the values of a line are checked here, and the factors read from files
  are read here.
 */

/*
  The factor "file path e_1 ... e_k": g_j = g^e_j on the pieces of the
  file, the Gram matrix of each piece then its isometry g (on the columns),
  checked to be an isometry of an even lattice.
 */
template <typename T>
IsometryFactor<T> MakeFileFactor(std::string const &path,
                                 std::vector<int64_t> const &powers) {
  IsometryFactor<T> f;
  f.desc = "file " + path;
  f.orth = false;
  for (int64_t e : powers) {
    if (e < 0) {
      std::cerr << "ISOM_FACTORS: the powers must be non negative\n";
      throw TerminalException{1};
    }
    f.powers.push_back(e);
  }
  std::vector<MyMatrix<T>> lst = ReadListMatrixFile<T>(path);
  if (lst.size() % 2 != 0) {
    std::cerr << "ISOM_FACTORS: " << path
              << " has an odd number of matrices\n";
    throw TerminalException{1};
  }
  for (size_t i = 0; i + 1 < lst.size(); i += 2) {
    std::optional<std::string> err = IsometryInputError(lst[i], lst[i + 1]);
    if (err) {
      std::cerr << "ISOM_FACTORS: " << path << ", piece " << i / 2 << ": "
                << *err << "\n";
      throw TerminalException{1};
    }
    std::vector<MyMatrix<T>> gens;
    for (int64_t e : f.powers) {
      gens.push_back(MatrixPower(lst[i + 1], e));
    }
    f.pieces.push_back({lst[i], gens});
  }
  if (f.pieces.empty()) {
    // no piece of that kind: no pair at all
    f.rank = -1;
    return f;
  }
  f.rank = f.pieces[0].gram.rows();
  for (auto const &g : f.pieces[0].isometries) {
    f.mus.push_back(MinimalPolynomialCoeffs(g));
  }
  for (auto const &[A, gens] : f.pieces) {
    bool same = A.rows() == f.rank;
    for (size_t j = 0; same && j < gens.size(); j++) {
      same = MinimalPolynomialCoeffs(gens[j]) == f.mus[j];
    }
    if (!same) {
      std::cerr << "ISOM_FACTORS: the pieces of " << path
                << " differ in rank or minimal polynomial\n";
      throw TerminalException{1};
    }
  }
  return f;
}

/*
  The factor "irrep path c": the file holds the Gram matrix of a G-lattice
  M in rho, then the actions of the n_gen generators on it (on the
  columns); the pieces are made in FactorSeeds.
 */
template <typename T>
IsometryFactor<T> MakeIrrepFactor(std::string const &path, int c, int n_gen) {
  std::vector<MyMatrix<T>> lst = ReadListMatrixFile<T>(path);
  if (UniversalScalarConversion<int, size_t>(lst.size()) != n_gen + 1 || c <= 0) {
    std::cerr << "ISOM_FACTORS: " << path << " must hold a Gram matrix and "
              << n_gen << " generators, and c must be positive\n";
    throw TerminalException{1};
  }
  IsometryFactor<T> f;
  f.desc = "irrep " + path + " " + std::to_string(c);
  f.orth = false;
  f.character = false;
  f.multiplicity = c;
  GroupLattice<T> M{lst[0], {}};
  for (int j = 0; j < n_gen; j++) {
    std::optional<std::string> err = IsometryInputError(lst[0], lst[j + 1]);
    if (err) {
      std::cerr << "ISOM_FACTORS: " << path << ", generator " << j << ": "
                << *err << "\n";
      throw TerminalException{1};
    }
    M.gens.push_back(lst[j + 1]);
    f.mus.push_back(MinimalPolynomialCoeffs(lst[j + 1]));
  }
  f.irrep = M;
  f.rank = M.gram.rows() * c;
  return f;
}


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
      if (s != 1 && s != -1) {
        std::cerr << "ISOM_FACTORS: a sign must be 1 or -1: " << line << "\n";
        throw TerminalException{1};
      }
    }
    if (!(ls >> rank)) {
      std::cerr << "ISOM_FACTORS: bad line: " << line << "\n";
      throw TerminalException{1};
    }
    if (rank <= 0) {
      std::cerr << "ISOM_FACTORS: the rank of an orth factor must be "
                   "positive: "
                << line << "\n";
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
      if (powers[j] < 0) {
        std::cerr << "ISOM_FACTORS: the powers must be non negative: " << line
                  << "\n";
        throw TerminalException{1};
      }
    }
    if (d < 3 || b <= 0) {
      std::cerr << "ISOM_FACTORS: herm needs d >= 3 and b > 0: " << line
                << "\n";
      throw TerminalException{1};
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
    // the power is optional for one generator (1 by default)
    int64_t e = 0;
    if (ls >> e) {
      powers[j] = e;
    } else if (n_gen > 1) {
      std::cerr << "ISOM_FACTORS: bad line: " << line << "\n";
      throw TerminalException{1};
    }
  }
  return MakeFileFactor<T>(path, powers);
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
