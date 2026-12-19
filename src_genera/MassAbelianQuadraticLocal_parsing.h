// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSABELIANQUADRATICLOCAL_PARSING_H_
#define SRC_GENERA_MASSABELIANQUADRATICLOCAL_PARSING_H_

// clang-format off
#include "MassAbelianQuadraticLocal.h"
#include "parsing.h"
#include <string>
// clang-format on

/*
  The parsing of the L-value method (MassAbelianQuadraticLocal.h).
 */

inline QuadLValueMethod ParseQuadLValueMethod(std::string const &s) {
  if (s == "double") {
    return QuadLValueMethod::Double;
  }
  if (s == "mpfr") {
    return QuadLValueMethod::Mpfr;
  }
  if (s == "arb") {
#ifdef ENABLE_FLINT_SUPPORT
    return QuadLValueMethod::Arb;
#else
    std::cerr << "ABQUAD: lvalue=arb needs flint, this program is built "
                 "without flint (make ENABLE_FLINT_SUPPORT=1)\n";
    throw TerminalException{1};
#endif
  }
  std::cerr << "ABQUAD: the L-value method " << s
            << " is not double, mpfr or arb\n";
  throw TerminalException{1};
}

/*
  The option lvalue=double / lvalue=mpfr / lvalue=arb of the command line
  programs, found
  anywhere among the arguments and removed from them; mpfr when absent.
 */
inline QuadLValueMethod ExtractQuadLValueOption(int &argc, char *argv[]) {
  QuadLValueMethod res = QuadLValueMethod::Mpfr;
  int j = 0;
  for (int i = 0; i < argc; i++) {
    std::string a = argv[i];
    if (a.rfind("lvalue=", 0) == 0) {
      res = ParseQuadLValueMethod(a.substr(7));
    } else {
      argv[j++] = argv[i];
    }
  }
  argc = j;
  return res;
}

// clang-format off
#endif  // SRC_GENERA_MASSABELIANQUADRATICLOCAL_PARSING_H_
// clang-format on
