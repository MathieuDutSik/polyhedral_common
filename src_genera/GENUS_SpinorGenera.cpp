// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "GenusSpinor.h"
#include "PrimeSets.h"
#include "Arithmetic_dispatch_types.h"
#include "GenusSymbol_parsing.h"
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

/*
  The spinor genera of a genus of positive definite lattices of rank >= 3
  (GenusSpinor.h): their number, proper and improper, and for the small
  odd primes l prime to det the number of connected components of the
  l-neighbour graph of the genus, 1 when a single seed suffices for the
  enumeration at l.
 */

static void PrintUsage() {
  std::cerr << R"(
GENUS_SpinorGenera symbol [GenusSymbol]
GENUS_SpinorGenera gram [FileGram]
GENUS_SpinorGenera list [FileList]
  with optionally arithmetic=NAME anywhere on the command line

The spinor genera of a genus of positive definite lattices of rank >= 3.

  symbol   the genus as a symbol in the notation of the DefLatDB labels
           (see GenusSymbol.h), e.g. "II{1}^{8}_{II}{25}^{-1}"; a lattice
           of the genus is built for the improper spinor genera
  gram     a Gram matrix of a lattice of the genus
  list     per line: label n g_11 g_12 ... g_nn (the upper triangle of a
           Gram matrix), one output line per genus:
           label proper improper

  arithmetic (default )" << default_rational_integer_arithmetic_by_library()
            << R"(), possible values:
)";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T, typename Tint>
void PrintReport(GenusSymbol<Tint> const &s, MyMatrix<T> const &G) {
  std::cout << "genus " << GenusSymbolString(s) << "\n";
  std::cout << "rank " << s.rank << ", determinant "
            << GenusSymbolDeterminant<Tint>(s) << "\n";
  if (s.rank < 3) {
    std::cout << "rank below 3: the spinor genera do not control the "
                 "neighbour graphs\n";
    return;
  }
  SpinorGenusData<Tint> data = GenusSpinorData<T, Tint>(s, G);
  std::cout << "proper spinor genera " << data.n_proper() << "\n";
  std::cout << "improper spinor genera " << *data.n_improper() << "\n";
  Tint d = GenusSymbolDeterminant<Tint>(s);
  std::cout << "components of the l-neighbour graph, odd l prime to det:";
  int n_shown = 0;
  for (Tint l(3); n_shown < 12; l = NextPrime(l)) {
    if (ResInt(d, l) == 0) {
      continue;
    }
    std::cout << " " << l << ":" << data.neighbor_components(l);
    n_shown++;
  }
  std::cout << "\n";
}

template <typename T, typename Tint>
void process(std::string const &mode, std::string const &arg) {
  if (mode == "symbol") {
    GenusSymbol<Tint> s = ParseGenusSymbol<Tint>(arg);
    MyMatrix<T> G = GenusSymbolRepresentative<T, Tint>(s, std::cerr);
    PrintReport<T, Tint>(s, G);
  } else if (mode == "gram") {
    MyMatrix<T> G = ReadMatrixFile<T>(arg);
    if (!IsSymmetricMatrix(G) || !IsIntegralMatrix(G)) {
      std::cerr << "GENUS_SpinorGenera: the Gram matrix must be symmetric "
                   "and integral\n";
      throw TerminalException{1};
    }
    PrintReport<T, Tint>(GenusSymbolOfGram<T, Tint>(G), G);
  } else if (mode == "list") {
    std::ifstream is(arg);
    std::string line;
    while (std::getline(is, line)) {
      if (line.empty()) {
        continue;
      }
      std::istringstream ls(line);
      std::string label;
      int n;
      ls >> label >> n;
      MyMatrix<T> G(n, n);
      for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
          ls >> G(i, j);
          G(j, i) = G(i, j);
        }
      }
      if (n < 3) {
        std::cout << label << " rank_below_3\n";
        continue;
      }
      SpinorGenusData<Tint> data =
          GenusSpinorData<T, Tint>(GenusSymbolOfGram<T, Tint>(G), G);
      std::cout << label << " " << data.n_proper() << " "
                << *data.n_improper() << "\n";
      std::cout.flush();
    }
  } else {
    PrintUsage();
    throw TerminalException{1};
  }
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 3) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::string mode = argv[1];
    std::string arg = argv[2];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(mode, arg);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of GENUS_SpinorGenera\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_SpinorGenera\n";
    exit(e.eVal);
  }
  runtime(time);
}
