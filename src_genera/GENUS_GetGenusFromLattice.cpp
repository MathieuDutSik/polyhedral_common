// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "GenusSymbol.h"
#include "Arithmetic_dispatch_types.h"
#include <string>
// clang-format on

/*
  The genus of a positive definite integral lattice, as the symbol that
  GENUS_Enumerate takes (GenusSymbol in its DATA block): the Conway-Sloane
  symbol in the notation of the DefLatDB labels (GenusSymbol.h).
 */

static void PrintUsage() {
  std::cerr << R"(
GENUS_GetGenusFromLattice [FileGram] [FileO]
or
GENUS_GetGenusFromLattice [FileGram]
  with optionally arithmetic=NAME anywhere on the command line

Prints the genus symbol of the Gram matrix in FileGram, e.g.
II{1}^{8}_{II}{25}^{-1}, the input of GENUS_Enumerate. The Gram matrix must
be integral and positive definite.

 ------- FileO --------

  stdout       write to std::cout
  stderr       write to std::cerr
  anything     else is taken as a file name to write to
               Default: stdout

  arithmetic (default )" << default_rational_integer_arithmetic_by_library()
            << R"(), possible values:
)";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T, typename Tint>
void process(std::string const &FileGram, std::string const &FileO) {
  MyMatrix<T> G = ReadMatrixFile<T>(FileGram);
  if (!IsSymmetricMatrix(G) || !IsIntegralMatrix(G) ||
      !IsPositiveDefinite(G, std::cerr)) {
    std::cerr << "GENUS_GetGenusFromLattice: the Gram matrix must be "
                 "symmetric, integral and positive definite\n";
    throw TerminalException{1};
  }
  GenusSymbol<Tint> s = GenusSymbolOfGram<T, Tint>(G);
  std::cerr << "rank " << s.rank << ", determinant "
            << GenusSymbolDeterminant<Tint>(s) << ", "
            << (s.even ? "even" : "odd") << "\n";
  auto f = [&](std::ostream &os) -> void {
    os << GenusSymbolString(s) << "\n";
  };
  FILE_PrintStderrStdoutFile(FileO, f);
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 2 && argc != 3) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::string FileGram = argv[1];
    std::string FileO = (argc == 3) ? argv[2] : "stdout";
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(FileGram, FileO);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of GENUS_GetGenusFromLattice\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_GetGenusFromLattice\n";
    exit(e.eVal);
  }
  runtime(time);
}
