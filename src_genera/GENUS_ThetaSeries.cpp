// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "ThetaSeries.h"
#include "parsing.h"
#include "Arithmetic_dispatch_types.h"
#include <string>
#include <vector>
// clang-format on

/*
  The theta series (ThetaSeries.h) of positive definite integral lattices,
  of degree 1 or 2, up to the norm N, for a list of Gram matrices.
 */

static void PrintUsage() {
  std::cerr << R"(
GENUS_ThetaSeries [FileListGram] [N] [degree] [OutFormat] [FileO]
or
GENUS_ThetaSeries [FileListGram] [N]
  with optionally arithmetic=NAME anywhere on the command line

FileListGram: the number of Gram matrices, then the matrices (the format of
ReadListMatrixFile), integral and positive definite.
N: the largest norm x^T G x.
degree: 1 (default) or 2.

 ------- OutFormat --------

  GAP (default)  degree 1: return [[r(0), ..., r(N)], ...], one list per
                 matrix, r(k) the number of x with x^T G x = k;
                 degree 2: return [[[a, b, c, r], ...], ...], r the number
                 of pairs (x, y) of Gram matrix [[a, b], [b, c]], for
                 0 <= 2 b <= a <= c <= N
  CPP            degree 1: a line r(0) ... r(N) per matrix;
                 degree 2: a line "a b c r" per coefficient, a blank line
                 between the matrices

 ------- FileO --------

  stdout (default), stderr, or a file name

  arithmetic (default )" << default_rational_integer_arithmetic_by_library()
            << R"(), possible values:
)";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T, typename Tint>
void process(std::string const &FileListGram, int N, int degree,
             std::string const &OutFormat, std::string const &FileO) {
  std::vector<MyMatrix<T>> ListG = ReadListMatrixFile<T>(FileListGram);
  for (auto const &G : ListG) {
    if (!IsSymmetricMatrix(G) || !IsIntegralMatrix(G) ||
        !IsPositiveDefinite(G, std::cerr)) {
      std::cerr << "GENUS_ThetaSeries: the Gram matrices must be symmetric, "
                   "integral and positive definite\n";
      throw TerminalException{1};
    }
  }
  auto f = [&](std::ostream &os) -> void {
    if (OutFormat == "GAP") {
      os << "return [";
    }
    for (size_t i = 0; i < ListG.size(); i++) {
      if (OutFormat == "GAP" && i > 0) {
        os << ",\n";
      }
      if (OutFormat == "CPP" && i > 0 && degree == 2) {
        os << "\n";
      }
      if (degree == 1) {
        std::vector<Tint> coeff = ThetaSeries<T, Tint>(ListG[i], N, std::cerr);
        if (OutFormat == "GAP") {
          os << "[";
        }
        for (size_t k = 0; k < coeff.size(); k++) {
          if (k > 0) {
            os << ((OutFormat == "GAP") ? ", " : " ");
          }
          os << coeff[k];
        }
        os << ((OutFormat == "GAP") ? "]" : "\n");
      } else {
        std::vector<ThetaDegreeTwoCoefficient<Tint>> coeff =
            ThetaSeriesDegreeTwo<T, Tint>(ListG[i], N, std::cerr);
        if (OutFormat == "GAP") {
          os << "[";
        }
        for (size_t k = 0; k < coeff.size(); k++) {
          auto const &e = coeff[k];
          if (OutFormat == "GAP") {
            os << ((k > 0) ? ", " : "") << "[" << e.a << ", " << e.b << ", "
               << e.c << ", " << e.count << "]";
          } else {
            os << e.a << " " << e.b << " " << e.c << " " << e.count << "\n";
          }
        }
        if (OutFormat == "GAP") {
          os << "]";
        }
      }
    }
    if (OutFormat == "GAP") {
      os << "];\n";
    }
  };
  FILE_PrintStderrStdoutFile(FileO, f);
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc < 3 || argc > 6) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::string FileListGram = argv[1];
    int N = ParseCheckedScalar<int>(argv[2], "GENUS_ThetaSeries: N");
    int degree = (argc >= 4) ? ParseCheckedScalar<int>(argv[3], "GENUS_ThetaSeries: degree") : 1;
    std::string OutFormat = (argc >= 5) ? argv[4] : "GAP";
    std::string FileO = (argc >= 6) ? argv[5] : "stdout";
    if (N < 0 || (degree != 1 && degree != 2) ||
        (OutFormat != "GAP" && OutFormat != "CPP")) {
      std::cerr << "GENUS_ThetaSeries: N must be >= 0, the degree 1 or 2 and "
                   "the OutFormat GAP or CPP\n";
      throw TerminalException{1};
    }
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(FileListGram, N, degree, OutFormat, FileO);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of GENUS_ThetaSeries\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_ThetaSeries\n";
    exit(e.eVal);
  }
  runtime(time);
}
