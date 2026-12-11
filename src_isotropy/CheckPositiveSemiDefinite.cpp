// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Positivity.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T> void process(std::string const &FileI) {
  // reading the matrix
  MyMatrix<T> TheMat = ReadMatrixFile<T>(FileI);
  // computing the kernel
  DiagSymMat<T> eDiag = DiagonalizeSymmetricMatrix(TheMat, std::cerr);
  if (eDiag.nbMinus > 0) {
    std::cout << "The matrix is NOT positive semidefinite\n";
  } else {
    if (eDiag.nbZero > 0)
      std::cout << "The matrix is positive semidefinite\n";
    else
      std::cout << "The matrix is positive definite\n";
  }
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 2) {
      fprintf(stderr, "Number of argument is = %d\n", argc);
      fprintf(stderr, "This program is used as\n");
      fprintf(stderr, "CheckPositiveSemiDefinite [inputMat]\n");
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line\n";
      std::cerr << "\n";
      std::cerr << "arithmetic (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    std::string FileI = argv[1];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch,
        [&]<typename T, typename Tint>() -> void { process<T>(FileI); });
    dispatch.run(arith);
    std::cerr << "Normal termination of CheckPositiveSemiDefinite\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in CheckPositiveSemiDefinite\n";
    exit(e.eVal);
  }
  runtime(time);
}
