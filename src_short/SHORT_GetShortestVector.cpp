// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "rational.h"
#include "SHORT_Realizability.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T>
void process(std::string const &FileIn, std::string const &FileOut) {
  //    using Tint=mpz_class;
  using Tint = int;
  //    using Tgroup=TheGroupFormat<mpz_class>;
  std::ifstream is(FileIn);
  MyMatrix<T> M = ReadMatrix<T>(is);
  //
  Tshortest<T, Tint> rec_shv = T_ShortestVector<T, Tint>(M, std::cerr);
  int nbRow = rec_shv.SHV.rows();
  std::cerr << "nbRow=" << nbRow << "\n";
  std::ofstream os(FileOut);
  os << "return rec(min:=" << rec_shv.min << ", SHV:=";
  WriteMatrixGAP(os, rec_shv.SHV);
  os << ");\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 3) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "SHORT_GetShortestVector [FileIn] [FileOut]\n";
      std::cerr << "\n";
      std::cerr << "[FileIn]   : The input file of the system\n";
      std::cerr
          << "[FileOut]  : The output file of the program (GAP readable)\n";
      std::cerr << "with optionally arithmetic=NAME anywhere on the command "
                   "line,\n";
      std::cerr << "arithmetic (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    //
    std::string FileIn = argv[1];
    std::string FileOut = argv[2];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T>(FileIn, FileOut);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of the SHORT_GetShortestVector\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in SHORT_GetShortestVector\n";
    exit(e.eVal);
  }
  runtime(time1);
}
