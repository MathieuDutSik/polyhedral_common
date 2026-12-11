// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "rational.h"
#include "Group.h"
#include "NumberTheory.h"
#include "Permutation.h"
#include "SHORT_Realizability.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T>
void process(std::string const &FileIn, std::string const &FileOut) {
  using Tint = int;
  //
  std::vector<MyMatrix<Tint>> ListSHV = ReadListMatrixFile<Tint>(FileIn);
  std::unordered_set<MyMatrix<Tint>> set;
  for (auto &SHV : ListSHV) {
    MyMatrix<Tint> SHV_can = SHORT_Canonicalize<T, Tint>(SHV, std::cerr);
    set.insert(SHV_can);
  }
  std::vector<MyMatrix<Tint>> v;
  for (auto &fSHV : set) {
    v.push_back(fSHV);
  }
  //
  std::ofstream os(FileOut);
  os << "return rec(ListReduced:=[";
  bool IsFirst = true;
  for (auto &eSHV : v) {
    if (!IsFirst)
      os << ",\n";
    IsFirst = false;
    WriteMatrixGAP(os, eSHV);
  }
  os << "]);\n";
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
      std::cerr << "SHORT_ReduceVectorFamilyGAP [FileIn] [FileOut]\n";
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
    std::string FileIn = argv[1];
    std::string FileOut = argv[2];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T>(FileIn, FileOut);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of the SHORT_ReduceVectorFamilyGAP\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in SHORT_ReduceVectorFamilyGAP\n";
    exit(e.eVal);
  }
  runtime(time1);
}
