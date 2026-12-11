// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "lorentzian_linalg.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

static void PrintUsage() {
  std::cerr << "COXDYN_GetFacetOneDomain [FileI] [FileO]\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line\n";
  std::cerr << "arithmetic (default "
            << default_rational_integer_arithmetic_by_library()
            << "), possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T>
void process(std::string const &FileI, std::string const &FileO) {
  std::vector<MyVector<T>> l_vect;
  {
    MyMatrix<T> M = ReadMatrixFile<T>(FileI);
    int n_rows = M.rows();
    for (int i_row = 0; i_row < n_rows; i_row++) {
      MyVector<T> V = GetMatrixRow(M, i_row);
      l_vect.push_back(V);
    }
  }
  std::vector<MyVector<T>> l_vect_red = GetFacetOneDomain(l_vect, std::cerr);
  //
  MyMatrix<T> Mred = MatrixFromVectorFamily(l_vect_red);
  std::ofstream os(FileO);
  os << "return ";
  WriteMatrixGAP(os, Mred);
  os << ";\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 3) {
      PrintUsage();
      throw TerminalException{1};
    }
    //
    std::string FileI = argv[1];
    std::string FileO = argv[2];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T>(FileI, FileO);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of COXDYN_GetFacetOneDomain\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in COXDYN_GetFacetOneDomain\n";
    exit(e.eVal);
  }
  runtime(time);
}
