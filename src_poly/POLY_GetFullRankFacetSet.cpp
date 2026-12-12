// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "POLY_SamplingFacet.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T>
void process(std::string const &eFile, std::string const &FileOut) {
  MyMatrix<T> EXT = ReadMatrixFile<T>(eFile);
  size_t n_rows = EXT.rows();
  vectface ListFace = GetFullRankFacetSet(EXT, std::cerr);
  std::cerr << "We have ListFace\n";
  std::ofstream os(FileOut);
  os << "return [";
  bool IsFirst = true;
  for (auto &eFace : ListFace) {
    if (!IsFirst)
      os << ",\n";
    bool IsFirstB = true;
    os << "[";
    for (size_t i_row = 0; i_row < n_rows; i_row++) {
      if (eFace[i_row] == 1) {
        if (!IsFirstB)
          os << ",";
        os << (i_row + 1);
        IsFirstB = false;
      }
    }
    os << "]";
    IsFirst = false;
  }
  os << "];\n";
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
      std::cerr << "POLY_GetFullRankFacetSet [DATAIN] [DATAOUT]\n";
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_arithmetics_by_library(std::cerr);
      return -1;
    }
    std::string eFile = argv[1];
    std::string FileOut = argv[2];
    ArithmeticDispatch dispatch;
    add_rational_arithmetics_by_library(
        dispatch, [&]<typename T>() -> void { process<T>(eFile, FileOut); });
    dispatch.run(arith);
    std::cerr << "Normal termination of POLY_GetFullRankFacetSet\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in POLY_GetFullRankFacetSet\n";
    exit(e.eVal);
  }
  runtime(time1);
}
