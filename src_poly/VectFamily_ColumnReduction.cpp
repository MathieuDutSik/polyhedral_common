// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>

// clang-format off
#include "NumberTheory.h"
#include "NumberTheoryRealField.h"
#ifdef QUADRATIC_FIELDS
#include "NumberTheoryQuadField.h"
#endif
#include "NumberTheorySafeInt.h"
#include "POLY_Fundamental.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T>
void process(std::string const &FileInput, std::string const &OutFormat,
             std::string const &FileO) {
  MyMatrix<T> M = ReadMatrixFile<T>(FileInput);
  MyMatrix<T> Mred = ColumnReduction(M);
  auto print_mat = [&](std::ostream &os) -> void {
    if (OutFormat == "GAP") {
      os << "return ";
      WriteMatrixGAP(os, Mred);
      os << ";\n";
      return;
    }
    if (OutFormat == "CPP") {
      return WriteMatrix(os, Mred);
    }
    std::cerr << "No matching format in print_mat\n";
    throw TerminalException{1};
  };
  FILE_PrintStderrStdoutFile(FileO, print_mat);
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 2 && argc != 4) {
      std::cerr << "VectFamily_ColumnReduction [FileI] [OutFormat] [FileO]\n";
      std::cerr << "or\n";
      std::cerr << "VectFamily_ColumnReduction [FileI]\n";
      std::cerr << "\n";
      std::cerr << " ------- OutFormat --------\n";
      std::cerr << "Possible values for OutFormat\n";
      std::cerr << "GAP : for writing in GAP readable file\n";
      std::cerr << "CPP : for writing in CPP polyhedral readable file\n";
      std::cerr << "\n";
      std::cerr << " ------- FileO --------\n";
      std::cerr << "Possible values for FileO\n";
      std::cerr << "stderr : for writing to std::cerr\n";
      std::cerr << "stdout : for writing in std::cout\n";
      std::cerr << "otherwise written to the named file in output\n";
      std::cerr << "\n";
      std::cerr << "with optionally arithmetic=NAME anywhere on the command "
                   "line (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_arithmetics_by_library(std::cerr);
      throw TerminalException{1};
    }
    std::string FileInput = argv[1];
    std::string OutFormat = "CPP";
    std::string FileO = "stderr";
    if (argc == 4) {
      OutFormat = argv[2];
      FileO = argv[3];
    }
    ArithmeticDispatch dispatch;
    add_rational_arithmetics_by_library(dispatch, [&]<typename T>() -> void {
      process<T>(FileInput, OutFormat, FileO);
    });
    dispatch.run(arith);
    std::cerr << "Normal termination of VectFamily_ColumnReduction\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in VectFamily_ColumnReduction\n";
    exit(e.eVal);
  }
  runtime(time1);
}
