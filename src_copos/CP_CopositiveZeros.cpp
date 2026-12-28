// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>

// clang-format off
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryBoostGmpInt.h"
#include "NumberTheory.h"
#ifdef ENABLE_FLINT_SUPPORT
#include "NumberTheoryFlint.h"
#endif
#include "Copositivity.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T>
void compute(std::string const &FileI, std::string const &OutFormat,
             std::ostream &os) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  std::cerr << "Reading input\n";
  MyMatrix<T> eSymmMat = ReadMatrixFile<T>(FileI);
  std::cerr << "eSymmMat=\n";
  WriteMatrix(std::cerr, eSymmMat);
  //
  CopositiveZerosResult<Tint> result =
      CopositiveMinimalZeros<T, Tint>(eSymmMat, std::cerr);

  if (OutFormat == "classic") {
    if (!result.is_copositive) {
      os << "The matrix is not copositive, violating vector:\n";
      WriteVector(os, result.violation);
      return;
    }
    os << "The matrix is copositive, number of minimal zeros="
       << result.zeros.size() << "\n";
    for (auto &x : result.zeros)
      WriteVector(os, x);
    return;
  }
  if (OutFormat == "GAP") {
    if (!result.is_copositive) {
      os << "return rec(isCopositive:=false, eVect:="
         << StringVectorGAP(result.violation) << ");\n";
      return;
    }
    os << "return rec(isCopositive:=true, ListZero:=[";
    for (size_t i = 0; i < result.zeros.size(); i++) {
      if (i > 0)
        os << ",";
      os << StringVectorGAP(result.zeros[i]);
    }
    os << "]);\n";
    return;
  }
  std::cerr << "No matching for OutFormat=" << OutFormat << "\n";
  throw TerminalException{1};
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    std::string FileI;
    std::string OutFormat = "classic";
    std::string OutFile = "stderr";
    // The dispatch writing its output to os.
    auto make_dispatch = [&](std::ostream &os) -> ArithmeticDispatch {
      ArithmeticDispatch dispatch;
      auto f_arith = [&]<typename T>() -> void {
        compute<T>(FileI, OutFormat, os);
      };
      add_rational_arithmetics_by_library(dispatch, f_arith);
      return dispatch;
    };
    if (argc != 3 && argc != 5) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "CP_CopositiveZeros [arith] [DATASYMM]\n";
      std::cerr << "    or\n";
      std::cerr
          << "CP_CopositiveZeros [arith] [DATASYMM] [OutFormat] [OutFile]\n";
      std::cerr << "\n";
      std::cerr << "arith: " << make_dispatch(std::cerr).choices() << "\n";
      std::cerr << "DATASYMM: The input data of the symmetric matrix A\n";
      std::cerr << "Tests whether A is copositive and if so returns its "
                   "minimal zeros: the x >= 0, x != 0 with A[x] = 0 whose "
                   "support contains the support of no other zero, as "
                   "primitive integral vectors\n";
      return -1;
    }
    std::string arith = argv[1];
    FileI = argv[2];
    if (argc == 5) {
      OutFormat = argv[3];
      OutFile = argv[4];
    }
    //
    auto f_print = [&](std::ostream &os_out) -> void {
      make_dispatch(os_out).run(arith);
    };
    //
    FILE_PrintStderrStdoutFile(OutFile, f_print);
    //
    std::cerr << "Normal completion of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in CP_CopositiveZeros\n";
    exit(e.eVal);
  }
  runtime(time1);
}
