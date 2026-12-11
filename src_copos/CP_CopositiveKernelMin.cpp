// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Copositivity.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T, typename Tint>
void process(std::string const &FileSymm, std::string const &FileBasis,
             std::string const &max_norm_s) {
  MyMatrix<T> eSymmMat = ReadMatrixFile<T>(FileSymm);
  //
  MyMatrix<Tint> TheBasis = ReadMatrixFile<Tint>(FileBasis);
  //
  T MaxNorm = ParseScalar<T>(max_norm_s);
  //
  std::vector<MyVector<Tint>> LVect =
      EnumerateShortVectorInCone_UnderPositivityCond<T, Tint>(
          eSymmMat, TheBasis, MaxNorm, std::cerr);
  std::cerr << "|LVect|=" << LVect.size() << "\n";
  for (auto &eVect : LVect) {
    std::cerr << "eVect=";
    WriteVector(std::cerr, eVect);
  }
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 4) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "CP_CopositiveKernelMin [DATASYMM] [DATABASIS] [MaxNorm]\n";
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line\n";
      std::cerr << "\n";
      std::cerr << "DATASYMM: The input data of the symmetric matrix\n";
      std::cerr << "DATABASIS: The input data of the matrix basis\n";
      std::cerr << "It returns the copositive minimum vectors assuming that "
                   "the basis give non-negative pairwise scalar products\n";
      std::cerr << "\n";
      std::cerr << "arithmetic (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    //
    std::cerr << "Reading input\n";
    //
    std::string FileSymm = argv[1];
    std::string FileBasis = argv[2];
    std::string max_norm_s = argv[3];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(FileSymm, FileBasis, max_norm_s);
        });
    dispatch.run(arith);
    //
    std::cerr << "Normal completion of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in CP_CopositiveKernelMin\n";
    exit(e.eVal);
  }
  runtime(time1);
}
