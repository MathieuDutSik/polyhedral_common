// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "lorentzian_perfect.h"
#include "Permutation.h"
#include "Group.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

#ifdef DEBUG
#define DEBUG_LORENTZIAN_PERFECT
#endif

template <typename Tint>
void WriteEquivalence(std::optional<MyMatrix<Tint>> const &opt,
                      std::string const &OutFormat, std::ostream &os_out) {
  if (OutFormat == "CPP") {
    if (opt) {
      WriteMatrix(os_out, *opt);
    } else {
      os_out << "-1\n";
    }
    return;
  }
  if (OutFormat == "GAP") {
    os_out << "return ";
    if (opt) {
      WriteMatrixGAP(os_out, *opt);
    } else {
      os_out << "fail";
    }
    os_out << ";\n";
    return;
  }
  std::cerr << "Failed to find a matching entry in WriteEquivalence\n";
  throw TerminalException{1};
}

template <typename T, typename Tint>
void process_C(std::string const &FileMatrix1, std::string const &FileMatrix2,
               std::string const &OutFormat, std::string const &FileOut) {
  using Tidx = uint32_t;
  using Telt = permutalib::SingleSidedPerm<Tidx>;
  using Tint_grp = mpz_class;
  using Tgroup = permutalib::Group<Telt, Tint_grp>;

  MyMatrix<T> LorMat1 = ReadMatrixFile<T>(FileMatrix1);
  MyMatrix<T> LorMat2 = ReadMatrixFile<T>(FileMatrix2);
#ifdef DEBUG_LORENTZIAN_PERFECT
  std::cerr << "LORPERF: process_C: Before LORENTZ_TestEquivalenceMatrices\n";
#endif
  std::optional<MyMatrix<Tint>> opt =
      LORENTZ_TestEquivalenceMatrices<T, Tint, Tgroup>(LorMat1, LorMat2,
                                                       std::cerr);
  if (opt) {
    MyMatrix<Tint> const &eEquiv = *opt;
    MyMatrix<T> eEquiv_T = UniversalMatrixConversion<T, Tint>(eEquiv);
    MyMatrix<T> prod = eEquiv_T * LorMat1 * eEquiv_T.transpose();
    if (prod != LorMat2) {
      std::cerr << "eEquiv is not an equivalence\n";
      throw TerminalException{1};
    }
  }
#ifdef DEBUG_LORENTZIAN_PERFECT
  std::cerr << "LORPERF: process_C: After LORENTZ_TestEquivalenceMatrices\n";
#endif
  auto f = [&](std::ostream &os_out) -> void {
    WriteEquivalence(opt, OutFormat, os_out);
  };
  FILE_PrintStderrStdoutFile(FileOut, f);
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 3 && argc != 5) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "LORENTZ_PERF_Isomorphism [fileMatrix1] [FileMatrix2] "
                   "[OutFormat] [FileOut]\n";
      std::cerr << "or\n";
      std::cerr << "LORENTZ_PERF_Isomorphism [fileMatrix1] [FileMatrix2]\n";
      std::cerr << "With file.nml a namelist file\n";
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line\n";
      std::cerr << "arithmetic (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    //
    std::string FileMatrix1 = argv[1];
    std::string FileMatrix2 = argv[2];
    std::string OutFormat = "CPP";
    std::string FileOut = "stderr";
    if (argc == 5) {
      OutFormat = argv[3];
      FileOut = argv[4];
    }
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process_C<T, Tint>(FileMatrix1, FileMatrix2, OutFormat, FileOut);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of LORENTZ_PERF_Isomorphism\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in LORENTZ_PERF_Isomorphism\n";
    exit(e.eVal);
  }
  runtime(time1);
}
