// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#ifdef OSCAR_USE_BOOST_GMP_BINDINGS
# include "NumberTheoryBoostGmpInt.h"
#else
# include "NumberTheory.h"
#endif
#include "Group.h"
#include "Permutation.h"
#include "IndefApproxCanonical.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T, typename Tint>
void process(std::string const &FileI, std::string const &OutFormat,
             std::string const &FileO) {
  using Tidx = uint32_t;
  using Telt = permutalib::SingleSidedPerm<Tidx>;
  using TintGroup = mpz_class;
  using Tgroup = permutalib::Group<Telt, TintGroup>;
  MyMatrix<T> M = ReadMatrixFile<T>(FileI);
  std::cerr << "We have M\n";
  auto print_result = [&](std::ostream &os) -> void {
    ResultReduction<T, Tint> ResRed =
        ApproxCanonicalIndefiniteForm<T, Tint, Tgroup>(M, std::cerr);
    MyMatrix<T> B_T = UniversalMatrixConversion<T, Tint>(ResRed.B);
    MyMatrix<T> M_Control = B_T * M * B_T.transpose();
    if (T_abs(DeterminantMat(B_T)) != 1) {
      std::cerr << "B_T should have determinant 1 or -1\n";
      throw TerminalException{1};
    }
    if (M_Control != ResRed.Mred) {
      std::cerr << "M_Control is not what it should be\n";
      throw TerminalException{1};
    }
    if (OutFormat == "GAP") {
      os << "return rec(B:=";
      WriteMatrixGAP(os, ResRed.B);
      os << ", Mred:=";
      WriteMatrixGAP(os, ResRed.Mred);
      os << ");\n";
      return;
    }
    if (OutFormat == "Oscar") {
      WriteMatrix(os, ResRed.B);
      WriteMatrix(os, ResRed.Mred);
      return;
    }
    std::cerr << "Failed to find a matching entry for OutFormat=" << OutFormat
              << "\n";
    throw TerminalException{1};
  };
  FILE_PrintStderrStdoutFile(FileO, print_result);
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 4 && argc != 2) {
      std::cerr
          << "INDEF_FORM_ApproxCanonicalForm [FileI] [OutFormat] [FileO]\n";
      std::cerr << "or\n";
      std::cerr << "INDEF_FORM_ApproxCanonicalForm [FileI]\n";
      std::cerr << "or\n";
      std::cerr << "FileI     : The input file\n";
      std::cerr << "OutFormat : Possible values, GAP and Oscar\n";
      std::cerr << "            Default: GAP\n";
      std::cerr << "FileO     : The output file\n";
      std::cerr << "            stdout: write to std::cout\n";
      std::cerr << "            stderr: write to std::cerr\n";
      std::cerr << "            Other filename get written to files\n";
      std::cerr << "            Default: stderr\n";
      std::cerr << "\nwith optionally arithmetic=NAME anywhere on the "
                   "command line (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      throw TerminalException{1};
    }
    std::string FileI = argv[1];
    std::string OutFormat = "GAP";
    std::string FileO = "stderr";
    if (argc == 4) {
      OutFormat = argv[2];
      FileO = argv[3];
    }
    ArithmeticDispatch dispatch;
#ifdef OSCAR_USE_BOOST_GMP_BINDINGS
    // The Oscar build runs the boost bindings of GMP under the name gmp.
    dispatch.add("gmp", "boost::multiprecision::mpq_rational and mpz_int",
                 [&]() -> void {
                   process<boost::multiprecision::mpq_rational,
                           boost::multiprecision::mpz_int>(FileI, OutFormat,
                                                           FileO);
                 });
#else
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(FileI, OutFormat, FileO);
        });
#endif
    dispatch.run(arith);
    std::cerr << "Normal termination of INDEF_FORM_ApproxCanonicalForm\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in INDEF_FORM_ApproxCanonicalForm, runtime=" << time
              << "\n";
    exit(e.eVal);
  }
  runtime(time);
}
