// Copyright (C) 202" Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryBoostGmpInt.h"
#include "NumberTheoryCommon.h"
#include "NumberTheoryGmp.h"
#ifdef ENABLE_FLINT_SUPPORT
#include "NumberTheoryFlint.h"
#endif
#include "CombinedAlgorithms.h"
#include "Group.h"
#include "Permutation.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T>
void process(std::string const &File1, std::string const &File2,
             std::string const &OutFormat, std::ostream &os_out) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  using Tidx = uint32_t;
  using Telt = permutalib::SingleSidedPerm<Tidx>;
  // The group order is counted in TintGroup, which is unrelated to the
  // arithmetic of the coordinates: fixing it to mpz_class keeps the
  // permutation group out of whichever arithmetic Tint happens to be.
  using TintGroup = mpz_class;
  using Tgroup = permutalib::Group<Telt, TintGroup>;
  MyMatrix<T> Q1 = ReadMatrixFile<T>(File1);
  MyMatrix<T> Q2 = ReadMatrixFile<T>(File2);
  IndefiniteCombinedAlgo<T, Tint, Tgroup> comb(std::cerr);
  std::optional<MyMatrix<Tint>> opt = comb.INDEF_FORM_TestEquivalence(Q1, Q2);
  if (opt) {
    MyMatrix<Tint> const &eEquiv = *opt;
    MyMatrix<T> eEquiv_T = UniversalMatrixConversion<T, Tint>(eEquiv);
    MyMatrix<T> prod = eEquiv_T * Q1 * eEquiv_T.transpose();
    if (prod != Q2) {
      std::cerr << "Q1 is not mapped to Q2\n";
      throw TerminalException{1};
    }
  }
  if (OutFormat == "PYTHON") {
    if (opt) {
      WriteMatrixPYTHON(os_out, *opt);
    } else {
      os_out << "None";
    }
    os_out << "\n";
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
  std::cerr << "Failed to find a matching OutFormat\n";
  throw TerminalException{1};
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string File1;
    std::string File2;
    std::string OutFormat = "GAP";
    std::string OutFile = "stderr";
    // The dispatch writing its output to os.
    auto make_dispatch = [&](std::ostream &os) -> ArithmeticDispatch {
      ArithmeticDispatch dispatch;
      add_rational_arithmetics_by_library(dispatch, [&]<typename T>() -> void {
        process<T>(File1, File2, OutFormat, os);
      });
      return dispatch;
    };
    if (argc != 4 && argc != 6) {
      std::cerr << "INDEF_FORM_TestEquivalence [arith] [File1] [File2]\n";
      std::cerr << "or\n";
      std::cerr << "INDEF_FORM_TestEquivalence [arith] [File1] [File2] "
                   "[OutFormat] [OutFile]\n";
      std::cerr << "\n";
      std::cerr << "     ------- arith -------\n";
      std::cerr << "\n";
      make_dispatch(std::cerr).print_descriptions(std::cerr);
      throw TerminalException{1};
    }
    std::string arith = argv[1];
    File1 = argv[2];
    File2 = argv[3];
    if (argc == 6) {
      OutFormat = argv[4];
      OutFile = argv[5];
    }
    auto f = [&](std::ostream &os) -> void {
      make_dispatch(os).run(arith);
    };
    FILE_PrintStderrStdoutFile(OutFile, f);
    //
    std::cerr << "Normal termination of INDEF_FORM_TestEquivalence\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in INDEF_FORM_TestEquivalence, runtime=" << time
              << "\n";
    exit(e.eVal);
  }
  runtime(time);
}
