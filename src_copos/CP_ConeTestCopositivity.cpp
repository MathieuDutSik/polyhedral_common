// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryBoostGmpInt.h"
#include "NumberTheory.h"
#ifdef ENABLE_FLINT_SUPPORT
#include "NumberTheoryFlint.h"
#endif
#include "Group.h"
#include "Permutation.h"
#include "CopositivityCone.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T, typename Tgroup>
void compute(std::string const &FileMat, std::string const &FileEXT,
             std::string const &FileGRP, bool const &strict,
             ConeDecompositionOptions const &opts, std::string const &OutFormat,
             std::ostream &os_out) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  ConeInput<T, Tint, Tgroup> input =
      ReadConeInput<T, Tint, Tgroup>(FileMat, FileEXT, FileGRP, std::cerr);
  std::cerr << "n=" << input.EXT.cols() << " |EXT|=" << input.EXT.rows()
            << " |GRP|=" << input.GRP.size() << "\n";
  std::vector<ConePiece<Tint>> l_piece =
      SymmetricConeDecomposition<T, Tint, Tgroup>(input.EXT, input.GRP, opts,
                                                  std::cerr);
  std::cerr << "|pieces|=" << l_piece.size() << "\n";
  CopositivityTestResult<Tint> eResult =
      TestCopositivityConePieces(input.eSymmMat, l_piece, strict, std::cerr);
  WriteCopositivityTestResult(os_out, OutFormat, eResult);
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    using Tidx = uint32_t;
    using Telt = permutalib::SingleSidedPerm<Tidx>;
    using TintGroup = mpz_class;
    using Tgroup = permutalib::Group<Telt, TintGroup>;
    std::string FileMat, FileEXT, FileGRP;
    bool strict = false;
    ConeDecompositionOptions opts;
    std::string OutFormat = "classic";
    std::string OutFile = "stderr";
    auto make_dispatch = [&](std::ostream &os) -> ArithmeticDispatch {
      ArithmeticDispatch dispatch;
      auto f_arith = [&]<typename T>() -> void {
        compute<T, Tgroup>(FileMat, FileEXT, FileGRP, strict, opts, OutFormat,
                           os);
      };
      add_rational_arithmetics_by_library(dispatch, f_arith);
      return dispatch;
    };
    if (argc != 6 && argc != 8 && argc != 9) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "CP_ConeTestCopositivity [arith] [mode] [DATASYMM] [EXT] "
                   "[GRP]\n";
      std::cerr << "or\n";
      std::cerr << "CP_ConeTestCopositivity [arith] [mode] [DATASYMM] [EXT] "
                   "[GRP] [OutFormat] [OutFile]\n";
      std::cerr << "or\n";
      std::cerr << "CP_ConeTestCopositivity [arith] [mode] [DATASYMM] [EXT] "
                   "[GRP] [OutFormat] [OutFile] [MinSplitGroupSize]\n";
      std::cerr << "\n";
      std::cerr << "arith: " << make_dispatch(std::cerr).choices() << "\n";
      std::cerr << "mode: copositive or strict\n";
      std::cerr << "DATASYMM: the symmetric matrix A\n";
      std::cerr << "EXT: the extreme rays of a pointed cone C of full "
                   "dimension, integral (they are made primitive)\n";
      std::cerr << "GRP: a group of permutations of the rays, each induced by "
                   "a matrix g of GL_n(Z) with g A g^T = A\n";
      std::cerr << "OutFormat: classic, GAP or PYTHON. Default is classic\n";
      std::cerr << "OutFile: the output file, std::cerr if absent\n";
      std::cerr << "MinSplitGroupSize: the faces whose stabilizer has fewer "
                   "elements are triangulated without the group. Default 2\n";
      std::cerr << "\n";
      std::cerr << "It returns whether A[x] >= 0 (A[x] > 0 for strict) for "
                   "all x in C, x != 0, and otherwise such an x with "
                   "A[x] < 0 (A[x] <= 0)\n";
      return -1;
    }
    std::string arith = argv[1];
    std::string mode = argv[2];
    FileMat = argv[3];
    FileEXT = argv[4];
    FileGRP = argv[5];
    if (argc >= 8) {
      OutFormat = argv[6];
      OutFile = argv[7];
    }
    if (argc == 9)
      opts.min_split_group_size = ParseScalar<size_t>(argv[8]);
    if (mode != "copositive" && mode != "strict") {
      std::cerr << "mode=" << mode << " but it should be copositive or strict\n";
      throw TerminalException{1};
    }
    strict = mode == "strict";
    if (OutFormat != "classic" && OutFormat != "GAP" && OutFormat != "PYTHON") {
      std::cerr << "OutFormat=" << OutFormat
                << " but it should be classic, GAP or PYTHON\n";
      throw TerminalException{1};
    }
    auto f_print = [&](std::ostream &os) -> void {
      make_dispatch(os).run(arith);
    };
    FILE_PrintStderrStdoutFile(OutFile, f_print);
    std::cerr << "Normal completion of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in CP_ConeTestCopositivity\n";
    exit(e.eVal);
  }
  runtime(time1);
}
