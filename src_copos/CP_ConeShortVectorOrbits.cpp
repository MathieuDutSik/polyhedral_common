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
             std::string const &FileGRP, std::string const &strMaxNorm,
             ConeDecompositionOptions const &opts, std::string const &OutFormat,
             std::ostream &os_out) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  ConeInput<T, Tint, Tgroup> input =
      ReadConeInput<T, Tint, Tgroup>(FileMat, FileEXT, FileGRP, std::cerr);
  T MaxNorm = ParseScalar<T>(strMaxNorm);
  std::cerr << "n=" << input.EXT.cols() << " |EXT|=" << input.EXT.rows()
            << " |GRP|=" << input.GRP.size() << " MaxNorm=" << MaxNorm << "\n";
  ConeShortVectorOrbitsResult<T, Tint, typename Tgroup::Tint> res =
      ConeShortVectorOrbits<T, Tint, Tgroup>(input.eSymmMat, input.EXT,
                                             input.GRP, MaxNorm, opts,
                                             std::cerr);
  WriteConeShortVectorOrbits(os_out, OutFormat, res);
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    using Tidx = uint32_t;
    using Telt = permutalib::SingleSidedPerm<Tidx>;
    using TintGroup = mpz_class;
    using Tgroup = permutalib::Group<Telt, TintGroup>;
    std::string FileMat, FileEXT, FileGRP, strMaxNorm;
    ConeDecompositionOptions opts;
    std::string OutFormat = "classic";
    std::string OutFile = "stderr";
    auto make_dispatch = [&](std::ostream &os) -> ArithmeticDispatch {
      ArithmeticDispatch dispatch;
      auto f_arith = [&]<typename T>() -> void {
        compute<T, Tgroup>(FileMat, FileEXT, FileGRP, strMaxNorm, opts,
                           OutFormat, os);
      };
      add_rational_arithmetics_by_library(dispatch, f_arith);
      return dispatch;
    };
    if (argc != 6 && argc != 8 && argc != 9) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "CP_ConeShortVectorOrbits [arith] [DATASYMM] [EXT] [GRP] "
                   "[MaxNorm]\n";
      std::cerr << "or\n";
      std::cerr << "CP_ConeShortVectorOrbits [arith] [DATASYMM] [EXT] [GRP] "
                   "[MaxNorm] [OutFormat] [OutFile]\n";
      std::cerr << "or\n";
      std::cerr << "CP_ConeShortVectorOrbits [arith] [DATASYMM] [EXT] [GRP] "
                   "[MaxNorm] [OutFormat] [OutFile] [MinSplitGroupSize]\n";
      std::cerr << "\n";
      std::cerr << "arith: " << make_dispatch(std::cerr).choices() << "\n";
      std::cerr << "DATASYMM: the symmetric matrix A\n";
      std::cerr << "EXT: the extreme rays of a pointed cone C of full "
                   "dimension, integral (they are made primitive)\n";
      std::cerr << "GRP: a group of permutations of the rays, each induced by "
                   "a matrix g of GL_n(Z) with g A g^T = A\n";
      std::cerr << "MaxNorm: the bound on the norm\n";
      std::cerr << "OutFormat: classic or GAP. Default is classic\n";
      std::cerr << "OutFile: the output file, std::cerr if absent\n";
      std::cerr << "MinSplitGroupSize: the faces whose stabilizer has fewer "
                   "elements are triangulated without the group. Default 2\n";
      std::cerr << "\n";
      std::cerr << "If A is strictly copositive on C, it returns one "
                   "representative of each orbit of the vectors x of "
                   "C cap Z^n, x != 0 with A[x] <= MaxNorm, with its norm and "
                   "the size of its orbit. Otherwise it returns a vector x of "
                   "C with A[x] <= 0\n";
      return -1;
    }
    std::string arith = argv[1];
    FileMat = argv[2];
    FileEXT = argv[3];
    FileGRP = argv[4];
    strMaxNorm = argv[5];
    if (argc >= 8) {
      OutFormat = argv[6];
      OutFile = argv[7];
    }
    if (argc == 9)
      opts.min_split_group_size = ParseScalar<size_t>(argv[8]);
    if (OutFormat != "classic" && OutFormat != "GAP") {
      std::cerr << "OutFormat=" << OutFormat
                << " but it should be classic or GAP\n";
      throw TerminalException{1};
    }
    auto f_print = [&](std::ostream &os) -> void {
      make_dispatch(os).run(arith);
    };
    FILE_PrintStderrStdoutFile(OutFile, f_print);
    std::cerr << "Normal completion of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in CP_ConeShortVectorOrbits\n";
    exit(e.eVal);
  }
  runtime(time1);
}
