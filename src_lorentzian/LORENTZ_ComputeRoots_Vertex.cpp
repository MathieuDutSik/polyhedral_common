// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "Group.h"
#include "NumberTheory.h"
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryBoostGmpInt.h"
#include "Permutation.h"
#include "edgewalk.h"
#include "vinberg.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

static void PrintUsage() {
  std::cerr << "Program is used as\n";
  std::cerr << "LORENTZ_ComputeRoots_Vertex [G] [Vertex]\n";
  std::cerr << "or\n";
  std::cerr << "LORENTZ_ComputeRoots_Vertex [G] [Vertex] [outfile]\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line\n";
  std::cerr << "arithmetic (default "
            << default_rational_integer_arithmetic_by_library()
            << "), possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T, typename Tint>
void process(std::string const &FileLorMat, std::string const &FileVertex,
             std::optional<std::string> const &opt_out) {
  MyMatrix<T> G = ReadMatrixFile<T>(FileLorMat);
  //
  std::ifstream is2(FileVertex);
  MyVector<T> gen = ReadVector<T>(is2);
  //
  // This code is mainly for testing
  std::string OptionNorms = "all";
  std::vector<T> l_norms =
      get_initial_list_norms<T, Tint>(G, OptionNorms, std::cerr);
  SublattInfos<T> si = ComputeSublatticeInfos<T, Tint>(G, l_norms, std::cerr);
  //
  MyMatrix<Tint> MatRoot = get_simple_cone<T, Tint>(si, gen, std::cerr);
  //
  auto prt = [&](std::ostream &os) -> void {
    os << "return " << StringMatrixGAP(MatRoot) << ";\n";
  };
  if (!opt_out) {
    prt(std::cerr);
  } else {
    std::ofstream os(*opt_out);
    prt(os);
  }
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 3 && argc != 4) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::string FileLorMat = argv[1];
    std::string FileVertex = argv[2];
    std::optional<std::string> opt_out;
    if (argc == 4) {
      opt_out = std::string(argv[3]);
    }
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(FileLorMat, FileVertex, opt_out);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of LORENTZ_ComputeRoots_Vertex\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in LORENTZ_ComputeRoots_Vertex\n";
    exit(e.eVal);
  }
  runtime(time);
}
