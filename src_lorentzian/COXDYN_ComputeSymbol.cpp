// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "coxeter_dynkin.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

static void PrintUsage() {
  std::cerr << "COXDYN_ComputeSymbol [FileG] [FileRoot]\n";
  std::cerr << "or\n";
  std::cerr << "COXDYN_ComputeSymbol [FileG] [FileRoot] [OutFile]\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line\n";
  std::cerr << "arithmetic (default "
            << default_rational_integer_arithmetic_by_library()
            << "), possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T>
void process(std::string const &FileG, std::string const &FileRoot,
             std::optional<std::string> const &opt_out) {
  MyMatrix<T> G = ReadMatrixFile<T>(FileG);
  MyMatrix<T> MatRoot = ReadMatrixFile<T>(FileRoot);
  std::vector<MyVector<T>> l_root;
  for (int i = 0; i < MatRoot.rows(); i++) {
    MyVector<T> eLine = GetMatrixRow(MatRoot, i);
    l_root.push_back(eLine);
  }
  std::pair<MyMatrix<T>, MyMatrix<T>> ep = ComputeCoxeterMatrix(G, l_root);
  const MyMatrix<T> &CoxMat = ep.first;
  const MyMatrix<T> &ScalMat = ep.second;
  //    std::cerr << "CoxMat=\n";
  //    WriteMatrix(std::cerr, CoxMat);
  std::string symb = coxeter_dynkin_matrix_to_string(CoxMat);
  auto prt = [&](std::ostream &os) -> void {
    os << "return rec(CoxMat:=";
    WriteMatrixGAP(os, CoxMat);
    os << ", ScalMat:=";
    WriteMatrixGAP(os, ScalMat);
    os << ", symb:=\"" << symb << "\");\n";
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
    std::string FileG = argv[1];
    std::string FileRoot = argv[2];
    std::optional<std::string> opt_out;
    if (argc == 4) {
      opt_out = std::string(argv[3]);
    }
    //
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T>(FileG, FileRoot, opt_out);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of COXDYN_ComputeSymbol\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in COXDYN_ComputeSymbol\n";
    exit(e.eVal);
  }
  runtime(time);
}
