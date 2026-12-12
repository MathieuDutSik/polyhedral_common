// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Decompositions.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T> void process(std::string const &FileI) {
  std::ifstream is(FileI);
  //
  // The polyhedral cones.
  std::vector<MyMatrix<T>> l_FAC;
  //
  auto f_test = [](MyMatrix<T> const &FACtot) -> bool {
    Face f(4);
    bool test1 =
        !SearchPositiveRelationSimple_Direct(FACtot, std::cerr).eTestExist;
    f[0] = test1;
    bool test2 = !SearchPositiveRelationSimple_DualMethod(FACtot, std::cerr)
                      .eTestExist;
    f[1] = test2;
    bool test3 = IsFullDimensional_V1(FACtot, std::cerr);
    f[2] = test3;
    bool test4 = IsFullDimensional(FACtot, std::cerr);
    f[3] = test4;
    for (int i = 0; i < 4; i++) {
      if (f[i] != test1) {
        std::cerr << "We have i=" << i << " test1=" << test1
                  << " f[i]=" << f[i] << "\n";
        std::cerr << "We have a bug to resolve\n";
        throw TerminalException{1};
      }
    }
    return test1;
  };
  //
  size_t n_domain;
  is >> n_domain;
  for (size_t i = 0; i < n_domain; i++) {
    std::cerr << "i=" << i << " / " << n_domain << "\n";
    MyMatrix<T> FAC = ReadMatrix<T>(is);
    std::cerr << "We have read FAC, |FAC|=" << FAC.rows() << "/" << FAC.cols()
              << "\n";
    l_FAC.push_back(FAC);
  }
  //
  size_t n_false = 0;
  size_t n_true = 0;
  for (size_t i = 0; i < n_domain; i++) {
    for (size_t j = i + 1; j < n_domain; j++) {
      std::cerr << "i=" << i << " j=" << j << " n_domain=" << n_domain
                << "\n";
      MyMatrix<T> FACtot = Concatenate(l_FAC[i], l_FAC[j]);
      bool test = f_test(FACtot);
      if (test)
        n_true++;
      if (!test)
        n_false++;
    }
  }
  std::cerr << "Normal termination n_true=" << n_true
            << " n_false=" << n_false << "\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    std::string arith = ExtractArithmeticOption(argc, argv,
        default_rational_integer_arithmetic_by_library());
    if (argc != 2 && argc != 3) {
      std::cerr << "DEC_TestIntersectionMethods [FileI]\n";
      std::cerr << "\n";
      std::cerr << "  ------ FileI -------\n";
      std::cerr << "\n";
      std::cerr << "FileI is the input file containing the cones\n";
      std::cerr << "\nwith optionally arithmetic=NAME anywhere on the "
                   "command line (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_arithmetics_by_library(std::cerr);
      throw TerminalException{1};
    }
    ArithmeticDispatch dispatch;
    add_rational_arithmetics_by_library(
        dispatch, [&]<typename T>() -> void { process<T>(argv[1]); });
    dispatch.run(arith);
  } catch (TerminalException const &e) {
    exit(e.eVal);
  }
  runtime(time1);
}
