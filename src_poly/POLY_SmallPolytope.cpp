// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "NumberTheoryRealField.h"
#include "NumberTheorySafeInt.h"
#ifdef QUADRATIC_FIELDS
#include "NumberTheoryQuadField.h"
#endif
#include "POLY_LinearProgramming.h"
#include "POLY_DualDesc_reverse_search.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T> void process(int n, int k_p, int k_m) {
  MyMatrix<T> EXT = ZeroMatrix<T>(n + 1, n);
  for (int i = 0; i < n; i++)
    EXT(i, i) = 1;
  for (int i = 0; i < k_p; i++)
    EXT(n, i) = 1;
  for (int i = 0; i < k_m; i++)
    EXT(n, i) = -1;
  MyMatrix<T> NSP = NullspaceMat(EXT);
  if (NSP.rows() != 1) {
    std::cerr << "The rank is incorrect\n";
    throw TerminalException{1};
  }
  vectface vf = rev_search::DualDescription_incd(EXT);
  std::cerr << "|vf|=" << vf.size() << "\n";
  int n_p = 0;
  int n_m = 0;
  int n_z = 0;
  for (int i = 0; i <= n; i++) {
    T val = NSP(0, i);
    if (val > 0)
      n_p++;
    if (val < 0)
      n_m++;
    if (val == 0)
      n_z++;
  }
  int n_facet = n_p * n_m + n_z;
  std::cerr << "n_facet=" << n_facet << "\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 4) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "POLY_SmallPolytope [n] [k+] [k-]\n";
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line\n";
      std::cerr << "\n";
      std::cerr << "        --- arithmetic (default "
                << default_rational_integer_arithmetic_by_library()
                << ") ---\n";
      print_rational_arithmetics_by_library(std::cerr);
      return -1;
    }
    int n = ParseScalar<int>(argv[1]);
    int k_p = ParseScalar<int>(argv[2]);
    int k_m = ParseScalar<int>(argv[3]);
    ArithmeticDispatch dispatch;
    add_rational_arithmetics_by_library(
        dispatch, [&]<typename T>() -> void { process<T>(n, k_p, k_m); });
    dispatch.run(arith);
    std::cerr << "Normal termination of POLY_SmallPolytope\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in POLY_SmallPolytope\n";
    exit(e.eVal);
  }
  runtime(time1);
}
