// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "lorentzian_linalg.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

static void PrintUsage() {
  std::cerr << "LATT_GetIntegralMatricesPossibleOrders [dim]\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line\n";
  std::cerr << "arithmetic (default "
            << default_rational_integer_arithmetic_by_library()
            << "), possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename Tint> void process(std::string const &dim_str) {
  Tint dim = ParseScalar<Tint>(dim_str);
  //
  std::vector<Tint> l_order = GetIntegralMatricesPossibleOrders(dim);
  std::cerr << "dim=" << dim << " l_order =";
  for (auto &order : l_order)
    std::cerr << " " << order;
  std::cerr << "\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 2) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::string dim_str = argv[1];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<Tint>(dim_str);
        });
    dispatch.run(arith);
    //
    std::cerr
        << "Normal termination of LATT_GetIntegralMatricesPossibleOrders\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in LATT_GetIntegralMatricesPossibleOrders\n";
    exit(e.eVal);
  }
  runtime(time);
}
