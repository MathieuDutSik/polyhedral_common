// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "SimulDiophantApprox.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename Tint>
void process(std::string const &FileI, std::string const &epsilon_str) {
  //    using T = mpq_class;
  using T = double;
  //
  MyVector<T> V = ReadVectorFile<T>(FileI);
  //
  T epsilon = ParseScalar<T>(epsilon_str);
  //
  DiophantResult<Tint> eRes =
      SimultaneousDiophantineApproximation<T, Tint>(V, epsilon, std::cerr);
  //
  std::cerr << "Proposed solution = " << GapStringDiophantineApprox(eRes)
            << "\n";
  T penalty = ComputeDiophantinePenalty(V, eRes);
  std::cerr << "penalty=" << penalty << "\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 3) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "LATT_DiophantApprox [FileIn] [epsilon]\n";
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line\n";
      std::cerr << "\n";
      std::cerr << "FileIn  : The vector file on on input\n";
      std::cerr << "epsilon : The epsilon value on input\n";
      std::cerr << "\n";
      std::cerr << "arithmetic (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values (only the integer type is used):\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    //
    std::string FileI = argv[1];
    std::string epsilon_str = argv[2];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<Tint>(FileI, epsilon_str);
        });
    dispatch.run(arith);
    //
    std::cerr << "Normal termination of LATT_DiophantApprox\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in LATT_DiophantApprox\n";
    exit(e.eVal);
  }
  runtime(time);
}
