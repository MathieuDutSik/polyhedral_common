// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "MaximalOrders.h"
#include "Arithmetic_dispatch_types.h"
#include "parsing.h"
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

/*
  The maximal order of a commutative order given by a polynomial:

    GENUS_MaximalOrder c0,c1,...,cn

  prints "disc_order disc_maximal_order" for the order Z[x] / (f), f =
  c_0 + c_1 x + ... + x^n monic irreducible, and its maximal order
  (CommutativeMaximalOrder, MaximalOrders.h): the discriminants of their
  trace forms.
 */

// The integers of a comma separated list, of any size.
template <typename Tint>
std::vector<Tint> ParseIntList(std::string const &lst) {
  std::vector<Tint> res;
  std::stringstream ss(lst);
  std::string tok;
  while (std::getline(ss, tok, ',')) {
    if (tok.empty()) {
      continue;
    }
    res.push_back(
        ParseCheckedScalar<Tint>(tok, "GENUS_MaximalOrder: a coefficient"));
  }
  return res;
}

/*
  The order Z[x] / (f) of a monic irreducible f = c_0 + c_1 x + ... + x^n,
  as the powers of its companion matrix, and its maximal order
  (CommutativeMaximalOrder): "disc_order disc_maximal_order", the
  discriminants of their trace forms.
 */
template <typename T, typename Tint>
void PrintMaximalOrder(std::string const &f_str) {
  std::vector<Tint> f = ParseIntList<Tint>(f_str);
  if (f.size() < 2 || f.back() != 1) {
    std::cerr << "GENUS_MaximalOrder: the polynomial " << f_str
              << " is not monic of degree at least 1 (c0,...,cn with cn = 1)\n";
    throw TerminalException{1};
  }
  int n = UniversalScalarConversion<int, size_t>(f.size()) - 1;
  MyMatrix<T> A = ZeroMatrix<T>(n, n);
  for (int i = 0; i + 1 < n; i++) {
    A(i + 1, i) = 1;
  }
  for (int i = 0; i < n; i++) {
    A(i, n - 1) = -UniversalScalarConversion<T, Tint>(f[i]);
  }
  std::vector<MyMatrix<T>> O{IdentityMat<T>(n)};
  for (int i = 1; i < n; i++) {
    O.push_back(O.back() * A);
  }
  auto disc_of = [&](std::vector<MyMatrix<T>> const &Ob) -> T {
    return T_abs(TraceGramDeterminant(Ob));
  };
  std::cout << disc_of(O) << " "
            << disc_of(CommutativeMaximalOrder<T, Tint>(O)) << "\n";
}

int main(int argc, char *argv[]) {
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 2) {
      std::cerr << "This program is used as\n";
      std::cerr << "GENUS_MaximalOrder c0,c1,...,cn\n";
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line, default "
                << default_rational_integer_arithmetic_by_library()
                << ", possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    std::string f_str = argv[1];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          PrintMaximalOrder<T, Tint>(f_str);
        });
    dispatch.run(arith);
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_MaximalOrder\n";
    exit(e.eVal);
  }
}
