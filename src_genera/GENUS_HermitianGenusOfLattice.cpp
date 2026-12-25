// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "HermitianGenusSymbol.h"
#include "Arithmetic_dispatch_types.h"
#include "HermitianGenusSymbol_parsing.h"
#include <string>
// clang-format on

/*
  GENUS_HermitianGenusOfLattice: the genus symbol (OrderGenusSymbol of
  LocalSymbol.h, GenusSymbolOfOrderLattice of HermitianGenusSymbol.h) of a
  lattice over an order with involution, given by a description file
  (read_number_field_realified_ring of NumberFieldOrder.h): a Hermitian
  lattice over a CM field; a quadratic lattice over a totally real field
  (the identity involution), with at a dyadic prime the invariants of
  O'Meara 93:28 (QuadDyadicSymbolOfOrderLattice; such a symbol is compared
  by QuadDyadicSymbolEquivalent, not as a text); a lattice over Z
  (NumberField 1 0 1 conj 0), with the Conway-Sloane 2-adic symbol (the
  norm of a block, its scale for type I and its scale + 1 for type II, and
  its oddity o). The description:

    ring NumberField deg c_0 ... c_deg conj t_0 ... t_{deg-1}
    dimension m
    form [h_0] ... [h_{deg-1}]
    generators r [g_0] ... [g_{deg-1}]   (optional)

  Without generators the lattice is O_E^m. With them it is the O_E-span of
  the r rows of g = sum_k theta^k g_k (r x m matrices, rational entries),
  which need not be free: a lattice of rank m that is not free is given by
  m + 1 generators. The symbol is the input of GENUS_HermitianEnumerate.
 */

template <typename T, typename Tint>
void process(std::string const &FileDesc, std::string const &out) {
  DescriptionTokenReader<Tint> tr{read_description_tokens(FileDesc)};
  auto [ring, opt_ord] = read_number_field_realified_ring<T, Tint>(tr, std::cerr);
  if (!opt_ord) {
    std::cerr << "GENUS_HermitianGenusOfLattice: the ring must be given as "
                 "a NumberField\n";
    throw TerminalException{1};
  }
  NumberFieldOrder<T, Tint> const &ord = *opt_ord;
  MyMatrix<T> A = read_herm_lattice_basis<T, Tint>(tr, ord, ring);
  if (DeterminantMat(MyMatrix<T>(A * UniversalMatrixConversion<T, Tint>(ring.B) *
                                 A.transpose())) == 0) {
    std::cerr << "GENUS_HermitianGenusOfLattice: the form is degenerate\n";
    throw TerminalException{1};
  }
  OrderLattice<T, Tint> L = OrderLatticeOfBasis(ord, ring, A);
  std::string sym = OrderGenusSymbolString(GenusSymbolOfOrderLattice(L));
  auto f = [&](std::ostream &os) -> void { os << sym << "\n"; };
  FILE_PrintStderrStdoutFile(out, f);
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 2 && argc != 3) {
      std::cerr << "GENUS_HermitianGenusOfLattice [description] [output]\n";
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line, default "
                << default_rational_integer_arithmetic_by_library()
                << ", possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    std::string FileDesc = argv[1];
    std::string out = (argc == 3) ? argv[2] : "stdout";
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(FileDesc, out);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of GENUS_HermitianGenusOfLattice\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_HermitianGenusOfLattice\n";
    exit(e.eVal);
  }
  runtime(time);
}
