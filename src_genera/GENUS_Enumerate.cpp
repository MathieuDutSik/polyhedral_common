// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#ifdef ENABLE_FLINT_SUPPORT
# include "NumberTheoryFlint.h"
#endif
#include "Group.h"
#include "Permutation.h"
#include "GenusEnumerationInput.h"
#include "SignatureSymmetric.h"
#include "Arithmetic_dispatch_types.h"
#include <optional>
#include <string>
#include <vector>
// clang-format on

template <typename T, typename Tint, typename Tgroup>
void ProcessGenus(FullNamelist const &eFull, std::ostream &os) {
  GenusEnumerationInput<T, Tint, Tgroup> input =
      ReadGenusEnumerationInput<T, Tint, Tgroup>(eFull, os);
  WriteGenusEnumerationInput(os, input);
  GenusSpec<Tint> const &spec = input.spec;
  Tint const &prime = input.prime;
  GenusEnumerationResult<T, Tint, Tgroup> result =
      input.even
          ? GenusEnumeration<T, Tint, Tgroup>(
                input.ListSeed, input.TotalMass, prime, spec.methods,
                spec.strategy, spec.rw, spec.hecke, spec.order, spec.stop,
                input.max_runtime_second, os)
          : GenusEnumerationOdd<T, Tint, Tgroup>(
                input.ListSeed, input.TotalMass, prime, spec.methods,
                spec.strategy, spec.rw, spec.hecke, spec.order, spec.stop,
                input.max_runtime_second, os);
  // With the strategies other than out_prime there is no single prime; 0
  // marks that in the output record.
  Tint prime_out =
      (spec.strategy == NeighborStrategy::OutPrime) ? prime : Tint(0);
  auto f = [&](std::ostream &os_out) -> void {
    WriteGenusEnumerationResult(os_out, result, input.OutFormat, prime_out);
  };
  FILE_PrintStderrStdoutFile(input.OutFile, f);
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    // The group orders are counted in TintGroup and the mass lives in
    // overlying_field<TintGroup>. Both are unrelated to the arithmetic of
    // the lattice coordinates, so Tgroup is fixed once here while the
    // coordinate types T / Tint are chosen per arithmetic below.
    using Tidx = uint32_t;
    using Telt = permutalib::SingleSidedPerm<Tidx>;
    using TintGroup = mpz_class;
    using Tgroup = permutalib::Group<Telt, TintGroup>;
    //
    FullNamelist eFull = NAMELIST_GetStandard_GENUS_ENUMERATE();
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library(
        dispatch, [&]<typename T, typename Tint>() -> void {
          ProcessGenus<T, Tint, Tgroup>(eFull, std::cerr);
        });
    if (argc != 2) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "GENUS_Enumerate [file.nml]\n";
      std::cerr << "With file.nml a namelist file\n";
      eFull.NAMELIST_WriteNamelistFile(std::cerr, true);
      std::cerr << "arithmetic values:\n";
      dispatch.print_descriptions(std::cerr);
      return -1;
    }
    std::string eFileName = argv[1];
    NAMELIST_ReadNamelistFile(eFileName, eFull);
    std::string arith = GetNamelistStringEntry(eFull, "DATA", "arithmetic");
    dispatch.run(arith);
    std::cerr << "Normal termination of GENUS_Enumerate\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_Enumerate\n";
    exit(e.eVal);
  }
  runtime(time);
}
