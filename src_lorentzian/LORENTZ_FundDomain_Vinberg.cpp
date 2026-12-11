// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "MAT_Matrix.h"
#include "LatticeStabEquiCan.h"
#include "PolytopeEquiStab.h"
#include "vinberg.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    FullNamelist eFull = NAMELIST_GetStandard_VINBERG();
    if (argc != 2) {
      std::cerr << "LORENTZ_FundDomain_Vinberg [FileNML]\n";
      std::cerr << "with fileNML a namelist file\n";
      eFull.NAMELIST_WriteNamelistFile(std::cerr, true);
      throw TerminalException{1};
    }
    std::string eFileName = argv[1];
    NAMELIST_ReadNamelistFile(eFileName, eFull);
    std::string arith = eFull.get_block("PROC").get_string("arithmetic");
    //
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          MainFunctionVinberg<T, Tint>(eFull, std::cerr);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of LORENTZ_FundDomain_Vinberg\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in LORENTZ_FundDomain_Vinberg\n";
    exit(e.eVal);
  }
  runtime(time);
}
