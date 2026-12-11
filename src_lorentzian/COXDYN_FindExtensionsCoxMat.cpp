// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "coxeter_dynkin.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

static void PrintUsage() {
  std::cerr << "COXDYN_FindExtensionsCoxMat [FileCoxMat] [opt_sph_eucl] "
               "[opt_lorentzian] [OutFile]\n";
  std::cerr << "Used for debugging the enumeration of extensions of "
               "Coxeter-Dynkin diagrams\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line\n";
  std::cerr << "arithmetic (default "
            << default_rational_integer_arithmetic_by_library()
            << "), possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T>
void process(std::string const &FileCoxMat, DiagramSelector const &DS,
             std::string const &OutFile) {
  MyMatrix<T> M = ReadMatrixFile<T>(FileCoxMat);
  std::string symb = coxeter_dynkin_matrix_to_string(M);
  std::cerr << "symb=" << symb << "\n";

  std::vector<MyVector<T>> LVect = FindDiagramExtensions(M, DS);
  MyMatrix<T> Mtot = MatrixFromVectorFamily(LVect);
  std::ofstream os(OutFile);
  os << "return " << StringMatrixGAP(Mtot) << ";\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 5) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::string FileCoxMat = argv[1];
    //
    std::string opt_se = argv[2];
    bool only_spherical = true;
    bool setval = false;
    if (opt_se == "spherical") {
      only_spherical = true;
      setval = true;
    }
    if (opt_se == "euclidean") {
      only_spherical = false;
      setval = true;
    }
    if (!setval) {
      std::cerr << "We have opt_se=" << opt_se << "\n";
      std::cerr << "Only allowed values are \"spherical\" and \"euclidean\"\n";
      throw TerminalException{1};
    }
    //
    std::string opt_lor = argv[3];
    bool only_lorentzian = true;
    setval = false;
    if (opt_lor == "lorentzian") {
      only_lorentzian = true;
      setval = true;
    }
    if (opt_lor == "general") {
      only_lorentzian = false;
      setval = true;
    }
    if (!setval) {
      std::cerr << "We have opt_lor=" << opt_lor << "\n";
      std::cerr << "Only allowed values are \"lorentzian\" and \"general\"\n";
      throw TerminalException{1};
    }
    //
    DiagramSelector DS;
    DS.OnlySimplyLaced = false;
    DS.OnlyLorentzianAdmissible = only_lorentzian;
    DS.OnlySpherical = only_spherical;
    //
    std::string OutFile = argv[4];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T>(FileCoxMat, DS, OutFile);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of COXDYN_FindExtensionsCoxMat\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in COXDYN_FindExtensionsCoxMat\n";
    exit(e.eVal);
  }
  runtime(time);
}
