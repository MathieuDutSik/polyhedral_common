// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "coxeter_dynkin.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

static void PrintUsage() {
  std::cerr
      << "COXDYN_FindExtensions [strin] [opt_sph_eucl] [opt_lorentzian]\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line\n";
  std::cerr << "arithmetic (default "
            << default_rational_integer_arithmetic_by_library()
            << "), possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T>
void process(std::string const &str, DiagramSelector const &DS,
             bool only_spherical) {
  MyMatrix<T> M = string_to_coxdyn_matrix<T>(str);
  std::vector<std::string> LOut;
  std::vector<MyVector<T>> LVect = FindDiagramExtensions(M, DS);
  for (auto &eV : LVect) {
    MyMatrix<T> Mext = ExtendMatrix(M, eV);
    std::string stro = coxeter_dynkin_matrix_to_string(Mext);
    LOut.push_back(stro);
  }
  size_t len = LVect.size();
  std::cerr << "input = " << str << " only_spherical=" << only_spherical
            << "\n";
  for (size_t i = 0; i < len; i++)
    std::cerr << "i=" << i << " diag=" << LOut[i]
              << " v=" << StringVector(LVect[i]) << "\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 4) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::string str = argv[1];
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
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T>(str, DS, only_spherical);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of COXDYN_FindExtensions\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in COXDYN_FindExtensions\n";
    exit(e.eVal);
  }
  runtime(time);
}
