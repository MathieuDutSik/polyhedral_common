// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "MAT_MatrixInt.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T>
void process(std::string const &FileExt, std::string const &FileSave) {
  MyMatrix<T> eMat = ReadMatrixFile<T>(FileExt);
  std::cerr << "After read matrix\n";
  AffineBasisResult eBasRes = ComputeAffineBasis<T>(eMat);
  std::cerr << "result=" << eBasRes.result << "\n";
  if (eBasRes.result == true) {
    int n = eBasRes.ListIdx.size();
    std::cerr << "ListIdx=";
    for (int i = 0; i < n; i++)
      std::cerr << eBasRes.ListIdx[i] << " ";
    std::cerr << "\n";
    //
    MyMatrix<T> eBasis = SelectRow(eMat, eBasRes.ListIdx);
    T eDet = DeterminantMat(eBasis);
    std::cerr << "eDet=" << eDet << "\n";
    std::ofstream BASfs(FileSave);
    BASfs << "return ";
    WriteMatrixGAP(BASfs, eBasis);
    BASfs << ";\n";
  }
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 3) {
      std::cerr << "This program is used as\n";
      std::cerr << "POLY_CreateAffineBasis [eMat] [FileSave]\n";
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line\n";
      std::cerr << "\n";
      std::cerr << "eMat: the symmetric matrix which we want to express\n";
      std::cerr << "\narithmetic (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_arithmetics_by_library(std::cerr);
      return -1;
    }
    std::cerr << "Reading input\n";
    std::string FileExt = argv[1];
    std::string FileSave = argv[2];
    ArithmeticDispatch dispatch;
    add_rational_arithmetics_by_library(
        dispatch, [&]<typename T>() -> void { process<T>(FileExt, FileSave); });
    dispatch.run(arith);
    std::cerr << "Normal termination of POLY_CreateAffineBasis\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in POLY_CreateAffineBasis\n";
    exit(e.eVal);
  }
  runtime(time1);
}
