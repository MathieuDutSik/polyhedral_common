// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#include "NumberTheory.h"
#include "SHORT_Realizability.h"
#include "SHORT_Enumeration.h"
#include "Arithmetic_dispatch_types.h"

template <typename T>
void process(std::string const &FilePrime, std::string const &FileIn,
             std::string const &FileOut) {
  std::vector<PrimeListAllowed> ListP;
  std::cerr << "FilePrime=" << FilePrime << "\n";
  std::ifstream is(FilePrime);
  int n;
  is >> n;
  std::cerr << "n=" << n << "\n";
  int nbPrime;
  is >> nbPrime;
  std::cerr << "nbPrime=" << nbPrime << "\n";
  for (int iPrime = 0; iPrime < nbPrime; iPrime++) {
    int ePrime;
    is >> ePrime;
    std::cerr << "iPrime=" << iPrime << " ePrime=" << ePrime << "\n";
    bool DoWeListFeasible;
    is >> DoWeListFeasible;
    std::cerr << "DoWeListFeasible=" << DoWeListFeasible << "\n";
    int nbCase;
    is >> nbCase;
    std::cerr << "nbCase=" << nbCase << "\n";
    std::vector<MyVector<int>> ListCases;
    for (int iCase = 0; iCase < nbCase; iCase++) {
      MyVector<int> eCase(n);
      std::cerr << "iCase=" << iCase << " / " << nbCase << "\n";
      for (int i = 0; i < n; i++) {
        int eVal;
        is >> eVal;
        eCase(i) = eVal;
      }
      ListCases.push_back(eCase);
    }
    PrimeListAllowed eCaseP{ePrime, DoWeListFeasible, ListCases};
    ListP.push_back(eCaseP);
  }
  std::cerr << "We have ListP\n";
  //
  std::ifstream isI(FileIn);
  std::ofstream osO(FileOut);
  osO << "return [";
  bool IsFirst = true;
  int nbCase = 0;
  int nbCaseCorr = 0;
  while (1) {
    int eStatus;
    isI >> eStatus;
    std::cerr << "nbCase=" << nbCase << " nbCaseCorr=" << nbCaseCorr << "\n";
    if (eStatus == 0)
      break;
    MyMatrix<T> M = ReadMatrix<T>(isI);
    //      std::cerr << "Before IsMathingListOfPrime\n";
    bool test = IsMatchingListOfPrimes(ListP, M);
    //      std::cerr << "After IsMathingListOfPrime\n";
    if (test) {
      if (!IsFirst)
        osO << ",\n";
      IsFirst = false;
      WriteMatrixGAP(osO, M);
      nbCaseCorr++;
    }
    nbCase++;
  }
  osO << "];\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 4) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr
          << "SHORT_CheckPrimeRealizability [FilePrime] [FileIn] [FileOut]\n";
      std::cerr << "\n";
      std::cerr
          << "[FilePrime] : The input file of the list of primes considered\n";
      std::cerr << "[FileIn]    : The input file of the system\n";
      std::cerr
          << "[FileOut]   : The output file of the program (GAP readable)\n";
      std::cerr << "with optionally arithmetic=NAME anywhere on the command "
                   "line,\n";
      std::cerr << "arithmetic (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    //
    std::string FilePrime = argv[1];
    std::string FileIn = argv[2];
    std::string FileOut = argv[3];
    //
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T>(FilePrime, FileIn, FileOut);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of SHORT_CheckPrimeRealizability\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in SHORT_CheckPrimeRealizability\n";
    exit(e.eVal);
  }
  runtime(time1);
}
