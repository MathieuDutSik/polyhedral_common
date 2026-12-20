// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Group.h"
#include "Permutation.h"
#include "HermitianLattice.h"
#include "Arithmetic_dispatch_types.h"
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

/*
  The pieces (L_2, zeta) of GENUS_GlueIsometry factors: one pair per
  hermitian genus over Z[zeta_d] of rank b, positive definite, whose trace
  lattice is even with det dividing N (HermitianLattice.h), written as a
  list of Gram matrices and isometries acting on the columns (g^T G g = G),
  in turn, as HermitianPieces.jl does with Hecke.jl.

    GENUS_HermitianPieces d b N OutFile
    GENUS_HermitianPieces --jobs FileJobs   (lines "d b N E OutFile", E
                                              unused, as for
                                              HermitianPieces.jl)

  and, for the comparisons with hermitian_genera of Hecke.jl:

    GENUS_HermitianPieces genera d b N
        a line "d b N number": the hermitian genera of rank b over
        Q(zeta_d) / Q(zeta_d)^+ with scales between O_E and N O_E
        (HermitianGenus.h)
    GENUS_HermitianPieces compare FilePieces d b N
        every invariant (HermitianPairInvariant) of the pieces of the file
        (Gram matrices and isometries acting on the columns, in turn) is
        one of the pieces of the search; the missing ones, then a line
        "file= ours= missing="
    GENUS_HermitianPieces invariants FilePieces d
        the invariant of each pair of the file, and whether they are
        distinct
    GENUS_HermitianPieces primes dmax lmax
        lines "d l kind primes e0": for 3 <= d <= dmax, d not 2 mod 4, and
        the primes l < lmax, the type of the primes of Q(zeta_d)^+ over l
        in Q(zeta_d) (0 split, 1 inert, 2 ramified), their number and
        their ramification index (HermPrimesAbove)
 */

using Tidx = uint32_t;
using Telt = permutalib::SingleSidedPerm<Tidx>;
using Tgroup = permutalib::Group<Telt, mpz_class>;

template <typename T, typename Tint>
void WritePieces(int64_t d, int b, Tint const &N, std::string const &out) {
  std::vector<std::pair<MyMatrix<T>, MyMatrix<T>>> pieces =
      HermitianPieces<T, Tint, Tgroup>(d, b, N, std::cerr);
  std::ofstream os(out);
  os << 2 * pieces.size() << "\n";
  for (auto const &[G, P] : pieces) {
    WriteMatrix(os, G);
    WriteMatrix(os, MyMatrix<T>(P.transpose()));
  }
  std::cout << out << ": " << pieces.size() << " pieces" << std::endl;
}

void PrintPrimes(int64_t dmax, int64_t lmax) {
  for (int64_t d = 3; d <= dmax; d++) {
    if (d % 4 == 2) {
      continue;
    }
    for (int64_t l = 2; l < lmax; l++) {
      if (!IsPrime(l)) {
        continue;
      }
      HermPrimeData pd = HermPrimesAbove(d, l);
      std::cout << d << " " << l << " " << static_cast<int>(pd.kind) << " " << pd.n_prime << " "
                << pd.e0 << "\n";
    }
  }
}

template <typename Tint> void PrintGenera(int64_t d, int b, Tint const &N) {
  std::vector<HermPrimeSymbols> ps = HermitianPrimeSymbols(d, b, N);
  std::cout << d << " " << b << " " << N << " "
            << HermitianGlobalGenera(ps).size() << "\n";
}

template <typename T, typename Tint>
void ComparePieces(std::string const &file, int64_t d, int b,
                   Tint const &N) {
  std::vector<MyMatrix<T>> lst = ReadListMatrixFile<T>(file);
  std::set<std::string> ours;
  for (auto const &pr : HermitianPieces<T, Tint, Tgroup>(d, b, N, std::cerr)) {
    ours.insert(HermitianPairInvariant<T, Tint>(pr.first, pr.second, d));
  }
  size_t n_missing = 0, n_file = 0;
  for (size_t i = 0; i + 1 < lst.size(); i += 2) {
    n_file++;
    std::string inv = HermitianPairInvariant<T, Tint>(
        lst[i], MyMatrix<T>(lst[i + 1].transpose()), d);
    if (ours.count(inv) == 0) {
      n_missing++;
      std::cout << "missing: " << inv << "\n";
    }
  }
  std::cout << "file=" << n_file << " ours=" << ours.size()
            << " missing=" << n_missing << "\n";
}

template <typename T, typename Tint>
void PrintInvariants(std::string const &file, int64_t d) {
  std::vector<MyMatrix<T>> lst = ReadListMatrixFile<T>(file);
  std::set<std::string> seen;
  size_t n_dup = 0;
  for (size_t i = 0; i + 1 < lst.size(); i += 2) {
    std::string inv = HermitianPairInvariant<T, Tint>(
        lst[i], MyMatrix<T>(lst[i + 1].transpose()), d);
    std::cout << inv << "\n";
    if (!seen.insert(inv).second) {
      n_dup++;
    }
  }
  std::cout << "pieces=" << lst.size() / 2 << " distinct=" << seen.size()
            << " duplicates=" << n_dup << "\n";
}

void PrintUsage() {
  std::cerr << "GENUS_HermitianPieces d b N OutFile\n";
  std::cerr << "GENUS_HermitianPieces --jobs FileJobs\n";
  std::cerr << "GENUS_HermitianPieces genera d b N\n";
  std::cerr << "GENUS_HermitianPieces compare FilePieces d b N\n";
  std::cerr << "GENUS_HermitianPieces invariants FilePieces d\n";
  std::cerr << "GENUS_HermitianPieces primes dmax lmax\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line, default "
            << default_rational_integer_arithmetic_by_library()
            << ", possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

// The modes using the arithmetic. Returns 0 for the modes compare and
// invariants, 1 for the modes writing pieces, -1 when no mode matches.
template <typename T, typename Tint> int process(int argc, char *argv[]) {
  std::string mode = (argc > 1) ? argv[1] : "";
  if (mode == "compare" && argc == 6) {
    ComparePieces<T, Tint>(argv[2], std::stoll(argv[3]), std::stoi(argv[4]),
                           ParseScalar<Tint>(argv[5]));
    return 0;
  }
  if (mode == "invariants" && argc == 4) {
    PrintInvariants<T, Tint>(argv[2], std::stoll(argv[3]));
    return 0;
  }
  if (mode == "genera" && argc == 5) {
    PrintGenera<Tint>(std::stoll(argv[2]), std::stoi(argv[3]),
                      ParseScalar<Tint>(argv[4]));
    return 0;
  }
  if (argc == 3 && mode == "--jobs") {
    std::ifstream is(argv[2]);
    std::string line;
    while (std::getline(is, line)) {
      std::istringstream ls(line);
      int64_t d;
      int b;
      std::string N_s, E_s, out;
      if (line.empty() || line[0] == '#' ||
          !(ls >> d >> b >> N_s >> E_s >> out)) {
        continue;
      }
      WritePieces<T, Tint>(d, b, ParseScalar<Tint>(N_s), out);
    }
    return 1;
  }
  if (argc == 5) {
    WritePieces<T, Tint>(std::stoll(argv[1]), std::stoi(argv[2]),
                         ParseScalar<Tint>(argv[3]), argv[4]);
    return 1;
  }
  return -1;
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    std::string mode = (argc > 1) ? argv[1] : "";
    if (mode == "primes" && argc == 4) {
      PrintPrimes(std::stoll(argv[2]), std::stoll(argv[3]));
      return 0;
    }
    int status = -1;
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          status = process<T, Tint>(argc, argv);
        });
    dispatch.run(arith);
    if (status == 0) {
      return 0;
    }
    if (status == -1) {
      PrintUsage();
      return -1;
    }
    std::cerr << "Normal termination of GENUS_HermitianPieces\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_HermitianPieces\n";
    exit(e.eVal);
  }
  runtime(time);
}
