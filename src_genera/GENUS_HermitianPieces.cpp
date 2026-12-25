// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Group.h"
#include "Permutation.h"
#include "HermitianLattice.h"
#include "HermitianGenera.h"
#include "Arithmetic_dispatch_types.h"
#include "parsing.h"
#include <fstream>
#include <map>
#include <optional>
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
        (HermitianGenera over the order Z[zeta_d], HermitianGenera.h)
    GENUS_HermitianPieces genera FileCases
        the same for each line "d b N ..." of the file, the orders and
        their prime ideals computed once per d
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
        their ramification index over l, from the Dirichlet characters
        (DecomposePrimeCM, ScalarAbelianField.h)
 */

using Tidx = uint32_t;
using Telt = permutalib::SingleSidedPerm<Tidx>;
using Tgroup = permutalib::Group<Telt, mpz_class>;

/*
  The check of a case d b N: Q(zeta_d) is a CM field (d >= 3), b and N are
  positive; the reason why not, empty when they are.
 */
template <typename Tint>
std::optional<std::string> PiecesCaseError(int64_t d, int b, Tint const &N) {
  if (d < 3) {
    return "d = " + std::to_string(d) + ": Q(zeta_d) is Q for d <= 2, not a "
           "CM field";
  }
  if (b < 1) {
    return "the rank b = " + std::to_string(b) + " is not positive";
  }
  if (N < 1) {
    return std::string("the determinant bound N is not positive");
  }
  return {};
}

// The case d b N checked (PiecesCaseError), what naming it in the message.
template <typename Tint>
void CheckPiecesCase(int64_t d, int b, Tint const &N, std::string const &what) {
  std::optional<std::string> err = PiecesCaseError(d, b, N);
  if (err) {
    std::cerr << "GENUS_HermitianPieces: " << what << ": " << *err << "\n";
    throw TerminalException{1};
  }
}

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

template <typename Tint> void PrintPrimes(int64_t dmax, Tint const &lmax) {
  for (int64_t d = 3; d <= dmax; d++) {
    if (d % 4 == 2) {
      continue;
    }
    AbelianField F{NormalizeCyclotomicIndex(d), {1}};
    for (Tint l(2); l < lmax; l++) {
      if (!IsPrime(l)) {
        continue;
      }
      CMPrimeDecomposition dec = DecomposePrimeCM(F, l);
      std::cout << d << " " << l << " " << static_cast<int>(dec.type) << " "
                << dec.K.g << " " << dec.K.e << "\n";
    }
  }
}

/*
  The genera of rank b over Z[zeta_d] with scales between O_E and N O_E,
  of any determinant: at the primes of K_0 over 2, over the ramified prime
  and over those of N, the scale of N O_E at P is e(P) v_l(N). The order
  and its prime ideals are kept by d, for the cases of a file.
 */
template <typename T, typename Tint> struct CyclotomicGeneraData {
  NumberFieldOrder<T, Tint> ord;
  HermGeneraPrimeCache<Tint> prime_cache;
};

template <typename T, typename Tint>
void PrintGenera(std::map<int64_t, CyclotomicGeneraData<T, Tint>> &data,
                 int64_t d, int b, Tint const &N) {
  int64_t dn = NormalizeCyclotomicIndex(d);
  auto iter = data.find(dn);
  if (iter == data.end()) {
    CyclotomicGeneraData<T, Tint> cd{NumberFieldOrderOfField<T, Tint>(
        NumberFieldCyclotomic<T>(dn), false, std::cerr), {}};
    iter = data.emplace(dn, std::move(cd)).first;
  }
  NumberFieldOrder<T, Tint> const &ord = iter->second.ord;
  HermGeneraPrimeCache<Tint> &cache = iter->second.prime_cache;
  std::set<Tint> l_ell{Tint(2)};
  for (Tint const &f :
       PrimeDivisors(T_abs(DeterminantMat(ord.trace_norm_form())))) {
    l_ell.insert(f);
  }
  if (N > 1) {
    for (Tint const &f : PrimeDivisors(N)) {
      l_ell.insert(f);
    }
  }
  std::vector<std::pair<Tint, std::map<size_t, HermGeneraBounds>>> l_bound;
  for (Tint const &ell : l_ell) {
    if (cache.count(ell) == 0) {
      cache.emplace(ell, HermGeneraEllCache<Tint>{PrimeIdealsAbove(ord, ell), {}});
    }
    std::vector<PrimeIdeal<Tint>> const &l_prime = cache.at(ell).l_prime;
    int vN = UniversalScalarConversion<int, size_t>(prime_valuation(N, ell));
    std::map<size_t, HermGeneraBounds> bmap;
    for (auto const &p : HermK0PrimesAbove(ord, l_prime)) {
      bmap[p.i_P] = HermGeneraBounds{{}, 0, l_prime[p.i_P].e * vN};
    }
    l_bound.push_back({ell, bmap});
  }
  std::cout << d << " " << b << " " << N << " "
            << HermitianGenera(ord, b, l_bound, 0, cache, std::cerr).size()
            << std::endl;
}

// The cases of a file, lines "d b N ..." (the rest ignored), # comments.
template <typename T, typename Tint> void PrintGeneraFile(std::string const &file) {
  std::ifstream is(file);
  if (!is) {
    std::cerr << "GENUS_HermitianPieces: cannot open " << file << "\n";
    throw TerminalException{1};
  }
  std::map<int64_t, CyclotomicGeneraData<T, Tint>> data;
  std::string line;
  while (std::getline(is, line)) {
    std::istringstream ls(line);
    int64_t d;
    int b;
    std::string N_s;
    if (line.empty() || line[0] == '#' || !(ls >> d >> b >> N_s)) {
      continue;
    }
    Tint N =
        ParseCheckedScalar<Tint>(N_s, "GENUS_HermitianPieces: N of " + file);
    CheckPiecesCase(d, b, N, file + ", line " + line);
    PrintGenera<T, Tint>(data, d, b, N);
  }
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
  std::cerr << "GENUS_HermitianPieces genera FileCases\n";
  std::cerr << "GENUS_HermitianPieces compare FilePieces d b N\n";
  std::cerr << "GENUS_HermitianPieces invariants FilePieces d\n";
  std::cerr << "GENUS_HermitianPieces primes dmax lmax\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line, default "
            << default_rational_integer_arithmetic_by_library()
            << ", possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

// The modes using the arithmetic. Returns 0 for the modes compare,
// invariants, genera and primes, 1 for the modes writing pieces, -1 when
// no mode matches.
template <typename T, typename Tint> int process(int argc, char *argv[]) {
  std::string mode = (argc > 1) ? argv[1] : "";
  if (mode == "compare" && argc == 6) {
    int64_t d = ParseCheckedScalar<int64_t>(argv[3], "d");
    int b = ParseCheckedScalar<int>(argv[4], "b");
    Tint N = ParseCheckedScalar<Tint>(argv[5], "N");
    CheckPiecesCase(d, b, N, "compare");
    ComparePieces<T, Tint>(argv[2], d, b, N);
    return 0;
  }
  if (mode == "invariants" && argc == 4) {
    int64_t d = ParseCheckedScalar<int64_t>(argv[3], "d");
    CheckPiecesCase(d, 1, Tint(1), "invariants");
    PrintInvariants<T, Tint>(argv[2], d);
    return 0;
  }
  if (mode == "primes" && argc == 4) {
    PrintPrimes<Tint>(ParseCheckedScalar<int64_t>(argv[2], "dmax"),
                      ParseCheckedScalar<Tint>(argv[3], "lmax"));
    return 0;
  }
  if (mode == "genera" && argc == 5) {
    std::map<int64_t, CyclotomicGeneraData<T, Tint>> data;
    int64_t d = ParseCheckedScalar<int64_t>(argv[2], "d");
    int b = ParseCheckedScalar<int>(argv[3], "b");
    Tint N = ParseCheckedScalar<Tint>(argv[4], "N");
    CheckPiecesCase(d, b, N, "genera");
    PrintGenera<T, Tint>(data, d, b, N);
    return 0;
  }
  if (mode == "genera" && argc == 3) {
    PrintGeneraFile<T, Tint>(argv[2]);
    return 0;
  }
  if (argc == 3 && mode == "--jobs") {
    std::ifstream is(argv[2]);
    if (!is) {
      std::cerr << "GENUS_HermitianPieces: cannot open " << argv[2] << "\n";
      throw TerminalException{1};
    }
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
      Tint N = ParseCheckedScalar<Tint>(
          N_s, "GENUS_HermitianPieces: N of " + std::string(argv[2]));
      CheckPiecesCase(d, b, N, std::string(argv[2]) + ", line " + line);
      WritePieces<T, Tint>(d, b, N, out);
    }
    return 1;
  }
  if (argc == 5) {
    int64_t d = ParseCheckedScalar<int64_t>(argv[1], "d");
    int b = ParseCheckedScalar<int>(argv[2], "b");
    Tint N = ParseCheckedScalar<Tint>(argv[3], "N");
    CheckPiecesCase(d, b, N, "d b N");
    WritePieces<T, Tint>(d, b, N, argv[4]);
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
