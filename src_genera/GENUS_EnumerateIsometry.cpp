// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Arithmetic_dispatch_types.h"
#include "Group.h"
#include "Permutation.h"
#include "GenusEnumerationGroup.h"
#include "GenusEnumeration_parsing.h"
#include "GenusEnumerationGroup_parsing.h"
#include "parsing.h"
#include <optional>
#include <string>
#include <utility>
#include <vector>
// clang-format on

/*
  The classes of pairs (L, g) in the genus of a pair, g an isometry of
  finite order, by the sigma-stable Kneser neighbors, until the mass of
  the genus of the pair (GENUS_IsometryMass) is reached. See
  GenusEnumerationGroup.h. With k isometries per seed, the classes of
  (L, G) for the finite abelian group G = <g_1, ..., g_k>, the mass then
  given by GENUS_IsometryMass (GroupGenusMass); generators that do not commute give
  the classes of (L, G) for a non-abelian G, by the G-stable neighbors of
  the irreducible isotropic submodules.

  Exit status: 0 when the mass closed, 2 when the classes found weigh less
  than the target (incomplete), 3 when they weigh more (the target is
  wrong); see CheckGenusEnumerationGroupResult.
 */

template <typename T, typename Tint, typename Tgroup>
void process(std::string const &FileGram, std::string const &FileIsom,
             std::string const &FileMass, std::string const &OutFormat,
             std::string const &prime_str, size_t max_n_prime,
             PairMethods const &methods,
             std::ostream &os) {
  std::vector<MyMatrix<T>> ListGram = ReadListMatrixFile<T>(FileGram);
  std::vector<MyMatrix<T>> ListIsom = ReadListMatrixFile<T>(FileIsom);
  if (ListGram.empty() || ListIsom.empty() ||
      ListIsom.size() % ListGram.size() != 0) {
    std::cerr << "GENUS_EnumerateIsometry: the isometry file must hold k "
                 "isometries per Gram matrix, k >= 1\n";
    throw TerminalException{1};
  }
  size_t k = ListIsom.size() / ListGram.size();
  std::vector<std::pair<MyMatrix<T>, std::vector<MyMatrix<T>>>> ListSeed;
  for (size_t i = 0; i < ListGram.size(); i++) {
    MyMatrix<T> const &A = ListGram[i];
    if (!IsSymmetricMatrix(A) || !IsPositiveDefinite(A, std::cerr)) {
      std::cerr << "GENUS_EnumerateIsometry: a Gram matrix is not symmetric "
                   "positive definite\n";
      throw TerminalException{1};
    }
    std::vector<MyMatrix<T>> ListG;
    for (size_t j = 0; j < k; j++) {
      MyMatrix<T> const &g = ListIsom[i * k + j];
      if (g.transpose() * A * g != A) {
        std::cerr << "GENUS_EnumerateIsometry: g^T A g is not A for a seed\n";
        throw TerminalException{1};
      }
      ListG.push_back(g);
    }
    ListSeed.push_back({A, ListG});
  }
  Tint prime =
      ParseCheckedScalar<Tint>(prime_str, "GENUS_EnumerateIsometry: prime");
  if (prime != Tint(0) && !IsPrime(prime)) {
    std::cerr << "GENUS_EnumerateIsometry: prime = " << prime_str
              << " is neither 0 nor a prime\n";
    throw TerminalException{1};
  }
  std::optional<std::string> seed_error =
      GenusEnumerationAbelianGroupInputError<T, Tint>(ListSeed, prime);
  if (seed_error) {
    std::cerr << "GENUS_EnumerateIsometry: " << *seed_error << "\n";
    throw TerminalException{1};
  }
  using Tmass = typename GenusEnumerationGroupResult<T, Tint, Tgroup>::Tmass;
  Tmass TotalMass = ReadMassFile<Tmass>(FileMass);
  GenusEnumerationGroupResult<T, Tint, Tgroup> result =
      GenusEnumerationAbelianGroup<T, Tint, Tgroup>(
          ListSeed, TotalMass, prime, max_n_prime, methods,
          std::cerr);
  WriteGenusEnumerationGroupResult(os, result, OutFormat);
  CheckGenusEnumerationGroupResult(result);
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    // the group orders are in TintGroup, whatever the arithmetic of the
    // coordinates T / Tint chosen by arithmetic=
    using Tidx = uint32_t;
    using Telt = permutalib::SingleSidedPerm<Tidx>;
    using TintGroup = mpz_class;
    using Tgroup = permutalib::Group<Telt, TintGroup>;
    // empty when not given: gmp, or flint in a build without gmp (see
    // DISABLE_GMP_ARITHMETIC)
    std::string arith = ExtractArithmeticOption(argc, argv, "");
    PairMethods methods = ExtractPairMethodsOptions(argc, argv);
    ArithmeticDispatch dispatch;
    if (argc < 4 || argc > 8) {
      std::cerr << "GENUS_EnumerateIsometry [Gram] [Isometry] [Mass] "
                   "[OutFormat] [OutFile] [prime] [max_prime]\n";
      std::cerr << "\n";
      std::cerr << "Gram     (input) : the Gram matrices of the seeds, in the\n";
      std::cerr << "                   ListMatrix format\n";
      std::cerr << "Isometry (input) : their isometries g (g^T A g = A), in\n";
      std::cerr << "                   the ListMatrix format, k per seed\n";
      std::cerr << "                   (consecutive), generating a finite\n";
      std::cerr << "                   group\n";
      std::cerr << "Mass     (input) : the mass of the genus of the pair, as\n";
      std::cerr << "                   \"num den\" (GENUS_IsometryMass)\n";
      std::cerr << "OutFormat        : Summary (default) or GAP\n";
      std::cerr << "OutFile          : stderr (default), stdout or a file\n";
      std::cerr << "prime            : 0 (default): the good primes in\n";
      std::cerr << "                   increasing order; otherwise only that\n";
      std::cerr << "                   prime, which must not divide m det\n";
      std::cerr << "                   (m the exponent of the group)\n";
      std::cerr << "max_prime        : the number of primes brought in at\n";
      std::cerr << "                   most when prime = 0 (default 6)\n";
      std::cerr << "\n";
      std::cerr << "Exit status: 0 complete, 2 incomplete (the classes found\n";
      std::cerr << "weigh less than the mass), 3 the mass is exceeded (the\n";
      std::cerr << "target is wrong), 1 an error.\n";
      std::cerr << "recognition=canonical|isomorphism|auto (anywhere,\n";
      std::cerr << "        optional, default auto): how a neighbor is\n";
      std::cerr << "        recognized among the known classes, by the\n";
      std::cerr << "        canonical form of the pair or by isometry tests;\n";
      std::cerr << "        auto runs both on the first neighbors, then the\n";
      std::cerr << "        faster\n";
      std::cerr << "canonical_method=, isomorphism_method=,\n";
      std::cerr << "automorphism_method= (anywhere, optional, default\n";
      std::cerr << "        heuristic): the methods of the canonical form, of\n";
      std::cerr << "        the isometry tests and of the centralizers, as\n";
      std::cerr << "        NAME or plesken_souvignier:FAMILY (FAMILY among\n";
      std::cerr << "        zspan_closure, root_zspan_closure,\n";
      std::cerr << "        shells_zbasis, shells_fullrank);\n";
      std::cerr << "        the methods that apply to pairs:\n";
      for (auto &entry : ListLatticeStabCanIsomMethod()) {
        if (entry.several_forms) {
          std::cerr << "  " << entry.name << " : " << entry.description
                    << "\n";
        }
      }
      std::cerr << "arithmetic=NAME (anywhere, optional, default gmp, or\n";
      std::cerr << "        flint in a build without gmp): the arithmetic of\n";
      std::cerr << "        the computation, among\n";
      // the entries of dispatch are registered further down
      ArithmeticDispatch doc_dispatch;
      add_rational_integer_arithmetics_by_library(
          doc_dispatch, []<typename T, typename Tint>() -> void {});
      doc_dispatch.print_descriptions(std::cerr);
      return -1;
    }
    std::string FileGram = argv[1];
    std::string FileIsom = argv[2];
    std::string FileMass = argv[3];
    std::string OutFormat = (argc >= 5) ? argv[4] : "Summary";
    std::string OutFile = (argc >= 6) ? argv[5] : "stderr";
    std::string prime = (argc >= 7) ? argv[6] : "0";
    // checked before the enumeration, whose result is lost otherwise
    if (OutFormat != "Summary" && OutFormat != "GAP") {
      std::cerr << "GENUS_EnumerateIsometry: OutFormat = " << OutFormat
                << " is not Summary or GAP\n";
      throw TerminalException{1};
    }
    size_t max_n_prime =
        (argc >= 8) ? ParseCheckedScalar<size_t>(
                          argv[7], "GENUS_EnumerateIsometry: max_prime")
                    : 6;
    add_rational_integer_arithmetics_by_library(
        dispatch, [&]<typename T, typename Tint>() -> void {
          auto f = [&](std::ostream &os) -> void {
            process<T, Tint, Tgroup>(FileGram, FileIsom, FileMass, OutFormat, prime,
                                     max_n_prime, methods, os);
          };
          FILE_PrintStderrStdoutFile(OutFile, f);
        });
    if (arith.empty()) {
      arith = default_rational_integer_arithmetic_by_library();
    }
    dispatch.run(arith);
    std::cerr << "Normal termination of GENUS_EnumerateIsometry\n";
  } catch (GenusMassExceededException const &) {
    std::cerr << "GENUS_EnumerateIsometry: ERROR: the classes found weigh "
                 "more than the target mass, which is therefore wrong\n";
    exit(GENUS_EXIT_MASS_EXCEEDED);
  } catch (GenusMassNotClosedException const &) {
    std::cerr << "GENUS_EnumerateIsometry: INCOMPLETE: the mass did not "
                 "close; another prime or another seed is needed\n";
    exit(GENUS_EXIT_MASS_NOT_CLOSED);
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_EnumerateIsometry\n";
    exit(e.eVal);
  }
  runtime(time);
}
