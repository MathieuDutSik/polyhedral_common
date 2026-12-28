// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "QuadraticIndefinite.h"
#include "Arithmetic_dispatch_types.h"
#include "HermitianGenusSymbol_parsing.h"
#include <string>
#include <vector>
// clang-format on

/*
  GENUS_QuadraticIndefinite: representatives of the isometry classes of the
  genus of a quadratic lattice of rank >= 3 over a totally real field K,
  indefinite at some real place: one per improper spinor genus
  (QuadraticIndefinite.h).

    GENUS_QuadraticIndefinite [description] [OutFormat] [OutFile]

  The description is that of GENUS_GenusSymbols: the ring (a NumberField
  with the identity involution), the form, and the optional generators of
  the lattice. OutFormat is GAP or CPP. GAP gives a record with:
  - n_class and n_proper, the numbers of isometry and proper classes;
  - n_neg, the negative index of the form at each real place;
  - ListGram, the Gram matrices of the trace form Tr_{K/Q} on the Z-bases;
  - ListGenerators, for each representative the matrices g_0, ...,
    g_{deg-1} of its generators, in the format of the description files;
  - ListPrime, the primes of the neighbors used.
  CPP gives the number of classes, then the Gram matrices of the trace form.
 */

constexpr int MAX_NEIGHBOR_PRIME = 100000;

template <typename T, typename Tint>
void process(std::string const &FileDesc, std::string const &OutFormat,
             std::string const &OutFile) {
  with_quad_lattice_of_file<T, Tint>(FileDesc, "GENUS_QuadraticIndefinite",
      [&](RealifiedRing<T, Tint> const &ring, MyMatrix<T> const &A,
          OrderLattice<T, Tint> const &L) -> void {
    NumberFieldOrder<T, Tint> const &ord = L.ord.get();
    int m = ring.m;
    if (m < 3) {
      std::cerr << "GENUS_QuadraticIndefinite: the lattice has rank " << m
                << ", the representatives are done for rank >= 3\n";
      throw TerminalException{1};
    }
    if (DeterminantMat(UniversalMatrixConversion<T, Tint>(L.G)) == 0) {
      std::cerr << "GENUS_QuadraticIndefinite: the form is degenerate\n";
      throw TerminalException{1};
    }
    // the largest rational prime of the neighbors searched: the search
    // stops as soon as every class is found, so the bound is only reached
    // when the primes up to it do not generate the group of the spinor
    // genera
    Tint max_prime = UniversalScalarConversion<Tint, int>(MAX_NEIGHBOR_PRIME);
    QuadIndefiniteResult<T, Tint> res =
        QuadIndefiniteRepresentatives<T, Tint>(ord, ring, A, max_prime, std::cerr);
    if (res.definite) {
      std::cerr << "GENUS_QuadraticIndefinite: the form is definite at every "
                   "real place (GENUS_QuadraticEnumerate enumerates the "
                   "definite genera)\n";
      throw TerminalException{1};
    }
    if (!res.done) {
      std::cerr << "GENUS_QuadraticIndefinite: not done: " << res.reason << "\n";
      throw TerminalException{1};
    }
    MyMatrix<T> B_T = UniversalMatrixConversion<T, Tint>(ring.B);
    std::vector<MyMatrix<T>> l_gram;
    for (auto const &B : res.l_basis) {
      l_gram.push_back(B * B_T * B.transpose());
    }
    std::cerr << "GENUS_QuadraticIndefinite: " << l_gram.size()
              << " isometry classes, 2^" << res.dim_proper
              << " proper classes\n";
    auto f = [&](std::ostream &os) -> void {
      if (OutFormat == "CPP") {
        os << l_gram.size() << "\n";
        for (auto const &M : l_gram) {
          WriteMatrix(os, M);
        }
        return;
      }
      os << "return rec(n_class:=" << l_gram.size() << ", n_proper:=2^"
         << res.dim_proper << ", n_neg:=[";
      for (size_t i = 0; i < res.n_neg.size(); i++) {
        os << (i > 0 ? "," : "") << res.n_neg[i];
      }
      os << "],\nListGram:=[";
      for (size_t i = 0; i < l_gram.size(); i++) {
        os << (i > 0 ? ",\n" : "");
        WriteMatrixGAP(os, l_gram[i]);
      }
      os << "],\nListGenerators:=[";
      for (size_t i = 0; i < res.l_basis.size(); i++) {
        os << (i > 0 ? ",\n" : "") << "[";
        std::vector<MyMatrix<T>> l_g = herm_lattice_generators(ord, ring, res.l_basis[i]);
        for (size_t k = 0; k < l_g.size(); k++) {
          os << (k > 0 ? ", " : "");
          WriteMatrixGAP(os, l_g[k]);
        }
        os << "]";
      }
      os << "],\nListPrime:=[";
      for (size_t i = 0; i < res.l_prime.size(); i++) {
        os << (i > 0 ? ", " : "") << "\"" << res.l_prime[i] << "\"";
      }
      os << "]);\n";
    };
    FILE_PrintStderrStdoutFile(OutFile, f);
  });
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 2 && argc != 4) {
      std::cerr << "This program is used as\n";
      std::cerr << "GENUS_QuadraticIndefinite [description] [OutFormat] "
                   "[OutFile]\n";
      std::cerr << "with OutFormat GAP or CPP, OutFile a file or stdout / "
                   "stderr\n";
      std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
                   "line, default "
                << default_rational_integer_arithmetic_by_library()
                << ", possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    std::string OutFormat = (argc == 4) ? argv[2] : "GAP";
    std::string OutFile = (argc == 4) ? argv[3] : "stdout";
    if (OutFormat != "GAP" && OutFormat != "CPP") {
      std::cerr << "GENUS_QuadraticIndefinite: OutFormat is GAP or CPP\n";
      throw TerminalException{1};
    }
    std::string FileDesc = argv[1];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(FileDesc, OutFormat, OutFile);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of GENUS_QuadraticIndefinite\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_QuadraticIndefinite\n";
    exit(e.eVal);
  }
  runtime(time);
}
