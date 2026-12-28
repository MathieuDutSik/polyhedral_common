// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "GenusIndefinite.h"
#include "BinaryIndefinite.h"
#include "Arithmetic_dispatch_types.h"
#include <optional>
#include <string>
// clang-format on

/*
  GENUS_IndefiniteRepresentatives: representatives of the classes of the
  genus of an indefinite lattice over Z: of rank >= 3, one per improper
  spinor genus (GenusIndefinite.h); of rank 2, by the reduction theory of
  the binary forms (BinaryIndefinite.h).
    GENUS_IndefiniteRepresentatives [GramFile] [OutFormat] [OutFile]
  GramFile holds the Gram matrix of a lattice of the genus. OutFormat is
  GAP (a record with the number of classes, the signature, the Gram
  matrices and the primes of the neighbors used) or CPP (the number of
  classes, then the Gram matrices).
 */

template <typename T, typename Tint>
void process(std::string const &GramFile, std::string const &OutFormat,
             std::string const &OutFile) {
  MyMatrix<T> G_T = ReadMatrixFile<T>(GramFile);
  int n = G_T.rows();
  if (G_T.cols() != n || !IsSymmetricMatrix(G_T) || !IsIntegralMatrix(G_T)) {
    std::cerr << "GENUS_IndefiniteRepresentatives: the Gram matrix must be "
                 "square, symmetric and integral\n";
    throw TerminalException{1};
  }
  if (DeterminantMat(G_T) == 0) {
    std::cerr << "GENUS_IndefiniteRepresentatives: the form is degenerate\n";
    throw TerminalException{1};
  }
  GenusSignature sig = GenusIndefiniteSignature(G_T, std::cerr);
  if (sig.n_plus == 0 || sig.n_minus == 0) {
    std::cerr << "GENUS_IndefiniteRepresentatives: the form is definite "
                 "(GENUS_Enumerate enumerates the definite genera)\n";
    throw TerminalException{1};
  }
  MyMatrix<Tint> G = UniversalMatrixConversion<Tint, T>(G_T);
  GenusIndefiniteResult<T, Tint> res;
  if (n == 2) {
    // the binary forms: by their reduction theory, no neighbor
    res.l_gram = BinaryIndefiniteGenusRepresentatives<T, Tint>(G);
    res.n_class = res.l_gram.size();
  } else {
    std::optional<GenusIndefiniteResult<T, Tint>> opt =
        GenusIndefiniteRepresentatives<T, Tint>(G, std::cerr);
    if (!opt) {
      std::cerr << "GENUS_IndefiniteRepresentatives: for some prime l, no "
                   "l-neighbor was found among the "
                << GENUS_INDEFINITE_MAX_LINES << " lines tried\n";
      throw TerminalException{1};
    }
    res = *opt;
  }
  std::cerr << "GENUS_IndefiniteRepresentatives: signature (" << sig.n_plus
            << "," << sig.n_minus << "), " << res.n_class << " classes\n";
  auto f = [&](std::ostream &os) -> void {
    if (OutFormat == "CPP") {
      os << res.l_gram.size() << "\n";
      for (auto const &M : res.l_gram) {
        WriteMatrix(os, M);
      }
      return;
    }
    os << "return rec(n_class:=" << res.n_class << ", signature:=["
       << sig.n_plus << "," << sig.n_minus << "],\nListGram:=[";
    for (size_t i = 0; i < res.l_gram.size(); i++) {
      os << (i > 0 ? ",\n" : "");
      WriteMatrixGAP(os, res.l_gram[i]);
    }
    os << "],\nListPrime:=[";
    for (size_t i = 0; i < res.l_prime.size(); i++) {
      os << (i > 0 ? ", " : "") << res.l_prime[i];
    }
    os << "]);\n";
  };
  FILE_PrintStderrStdoutFile(OutFile, f);
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 2 && argc != 4) {
      std::cerr << "This program is used as\n";
      std::cerr << "GENUS_IndefiniteRepresentatives [GramFile] [OutFormat] "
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
    std::string GramFile = argv[1];
    std::string OutFormat = (argc == 4) ? argv[2] : "GAP";
    std::string OutFile = (argc == 4) ? argv[3] : "stdout";
    if (OutFormat != "GAP" && OutFormat != "CPP") {
      std::cerr << "GENUS_IndefiniteRepresentatives: OutFormat is GAP or CPP\n";
      throw TerminalException{1};
    }
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(GramFile, OutFormat, OutFile);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of GENUS_IndefiniteRepresentatives\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_IndefiniteRepresentatives\n";
    exit(e.eVal);
  }
  runtime(time);
}
