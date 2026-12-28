// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "DiscriminantForm.h"
#include "parsing.h"
#include "Arithmetic_dispatch_types.h"
#include <string>
#include <vector>
// clang-format on

/*
  The discriminant forms of integral lattices (DiscriminantForm.h): the
  form itself, the isometry test, the overlattices and the primitive
  embeddings into a genus.
 */

static void PrintUsage() {
  std::cerr << R"(
GENUS_DiscriminantForm form [FileGram] [OutFormat] [FileO]
GENUS_DiscriminantForm isometric [FileGram1] [FileGram2] [OutFormat] [FileO]
GENUS_DiscriminantForm overlattices [FileGram] [even|integral] [max_group] [OutFormat] [FileO]
GENUS_DiscriminantForm embedding [FileGram] [FileGramM] [max_group] [OutFormat] [FileO]
GENUS_DiscriminantForm unimodular_embedding [FileGram] [l_plus] [l_minus] [max_group] [OutFormat] [FileO]
  with optionally arithmetic=NAME anywhere on the command line

FileGram: a Gram matrix, integral, nondegenerate, of any signature.

  form                  the orders of the generators of L^# / L, the
                        generators (rows, coordinates of L), the matrix
                        g_i G g_j^T, and whether L is even
  isometric             whether the discriminant forms of the two even
                        lattices are isometric
  overlattices          the even (L even) or integral overlattices of L,
                        their index, basis and Gram matrix, for |L^# / L| at
                        most max_group (and at most 10^6 of them)
  embedding             the genera of the orthogonal complements K of the
                        primitive embeddings of the even lattice L into the
                        genus of the even lattice M (of any signatures): per
                        genus the order of the glue, a Gram matrix of K,
                        and a lattice M' of the genus of M containing L (+)
                        K, L and K primitive (its basis in the coordinates
                        of L (+) K and its Gram matrix); the discriminant
                        groups listed have at most max_group elements
  unimodular_embedding  the same into the even unimodular lattices of
                        signature (l_plus, l_minus)

 ------- OutFormat --------

  GAP (default)  a GAP record or list after "return"
  CPP            the same data in plain text

  arithmetic (default )" << default_rational_integer_arithmetic_by_library()
            << R"():
)";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

// The number of overlattices kept: a list in RAM, 10^6 small matrices.
static constexpr size_t MAX_OVERLATTICES = 1000000;

template <typename T>
MyMatrix<T> ReadCheckedGram(std::string const &FileGram, bool need_even) {
  MyMatrix<T> G = ReadMatrixFile<T>(FileGram);
  if (G.rows() != G.cols() || !IsSymmetricMatrix(G) || !IsIntegralMatrix(G)) {
    std::cerr << "GENUS_DiscriminantForm: " << FileGram
              << " is not a square symmetric integral matrix\n";
    throw TerminalException{1};
  }
  if (DeterminantMat(G) == 0) {
    std::cerr << "GENUS_DiscriminantForm: " << FileGram << " is degenerate\n";
    throw TerminalException{1};
  }
  if (need_even && !IsEvenDiagonal(G)) {
    std::cerr << "GENUS_DiscriminantForm: " << FileGram
              << " is not even, as this task requires\n";
    throw TerminalException{1};
  }
  return G;
}

template <typename T>
void WriteMatrixOut(std::ostream &os, MyMatrix<T> const &M,
                    std::string const &OutFormat) {
  if (OutFormat == "GAP") {
    if (M.rows() == 0) {
      os << "[]";
    } else {
      WriteMatrixGAP(os, M);
    }
  } else {
    WriteMatrix(os, M);
  }
}

template <typename T, typename Tint>
void process(std::vector<std::string> const &args, std::string const &OutFormat,
             std::string const &FileO) {
  std::string const &task = args[0];
  bool gap = OutFormat == "GAP";
  if (task == "form") {
    MyMatrix<T> G = ReadCheckedGram<T>(args[1], false);
    DiscriminantForm<T, Tint> D = ComputeDiscriminantForm<T, Tint>(G);
    auto f = [&](std::ostream &os) -> void {
      if (gap) {
        os << "return rec(orders:=[";
        for (size_t i = 0; i < D.orders.size(); i++) {
          os << (i > 0 ? "," : "") << D.orders[i];
        }
        os << "], gens:=";
        WriteMatrixOut(os, D.gens, OutFormat);
        os << ", bmat:=";
        WriteMatrixOut(os, D.bmat, OutFormat);
        os << ", even:=" << (D.even ? "true" : "false") << ");\n";
      } else {
        os << D.orders.size() << "\n";
        for (auto const &s : D.orders) {
          os << s << "\n";
        }
        WriteMatrix(os, D.gens);
        WriteMatrix(os, D.bmat);
        os << (D.even ? 1 : 0) << "\n";
      }
    };
    FILE_PrintStderrStdoutFile(FileO, f);
    return;
  }
  if (task == "isometric") {
    MyMatrix<T> G1 = ReadCheckedGram<T>(args[1], true);
    MyMatrix<T> G2 = ReadCheckedGram<T>(args[2], true);
    bool iso = DiscriminantFormsIsometric<T, Tint>(G1, G2, std::cerr);
    auto f = [&](std::ostream &os) -> void {
      if (gap) {
        os << "return " << (iso ? "true" : "false") << ";\n";
      } else {
        os << (iso ? 1 : 0) << "\n";
      }
    };
    FILE_PrintStderrStdoutFile(FileO, f);
    return;
  }
  if (task == "overlattices") {
    bool even = args[2] == "even";
    MyMatrix<T> G = ReadCheckedGram<T>(args[1], even);
    size_t max_group = ParseCheckedScalar<size_t>(args[3], "GENUS_DiscriminantForm: max_group");
    OverlatticeBounds bounds{max_group, MAX_OVERLATTICES};
    OverlatticeListing<T> res = ListOverlattices<T, Tint>(G, even, bounds);
    if (res.too_long) {
      std::cerr << "GENUS_DiscriminantForm: |L^# / L| is above max_group="
                << max_group << " or there are more than " << MAX_OVERLATTICES
                << " overlattices\n";
      throw TerminalException{1};
    }
    auto f = [&](std::ostream &os) -> void {
      if (gap) {
        os << "return [";
      } else {
        os << res.list.size() << "\n";
      }
      for (size_t i = 0; i < res.list.size(); i++) {
        Overlattice<T> const &M = res.list[i];
        if (gap) {
          os << (i > 0 ? ",\n" : "") << "rec(index:=" << M.index << ", basis:=";
          WriteMatrixOut(os, M.basis, OutFormat);
          os << ", gram:=";
          WriteMatrixOut(os, M.gram, OutFormat);
          os << ")";
        } else {
          os << M.index << "\n";
          WriteMatrix(os, M.basis);
          WriteMatrix(os, M.gram);
        }
      }
      if (gap) {
        os << "];\n";
      }
    };
    FILE_PrintStderrStdoutFile(FileO, f);
    return;
  }
  if (task == "unimodular_embedding" || task == "embedding") {
    MyMatrix<T> G = ReadCheckedGram<T>(args[1], true);
    size_t max_group = ParseCheckedScalar<size_t>(args.back(), "GENUS_DiscriminantForm: max_group");
    OverlatticeBounds bounds{max_group, MAX_OVERLATTICES};
    PrimitiveEmbeddingListing<T> res;
    if (task == "embedding") {
      MyMatrix<T> M = ReadCheckedGram<T>(args[2], true);
      res = PrimitiveEmbeddingComplements<T, Tint>(G, M, bounds, std::cerr);
    } else {
      int l_plus = ParseCheckedScalar<int>(args[2], "GENUS_DiscriminantForm: l_plus");
      int l_minus = ParseCheckedScalar<int>(args[3], "GENUS_DiscriminantForm: l_minus");
      if (l_plus < 0 || l_minus < 0) {
        std::cerr << "GENUS_DiscriminantForm: l_plus and l_minus must be >= 0\n";
        throw TerminalException{1};
      }
      res = UnimodularEmbeddingComplements<T, Tint>(G, l_plus, l_minus, bounds,
                                                    std::cerr);
    }
    if (res.too_long) {
      std::cerr << "GENUS_DiscriminantForm: a discriminant group of more than "
                   "max_group=" << max_group << " elements, or more than "
                << MAX_OVERLATTICES << " glue subgroups\n";
      throw TerminalException{1};
    }
    auto f = [&](std::ostream &os) -> void {
      if (gap) {
        os << "return [";
      } else {
        os << res.list.size() << "\n";
      }
      for (size_t i = 0; i < res.list.size(); i++) {
        PrimitiveEmbedding<T> const &e = res.list[i];
        if (gap) {
          os << (i > 0 ? ",\n" : "") << "rec(glue_order:=" << e.glue_order
             << ", complement:=";
          WriteMatrixOut(os, e.complement, OutFormat);
          os << ", basis:=";
          WriteMatrixOut(os, e.basis, OutFormat);
          os << ", lattice:=";
          WriteMatrixOut(os, e.lattice, OutFormat);
          os << ")";
        } else {
          os << e.glue_order << "\n" << e.complement.rows() << "\n";
          if (e.complement.rows() > 0) {
            WriteMatrix(os, e.complement);
          }
          WriteMatrix(os, e.basis);
          WriteMatrix(os, e.lattice);
        }
      }
      if (gap) {
        os << "];\n";
      }
    };
    FILE_PrintStderrStdoutFile(FileO, f);
    return;
  }
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc < 2) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::string task = argv[1];
    size_t n_arg = 0;
    if (task == "form") {
      n_arg = 2;
    } else if (task == "isometric") {
      n_arg = 3;
    } else if (task == "overlattices" || task == "embedding") {
      n_arg = 4;
    } else if (task == "unimodular_embedding") {
      n_arg = 5;
    } else {
      PrintUsage();
      throw TerminalException{1};
    }
    size_t n_given = argc - 1;
    if (n_given < n_arg || n_given > n_arg + 2) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::vector<std::string> args;
    for (size_t i = 0; i < n_arg; i++) {
      args.push_back(argv[1 + i]);
    }
    std::string OutFormat = (n_given >= n_arg + 1) ? argv[1 + n_arg] : "GAP";
    std::string FileO = (n_given >= n_arg + 2) ? argv[2 + n_arg] : "stdout";
    if (OutFormat != "GAP" && OutFormat != "CPP") {
      std::cerr << "GENUS_DiscriminantForm: OutFormat is GAP or CPP\n";
      throw TerminalException{1};
    }
    if (task == "overlattices" && args[2] != "even" && args[2] != "integral") {
      std::cerr << "GENUS_DiscriminantForm: the kind of overlattices is even "
                   "or integral\n";
      throw TerminalException{1};
    }
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(args, OutFormat, FileO);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of GENUS_DiscriminantForm\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_DiscriminantForm\n";
    exit(e.eVal);
  }
  runtime(time);
}
