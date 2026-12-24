// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "GenusSymbol.h"
#include "Arithmetic_dispatch_types.h"
#include "GenusSymbol_parsing.h"
#include "HermitianGenusSymbol.h"
#include "HermitianGenusSymbol_parsing.h"
#include "NumberFieldOrder_parsing.h"
#include "QuadraticLocalGenera.h"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

/*
  The genus symbols (GenusSymbol.h): the genera of positive definite
  lattices of given rank and determinant, and the genera given by labels.

    GENUS_GenusSymbols count n dmin dmax
        a line "n d number" per d, the even genera of rank n and
        determinant d (EnumerateGenusSymbols), as genera() of SageMath
        counts them; countodd: the odd genera
    GENUS_GenusSymbols list n d [build [gram]]
        the symbols of the even genera (listodd: the odd ones); with
        build, a lattice of each genus is constructed
        (GenusSymbolRepresentative, which checks its genus) and its symbol
        compared, printed with gram
    GENUS_GenusSymbols labels File
        File has lines "label n g_11 g_12 ... g_1n g_22 ... g_nn" (a
        label and the upper triangle of a Gram matrix of the genus, as
        DefLatDB gives them); for each, the symbol of the Gram matrix is
        compared with the parsed label and a lattice of the genus is built
        from the label alone: a line "OK label time" or "FAIL label stage
        time", then the counts
    GENUS_GenusSymbols same_genus D_1 ... D_k
        the genera of the quadratic lattices over a totally real field
        given by the description files D_i (as for
        GENUS_HermitianGenusOfLattice, the identity involution): the
        symbol of each (GenusSymbolOfOrderLattice) on stderr, and on
        stdout the line "genus g_1 ... g_k", g_i the index of the first
        D_j in the genus of D_i (QuadOrderGenusSymbolEquivalent, the
        dyadic symbols compared by O'Meara 93:28). Over Z (NumberField 1 0
        1) the symbols are those of the general code, and a second line
        "genus_conway_sloane ..." gives the genera by the Conway-Sloane
        symbols, which must be the same.
    GENUS_GenusSymbols local_genera c_0,...,c_d p m dv max_scale
        the local genera of the quadratic lattices of rank m over the
        totally real field K = Q(theta), theta a root of c_0 + ... + c_d
        x^d, at each prime P over the prime p, of determinant of
        valuation dv at P and with the scales in [0, max_scale]
        (QuadraticLocalGenera.h): a line "NAME: N local genera" per P,
        then the N symbols.
 */

void PrintUsage() {
  std::cerr << "GENUS_GenusSymbols count|countodd n dmin dmax\n";
  std::cerr << "GENUS_GenusSymbols list|listodd n d [build [gram]]\n";
  std::cerr << "GENUS_GenusSymbols labels File\n";
  std::cerr << "GENUS_GenusSymbols same_genus D_1 ... D_k\n";
  std::cerr << "GENUS_GenusSymbols local_genera c_0,...,c_d p m dv max_scale\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line\n";
  std::cerr << "  arithmetic (default "
            << default_rational_integer_arithmetic_by_library()
            << "), possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T, typename Tint>
void ProcessLabels(std::string const &file) {
  std::ifstream is(file);
  std::string line;
  int n_ok = 0, n_fail = 0;
  while (std::getline(is, line)) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    std::istringstream ls(line);
    std::string label;
    int n;
    ls >> label >> n;
    MyMatrix<T> G(n, n);
    for (int i = 0; i < n; i++) {
      for (int j = i; j < n; j++) {
        ls >> G(i, j);
        G(j, i) = G(i, j);
      }
    }
    auto start = std::chrono::steady_clock::now();
    std::string stage = "parse";
    auto elapsed = [&]() -> double {
      return std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                           start)
          .count();
    };
    try {
      GenusSymbol<Tint> s = ParseGenusSymbol<Tint>(label);
      stage = "symbol";
      GenusSymbol<Tint> s_G = GenusSymbolOfGram<T, Tint>(G);
      if (s_G != s) {
        std::cerr << "symbol of the Gram matrix: " << GenusSymbolString(s_G)
                  << "\nparsed label:              " << GenusSymbolString(s)
                  << "\n";
        throw TerminalException{1};
      }
      stage = "representative";
      MyMatrix<T> R = GenusSymbolRepresentative<T, Tint>(s, std::cerr);
      std::cout << "OK " << label << " " << elapsed() << "\n";
      n_ok++;
    } catch (TerminalException const &e) {
      std::cout << "FAIL " << label << " " << stage << " " << elapsed()
                << "\n";
      n_fail++;
    }
    std::cout.flush();
  }
  std::cout << "n_ok=" << n_ok << " n_fail=" << n_fail << "\n";
}

// The index of the first element equivalent to each, by eq.
template <typename Tsym, typename F>
std::vector<size_t> FirstEquivalentIndices(std::vector<Tsym> const &l, F eq) {
  std::vector<size_t> res;
  for (size_t i = 0; i < l.size(); i++) {
    size_t j = 0;
    while (j < i && !(res[j] == j && eq(l[j], l[i]))) {
      j++;
    }
    res.push_back(j);
  }
  return res;
}

template <typename T, typename Tint>
void ProcessSameGenus(std::vector<std::string> const &files) {
  std::vector<OrderGenusSymbol<Tint>> l_sym, l_sym_cs;
  bool over_z = false;
  for (auto const &file : files) {
    DescriptionTokenReader<Tint> tr{read_description_tokens(file)};
    auto [ring, opt_ord] = read_number_field_realified_ring<T, Tint>(tr, std::cerr);
    if (!opt_ord) {
      std::cerr << "GENUS_GenusSymbols: the ring of " << file
                << " must be given as a NumberField\n";
      throw TerminalException{1};
    }
    NumberFieldOrder<T, Tint> const &ord = *opt_ord;
    if (ord.conj != IdentityMat<Tint>(ord.deg)) {
      std::cerr << "GENUS_GenusSymbols: the involution of " << file
                << " is not the identity\n";
      throw TerminalException{1};
    }
    MyMatrix<T> A = read_herm_lattice_basis<T, Tint>(tr, ord, ring);
    OrderLattice<T, Tint> L = OrderLatticeOfBasis(ord, ring, A);
    l_sym.push_back(GenusSymbolOfOrderLattice(L, false));
    std::cerr << file << ": " << OrderGenusSymbolString(l_sym.back()) << "\n";
    if (ord.deg == 1) {
      over_z = true;
      l_sym_cs.push_back(GenusSymbolOfOrderLattice(L, true));
    }
  }
  auto print = [](std::string const &name, std::vector<size_t> const &v) {
    std::cout << name;
    for (size_t x : v) {
      std::cout << " " << (x + 1);
    }
    std::cout << "\n";
  };
  print("genus", FirstEquivalentIndices(l_sym, [](auto const &a, auto const &b) {
          return QuadOrderGenusSymbolEquivalent(a, b);
        }));
  if (over_z) {
    if (l_sym_cs.size() != l_sym.size()) {
      std::cerr << "GENUS_GenusSymbols: the lattices of same_genus are not "
                   "all over Z or all over a larger field\n";
      throw TerminalException{1};
    }
    print("genus_conway_sloane",
          FirstEquivalentIndices(l_sym_cs, [](auto const &a, auto const &b) {
            return a.m == b.m && a.entries.size() == b.entries.size() &&
                   std::equal(a.entries.begin(), a.entries.end(),
                              b.entries.begin(), [](auto const &x, auto const &y) {
                                return x.ell == y.ell && x.sym == y.sym;
                              });
          }));
  }
}

template <typename T, typename Tint>
void ProcessLocalGenera(std::string const &str_poly, std::string const &str_p,
                        int m, int dv, int max_scale) {
  std::string const name = "GENUS_GenusSymbols local_genera";
  std::vector<std::string> l_poly = STRING_Split(str_poly, ",");
  NumberFieldOrder<T, Tint> ord =
      TotallyRealOrderOfPolynomial<T, Tint>(l_poly, name);
  Tint p = ParseScalar<Tint>(str_p);
  if (p < 2 || !IsPrime(p)) {
    std::cerr << name << ": " << p << " is not a prime\n";
    throw TerminalException{1};
  }
  if (m < 1 || dv < 0 || max_scale < 0) {
    std::cerr << name << ": needs m >= 1, dv >= 0 and max_scale >= 0\n";
    throw TerminalException{1};
  }
  int d = ord.deg;
  // the lattice O_K, h = 1, for the local data at the dyadic primes
  std::vector<MyMatrix<T>> h(d, ZeroMatrix<T>(1, 1));
  h[0](0, 0) = T(1);
  RealifiedRing<T, Tint> ring = NumberFieldOrderRealifiedRing<T, Tint>(ord, 1, h);
  OrderLattice<T, Tint> L = OrderLatticeOfBasis(ord, ring, IdentityMat<T>(d));
  std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, p);
  for (size_t i = 0; i < l_prime.size(); i++) {
    std::vector<QuadLocalGenus<T>> l_gen;
    if (p == 2) {
      QuadDyadicLocalData<T> D = QuadDyadicLocalDataOfOrderLattice(L, l_prime, i);
      l_gen = QuadLocalGeneraDyadic(D.P, D.C, m, dv, 0, max_scale);
    } else {
      l_gen = QuadLocalGeneraOdd<T>(m, dv, 0, max_scale);
    }
    std::cout << l_prime[i].name << ": " << l_gen.size() << " local genera\n";
    for (auto const &g : l_gen) {
      std::cout << LocalSymbolString(g.sym) << "\n";
    }
  }
}

// Returns false when the arguments match no mode.
template <typename T, typename Tint> bool process(int argc, char *argv[]) {
  std::string mode = argv[1];
  if (mode == "labels") {
    ProcessLabels<T, Tint>(argv[2]);
    return true;
  }
  if (mode == "local_genera" && argc == 7) {
    ProcessLocalGenera<T, Tint>(argv[2], argv[3], std::stoi(argv[4]),
                                std::stoi(argv[5]), std::stoi(argv[6]));
    return true;
  }
  if (mode == "same_genus") {
    std::vector<std::string> files(argv + 2, argv + argc);
    ProcessSameGenus<T, Tint>(files);
    return true;
  }
  bool even = true;
  if (mode == "countodd" || mode == "listodd") {
    even = false;
    mode = mode.substr(0, mode.size() - 3);
  }
  if (mode == "count" && argc == 5) {
    int n = std::stoi(argv[2]);
    Tint dmin = ParseScalar<Tint>(argv[3]);
    Tint dmax = ParseScalar<Tint>(argv[4]);
    for (Tint d = dmin; d <= dmax; d += 1) {
      std::vector<GenusSymbol<Tint>> l =
          EnumerateGenusSymbols<Tint>(n, d, even);
      std::cout << n << " " << d << " " << l.size() << "\n";
    }
    return true;
  }
  if (mode == "list" && argc >= 4) {
    int n = std::stoi(argv[2]);
    Tint d = ParseScalar<Tint>(argv[3]);
    bool build = (argc > 4 && std::string(argv[4]) == "build");
    bool gram = (argc > 5 && std::string(argv[5]) == "gram");
    std::vector<GenusSymbol<Tint>> l = EnumerateGenusSymbols<Tint>(n, d, even);
    for (auto const &g : l) {
      std::cout << GenusSymbolString(g);
      if (build) {
        MyMatrix<T> G = GenusSymbolRepresentative<T, Tint>(g, std::cerr);
        GenusSymbol<Tint> g2 = GenusSymbolOfGram<T, Tint>(G);
        std::cout << (g2 == g ? " built" : " MISMATCH");
        if (gram) {
          std::cout << "\n" << G.rows() << " " << G.cols() << "\n";
          for (int i = 0; i < G.rows(); i++) {
            for (int j = 0; j < G.cols(); j++) {
              std::cout << (j > 0 ? " " : "") << G(i, j);
            }
            std::cout << "\n";
          }
        }
      }
      std::cout << "\n";
    }
    return true;
  }
  return false;
}

int main(int argc, char *argv[]) {
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc < 3) {
      PrintUsage();
      return -1;
    }
    bool matched = false;
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          matched = process<T, Tint>(argc, argv);
        });
    dispatch.run(arith);
    if (!matched) {
      PrintUsage();
      return -1;
    }
    return 0;
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_GenusSymbols\n";
    exit(e.eVal);
  }
}
