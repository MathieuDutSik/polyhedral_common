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
#include "QuadraticGenera.h"
#include "QuadraticGenusSeed.h"
#include "QuadraticSpinor.h"
#include "OrderLatticeNeighbor.h"
#include "parsing.h"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <map>
#include <numeric>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
// clang-format on

/*
  The genus symbols (GenusSymbol.h): the genera of positive definite
  lattices of given rank and determinant, and the genera given by labels.

    GENUS_GenusSymbols count n dmin dmax
        a line "n d number" per d, the even genera of rank n and
        determinant d (EnumerateGenusSymbols), as genera() of SageMath
        counts them; countodd: the odd genera
    GENUS_GenusSymbols countsig n_plus n_minus dmin dmax
    GENUS_GenusSymbols listsig n_plus n_minus d [build [gram]]
        the same for the signature (n_plus, n_minus), the determinant
        being (-1)^n_minus d (EnumerateGenusSymbolsSignature), as
        genera((n_plus, n_minus), (-1)^n_minus d) of SageMath; countsigodd
        and listsigodd: the odd genera
    GENUS_GenusSymbols list n d [build [gram]]
        the symbols of the even genera (listodd: the odd ones); with
        build, a lattice of each genus is constructed
        (GenusSymbolRepresentative, which checks its genus) and its symbol
        compared, printed with gram
    GENUS_GenusSymbols count c_0,...,c_d m nmin nmax [n_1,...,n_d]
    GENUS_GenusSymbols list c_0,...,c_d m det [n_1,...,n_d] [build]
        the same over the totally real field K = Q(theta) of the genera
        mode below (count: a line "m n N" per determinant n O_K): the
        even genera, of norm in 2 O_K (QuadOrderGenusSymbolIsEven), and
        with countodd and listodd the odd ones, among the integral genera
        of the genera mode; list prints as genera, and with build as
        genera_reps. Over K = Q (the polynomial 0,1) they are the genera of
        the count and list modes over Z, by another code.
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
        symbol of each (over K QuadGenusSymbolOfOrderLattice, with the
        test primes; over Z GenusSymbolOfOrderLattice) on stderr, and on
        stdout the line "genus g_1 ... g_k", g_i the index of the first
        D_j in the genus of D_i (QuadOrderGenusSymbolEquivalent, the
        dyadic symbols compared by O'Meara 93:28). Over Z (NumberField 1 0
        1) the symbols are those of the general code, and a second line
        "genus_conway_sloane ..." gives the genera by the Conway-Sloane
        symbols, which must be the same.
    GENUS_GenusSymbols spinor D_1 ... D_k
        the spinor genera of the genus of each quadratic lattice of rank
        >= 3 of the description files (as same_genus), over a totally
        real field or Z (QuadraticSpinor.h): a line "spinor D_i proper N
        improper M" (the numbers of proper and improper spinor genera),
        and a line "neighbours D_i NAME:c ..." with, for the first 12
        primes P outside S (those over 2 and those of the determinant),
        the number c of connected components of the P-neighbour graph of
        the isometry classes of the genus.
    GENUS_GenusSymbols local_genera c_0,...,c_d p m dv max_scale [D_1 ... D_k]
        the local genera of the quadratic lattices of rank m over the
        totally real field K = Q(theta), theta a root of c_0 + ... + c_d
        x^d, at each prime P over the prime p, of determinant of
        valuation dv at P and with the scales in [0, max_scale]
        (QuadraticLocalGenera.h): a line "NAME: N local genera" per P,
        then the N symbols. With description files D_i of lattices over
        K (same_genus), the symbol at P of each of rank m, valuation dv
        and scales in range is matched with the list: a line "NAME: not
        listed SYMBOL" for one that is not (the exit status is then 2),
        then "NAME: k lattices, c of the N local genera met".
    GENUS_GenusSymbols genera c_0,...,c_d m det [n_1,...,n_d]
        the genera of the quadratic lattices of rank m over the same K, of
        determinant ideal det: an integer n for n O_K, or a product of
        factors (ell,k)^v separated by spaces, (ell,k) the k-th prime above
        ell; n_i the number of negative entries at the i-th real place, by
        increasing real root of the polynomial (default 0, positive
        definite). The scales are at least 0 (integral lattices)
        (QuadraticGenera.h): a line "N genera", then the N genus symbols,
        with the local symbols at the primes over 2 and at those of det,
        and the unimodular ones at the test primes: when Cl / <S> has
        2-rank r > 0 (S the primes over 2 and of det), the symbols at S
        give 2^r genera each, told apart by the determinant classes at r
        primes (QuadGeneraTestPrimes). The same_genus mode uses these
        symbols over K.
    GENUS_GenusSymbols genera_reps c_0,...,c_d m det [n_1,...,n_d]
        the same, and a lattice of each genus (QuadraticGenusSeed.h): after
        its symbol, the diagonal of its space and its basis (the rows in
        the realified coordinates of K^m), and its symbol computed again
        must be that of the genus, a line "FAIL i" otherwise (the exit
        status is then 2); then "N representatives checked".
 */

void PrintUsage() {
  std::cerr << "GENUS_GenusSymbols count|countodd n dmin dmax\n";
  std::cerr << "GENUS_GenusSymbols countsig|countsigodd n_plus n_minus dmin dmax\n";
  std::cerr << "GENUS_GenusSymbols listsig|listsigodd n_plus n_minus d [build [gram]]\n";
  std::cerr << "GENUS_GenusSymbols count|countodd c_0,...,c_d m nmin nmax "
               "[n_1,...,n_d]\n";
  std::cerr << "GENUS_GenusSymbols list|listodd n d [build [gram]]\n";
  std::cerr << "GENUS_GenusSymbols list|listodd c_0,...,c_d m det "
               "[n_1,...,n_d] [build]\n";
  std::cerr << "GENUS_GenusSymbols labels File\n";
  std::cerr << "GENUS_GenusSymbols same_genus D_1 ... D_k\n";
  std::cerr << "GENUS_GenusSymbols spinor D_1 ... D_k\n";
  std::cerr << "GENUS_GenusSymbols local_genera c_0,...,c_d p m dv max_scale "
               "[D_1 ... D_k]\n";
  std::cerr << "GENUS_GenusSymbols genera|genera_reps c_0,...,c_d m det "
               "[n_1,...,n_d]\n";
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
  if (!is.good()) {
    std::cerr << "GENUS_GenusSymbols labels: the file " << file
              << " cannot be read\n";
    throw TerminalException{1};
  }
  std::string line;
  int n_ok = 0, n_fail = 0;
  while (std::getline(is, line)) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    std::istringstream ls(line);
    std::string label;
    int n = 0;
    ls >> label >> n;
    if (!ls || n < 1) {
      std::cerr << "GENUS_GenusSymbols labels: the line \"" << line
                << "\" does not start with a label and a rank\n";
      throw TerminalException{1};
    }
    MyMatrix<T> G(n, n);
    for (int i = 0; i < n; i++) {
      for (int j = i; j < n; j++) {
        ls >> G(i, j);
        G(j, i) = G(i, j);
      }
    }
    if (!ls) {
      std::cerr << "GENUS_GenusSymbols labels: the line \"" << line
                << "\" has fewer than " << n * (n + 1) / 2 << " entries\n";
      throw TerminalException{1};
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
      (void)GenusSymbolRepresentative<T, Tint>(s, std::cerr);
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

// The polynomial of the field and the genus symbol of the quadratic lattice
// of a description file, and over Z its Conway-Sloane symbol.
template <typename Tint> struct QuadFileSymbol {
  PolyZ<Tint> phi;
  OrderGenusSymbol<Tint> sym;
  std::optional<OrderGenusSymbol<Tint>> sym_cs;
};

// The quadratic lattice of a description file, given to f (it refers to
// the order read with it).
template <typename T, typename Tint, typename F>
void WithQuadLatticeOfFile(std::string const &file, F f) {
  DescriptionTokenReader<Tint> tr{read_description_tokens(file)};
  auto [ring, opt_ord] = read_number_field_realified_ring<T, Tint>(tr, std::cerr);
  if (!opt_ord) {
    std::cerr << "GENUS_GenusSymbols: the ring of " << file
              << " must be given as a NumberField\n";
    throw TerminalException{1};
  }
  NumberFieldOrder<T, Tint> const &ord = *opt_ord;
  if (!EAutIsIdentity(ord.conj, ord)) {
    std::cerr << "GENUS_GenusSymbols: the involution of " << file
              << " is not the identity\n";
    throw TerminalException{1};
  }
  MyMatrix<T> A = read_herm_lattice_basis<T, Tint>(tr, ord, ring);
  f(OrderLatticeOfBasis(ord, ring, A));
}

template <typename T, typename Tint>
QuadFileSymbol<Tint> QuadSymbolOfFile(std::string const &file) {
  QuadFileSymbol<Tint> res;
  WithQuadLatticeOfFile<T, Tint>(file, [&](OrderLattice<T, Tint> const &L) -> void {
    NumberFieldOrder<T, Tint> const &ord = L.ord.get();
    // over Z the symbol of the general code, to compare it with the
    // Conway-Sloane one; over K the complete one (with the test primes)
    OrderGenusSymbol<Tint> sym;
    if (ord.deg == 1) {
      sym = GenusSymbolOfOrderLattice(L, false);
    } else {
      std::map<std::vector<QuadGeneraPrimeKey<Tint>>, QuadGeneraGlobalData<T, Tint>> gd_cache;
      sym = QuadGenusSymbolOfOrderLattice(L, gd_cache, std::cerr);
    }
    res = QuadFileSymbol<Tint>{ord.field.Phi, sym, {}};
    if (ord.deg == 1) {
      res.sym_cs = GenusSymbolOfOrderLattice(L, true);
    }
  });
  return res;
}

/*
  The spinor genera of the genus of the quadratic lattice of each file
  (QuadraticSpinor.h): a line "spinor FILE proper N improper M", then
  "neighbours FILE" and, for the first 12 primes P outside S (over the odd
  primes by increasing ell), "NAME:c" with c the number of components of
  the P-neighbour graph of the isometry classes.
 */
template <typename T, typename Tint>
void ProcessSpinor(std::vector<std::string> const &files) {
  for (auto const &file : files) {
    WithQuadLatticeOfFile<T, Tint>(file, [&](OrderLattice<T, Tint> const &L) -> void {
      NumberFieldOrder<T, Tint> const &ord = L.ord.get();
      if (L.n() / ord.deg < 3) {
        std::cerr << "GENUS_GenusSymbols spinor: the lattice of " << file
                  << " has rank " << L.n() / ord.deg
                  << ", the spinor genera are done for rank >= 3\n";
        throw TerminalException{1};
      }
      std::map<std::vector<QuadGeneraPrimeKey<Tint>>, QuadGeneraGlobalData<T, Tint>> gd_cache;
      QuadSpinorGenera<Tint> sg = QuadSpinorGeneraOfOrderLattice(L, gd_cache, std::cerr);
      QuadGeneraGlobalData<T, Tint> &gd = gd_cache.find(sg.key_S)->second;
      auto pow2 = [](size_t k) -> Tint {
        return MyPow<Tint>(Tint(2), UniversalScalarConversion<int, size_t>(k));
      };
      std::cout << "spinor " << file << " proper " << pow2(sg.dim_proper())
                << " improper " << pow2(sg.dim_improper()) << "\n";
      std::cout << "neighbours " << file;
      int n_shown = 0;
      for (Tint ell(3); n_shown < 12; ell = NextPrimeAfter(ell)) {
        std::vector<PrimeIdeal<Tint>> const &l_prime = gd.above(ell);
        std::vector<HermK0Prime<Tint>> l_k0 = HermK0PrimesAbove(ord, l_prime);
        for (size_t k = 0; k < l_prime.size() && n_shown < 12; k++) {
          if (gd.in_S(ell, k)) {
            continue;
          }
          std::cout << " " << l_k0[k].name << ":"
                    << pow2(QuadSpinorNeighborComponentsDim(sg, gd, ell, k));
          n_shown++;
        }
      }
      std::cout << "\n";
    });
  }
}

template <typename T, typename Tint>
void ProcessSameGenus(std::vector<std::string> const &files) {
  std::vector<OrderGenusSymbol<Tint>> l_sym, l_sym_cs;
  bool over_z = false;
  for (auto const &file : files) {
    QuadFileSymbol<Tint> fs = QuadSymbolOfFile<T, Tint>(file);
    l_sym.push_back(fs.sym);
    std::cerr << file << ": " << OrderGenusSymbolString(l_sym.back()) << "\n";
    if (fs.sym_cs) {
      over_z = true;
      l_sym_cs.push_back(*fs.sym_cs);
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

// Returns false when a lattice of the files has a local symbol not listed.
template <typename T, typename Tint>
bool ProcessLocalGenera(std::string const &str_poly, std::string const &str_p,
                        int m, int dv, int max_scale,
                        std::vector<std::string> const &files) {
  std::string const name = "GENUS_GenusSymbols local_genera";
  std::vector<std::string> l_poly = STRING_Split(str_poly, ",");
  NumberFieldOrder<T, Tint> ord =
      TotallyRealOrderOfPolynomial<T, Tint>(l_poly, name);
  Tint p = ParseCheckedScalar<Tint>(str_p, name + ": p");
  if (p < 2 || !IsPrime(p)) {
    std::cerr << name << ": " << p << " is not a prime\n";
    throw TerminalException{1};
  }
  if (m < 1 || dv < 0 || max_scale < 0) {
    std::cerr << name << ": needs m >= 1, dv >= 0 and max_scale >= 0\n";
    throw TerminalException{1};
  }
  // the lattice O_K, h = 1, for the local data at the dyadic primes
  OrderLattice<T, Tint> L = OrderLatticeOfUnitForm(ord);
  std::vector<QuadFileSymbol<Tint>> l_file;
  for (auto const &file : files) {
    l_file.push_back(QuadSymbolOfFile<T, Tint>(file));
    if (l_file.back().phi != ord.field.Phi) {
      std::cerr << name << ": the field of " << file
                << " is not the one of the polynomial\n";
      throw TerminalException{1};
    }
  }
  bool all_listed = true;
  std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, p);
  // the names of the genus symbols (the involution is the identity: one
  // per prime, in the same order)
  std::vector<HermK0Prime<Tint>> l_k0 = HermK0PrimesAbove(ord, l_prime);
  for (size_t i = 0; i < l_prime.size(); i++) {
    std::string const &pname = l_k0[i].name;
    std::vector<QuadLocalGenus<T>> l_gen;
    if (p == 2) {
      QuadDyadicLocalData<T> D = QuadDyadicLocalDataOfOrderLattice(L, l_prime, i);
      l_gen = QuadLocalGeneraDyadic(D.P, D.C, m, dv, 0, max_scale);
    } else {
      l_gen = QuadLocalGeneraOdd<T>(m, dv, 0, max_scale);
    }
    std::cout << pname << ": " << l_gen.size() << " local genera\n";
    for (auto const &g : l_gen) {
      std::cout << LocalSymbolString(g.sym) << "\n";
    }
    if (files.empty()) {
      continue;
    }
    // the lattices of rank m with a symbol of this kind at P
    std::vector<int> met(l_gen.size(), 0);
    size_t n_lat = 0;
    for (auto const &fs : l_file) {
      if (fs.sym.m != m) {
        continue;
      }
      for (auto const &ent : fs.sym.entries) {
        if (ent.ell != p || ent.name != pname) {
          continue;
        }
        bool in_range = true;
        for (auto const &b : ent.sym.blocks) {
          if (b.scale < 0 || b.scale > max_scale) {
            in_range = false;
          }
        }
        if (ent.sym.det_valuation() != dv || !in_range) {
          continue;
        }
        n_lat++;
        bool found = false;
        for (size_t j = 0; j < l_gen.size(); j++) {
          bool eq = (p == 2) ? QuadDyadicSymbolEquivalent(l_gen[j].sym, ent.sym)
                             : l_gen[j].sym == ent.sym;
          if (eq) {
            met[j] = 1;
            found = true;
            break;
          }
        }
        if (!found) {
          all_listed = false;
          std::cout << pname << ": not listed "
                    << LocalSymbolString(ent.sym) << "\n";
        }
      }
    }
    std::cout << pname << ": " << n_lat << " lattices, "
              << std::accumulate(met.begin(), met.end(), 0) << " of the "
              << l_gen.size() << " local genera met\n";
  }
  return all_listed;
}

// The valuations at its primes of n O_K, n a positive integer.
template <typename T, typename Tint>
std::map<QuadGeneraPrimeKey<Tint>, int>
QuadDetValuationsOfInteger(NumberFieldOrder<T, Tint> const &ord,
                           Tint const &n) {
  std::map<QuadGeneraPrimeKey<Tint>, int> dv_of;
  for (auto const &[ell, a] : FactorsIntMap(n)) {
    std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, ell);
    for (size_t k = 0; k < l_prime.size(); k++) {
      dv_of[{ell, k}] = UniversalScalarConversion<int, size_t>(a) * l_prime[k].e;
    }
  }
  return dv_of;
}

// The valuations at its primes of the determinant ideal of str_det: an
// integer n for n O_K, or the factors (ell,k)^v.
template <typename T, typename Tint>
std::map<QuadGeneraPrimeKey<Tint>, int>
QuadDetValuations(NumberFieldOrder<T, Tint> const &ord,
                  std::string const &str_det, std::string const &name) {
  std::map<QuadGeneraPrimeKey<Tint>, int> dv_of;
  if (str_det.find('(') == std::string::npos) {
    Tint n_det = ParseCheckedScalar<Tint>(str_det, name + ": det");
    if (n_det < 1) {
      std::cerr << name << ": the determinant n must be positive\n";
      throw TerminalException{1};
    }
    dv_of = QuadDetValuationsOfInteger(ord, n_det);
  } else {
    std::string error;
    std::optional<std::vector<IdealFactor<Tint>>> opt =
        ParseIdealFactors<Tint>(str_det, error);
    if (!opt) {
      std::cerr << name << ": det: " << error << "\n";
      throw TerminalException{1};
    }
    std::map<QuadGeneraPrimeKey<Tint>, int> val;
    for (auto const &f : *opt) {
      if (!IsPrime(f.ell)) {
        std::cerr << name << ": " << f.ell << " in (" << f.ell << "," << f.k
                  << ") is not a prime\n";
        throw TerminalException{1};
      }
      std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, f.ell);
      if (f.k >= l_prime.size()) {
        std::cerr << name << ": there is no prime (" << f.ell << "," << f.k
                  << ")\n";
        throw TerminalException{1};
      }
      val[{f.ell, f.k}] += f.v;
    }
    for (auto const &[key, v] : val) {
      if (v < 0) {
        std::cerr << name << ": the determinant is not integral\n";
        throw TerminalException{1};
      }
      dv_of[key] = v;
    }
  }
  return dv_of;
}

// The numbers of negative entries at the real places of str_neg (all 0,
// positive definite, when it is empty).
template <typename T, typename Tint>
std::vector<int> QuadNegatives(NumberFieldOrder<T, Tint> const &ord, int m,
                               std::string const &str_neg,
                               std::string const &name) {
  std::vector<int> negatives(ord.deg, 0);
  if (!str_neg.empty()) {
    std::vector<std::string> l = STRING_Split(str_neg, ",");
    if (UniversalScalarConversion<int, size_t>(l.size()) != ord.deg) {
      std::cerr << name << ": the signatures need " << ord.deg
                << " entries, one per real place\n";
      throw TerminalException{1};
    }
    for (int i = 0; i < ord.deg; i++) {
      negatives[i] = ParseCheckedScalar<int>(l[i], name + ": a signature");
      if (negatives[i] < 0 || negatives[i] > m) {
        std::cerr << name << ": a signature is not in [0, " << m << "]\n";
        throw TerminalException{1};
      }
    }
  }
  return negatives;
}

// The parity of the genera kept: all, the even ones (norm in 2 O_K) or the
// odd ones.
enum class QuadParity { All, Even, Odd };

bool QuadParityKeeps(QuadParity parity, bool is_even) {
  return parity == QuadParity::All || (parity == QuadParity::Even) == is_even;
}

// The genera of rank m over K of determinant n O_K, n from nmin to nmax, of
// the parity: a line "m n N" per n.
template <typename T, typename Tint>
void ProcessCountField(std::string const &str_poly, int m,
                       std::string const &str_nmin,
                       std::string const &str_nmax, std::string const &str_neg,
                       QuadParity parity) {
  std::string const name = "GENUS_GenusSymbols count";
  std::vector<std::string> l_poly = STRING_Split(str_poly, ",");
  NumberFieldOrder<T, Tint> ord =
      TotallyRealOrderOfPolynomial<T, Tint>(l_poly, name);
  if (m < 1) {
    std::cerr << name << ": the rank must be positive\n";
    throw TerminalException{1};
  }
  Tint nmin = ParseCheckedScalar<Tint>(str_nmin, name + ": nmin");
  Tint nmax = ParseCheckedScalar<Tint>(str_nmax, name + ": nmax");
  if (nmin < 1) {
    std::cerr << name << ": the determinants must be positive\n";
    throw TerminalException{1};
  }
  std::vector<int> negatives = QuadNegatives(ord, m, str_neg, name);
  for (Tint n = nmin; n <= nmax; n += 1) {
    std::map<QuadGeneraPrimeKey<Tint>, int> dv_of =
        QuadDetValuationsOfInteger(ord, n);
    QuadGeneraGlobalData<T, Tint> gd =
        QuadGeneraSetup<T, Tint>(ord, dv_of, std::cerr);
    std::vector<QuadGenus<Tint>> l_genus =
        QuadraticGenera<T, Tint>(gd, m, negatives, std::cerr);
    size_t count = 0;
    for (auto const &G : l_genus) {
      if (QuadParityKeeps(parity, QuadOrderGenusSymbolIsEven(G.sym))) {
        count++;
      }
    }
    std::cout << m << " " << n << " " << count << "\n";
  }
}

// Returns false when a representative is not in its genus.
template <typename T, typename Tint>
bool ProcessGenera(std::string const &str_poly, int m, std::string const &str_det,
                   std::string const &str_neg, bool reps, QuadParity parity) {
  std::string const name = reps ? "GENUS_GenusSymbols genera_reps"
                                : "GENUS_GenusSymbols genera";
  std::vector<std::string> l_poly = STRING_Split(str_poly, ",");
  NumberFieldOrder<T, Tint> ord =
      TotallyRealOrderOfPolynomial<T, Tint>(l_poly, name);
  if (m < 1) {
    std::cerr << name << ": the rank must be positive\n";
    throw TerminalException{1};
  }
  std::map<QuadGeneraPrimeKey<Tint>, int> dv_of =
      QuadDetValuations(ord, str_det, name);
  std::vector<int> negatives = QuadNegatives(ord, m, str_neg, name);
  QuadGeneraGlobalData<T, Tint> gd = QuadGeneraSetup<T, Tint>(ord, dv_of, std::cerr);
  std::cerr << name << ": the kernel of G_S -> V has dimension "
            << gd.ker.size() << "\n";
  std::vector<QuadGenus<Tint>> l_genus;
  for (auto &G : QuadraticGenera<T, Tint>(gd, m, negatives, std::cerr)) {
    if (QuadParityKeeps(parity, QuadOrderGenusSymbolIsEven(G.sym))) {
      l_genus.push_back(std::move(G));
    }
  }
  std::cout << l_genus.size() << " genera\n";
  bool all_ok = true;
  std::map<std::vector<QuadGeneraPrimeKey<Tint>>, QuadGeneraGlobalData<T, Tint>> gd_cache;
  for (size_t i = 0; i < l_genus.size(); i++) {
    QuadGenus<Tint> const &G = l_genus[i];
    std::cout << OrderGenusSymbolString(G.sym) << "\n";
    if (!reps) {
      continue;
    }
    HermSeed<T, Tint> seed = QuadSeedOfGenus<T, Tint>(gd, G, negatives, std::cerr);
    OrderLattice<T, Tint> L = OrderLatticeOfBasis(ord, seed.ring, seed.basis);
    std::cout << "  space:";
    for (int a = 0; a < m; a++) {
      std::cout << " [";
      for (int k = 0; k < ord.deg; k++) {
        std::cout << (k > 0 ? "," : "") << seed.h[k](a, a);
      }
      std::cout << "]";
    }
    std::cout << "\n  basis: ";
    WriteMatrixGAP(std::cout, seed.basis);
    std::cout << "\n";
    OrderGenusSymbol<Tint> sym = QuadGenusSymbolOfOrderLattice(L, gd_cache, std::cerr);
    if (!QuadOrderGenusSymbolEquivalent(sym, G.sym)) {
      std::cout << "FAIL " << (i + 1) << " " << OrderGenusSymbolString(sym) << "\n";
      all_ok = false;
    }
  }
  if (reps) {
    std::cout << l_genus.size() << " representatives checked\n";
  }
  return all_ok;
}

// Returns false when the arguments match no mode.
template <typename T, typename Tint>
bool process(int argc, char *argv[], int &exit_status) {
  std::string mode = argv[1];
  if (mode == "labels") {
    ProcessLabels<T, Tint>(argv[2]);
    return true;
  }
  if (mode == "local_genera" && argc >= 7) {
    std::vector<std::string> files(argv + 7, argv + argc);
    std::string const name = "GENUS_GenusSymbols local_genera";
    if (!ProcessLocalGenera<T, Tint>(
            argv[2], argv[3], ParseCheckedScalar<int>(argv[4], name + ": m"),
            ParseCheckedScalar<int>(argv[5], name + ": dv"),
            ParseCheckedScalar<int>(argv[6], name + ": max_scale"), files)) {
      exit_status = 2;
    }
    return true;
  }
  if ((mode == "genera" || mode == "genera_reps") && (argc == 5 || argc == 6)) {
    if (!ProcessGenera<T, Tint>(argv[2],
                                ParseCheckedScalar<int>(
                                    argv[3],
                                    "GENUS_GenusSymbols " + mode + ": m"),
                                argv[4],
                                argc == 6 ? std::string(argv[5]) : std::string(),
                                mode == "genera_reps", QuadParity::All)) {
      exit_status = 2;
    }
    return true;
  }
  if (mode == "spinor") {
    std::vector<std::string> files(argv + 2, argv + argc);
    ProcessSpinor<T, Tint>(files);
    return true;
  }
  if (mode == "same_genus") {
    std::vector<std::string> files(argv + 2, argv + argc);
    ProcessSameGenus<T, Tint>(files);
    return true;
  }
  bool even = true;
  if (mode == "countodd" || mode == "listodd" || mode == "countsigodd" ||
      mode == "listsigodd") {
    even = false;
    mode = mode.substr(0, mode.size() - 3);
  }
  if (mode == "countsig" && argc == 6) {
    int n_plus = ParseCheckedScalar<int>(argv[2], "GENUS_GenusSymbols countsig: n_plus");
    int n_minus = ParseCheckedScalar<int>(argv[3], "GENUS_GenusSymbols countsig: n_minus");
    Tint dmin = ParseCheckedScalar<Tint>(argv[4], "GENUS_GenusSymbols countsig: dmin");
    Tint dmax = ParseCheckedScalar<Tint>(argv[5], "GENUS_GenusSymbols countsig: dmax");
    for (Tint d = dmin; d <= dmax; d += 1) {
      std::vector<GenusSymbol<Tint>> l =
          EnumerateGenusSymbolsSignature<Tint>(n_plus, n_minus, d, even);
      std::cout << n_plus << " " << n_minus << " " << d << " " << l.size() << "\n";
    }
    return true;
  }
  if (mode == "listsig" && argc >= 5) {
    int n_plus = ParseCheckedScalar<int>(argv[2], "GENUS_GenusSymbols listsig: n_plus");
    int n_minus = ParseCheckedScalar<int>(argv[3], "GENUS_GenusSymbols listsig: n_minus");
    Tint d = ParseCheckedScalar<Tint>(argv[4], "GENUS_GenusSymbols listsig: d");
    bool build = (argc > 5 && std::string(argv[5]) == "build");
    bool gram = (argc > 6 && std::string(argv[6]) == "gram");
    std::vector<GenusSymbol<Tint>> l =
        EnumerateGenusSymbolsSignature<Tint>(n_plus, n_minus, d, even);
    for (auto const &g : l) {
      std::cout << GenusSymbolString(g);
      if (build) {
        MyMatrix<T> G = GenusSymbolRepresentative<T, Tint>(g, std::cerr);
        GenusSymbol<Tint> g2 = GenusSymbolOfGram<T, Tint>(G);
        std::cout << (g2 == g ? " built" : " MISMATCH");
        if (gram) {
          std::cout << "\n";
          WriteMatrix(std::cout, G);
        }
      }
      std::cout << "\n";
    }
    return true;
  }
  // over K: the polynomial c_0,...,c_d in place of the rank
  bool over_field = argc >= 3 && std::string(argv[2]).find(',') != std::string::npos;
  QuadParity parity = even ? QuadParity::Even : QuadParity::Odd;
  if (mode == "count" && over_field && (argc == 6 || argc == 7)) {
    ProcessCountField<T, Tint>(argv[2],
                               ParseCheckedScalar<int>(
                                   argv[3], "GENUS_GenusSymbols count: m"),
                               argv[4], argv[5],
                               argc == 7 ? std::string(argv[6]) : std::string(),
                               parity);
    return true;
  }
  if (mode == "list" && over_field && argc >= 5) {
    // the optional signatures, then the optional "build"
    std::string str_neg;
    bool build = false;
    for (int i = 5; i < argc; i++) {
      std::string arg = argv[i];
      if (arg == "build") {
        build = true;
      } else if (str_neg.empty() && !build) {
        str_neg = arg;
      } else {
        return false;
      }
    }
    if (!ProcessGenera<T, Tint>(argv[2],
                                ParseCheckedScalar<int>(
                                    argv[3], "GENUS_GenusSymbols list: m"),
                                argv[4], str_neg, build, parity)) {
      exit_status = 2;
    }
    return true;
  }
  if (mode == "count" && argc == 5) {
    int n = ParseCheckedScalar<int>(argv[2], "GENUS_GenusSymbols count: n");
    Tint dmin =
        ParseCheckedScalar<Tint>(argv[3], "GENUS_GenusSymbols count: dmin");
    Tint dmax =
        ParseCheckedScalar<Tint>(argv[4], "GENUS_GenusSymbols count: dmax");
    for (Tint d = dmin; d <= dmax; d += 1) {
      std::vector<GenusSymbol<Tint>> l =
          EnumerateGenusSymbols<Tint>(n, d, even);
      std::cout << n << " " << d << " " << l.size() << "\n";
    }
    return true;
  }
  if (mode == "list" && argc >= 4) {
    int n = ParseCheckedScalar<int>(argv[2], "GENUS_GenusSymbols list: n");
    Tint d = ParseCheckedScalar<Tint>(argv[3], "GENUS_GenusSymbols list: d");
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
    int exit_status = 0;
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          matched = process<T, Tint>(argc, argv, exit_status);
        });
    dispatch.run(arith);
    if (!matched) {
      PrintUsage();
      return -1;
    }
    return exit_status;
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_GenusSymbols\n";
    exit(e.eVal);
  }
}
