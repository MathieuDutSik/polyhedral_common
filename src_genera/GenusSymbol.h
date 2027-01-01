// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_GENUSSYMBOL_H_
#define SRC_GENERA_GENUSSYMBOL_H_

// clang-format off
#include "MatrixUtilities.h"
#include "ArithmeticFunctions.h"
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include "LocalDensity.h"
#include "LocalDensityOverlattice.h"
#include "LocalSymbol.h"
#include "ClassicLLL.h"
#include "Indefinite_LLL.h"
#include "MAT_MatrixInt.h"
#include "COMB_Combinatorics.h"
#include <algorithm>
#include <array>
#include <functional>
#include <set>
#include <cstdint>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_GENUS_SYMBOL
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_GENUS_SYMBOL
#endif

/*
  The genus of a nondegenerate integral lattice as a symbol, and a lattice
  in a genus given by its symbol. The symbol holds the signature (n_minus,
  the number of negative squares; 0 for a positive definite lattice): the
  genus is given by the signature and the local symbols, which depend on
  the sign of the determinant (-1)^n_minus |det|, and the oddity formula
  involves the signature n_plus - n_minus (Conway-Sloane, Chapter 15, 7.7).

  The genus of L is determined by its rank, its parity and its Jordan
  decompositions at the primes p dividing 2 det(L) (Conway-Sloane, Sphere
  Packings, Lattices and Groups, Chapter 15, Sections 7.1-7.4 and 7.8):
  * at an odd p, a component q^{eps n} per scale q = p^k: its rank n and
    the Legendre symbol eps of the product of its units;
  * at p = 2, a component q^{eps n}_t or q^{eps n}_II per scale q = 2^k:
    eps the Jacobi symbol (2 / unit determinant), and for an odd component
    (type I) its oddity t, the trace of a diagonalization mod 8. Only the
    sums of the oddities over a compartment (a run of odd components of
    consecutive scales) are invariants, and the signs can be walked along
    a train; CanonicalTwoAdicReduction picks one symbol per class.

  The text form is that of the labels of DefLatDB (S. Muller),
  "rank.n_plus.det.level." followed by the symbol, the prefix being
  optional:
      II{1}^{8}_{II}{2}^{2}_{2}{5}^{2}
      I[{1}^{-8}{2}^{2}]_{4}{3}^{1}
  "II" for an even lattice, "I" for an odd one; {q}^{n} a component, the
  sign of n being eps; at p = 2 the subscript _{t} or _{II} gives the type,
  and [ ... ]_{t} a compartment with its total oddity. The unimodular
  components at the odd primes can be omitted: their rank and sign follow
  from the others and the determinant.

  A lattice of the genus is built as in Hecke.jl and SageMath
  (representative), but with search steps in place of the p-adic normal
  forms:
  1. a local Gram matrix G_p per prime p | 2d, block diagonal with the
     components of the symbol (TwoAdicLocalGram, OddPrimeLocalGram);
  2. the rational quadratic space V: a positive diagonal form of
     determinant d with the Hasse invariants of the G_p at p | 2d and 1
     elsewhere (RationalDiagonalWithInvariants); it exists iff the
     product formula holds, which is the oddity formula;
  3. an even lattice of V, made maximal at every prime of its determinant
     by isotropic steps L -> L + Z y/p (IsotropicRadicalVector). The even
     lattices that are maximal at p are all isometric at p, which fails
     for the integral ones at p = 2 (Z^8 and E_8 span one space), so an
     odd genus is built as 2 L, of Gram 4 G and even, and halved at the
     end, as in SageMath. Outside 2d the maximal lattice is unimodular
     since V has a unit determinant and Hasse invariant 1;
  4. at every p | 2d, the descent from the maximal lattice to one locally
     isometric to G_p by index p sublattices (DescendToLocalSymbol),
     following backwards the local symbols of a chain going up from G_p to
     a maximal lattice: every lattice of V_p lies in a maximal one and the
     maximal even lattices of V_p are isometric, so the target is reached;
  5. an LLL reduction, and (SANITY_CHECK_GENUS_SYMBOL) the check that the
     genus is the given one.

  References:
  - J. H. Conway and N. J. A. Sloane, Sphere Packings, Lattices and Groups,
    3rd ed., Grundlehren 290, Springer, 1999. (Chapter 15, Sections 7.2-7.8:
    the p-adic and 2-adic symbols, oddity fusion and sign walking (7.5), the
    canonical 2-adic symbol (7.6), the existence (7.7), the symbol for the
    genus (7.8))
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language, ISSAC
    2017, 157-164. (the construction of a representative)
  - A. K. Lenstra, H. W. Lenstra and L. Lovász, Factoring polynomials with
    rational coefficients, Math. Ann. 261 (1982), 515-534. (the final reduction)
  - S. Muller, DefLatDB: a database of genera of definite integer lattices,
    https://github.com/StevellM/DefLatDB. (the text form of the symbols)
  - The Sage Developers, SageMath, the Sage Mathematics Software System,
    https://www.sagemath.org. (the construction of a representative, genera())
 */

// The symbol of a genus. The 2-adic part is in canonical form: one
// (scale exponent, rank, sign, type, oddity) per Jordan component, sign
// +-1, type 1 for odd components, the oddity of a compartment on its first
// component. The odd primes are those dividing the determinant, with
// (scale exponent, rank, sign) per component, the unimodular one included.
template <typename Tint> struct GenusSymbol {
  int rank;
  bool even;
  std::vector<TwoAdicComponent> sym2;
  std::map<Tint, std::vector<LocalJordanBlock>> sym_odd;
  // the number of negative squares of the real form
  int n_minus = 0;
};

template <typename Tint>
bool operator==(GenusSymbol<Tint> const &a, GenusSymbol<Tint> const &b) {
  return a.rank == b.rank && a.even == b.even && a.sym2 == b.sym2 &&
         a.sym_odd == b.sym_odd && a.n_minus == b.n_minus;
}

template <typename Tint>
bool operator!=(GenusSymbol<Tint> const &a, GenusSymbol<Tint> const &b) {
  return !(a == b);
}

template <typename Tint> Tint GenusSymbolDeterminant(GenusSymbol<Tint> const &s) {
  Tint det(1);
  for (auto const &c : s.sym2) {
    det *= MyPow<Tint>(Tint(2), c.scale * c.rank);
  }
  for (auto const &[p, comps] : s.sym_odd) {
    for (auto const &c : comps) {
      det *= MyPow<Tint>(p, c.scale * c.rank);
    }
  }
  return det;
}

/*
  The sign of the local symbol at p of a determinant d > 0, u = d / p^v_p(d)
  its part prime to p: the Legendre symbol (u / p) at an odd p, the
  Kronecker symbol (2 / u) at p = 2, which is +1 iff u = +-1 mod 8.
 */
template <typename Tint> int LocalDeterminantSign(Tint const &d, Tint const &p) {
  Tint u = QuoInt(d, PrimePowerPart(d, p));
  if (p == 2) {
    Tint u8 = ResInt(u, Tint(8));
    return (u8 == 1 || u8 == 7) ? 1 : -1;
  }
  return jacobi_symbol(u, p);
}

/*
  The sign of the local symbol at p of the determinant (-1)^n_minus d, d >
  0: at an odd p the Legendre symbol of -1, (-1 / p) = (-1)^((p - 1) / 2),
  enters for an odd n_minus; at p = 2, (2 / -u) = (2 / u).
 */
template <typename Tint>
int LocalSignedDeterminantSign(Tint const &d, int n_minus, Tint const &p) {
  int sign = LocalDeterminantSign(d, p);
  if (p != 2 && n_minus % 2 == 1 && ResInt(p, Tint(4)) == 3) {
    sign = -sign;
  }
  return sign;
}

template <typename Tint>
std::string GenusSymbolString(GenusSymbol<Tint> const &s) {
  std::string str = s.even ? "II" : "I";
  if (s.n_minus > 0) {
    // the prefix rank.n_plus.det.level. that gives the signature; the
    // level is that of an even lattice: p^k for the largest scale p^k, 2^(k
    // + 1) at 2 when that component is odd
    Tint level(1);
    if (!s.sym2.empty()) {
      auto const &c = s.sym2.back();
      level *= MyPow<Tint>(Tint(2), c.scale + (c.type == 1 ? 1 : 0));
    }
    for (auto const &[p, comps] : s.sym_odd) {
      if (!comps.empty()) {
        level *= MyPow<Tint>(p, comps.back().scale);
      }
    }
    std::ostringstream os;
    os << s.rank << "." << (s.rank - s.n_minus) << "."
       << GenusSymbolDeterminant(s) << "." << level << ".";
    str = os.str() + str;
  }
  // the component of scale p^k
  auto comp = [](Tint const &p, int k, int rank, int sign) -> std::string {
    std::ostringstream os;
    os << "{" << MyPow<Tint>(p, k) << "}^{" << sign * rank << "}";
    return os.str();
  };
  Tint two(2);
  size_t i = 0;
  while (i < s.sym2.size()) {
    auto const &c = s.sym2[i];
    if (c.type == 0) {
      str += comp(two, c.scale, c.rank, c.sign) + "_{II}";
      i++;
      continue;
    }
    // the compartment starting at i
    size_t j = i + 1;
    while (j < s.sym2.size() && s.sym2[j].type == 1 &&
           s.sym2[j].scale == s.sym2[j - 1].scale + 1) {
      j++;
    }
    int oddity = 0;
    std::string inner;
    for (size_t k = i; k < j; k++) {
      inner += comp(two, s.sym2[k].scale, s.sym2[k].rank, s.sym2[k].sign);
      oddity += s.sym2[k].oddity;
    }
    oddity = UniversalScalarConversion<int, T_residue>(ResModSigned(oddity, 8));
    if (j == i + 1) {
      str += inner + "_{" + std::to_string(oddity) + "}";
    } else {
      str += "[" + inner + "]_{" + std::to_string(oddity) + "}";
    }
    i = j;
  }
  for (auto const &[p, comps] : s.sym_odd) {
    for (auto const &c : comps) {
      if (c.scale > 0) {
        str += comp(p, c.scale, c.rank, c.det);
      }
    }
  }
  return str;
}

// The diagonal of a diagonalization over Q of the non-degenerate S.
template <typename T> std::vector<T> RationalDiagonalForm(MyMatrix<T> S) {
  int n = S.rows();
  std::vector<T> diag;
  for (int k = 0; k < n; k++) {
    if (S(k, k) == 0) {
      int j_diag = -1, j_off = -1;
      for (int j = k + 1; j < n; j++) {
        if (S(j, j) != 0 && j_diag == -1) {
          j_diag = j;
        }
        if (S(k, j) != 0 && j_off == -1) {
          j_off = j;
        }
      }
      if (j_diag != -1) {
        S.row(k).swap(S.row(j_diag));
        S.col(k).swap(S.col(j_diag));
      } else if (j_off != -1) {
        S.row(k) += S.row(j_off);
        S.col(k) += S.col(j_off);
      }
#ifdef SANITY_CHECK_GENUS_SYMBOL
      else {
        std::cerr << "GSYM: RationalDiagonalForm of a degenerate matrix\n";
        throw TerminalException{1};
      }
#endif
    }
    T a = S(k, k);
    diag.push_back(a);
    for (int i = k + 1; i < n; i++) {
      T f = S(i, k) / a;
      for (int j = k + 1; j < n; j++) {
        S(i, j) -= f * S(k, j);
      }
    }
  }
  return diag;
}

// The Jordan components (scale exponent, rank, sign) of G at the odd p.
template <typename T, typename Tint>
std::vector<LocalJordanBlock> OddPrimeSymbolOfGram(MyMatrix<T> const &G,
                                                     Tint const &p) {
  std::vector<PadicClass<Tint>> classes;
  for (auto const &x : JordanDiagonalOdd<T, Tint>(G, p)) {
    classes.push_back(PadicFromRational<T, Tint>(x, p));
  }
  return OddLocalSymbolFromClasses(classes, p);
}

template <typename T, typename Tint>
GenusSymbol<Tint> GenusSymbolOfGram(MyMatrix<T> const &G) {
  GenusSymbol<Tint> s;
  int n = G.rows();
  s.rank = n;
  s.even = IsEvenDiagonal(G);
  s.n_minus = 0;
  for (T const &x : RationalDiagonalForm(G)) {
    if (x < 0) {
      s.n_minus++;
    }
  }
  // the Jordan splitting of G, as TwoAdicSymbolRaw reads it from 2 G
  std::vector<TwoAdicComponent> raw = TwoAdicSymbolRaw<T, Tint>(T(2) * G);
  for (auto &c : raw) {
    c.scale -= 1;
  }
  s.sym2 = CanonicalTwoAdicReduction(raw);
  T det = DeterminantMat(G);
  Tint det_i = UniversalScalarConversion<Tint, T>(det);
  for (Tint const &p : OddPrimeDivisors(det_i)) {
    s.sym_odd[p] = OddPrimeSymbolOfGram<T, Tint>(G, p);
  }
  return s;
}

//
// The existence of a symbol
//

// The (eps, oddity) pairs of the odd unimodular Z_2-forms of rank r:
// res[(eps + 1) / 2][t].
inline std::array<std::array<bool, 8>, 2> OddTwoAdicPairs(int r) {
  std::array<std::array<bool, 8>, 2> cur{};
  cur[1][0] = true;
  for (int i = 0; i < r; i++) {
    std::array<std::array<bool, 8>, 2> next{};
    for (int e = 0; e < 2; e++) {
      for (int t = 0; t < 8; t++) {
        if (!cur[e][t]) {
          continue;
        }
        for (int u : {1, 3, 5, 7}) {
          int eu = (u == 1 || u == 7) ? 1 : 0;
          // eps multiplies: index 1 for +1, 0 for -1
          int ne = (e == eu) ? 1 : 0;
          next[ne][(t + u) % 8] = true;
        }
      }
    }
    cur = next;
  }
  return cur;
}

/*
  Whether a 2-adic lattice has the canonical 2-adic symbol sym2. The signs
  of the components are only known up to the walks along the trains, so all
  of them are tried: those whose reduction has the signs of sym2, with in
  every compartment components of these signs whose oddities add up to the
  total of sym2, up to the shift of the oddity made by the walks.
 */
inline bool TwoAdicSymbolExists(std::vector<TwoAdicComponent> const &sym2) {
  size_t r = sym2.size();
  for (uint64_t mask = 0; mask < (uint64_t(1) << r); mask++) {
    std::vector<TwoAdicComponent> raw = sym2;
    for (size_t i = 0; i < r; i++) {
      raw[i].sign = ((mask >> i) & 1) ? -1 : 1;
      raw[i].oddity = 0;
    }
    std::vector<TwoAdicComponent> red = CanonicalTwoAdicReduction(raw);
    bool ok = true;
    for (size_t i = 0; i < r; i++) {
      ok = ok && red[i].sign == sym2[i].sign;
    }
    size_t i = 0;
    while (ok && i < r) {
      if (sym2[i].type == 0) {
        i++;
        continue;
      }
      // the compartment starting at i, and its possible total oddities
      size_t first = i;
      std::array<bool, 8> reach{};
      reach[0] = true;
      do {
        std::array<bool, 8> poss =
            OddTwoAdicPairs(sym2[i].rank)[raw[i].sign == 1 ? 1 : 0];
        std::array<bool, 8> next{};
        for (int t1 = 0; t1 < 8; t1++) {
          for (int t2 = 0; t2 < 8; t2++) {
            if (reach[t1] && poss[t2]) {
              next[(t1 + t2) % 8] = true;
            }
          }
        }
        reach = next;
        i++;
      } while (i < r && sym2[i].type == 1 &&
               sym2[i].scale == sym2[i - 1].scale + 1);
      ok = reach[ResModSigned(sym2[first].oddity - red[first].oddity, 8)];
    }
    if (ok) {
      return true;
    }
  }
  return false;
}

/*
  The oddity formula (Conway-Sloane, Chapter 15, 7.7): the oddity of the
  2-adic symbol minus the sum of the p-excesses is the signature n_plus -
  n_minus modulo 8.
 */
template <typename Tint>
bool GenusSymbolOddityFormula(GenusSymbol<Tint> const &s) {
  int64_t total = -(s.rank - 2 * s.n_minus);
  for (auto const &c : s.sym2) {
    total += c.oddity;
    if (c.scale % 2 == 1 && c.sign == -1) {
      total += 4;
    }
  }
  for (auto const &[p, comps] : s.sym_odd) {
    int p8 = UniversalScalarConversion<int, T_residue>(ResModOf(p, T_residue(8)));
    for (auto const &c : comps) {
      // p^k modulo 8
      int pk = (c.scale % 2 == 0) ? 1 : p8;
      total -= c.rank * (pk - 1);
      if (c.scale % 2 == 1 && c.det == -1) {
        total -= 4;
      }
    }
  }
  return ResModSigned(total, 8) == 0;
}

//
// The local Gram matrices
//

// Odd p: p^k diag(1, ..., 1, delta) per component, delta a non-residue for
// the sign -1.
template <typename T, typename Tint>
MyMatrix<T> OddPrimeLocalGram(Tint const &p,
                              std::vector<LocalJordanBlock> const &comps,
                              int n) {
  MyMatrix<T> G = ZeroMatrix<T>(n, n);
  T p_T = UniversalScalarConversion<T, Tint>(p);
  T delta = UniversalScalarConversion<T, Tint>(LeastNonResidue(p));
  int pos = 0;
  for (auto const &c : comps) {
    T q = MyPow<T>(p_T, c.scale);
    for (int i = 0; i < c.rank; i++) {
      G(pos + i, pos + i) = q;
    }
    if (c.det == -1) {
      G(pos + c.rank - 1, pos + c.rank - 1) *= delta;
    }
    pos += c.rank;
  }
  return G;
}

// Units u_1, ..., u_r of Z_2 (mod 8) with product of sign `sign` (+1 for
// +-1 mod 8) and sum t mod 8, by a dynamic programming over (product, sum).
inline std::optional<std::vector<int>> OddUnitDiagonal(int r, int sign,
                                                           int t) {
  // states: product in {1, 3, 5, 7} (index u / 2) and sum mod 8
  std::vector<std::array<int, 32>> pred(r + 1);
  std::vector<std::array<bool, 32>> reach(r + 1);
  for (auto &a : reach) {
    a.fill(false);
  }
  auto idx = [](int prod, int sum) -> int { return (prod / 2) * 8 + sum; };
  reach[0][idx(1, 0)] = true;
  for (int i = 0; i < r; i++) {
    for (int prod : {1, 3, 5, 7}) {
      for (int sum = 0; sum < 8; sum++) {
        if (!reach[i][idx(prod, sum)]) {
          continue;
        }
        for (int u : {1, 3, 5, 7}) {
          int j = idx((prod * u) % 8, (sum + u) % 8);
          if (!reach[i + 1][j]) {
            reach[i + 1][j] = true;
            pred[i + 1][j] = idx(prod, sum) * 8 + u;
          }
        }
      }
    }
  }
  for (int prod : {1, 3, 5, 7}) {
    int s = (prod == 1 || prod == 7) ? 1 : -1;
    if (s != sign || !reach[r][idx(prod, t)]) {
      continue;
    }
    std::vector<int> units;
    int j = idx(prod, t);
    for (int i = r; i > 0; i--) {
      units.push_back(pred[i][j] % 8);
      j = pred[i][j] / 8;
    }
    return units;
  }
  return {};
}

// A Gram matrix of the 2-adic class: the canonical symbol fixes only the
// sums of the oddities over the compartments and the products of the signs
// over the trains, so the individual (sign, oddity) of the components are
// searched among those whose canonical reduction is the given one.
template <typename T>
MyMatrix<T> TwoAdicLocalGram(std::vector<TwoAdicComponent> const &sym2,
                             int n) {
  // per component, its variants of possible (sign, oddity)
  std::vector<std::vector<TwoAdicComponent>> options;
  std::vector<int> sizes;
  for (TwoAdicComponent const &c : sym2) {
    std::vector<TwoAdicComponent> opt;
    for (int sign : {1, -1}) {
      TwoAdicComponent v = c;
      v.sign = sign;
      if (c.type == 0) {
        v.oddity = 0;
        opt.push_back(v);
        continue;
      }
      for (int t = 0; t < 8; t++) {
        if (OddUnitDiagonal(c.rank, sign, t)) {
          v.oddity = t;
          opt.push_back(v);
        }
      }
    }
    sizes.push_back(UniversalScalarConversion<int, size_t>(opt.size()));
    options.push_back(std::move(opt));
  }
  BlockIterationMultiple BlIter(sizes);
  for (std::vector<int> const &choice : BlIter) {
    std::vector<TwoAdicComponent> raw;
    for (size_t i = 0; i < options.size(); i++) {
      raw.push_back(options[i][choice[i]]);
    }
    if (CanonicalTwoAdicReduction(raw) == sym2) {
      MyMatrix<T> G = ZeroMatrix<T>(n, n);
      int pos = 0;
      for (auto const &c : raw) {
        T q = MyPow<T>(T(2), c.scale);
        if (c.type == 1) {
          std::vector<int> units = *OddUnitDiagonal(c.rank, c.sign, c.oddity);
          for (int i = 0; i < c.rank; i++) {
            G(pos + i, pos + i) = q * UniversalScalarConversion<T, int>(units[i]);
          }
        } else {
          // H = [[0, 1], [1, 0]] (sign +1), V = [[2, 1], [1, 2]] (sign -1)
          for (int i = 0; i < c.rank; i += 2) {
            G(pos + i, pos + i + 1) = q;
            G(pos + i + 1, pos + i) = q;
          }
          if (c.sign == -1) {
            G(pos, pos) = T(2) * q;
            G(pos + 1, pos + 1) = T(2) * q;
          }
        }
        pos += c.rank;
      }
      return G;
    }
  }
#ifdef SANITY_CHECK_GENUS_SYMBOL
  std::cerr << "GSYM: no 2-adic lattice has the 2-adic symbol of the genus\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

//
// Rational invariants
//

template <typename T, typename Tint>
int HilbertSymbolRational(T const &x, T const &y, Tint const &p) {
  return HilbertSymbolClass(PadicFromRational<T, Tint>(x, p),
                            PadicFromRational<T, Tint>(y, p), p);
}

// The Hasse invariant prod_{i < j} (a_i, a_j)_p of diag(a).
template <typename T, typename Tint>
int HasseInvariantDiagonal(std::vector<T> const &diag, Tint const &p) {
  int h = 1;
  T prod(1);
  for (size_t i = 0; i < diag.size(); i++) {
    if (i > 0) {
      h *= HilbertSymbolRational<T, Tint>(prod, diag[i], p);
    }
    prod *= diag[i];
  }
  return h;
}

/*
  A diagonal form over Q of rank n, n_minus negative entries and determinant
  d (of sign (-1)^n_minus) with the Hasse invariant hasse[p] at the primes
  of `hasse` and 1 at the others: (d) for n = 1, (x, d x) for n = 2, and
  (+-1, ..., +-1, x, y, +-d x y) for n >= 3 (the sign that of the entries
  -1, so that the determinant is d), with square-free x, y (of either sign)
  found by search. The invariants at an odd prime outside those of
  d x y are 1 since all the entries are units there; 2 is always checked,
  as (-1, -1)_2 = -1. The search ends when the product formula holds with
  the invariant (-1)^(n_minus (n_minus - 1) / 2) of the real place
  (Conway-Sloane, Chapter 15, 7.7), checked by the oddity formula: the
  form then exists (Hasse-Minkowski), and a form of rank >= 4 represents 1
  if it has a positive square and -1 if it has a negative one, since over
  Q_p every form of rank >= 4 represents every class, so that it splits
  into the +-1 and a form of rank 3, which is (x, y, d x y) up to squares.
 */
template <typename T, typename Tint>
std::vector<T> RationalDiagonalWithInvariants(int n, int n_minus, Tint const &d,
                                              std::map<Tint, int> const &hasse) {
  int n_plus = n - n_minus;
  T d_T = UniversalScalarConversion<T, Tint>(d);
  auto required = [&](Tint const &p) -> int {
    auto iter = hasse.find(p);
    return (iter == hasse.end()) ? 1 : iter->second;
  };
  std::set<Tint> hasse_primes{Tint(2)};
  for (auto const &kv : hasse) {
    hasse_primes.insert(kv.first);
  }
  auto matches = [&](std::vector<T> const &diag,
                     std::vector<Tint> const &extra) -> bool {
    std::set<Tint> primes = hasse_primes;
    primes.insert(extra.begin(), extra.end());
    for (Tint const &p : primes) {
      if (HasseInvariantDiagonal<T, Tint>(diag, p) != required(p)) {
        return false;
      }
    }
    return true;
  };
  auto n_negative = [](std::vector<T> const &diag) -> int {
    int cnt = 0;
    for (T const &x : diag) {
      if (x < 0) {
        cnt++;
      }
    }
    return cnt;
  };
  if (n == 1) {
    std::vector<T> diag{d_T};
    if (matches(diag, {})) {
      return diag;
    }
  } else if (n == 2) {
    // ends: x exists by Dirichlet's theorem once the oddity formula holds
    for (Tint x_abs(1);; x_abs++) {
      if (!IsSquareFree(x_abs)) {
        continue;
      }
      for (int sx : {1, -1}) {
        T x_T = UniversalScalarConversion<T, Tint>(x_abs) * T(sx);
        std::vector<T> diag{x_T, d_T * x_T};
        if (n_negative(diag) == n_minus && matches(diag, PrimeDivisors(x_abs))) {
          return diag;
        }
      }
    }
  } else {
    for (Tint sum(2);; sum++) {
      for (Tint x(1); x < sum; x++) {
        Tint y = sum - x;
        if (!IsSquareFree(x) || !IsSquareFree(y)) {
          continue;
        }
        std::vector<Tint> extra = PrimeDivisors(x);
        for (Tint const &q : PrimeDivisors(y)) {
          extra.push_back(q);
        }
        // neg3 negative entries among x, y, z: the n_minus - neg3 entries
        // -1 change the sign of the determinant, so z = +-d x y
        for (int neg3 = 0; neg3 <= 3; neg3++) {
          if (neg3 > n_minus || 3 - neg3 > n_plus) {
            continue;
          }
          T sign_prefix = ((n_minus - neg3) % 2 == 0) ? T(1) : T(-1);
          for (int sx : {1, -1}) {
            for (int sy : {1, -1}) {
              T x_T = UniversalScalarConversion<T, Tint>(x) * T(sx);
              T y_T = UniversalScalarConversion<T, Tint>(y) * T(sy);
              std::vector<T> three{x_T, y_T, sign_prefix * d_T * x_T * y_T};
              if (n_negative(three) != neg3) {
                continue;
              }
              std::vector<T> diag(n_plus - (3 - neg3), T(1));
              for (int i = 0; i < n_minus - neg3; i++) {
                diag.push_back(T(-1));
              }
              diag.insert(diag.end(), three.begin(), three.end());
              if (matches(diag, extra)) {
                return diag;
              }
            }
          }
        }
      }
    }
  }
#ifdef SANITY_CHECK_GENUS_SYMBOL
  // only n == 1 gets here: the invariants of the genus are not those of
  // <d>, the oddity formula failing
  std::cerr << "GSYM: no rational quadratic form with the invariants of the "
               "genus\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

//
// Lattices of the rational space
//

// A lattice of V by its basis B in the coordinates of V and its Gram G.
template <typename T> struct SymbolLattice {
  MyMatrix<T> B;
  MyMatrix<T> G;
};

template <typename T>
void ApplyBasisChange(SymbolLattice<T> &L, MyMatrix<T> const &E) {
  L.B = E * L.B;
  L.G = E * L.G * E.transpose();
}

/*
  The vectors modulo p of the functions below are residues (ResidueArithmetic
  .h): p is converted to T_small_prime by UniversalScalarConversion, a
  ConversionError beyond 2^64.
 */

// A term coef e_index of a combination of basis vectors modulo p.
struct ModTerm {
  int index;
  T_residue coef;
};

// A non-zero isotropic vector of the quadratic form c M c^T over F_p, p
// odd, M symmetric, by a diagonalization W M W^T = diag(delta).
inline std::optional<ModVector> IsotropicVectorFp(ModMatrix M,
                                                  T_small_prime p) {
  PrimeField const F_p{p};
  int m = M.rows();
  ModMatrix W = ModMatrixIdentity(m);
  auto add_mul = [&](T_residue &x, T_residue f, T_residue y) -> void {
    x = EAdd(x, EMul(f, y, F_p), F_p);
  };
  auto add_row = [&](int k, int j, T_residue f) -> void {
    // e_k <- e_k + f e_j
    for (int c = 0; c < m; c++) {
      add_mul(W(k, c), f, W(j, c));
    }
    for (int c = 0; c < m; c++) {
      add_mul(M(k, c), f, M(j, c));
    }
    for (int c = 0; c < m; c++) {
      M(c, k) = M(k, c);
    }
    add_mul(M(k, k), f, M(j, k));
  };
  std::vector<T_residue> delta;
  for (int k = 0; k < m; k++) {
    if (M(k, k) == 0) {
      int j_off = -1;
      for (int j = k + 1; j < m; j++) {
        if (M(k, j) != 0) {
          j_off = j;
          break;
        }
      }
      if (j_off == -1) {
        // e_k is in the radical of the remaining form, so isotropic
        return ModVector(W.row(k).begin(), W.row(k).end());
      }
      if (M(j_off, j_off) == 0) {
        add_row(k, j_off, 1);
      } else {
        W.row(k).swap(W.row(j_off));
        M.row(k).swap(M.row(j_off));
        M.col(k).swap(M.col(j_off));
      }
    }
    T_residue inv = EInv(M(k, k), F_p);
    for (int i = k + 1; i < m; i++) {
      if (M(i, k) != 0) {
        add_row(i, k, ENeg(EMul(M(i, k), inv, F_p), F_p));
      }
    }
    delta.push_back(M(k, k));
  }
  auto combine =
      [&](std::vector<ModTerm> const &terms) -> ModVector {
    ModVector v(m, 0);
    for (auto const &[i, f] : terms) {
      for (int c = 0; c < m; c++) {
        add_mul(v[c], f, W(i, c));
      }
    }
    return v;
  };
  for (int i = 0; i < m; i++) {
    for (int j = i + 1; j < m; j++) {
      T_residue r = EMul(ENeg(delta[i], F_p), EInv(delta[j], F_p), F_p);
      std::optional<T_residue> root = ResSqrtPrime(r, p);
      if (root) {
        return combine({{i, 1}, {j, *root}});
      }
    }
  }
  if (m >= 3) {
    // delta_0 + delta_1 y^2 + delta_2 z^2 = 0 has a solution
    T_residue inv2 = EInv(delta[2], F_p);
    for (T_residue y = 0; y < p; y++) {
      T_residue val = EAdd(delta[0], EMul(delta[1], EMul(y, y, F_p), F_p), F_p);
      std::optional<T_residue> root =
          ResSqrtPrime(EMul(ENeg(val, F_p), inv2, F_p), p);
      if (root) {
        return combine({{0, 1}, {1, y}, {2, *root}});
      }
    }
  }
  return {};
}

/*
  A vector y of the even L, mod p, with L + Z y / p even: y G = 0 mod p,
  and y G y^T = 0 mod p^2 (odd p) or mod 8 (p = 2). Odd p: the form y G y^T
  / p mod p on the radical mod p is diagonalized. p = 2: the combinations
  of the first j + 1 vectors of a basis of the radical with last coefficient
  1 are enumerated, for j < ISOTROPIC_RADICAL_TWO_MAX_SPAN, at most 2^j
  each.
 */
inline constexpr int ISOTROPIC_RADICAL_TWO_MAX_SPAN = 20;

template <typename T, typename Tint>
std::optional<ModVector> IsotropicRadicalVector(MyMatrix<T> const &G,
                                                Tint const &p) {
  ModMatrix R = KernelBasisModP(G, p);
  T_small_prime p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
  PrimeField const F_p_s{p_s};
  int m = R.rows();
  int n = G.rows();
  if (m == 0) {
    return {};
  }
  /*
    The form on the radical is needed modulo p^2 (odd p) or 8 only: for an
    integral G it is computed from the residues of G modulo that, as
    long as they keep the products of ModMatrixProduct in range, rather
    than as R G R^T over the rationals, 19% of the construction of the
    representative of I_16.
   */
  Tint const mod_full = (p == 2) ? Tint(8) : Tint(p * p);
  bool const use_mod =
      mod_full <= UniversalScalarConversion<Tint, T_residue>(
                      LOCAL_SYMBOL_KEY_MAX_MODULUS) &&
      IsIntegralMatrix(G);
  MyMatrix<T> RGR;
  ModMatrix RGR_mod;
  if (use_mod) {
    T_residue mod_r = UniversalScalarConversion<T_residue, Tint>(mod_full);
    ModMatrix Rm = R;
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        Rm(i, j) %= mod_r;
      }
    }
    RGR_mod = ModMatrixProduct(
        ModMatrixProduct(Rm, ModMatrixOfMatrix(G, mod_r), mod_r),
        ModMatrix(Rm.transpose()), mod_r);
  } else {
    MyMatrix<T> RT = UniversalMatrixConversion<T, T_residue>(R);
    RGR = RT * G * RT.transpose();
  }
  // the residues modulo mod of the form on the radical, divided by den (1,
  // or p for odd p, which divides the form on the radical)
  auto form = [&](T const &den, T_residue mod) -> ModMatrix {
    ModMatrix M(m, m);
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < m; j++) {
        if (use_mod) {
          T_residue val = RGR_mod(i, j);
          if (den != 1) {
            val /= p_s;
          }
          M(i, j) = val % mod;
        } else {
          T val = RGR(i, j) / den;
          M(i, j) = ResModOfRational<T, Tint>(val, mod);
        }
      }
    }
#ifdef SANITY_CHECK_GENUS_SYMBOL
    if (use_mod) {
      MyMatrix<T> RT = UniversalMatrixConversion<T, T_residue>(R);
      MyMatrix<T> RGR_T = RT * G * RT.transpose();
      for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) {
          if (M(i, j) != ResModOfRational<T, Tint>(RGR_T(i, j) / den, mod)) {
            std::cerr << "GSYM: IsotropicRadicalVector, the form on the "
                         "radical modulo p^2 or 8 is wrong\n";
            throw TerminalException{1};
          }
        }
      }
    }
#endif
    return M;
  };
  auto combine = [&](ModVector const &c) -> ModVector {
    ModVector y(n, 0);
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < n; j++) {
        y[j] = EAdd(y[j], EMul(c[i], R(i, j), F_p_s), F_p_s);
      }
    }
    return y;
  };
  if (p != 2) {
    std::optional<ModVector> c = IsotropicVectorFp(
        form(UniversalScalarConversion<T, Tint>(p), p_s), p_s);
    if (!c) {
      return {};
    }
    return combine(*c);
  }
  ModMatrix N = form(T(1), 8);
  int jmax = std::min(m, ISOTROPIC_RADICAL_TWO_MAX_SPAN);
  for (int j = 0; j < jmax; j++) {
    // the vectors with c_j = 1, c_i = 0 for i > j
    for (uint64_t mask = 0; mask < (uint64_t(1) << j); mask++) {
      ModVector c(m, 0);
      c[j] = 1;
      for (int i = 0; i < j; i++) {
        c[i] = (mask >> i) & 1;
      }
      // a sum of at most ISOTROPIC_RADICAL_TWO_MAX_SPAN^2 residues modulo 8
      T_residue norm = 0;
      for (int a = 0; a <= j; a++) {
        if (c[a] == 0) {
          continue;
        }
        norm += N(a, a);
        for (int b = a + 1; b <= j; b++) {
          if (c[b] != 0) {
            norm += 2 * N(a, b);
          }
        }
      }
      if (norm % 8 == 0) {
        return combine(c);
      }
    }
  }
  return {};
}

// The index of the first non-zero coordinate, and y made 1 there.
inline int NormalizeModVector(ModVector &y, T_small_prime p) {
  PrimeField const F_p{p};
  int k = 0;
  while (y[k] == 0) {
    k++;
  }
  T_residue inv = EInv(y[k], F_p);
  for (auto &x : y) {
    x = EMul(x, inv, F_p);
  }
  return k;
}

/*
  ApplyBasisChange for the E equal to the identity but for its row k, r: the
  rows of B and G other than k are kept, so that the change costs O(n^2)
  rather than the two products of n x n rational matrices, which were 40% of
  the construction of the representative of I_16 (16 steps of descent).
 */
template <typename T>
void ApplyRowChange(SymbolLattice<T> &L, int k, MyVector<T> const &r) {
  int n = L.G.rows();
  MyVector<T> rG = L.G.transpose() * r;
  MyMatrix<T> Bk = r.transpose() * L.B;
  for (int j = 0; j < L.B.cols(); j++) {
    L.B(k, j) = Bk(0, j);
  }
  T rGr = rG.dot(r);
  for (int j = 0; j < n; j++) {
    L.G(k, j) = rG(j);
    L.G(j, k) = rG(j);
  }
  L.G(k, k) = rGr;
}

// L -> L + Z y / p, y_k made 1 and the k-th basis vector replaced by y / p.
template <typename T, typename Tint>
void GoUp(SymbolLattice<T> &L, ModVector y, Tint const &p) {
  int n = L.G.rows();
  int k = NormalizeModVector(y, UniversalScalarConversion<T_small_prime, Tint>(p));
  T p_T = UniversalScalarConversion<T, Tint>(p);
  MyVector<T> r(n);
  for (int j = 0; j < n; j++) {
    r(j) = UniversalScalarConversion<T, T_residue>(y[j]) / p_T;
  }
#ifdef SANITY_CHECK_GENUS_SYMBOL
  SymbolLattice<T> L_check = L;
  MyMatrix<T> E = IdentityMat<T>(n);
  for (int j = 0; j < n; j++) {
    E(k, j) = r(j);
  }
  ApplyBasisChange(L_check, E);
#endif
  ApplyRowChange(L, k, r);
#ifdef SANITY_CHECK_GENUS_SYMBOL
  if (L.B != L_check.B || L.G != L_check.G) {
    std::cerr << "GSYM: GoUp differs from the basis change\n";
    throw TerminalException{1};
  }
#endif
}

/*
  A basis adapted to a Jordan splitting at p: rows P, p-integral and
  invertible mod p, with P S P^T block diagonal, S = G (odd p) or G / 2
  (p = 2), by the pivots of FindMinOrderEntry and Schur complements. Also
  the diagonal entries of P S P^T.
 */
template <typename T> struct PadicAdaptedBasisData {
  MyMatrix<T> P;
  std::vector<T> diag;
};

template <typename T, typename Tint>
PadicAdaptedBasisData<T> PadicAdaptedBasis(MyMatrix<T> const &G,
                                           Tint const &p) {
  int n = G.rows();
  MyMatrix<T> S = (p == 2) ? MyMatrix<T>(G / T(2)) : G;
  MyMatrix<T> P = IdentityMat<T>(n);
  std::vector<int> active(n);
  for (int i = 0; i < n; i++) {
    active[i] = i;
  }
  while (!active.empty()) {
    int a = active.size();
    MyMatrix<T> Sact(a, a);
    for (int i = 0; i < a; i++) {
      for (int j = 0; j < a; j++) {
        Sact(i, j) = S(active[i], active[j]);
      }
    }
    auto [i0, j0] = FindMinOrderEntry<T, Tint>(Sact, p);
    int gi = active[i0], gj = active[j0];
    std::vector<int> I;
    if (i0 != j0 && p != 2) {
      // e_i <- e_i + e_j makes the diagonal of minimal order
      P.row(gi) += P.row(gj);
      S.row(gi) += S.row(gj);
      S.col(gi) += S.col(gj);
      I = {gi};
    } else if (i0 == j0) {
      I = {gi};
    } else {
      I = {gi, gj};
    }
    int b = I.size();
    MyMatrix<T> Bk(b, b);
    for (int u = 0; u < b; u++) {
      for (int v = 0; v < b; v++) {
        Bk(u, v) = S(I[u], I[v]);
      }
    }
    MyMatrix<T> Binv = Inverse(Bk);
    std::vector<int> rest;
    for (int r : active) {
      if (std::find(I.begin(), I.end(), r) == I.end()) {
        rest.push_back(r);
      }
    }
    std::vector<MyVector<T>> coef;
    for (int r : rest) {
      MyVector<T> sr(b);
      for (int u = 0; u < b; u++) {
        sr(u) = S(r, I[u]);
      }
      coef.push_back(Binv.transpose() * sr);
    }
    for (size_t x = 0; x < rest.size(); x++) {
      int r = rest[x];
      for (int u = 0; u < b; u++) {
        P.row(r) -= coef[x](u) * P.row(I[u]);
      }
      for (size_t y = 0; y < rest.size(); y++) {
        int s = rest[y];
        for (int u = 0; u < b; u++) {
          S(r, s) -= coef[x](u) * S(I[u], s);
        }
      }
    }
    for (int r : rest) {
      for (int u = 0; u < b; u++) {
        S(r, I[u]) = 0;
        S(I[u], r) = 0;
      }
    }
    active = rest;
  }
  std::vector<T> diag(n);
  for (int i = 0; i < n; i++) {
    diag[i] = S(i, i);
  }
  return {std::move(P), std::move(diag)};
}

/*
  Linear forms f mod p on L whose kernels, the index p sublattices, are
  tried in the descent: in coordinates of a Jordan-adapted basis, the
  combinations of at most `weight` basis vectors, with all coefficients for
  p <= 13 and a few more those making a binary combination isotropic.
  Normalized with first non-zero coordinate 1, without repetition, by
  increasing weight. f is called on each in turn until it returns true,
  and whether it did is returned: the descent stops at the first form that
  fits, and building and deduplicating all of them (2516 in rank 16 at
  p = 2) was half of the construction of the representative of I_16.
 */
template <typename T, typename Tint, typename F>
bool ForEachSublatticeForm(MyMatrix<T> const &G, Tint const &p, int weight,
                           F f) {
  int n = G.rows();
  T_small_prime p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
  PrimeField const F_p_s{p_s};
  auto [P, diag] = PadicAdaptedBasis<T, Tint>(G, p);
  MyMatrix<T> Q = Inverse(P);
  ModMatrix Qp(n, n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      Qp(i, j) = ResModOfRational<T, Tint>(Q(i, j), p_s);
    }
  }
  std::vector<T_residue> lambdas;
  for (T_residue l = 1; l < p_s && l <= 12; l++) {
    lambdas.push_back(l);
  }
  std::vector<PadicClass<Tint>> cls;
  for (int i = 0; i < n; i++) {
    cls.push_back(PadicFromRational<T, Tint>(diag[i] == 0 ? T(1) : diag[i], p));
  }
  std::set<ModVector> seen;
  auto push = [&](std::vector<ModTerm> const &c) -> bool {
    ModVector form(n, 0);
    for (auto const &[i, l] : c) {
      for (int r = 0; r < n; r++) {
        form[r] = EAdd(form[r], EMul(Qp(r, i), l, F_p_s), F_p_s);
      }
    }
    if (std::all_of(form.begin(), form.end(),
                    [](T_residue x) { return x == 0; })) {
      return false;
    }
    NormalizeModVector(form, p_s);
    return seen.insert(form).second && f(form);
  };
  for (int i = 0; i < n; i++) {
    if (push({{i, 1}})) {
      return true;
    }
  }
  if (weight >= 2) {
    for (int i = 0; i < n; i++) {
      for (int j = i + 1; j < n; j++) {
        std::vector<T_residue> ls = lambdas;
        if (p != 2 && diag[i] != 0 && diag[j] != 0 && cls[i].val == cls[j].val) {
          T_residue u_i = ResModOf(cls[i].unit, p_s);
          T_residue u_j = ResModOf(cls[j].unit, p_s);
          T_residue r = EMul(ENeg(u_i, F_p_s), EInv(u_j, F_p_s), F_p_s);
          std::optional<T_residue> root = ResSqrtPrime(r, p_s);
          if (root) {
            ls.push_back(*root);
          }
        }
        for (T_residue l : ls) {
          if (push({{i, 1}, {j, l}})) {
            return true;
          }
        }
      }
    }
  }
  if (weight >= 3) {
    std::vector<T_residue> ls3;
    for (T_residue l = 1; l < p_s && l <= 4; l++) {
      ls3.push_back(l);
    }
    for (int i = 0; i < n; i++) {
      for (int j = i + 1; j < n; j++) {
        for (int k = j + 1; k < n; k++) {
          for (T_residue l1 : ls3) {
            for (T_residue l2 : ls3) {
              if (push({{i, 1}, {j, l1}, {k, l2}})) {
                return true;
              }
            }
          }
        }
      }
    }
  }
  if (weight >= 4) {
    // p = 2 only: the sums of four basis vectors
    for (int i = 0; i < n; i++) {
      for (int j = i + 1; j < n; j++) {
        for (int k = j + 1; k < n; k++) {
          for (int l = k + 1; l < n; l++) {
            if (push({{i, 1}, {j, 1}, {k, 1}, {l, 1}})) {
              return true;
            }
          }
        }
      }
    }
  }
  return false;
}

// The kernel of f mod p as a basis change: rows e_i - f_i e_k (i != k) and
// p e_k, with f_k = 1.
template <typename T, typename Tint>
MyMatrix<T> IndexPSublatticeChange(ModVector const &f, Tint const &p) {
  int n = f.size();
  int k = 0;
  while (f[k] == 0) {
    k++;
  }
  MyMatrix<T> E = IdentityMat<T>(n);
  for (int i = 0; i < n; i++) {
    if (i != k) {
      E(i, k) = -UniversalScalarConversion<T, T_residue>(f[i]);
    }
  }
  E(k, k) = UniversalScalarConversion<T, Tint>(p);
  return E;
}

/*
  ApplyBasisChange(L, IndexPSublatticeChange(f, p)) in O(n^2): with the rows
  e_i + c_i e_k (c_i = -f_i, i != k) and p e_k,
      G'_ij = G_ij + c_j G_ik + c_i G_kj + c_i c_j G_kk ,
      G'_ik = p (G_ik + c_i G_kk) ,  G'_kk = p^2 G_kk ,
  and B'_i = B_i + c_i B_k, B'_k = p B_k.
 */
template <typename T, typename Tint>
void ApplyIndexPSublattice(SymbolLattice<T> &L, ModVector const &f,
                           Tint const &p) {
  int n = f.size();
  int k = 0;
  while (f[k] == 0) {
    k++;
  }
#ifdef SANITY_CHECK_GENUS_SYMBOL
  SymbolLattice<T> L_check = L;
  ApplyBasisChange(L_check, IndexPSublatticeChange<T, Tint>(f, p));
#endif
  T p_T = UniversalScalarConversion<T, Tint>(p);
  std::vector<T> c(n);
  for (int i = 0; i < n; i++) {
    c[i] = (i == k) ? T(0) : T(-UniversalScalarConversion<T, T_residue>(f[i]));
  }
  T const Gkk = L.G(k, k);
  // the column k of G, before the change
  std::vector<T> Gk(n);
  for (int i = 0; i < n; i++) {
    Gk[i] = L.G(i, k);
  }
  for (int i = 0; i < n; i++) {
    if (i == k) {
      continue;
    }
    for (int j = i; j < n; j++) {
      if (j == k) {
        continue;
      }
      T val = L.G(i, j) + c[j] * Gk[i] + c[i] * Gk[j] + c[i] * c[j] * Gkk;
      L.G(i, j) = val;
      L.G(j, i) = val;
    }
    T val_k = p_T * (Gk[i] + c[i] * Gkk);
    L.G(i, k) = val_k;
    L.G(k, i) = val_k;
  }
  L.G(k, k) = p_T * p_T * Gkk;
  for (int i = 0; i < n; i++) {
    if (i != k && c[i] != 0) {
      for (int j = 0; j < L.B.cols(); j++) {
        L.B(i, j) += c[i] * L.B(k, j);
      }
    }
  }
  for (int j = 0; j < L.B.cols(); j++) {
    L.B(k, j) *= p_T;
  }
#ifdef SANITY_CHECK_GENUS_SYMBOL
  if (L.B != L_check.B || L.G != L_check.G) {
    std::cerr << "GSYM: ApplyIndexPSublattice differs from the basis "
                 "change\n";
    throw TerminalException{1};
  }
#endif
}

// The largest scale exponent of a Jordan component of G at p: minus the
// least valuation of an entry of G^{-1}.
template <typename T, typename Tint>
int MaxScaleAt(MyMatrix<T> const &G, Tint const &p) {
  MyMatrix<T> Ginv = Inverse(G);
  int e = 0;
  for (int i = 0; i < G.rows(); i++) {
    for (int j = 0; j < G.cols(); j++) {
      if (Ginv(i, j) != 0) {
        e = std::max(e, -PadicFromRational<T, Tint>(Ginv(i, j), p).val);
      }
    }
  }
  return e;
}

/*
  The local symbol key at p of the integral G; at p = 2 that of 2 G, which
  is even. e is the largest scale exponent of the target: the residues of
  the Gram matrix modulo p^{e+7} determine the Jordan components up to
  that scale and their units, which is much less than the p^{v_p(det)+5}
  of LocalSymbolKeyModular when there are many components (the 4 G of an
  odd genus at p = 2). A G with a component beyond that scale is not of
  the target class, and gets the empty key.
 */
// The precision of SymbolKeyAt for the largest scale exponent e, and the
// modulus p^{prec+5} of LocalSymbolKeyModular, when it is at most
// LOCAL_SYMBOL_KEY_MAX_MODULUS; above it the key is computed over the
// rationals.
struct SymbolKeyPrecision {
  int prec;
  T_residue modulus;
};

template <typename Tint>
std::optional<SymbolKeyPrecision> SymbolKeyModulus(Tint const &p, int e) {
  int prec = (p == 2) ? e + 2 : e + 1;
  Tint M = MyPow<Tint>(p, prec + 5);
  if (M > UniversalScalarConversion<Tint, T_residue>(
              LOCAL_SYMBOL_KEY_MAX_MODULUS)) {
    return {};
  }
  return SymbolKeyPrecision{prec, UniversalScalarConversion<T_residue, Tint>(M)};
}

template <typename T, typename Tint>
std::vector<int> SymbolKeyAt(MyMatrix<T> const &G, Tint const &p, int e) {
  MyMatrix<T> G2 = (p == 2) ? MyMatrix<T>(T(2) * G) : G;
  std::optional<SymbolKeyPrecision> mod = SymbolKeyModulus(p, e);
  if (!mod) {
    return LocalSymbolKey<T, Tint>(G2, p);
  }
  std::optional<std::vector<int>> key = LocalSymbolKeyModular(
      ModMatrixOfMatrix(G2, mod->modulus), p, mod->prec);
  if (key) {
    return *key;
  }
  return {};
}

/*
  The residues modulo M of the Gram matrix of the kernel of f, from those of
  G, in the basis of IndexPSublatticeChange (f_k = 1): O(n^2) operations in
  place of the rational products.
 */
inline ModMatrix SublatticeGramModular(ModMatrix const &Gm, ModVector const &f,
                                       T_residue p, T_residue M) {
  ResidueRing const R_M{M};
  int n = Gm.rows();
  int k = 0;
  while (f[k] == 0) {
    k++;
  }
  ModMatrix H(n, n);
  for (int i = 0; i < n; i++) {
    for (int j = i; j < n; j++) {
      T_residue val;
      if (i == k && j == k) {
        val = EMul(EMul(p, p, R_M), Gm(k, k), R_M);
      } else if (i == k || j == k) {
        int o = (i == k) ? j : i;
        val = EMul(p, ESub(Gm(o, k), EMul(f[o], Gm(k, k), R_M), R_M), R_M);
      } else {
        T_residue sub = EAdd(EMul(f[j], Gm(i, k), R_M),
                             EMul(f[i], Gm(k, j), R_M), R_M);
        T_residue add = EMul(EMul(f[i], f[j], R_M), Gm(k, k), R_M);
        val = EAdd(ESub(Gm(i, j), sub, R_M), add, R_M);
      }
      H(i, j) = val;
      H(j, i) = val;
    }
  }
  return H;
}

/*
  The last resort of the descent: f(form) on all the linear forms mod p,
  first non-zero coordinate 1 (an odometer, no total is formed), until f
  returns true; whether it did.
 */
template <typename F>
inline bool ForEachLinearForm(int n, T_small_prime p, F f) {
  for (int k = 0; k < n; k++) {
    ModVector form(n);
    form[k] = 1;
    while (true) {
      if (f(form)) {
        return true;
      }
      int i = k + 1;
      while (i < n && form[i] == p - 1) {
        form[i] = 0;
        i++;
      }
      if (i == n) {
        break;
      }
      form[i]++;
    }
  }
  return false;
}

/*
  The descent at p from L, maximal at p, to a sublattice of p-power index
  locally isometric to Gp. Going up from Gp by isotropic steps gives a
  chain Gp = T_0 < T_1 < ... < T_k of index p, T_k maximal, hence locally
  isometric to L. The descent follows the local symbol keys of that chain
  backwards: from a lattice locally isometric to T_{i+1}, some index p
  sublattice is locally isometric to T_i, and it is looked for among the
  kernels of SublatticeForms, of weight 2, 3 (and 4 at p = 2), and then of
  all the linear forms (ForEachLinearForm, a complete search). An unguided
  search over all the keys reachable at each level grows too fast
  (hundreds of keys after six steps at p = 2 in rank 10).
 */
template <typename T, typename Tint>
SymbolLattice<T> DescendToLocalSymbol(SymbolLattice<T> const &L,
                                      Tint const &p,
                                      MyMatrix<T> const &Gp,
                                      [[maybe_unused]] std::ostream &os) {
  int n = Gp.rows();
  T_small_prime p_s = UniversalScalarConversion<T_small_prime, Tint>(p);
  // the chain of keys, from Gp up to a maximal lattice
  std::vector<std::vector<int>> chain;
  std::vector<int> scales;
  {
    SymbolLattice<T> M;
    M.B = IdentityMat<T>(n);
    M.G = Gp;
    int e = MaxScaleAt<T, Tint>(M.G, p);
    chain.push_back(SymbolKeyAt<T, Tint>(M.G, p, e));
    scales.push_back(e);
    while (true) {
      std::optional<ModVector> y =
          IsotropicRadicalVector<T, Tint>(M.G, p);
      if (!y) {
        break;
      }
      GoUp(M, *y, p);
      e = MaxScaleAt<T, Tint>(M.G, p);
      chain.push_back(SymbolKeyAt<T, Tint>(M.G, p, e));
      scales.push_back(e);
    }
  }
  int steps = UniversalScalarConversion<int, size_t>(chain.size()) - 1;
#ifdef SANITY_CHECK_GENUS_SYMBOL
  int v_target = PadicFromRational<T, Tint>(DeterminantMat(Gp), p).val;
  int v0 = v_target - 2 * steps;
  if (PadicFromRational<T, Tint>(DeterminantMat(L.G), p).val != v0 ||
      SymbolKeyAt<T, Tint>(L.G, p, MaxScaleAt<T, Tint>(L.G, p)) !=
          chain.back()) {
    std::cerr << "GSYM: at p=" << p << " the maximal lattice of the rational "
              << "space is not locally isometric to that above the genus\n";
    throw TerminalException{1};
  }
#endif
#ifdef DEBUG_GENUS_SYMBOL
  os << "GSYM: p=" << p << " descent in " << steps << " steps\n";
#endif
  SymbolLattice<T> cur = L;
  for (int i = steps - 1; i >= 0; i--) {
    bool found = false;
    // weight up to 3 (4 at p = 2) in an adapted basis, then all forms
    int max_weight = (p == 2) ? 4 : 3;
    // the keys of the candidates from the residues of the Gram matrix
    std::optional<SymbolKeyPrecision> mod = SymbolKeyModulus(p, scales[i]);
    ModMatrix Gm;
    if (mod) {
      MyMatrix<T> G2 = (p == 2) ? MyMatrix<T>(T(2) * cur.G) : cur.G;
      Gm = ModMatrixOfMatrix(G2, mod->modulus);
    }
    auto try_form = [&](ModVector const &f) -> bool {
      bool match;
      if (mod) {
        std::optional<std::vector<int>> key = LocalSymbolKeyModular(
            SublatticeGramModular(Gm, f, p_s, mod->modulus), p, mod->prec);
        match = key && *key == chain[i];
      } else {
        SymbolLattice<T> N = cur;
        ApplyIndexPSublattice<T, Tint>(N, f, p);
        match = SymbolKeyAt<T, Tint>(N.G, p, scales[i]) == chain[i];
      }
      if (match) {
        ApplyIndexPSublattice<T, Tint>(cur, f, p);
      }
      return match;
    };
    found = ForEachSublatticeForm<T, Tint>(cur.G, p, max_weight, try_form);
#ifdef DEBUG_GENUS_SYMBOL
    os << "GSYM: p=" << p << " step " << i << ", the forms of weight at most "
       << max_weight << (found ? " give" : " do not give")
       << " the next local class\n";
#endif
    // then all the forms: a sublattice in the next local class exists, so
    // this complete search finds one
    if (!found) {
#ifdef DEBUG_GENUS_SYMBOL
      os << "GSYM: p=" << p << " step " << i << ", all the forms\n";
#endif
      found = ForEachLinearForm(n, p_s, try_form);
    }
#ifdef SANITY_CHECK_GENUS_SYMBOL
    if (!found) {
      std::cerr << "GSYM: the descent at p=" << p << " found no sublattice "
                << "in the next local class, " << i << " steps from the end\n";
      throw TerminalException{1};
    }
#endif
  }
  return cur;
}

// The LLL reduction of a definite lattice (of -G for a negative one), the
// indefinite LLL of Indefinite_LLL.h otherwise.
template <typename T, typename Tint>
void LLLReduceSymbolLattice(SymbolLattice<T> &L, int n_minus, std::ostream &os) {
  int n = L.G.rows();
  if (n_minus == 0 || n_minus == n) {
    MyMatrix<T> G_pos = (n_minus == 0) ? L.G : MyMatrix<T>(-L.G);
    LLLreduction<T, Tint> red = LLLreducedBasis<T, Tint>(G_pos, os);
    ApplyBasisChange(L, UniversalMatrixConversion<T, Tint>(red.Pmat));
  } else {
    ResultIndefiniteLLL<T, Tint> red = Indefinite_LLL<T, Tint>(L.G, os);
    ApplyBasisChange(L, UniversalMatrixConversion<T, Tint>(red.B));
  }
}

/*
  A Gram matrix of a lattice in the genus of the symbol s, see the comment
  at the top. T is a field (mpq_class), Tint its ring of integers.
 */
template <typename T, typename Tint>
MyMatrix<T> GenusSymbolRepresentative(GenusSymbol<Tint> const &s, std::ostream &os) {
  int n = s.rank;
  // the determinant, of sign (-1)^n_minus
  Tint d = GenusSymbolDeterminant<Tint>(s);
  if (s.n_minus % 2 == 1) {
    d = -d;
  }
#ifdef SANITY_CHECK_GENUS_SYMBOL
  T d_T = UniversalScalarConversion<T, Tint>(d);
#endif
  // 1. the local Gram matrices and their Hasse invariants. The scaling by
  // 4 of an odd genus is a square: it changes neither.
  std::map<Tint, MyMatrix<T>> local;
  local.emplace(Tint(2), TwoAdicLocalGram<T>(s.sym2, n));
  for (auto const &[p, comps] : s.sym_odd) {
    local.emplace(p, OddPrimeLocalGram<T, Tint>(p, comps, n));
  }
  std::map<Tint, int> hasse;
#ifdef SANITY_CHECK_GENUS_SYMBOL
  int hasse_prod = 1;
#endif
  for (auto const &[p, Gp] : local) {
    std::vector<T> diag = RationalDiagonalForm(Gp);
#ifdef SANITY_CHECK_GENUS_SYMBOL
    // det G_p / d must be a square of Q_p
    T ratio = DeterminantMat(Gp) / d_T;
    PadicClass<Tint> c = PadicFromRational<T, Tint>(ratio, p);
    bool square = (c.val % 2 == 0) &&
                  ((p == 2) ? (c.unit == 1) : (jacobi_symbol(c.unit, p) == 1));
    if (!square) {
      std::cerr << "GSYM: the symbol at p=" << p
                << " does not match the determinant " << d << "\n";
      throw TerminalException{1};
    }
#endif
    hasse[p] = HasseInvariantDiagonal<T, Tint>(diag, p);
#ifdef SANITY_CHECK_GENUS_SYMBOL
    hasse_prod *= hasse[p];
#endif
  }
#ifdef SANITY_CHECK_GENUS_SYMBOL
  // the product formula is the oddity formula, checked by ParseGenusSymbol
  // and EnumerateGenusSymbols; the real place has the Hasse invariant
  // (-1)^(n_minus (n_minus - 1) / 2)
  int hasse_real = ((s.n_minus * (s.n_minus - 1) / 2) % 2 == 0) ? 1 : -1;
  if (hasse_prod != hasse_real) {
    std::cerr << "GSYM: the Hasse invariants of the symbol "
              << GenusSymbolString(s)
              << " violate the product formula: no lattice of this signature "
                 "has it (the oddity formula fails)\n";
    throw TerminalException{1};
  }
#endif
  // 2. the rational space
  std::vector<T> diag = RationalDiagonalWithInvariants<T, Tint>(n, s.n_minus, d, hasse);
#ifdef DEBUG_GENUS_SYMBOL
  os << "GSYM: rational form diag(";
  for (auto const &x : diag) {
    os << " " << x;
  }
  os << " )\n";
#endif
  // 2'. The diagonal form, when it is integral, is often already in the
  // genus (I_n, <1, ..., 1, d>): one symbol to compute in place of the
  // descents, which took 60% of the enumeration of I_16 (16 steps at 2).
  if (std::all_of(diag.begin(), diag.end(),
                  [](T const &x) -> bool { return IsInteger(x); })) {
    MyMatrix<T> D = ZeroMatrix<T>(n, n);
    for (int i = 0; i < n; i++) {
      D(i, i) = diag[i];
    }
    if (GenusSymbolOfGram<T, Tint>(D) == s) {
#ifdef DEBUG_GENUS_SYMBOL
      os << "GSYM: the diagonal form is in the genus\n";
#endif
      return D;
    }
  }
  // 3. an even lattice of V, maximal at every prime of its determinant
  SymbolLattice<T> L;
  L.B = T(2) * IdentityMat<T>(n);
  L.G = ZeroMatrix<T>(n, n);
  for (int i = 0; i < n; i++) {
    L.G(i, i) = T(4) * diag[i];
  }
  {
    T det = T_abs(DeterminantMat(L.G));
    Tint det_i = UniversalScalarConversion<Tint, T>(det);
    std::vector<Tint> primes{Tint(2)};
    for (Tint const &p : OddPrimeDivisors(det_i)) {
      primes.push_back(p);
    }
    for (Tint const &p : primes) {
      while (true) {
        std::optional<ModVector> y =
            IsotropicRadicalVector<T, Tint>(L.G, p);
        if (!y) {
          break;
        }
        GoUp(L, *y, p);
      }
      LLLReduceSymbolLattice<T, Tint>(L, s.n_minus, os);
#ifdef SANITY_CHECK_GENUS_SYMBOL
      if (p != 2 && s.sym_odd.count(p) == 0 &&
          PadicFromRational<T, Tint>(DeterminantMat(L.G), p).val != 0) {
        std::cerr << "GSYM: the maximal lattice at p=" << p
                  << " is not unimodular\n";
        throw TerminalException{1};
      }
#endif
    }
  }
  // 4. the descents at the primes of 2 d, to 2 L for an odd genus
  for (auto const &[p, Gp_L] : local) {
    MyMatrix<T> Gp = (p == 2 && !s.even) ? MyMatrix<T>(T(4) * Gp_L) : Gp_L;
    L = DescendToLocalSymbol<T, Tint>(L, p, Gp, os);
    LLLReduceSymbolLattice<T, Tint>(L, s.n_minus, os);
  }
  if (!s.even) {
    L.G /= T(4);
    L.B /= T(2);
  }
  // 5. the check
#ifdef SANITY_CHECK_GENUS_SYMBOL
  GenusSymbol<Tint> s_L = GenusSymbolOfGram<T, Tint>(L.G);
  if (s_L != s) {
    std::cerr << "GSYM: the lattice built has the genus "
              << GenusSymbolString(s_L) << ", not " << GenusSymbolString(s)
              << "\n";
    throw TerminalException{1};
  }
#endif
  return L.G;
}

/*
  All the genera of lattices of signature (n_plus, n_minus), rank n =
  n_plus + n_minus and determinant (-1)^n_minus d, even or odd, as symbols
  (the analogue of genera() of SageMath; EnumerateGenusSymbols for the
  positive definite ones). An
  odd lattice has an odd unimodular component at 2, an even one an even
  (or no) unimodular component.

  At an odd p with p^v || d: the Jordan components (k, n_k, eps_k), scales
  k >= 0, sum n_k = n, sum k n_k = v, prod eps_k = (((-1)^n_minus d / p^v)
  / p). At p =
  2: the components (k, n_k, eps_k, type, oddity), the unimodular one even
  (the lattice is even), an even component of even rank and oddity 0, an
  odd one with the (eps, t) of a diagonal form of n_k units (a dynamic
  programme on (2 / u), u mod 8), prod eps_k = (2 / (d / 2^v)); the raw
  symbol is put in canonical form, which merges the equivalent ones. The
  local symbols exist; the global genus exists iff the oddity formula
  holds: the oddity of the 2-adic symbol (sum of the oddities, plus 4 for
  each component of odd scale exponent and sign -1) minus the sum of the
  p-excesses (sum n_k (p^k - 1), plus 4 for each component of odd scale
  exponent and sign -1) is the signature n_plus - n_minus modulo 8
  (Conway-Sloane,
  Chapter 15, 7.7 and 10.5).
 */

// The compositions of (n, v) into Jordan ranks: n_k for k = 0..v, sum n_k
// = n, sum k n_k = v.
inline std::vector<std::vector<int>> JordanRankCompositions(int n, int v) {
  std::vector<std::vector<int>> res;
  std::vector<int> cur(v + 1, 0);
  std::function<void(int, int, int)> rec = [&](int k, int r_left, int v_left) {
    if (k == 0) {
      if (v_left == 0) {
        cur[0] = r_left;
        res.push_back(cur);
      }
      return;
    }
    for (int nk = 0; nk * k <= v_left && nk <= r_left; nk++) {
      cur[k] = nk;
      rec(k - 1, r_left - nk, v_left - nk * k);
    }
    cur[k] = 0;
  };
  rec(v, n, v);
  return res;
}

template <typename Tint>
std::vector<GenusSymbol<Tint>> EnumerateGenusSymbolsSignature(int n_plus,
                                                              int n_minus,
                                                              Tint const &d,
                                                              bool even) {
  std::vector<GenusSymbol<Tint>> res;
  int n = n_plus + n_minus;
  if (n <= 0 || n_plus < 0 || n_minus < 0 || d <= 0) {
    return res;
  }
  std::map<Tint, size_t> fac;
  if (d > 1) {
    fac = FactorsIntMap(d);
  }
  // the scales k of the components of non-zero rank of a composition
  auto present_scales = [](std::vector<int> const &comp) -> std::vector<int> {
    std::vector<int> present;
    for (size_t k = 0; k < comp.size(); k++) {
      if (comp[k] > 0) {
        present.push_back(UniversalScalarConversion<int, size_t>(k));
      }
    }
    return present;
  };
  // the local symbols at the odd primes
  std::vector<Tint> odd_primes;
  std::vector<std::vector<std::vector<LocalJordanBlock>>> local_odd;
  int v2 = 0;
  for (auto const &[p, mult] : fac) {
    int v = UniversalScalarConversion<int, size_t>(mult);
    if (p == 2) {
      v2 = v;
      continue;
    }
    int sign_det = LocalSignedDeterminantSign(d, n_minus, p);
    std::vector<std::vector<LocalJordanBlock>> lst;
    for (auto const &comp : JordanRankCompositions(n, v)) {
      std::vector<int> present = present_scales(comp);
      size_t np = present.size();
      for (uint64_t mask = 0; mask < (uint64_t(1) << np); mask++) {
        int prod = 1;
        std::vector<LocalJordanBlock> sym;
        for (size_t i = 0; i < np; i++) {
          int eps = ((mask >> i) & 1) ? -1 : 1;
          prod *= eps;
          sym.push_back({present[i], comp[present[i]], eps});
        }
        if (prod == sign_det) {
          lst.push_back(sym);
        }
      }
    }
    odd_primes.push_back(p);
    local_odd.push_back(lst);
  }
  // the local symbols at 2, canonical, without repetition
  int sign2 = LocalDeterminantSign(d, Tint(2));
  std::set<std::vector<TwoAdicComponent>> local2;
  for (auto const &comp : JordanRankCompositions(n, v2)) {
    // the options of each present component: (sign, type, oddity)
    std::vector<int> present = present_scales(comp);
    // an odd lattice has an odd unimodular component at 2
    if (!even && comp[0] == 0) {
      continue;
    }
    std::vector<std::vector<TwoAdicComponent>> options;
    std::vector<int> sizes;
    bool ok = true;
    for (int k : present) {
      std::vector<TwoAdicComponent> opt;
      int nk = comp[k];
      if (nk % 2 == 0 && (k > 0 || even)) {
        opt.push_back({k, nk, 1, 0, 0});
        opt.push_back({k, nk, -1, 0, 0});
      }
      if (k > 0 || !even) {
        std::array<std::array<bool, 8>, 2> pr = OddTwoAdicPairs(nk);
        for (int e = 0; e < 2; e++) {
          for (int t = 0; t < 8; t++) {
            if (pr[e][t]) {
              opt.push_back({k, nk, e == 1 ? 1 : -1, 1, t});
            }
          }
        }
      }
      if (opt.empty()) {
        ok = false;
        break;
      }
      sizes.push_back(UniversalScalarConversion<int, size_t>(opt.size()));
      options.push_back(std::move(opt));
    }
    if (!ok) {
      continue;
    }
    BlockIterationMultiple BlIter(sizes);
    for (std::vector<int> const &idx : BlIter) {
      std::vector<TwoAdicComponent> raw;
      int prod = 1;
      for (size_t i = 0; i < options.size(); i++) {
        raw.push_back(options[i][idx[i]]);
        prod *= raw.back().sign;
      }
      if (prod == sign2) {
        local2.insert(CanonicalTwoAdicReduction(raw));
      }
    }
  }
  // the products of the local symbols with the oddity formula
  for (auto const &l : local_odd) {
    if (l.empty()) {
      return res;
    }
  }
  std::vector<int> sizes_odd;
  for (auto const &l : local_odd) {
    sizes_odd.push_back(UniversalScalarConversion<int, size_t>(l.size()));
  }
  BlockIterationMultiple BlIterOdd(sizes_odd);
  for (auto const &s2 : local2) {
    for (std::vector<int> const &idx : BlIterOdd) {
      GenusSymbol<Tint> g;
      g.rank = n;
      g.even = even;
      g.n_minus = n_minus;
      g.sym2 = s2;
      for (size_t i = 0; i < odd_primes.size(); i++) {
        g.sym_odd[odd_primes[i]] = local_odd[i][idx[i]];
      }
      if (GenusSymbolOddityFormula(g)) {
        res.push_back(g);
      }
    }
  }
  return res;
}

template <typename Tint>
std::vector<GenusSymbol<Tint>> EnumerateGenusSymbols(int n, Tint const &d, bool even) {
  return EnumerateGenusSymbolsSignature<Tint>(n, 0, d, even);
}

template <typename Tint>
std::vector<GenusSymbol<Tint>> EnumerateEvenGenusSymbols(int n, Tint const &d) {
  return EnumerateGenusSymbols<Tint>(n, d, true);
}

/*
  The odd local symbol of g at p, also for a prime p not dividing its
  determinant, where it is one unimodular component (0, rank, (det / p)).
 */
template <typename Tint>
std::vector<LocalJordanBlock> OddLocalComponents(GenusSymbol<Tint> const &g,
                                                   Tint const &p) {
  auto iter = g.sym_odd.find(p);
  if (iter != g.sym_odd.end()) {
    return iter->second;
  }
  return {{0, g.rank,
           LocalSignedDeterminantSign(GenusSymbolDeterminant(g), g.n_minus, p)}};
}

/*
  Whether, at every odd prime p of the three symbols outside skip, the
  local symbols of g1 and g2 add up (the components of equal scale merged)
  to that of s: a necessary condition for a lattice of genus s to contain
  g1 (+) g2 with a glue supported on the primes of skip, as then L_p = (L_1)_p
  (+) (L_2)_p.
 */
template <typename Tint>
bool OddSymbolsAddUp(GenusSymbol<Tint> const &g1, GenusSymbol<Tint> const &g2,
                     GenusSymbol<Tint> const &s, std::set<Tint> const &skip) {
  std::set<Tint> primes;
  using GRef = std::reference_wrapper<GenusSymbol<Tint> const>;
  for (GenusSymbol<Tint> const &g : std::array<GRef, 3>{g1, g2, s}) {
    for (auto const &kv : g.sym_odd) {
      if (skip.count(kv.first) == 0) {
        primes.insert(kv.first);
      }
    }
  }
  for (Tint const &p : primes) {
    std::map<int, OddLevel> merged;
    for (GenusSymbol<Tint> const &g : std::array<GRef, 2>{g1, g2}) {
      for (auto const &c : OddLocalComponents<Tint>(g, p)) {
        OddLevel &lv = merged[c.scale];
        lv.rank += c.rank;
        lv.sign *= c.det;
      }
    }
    std::vector<LocalJordanBlock> sum;
    for (auto const &[k, lv] : merged) {
      if (lv.rank > 0) {
        sum.push_back({k, lv.rank, lv.sign});
      }
    }
    std::vector<LocalJordanBlock> target;
    for (auto const &c : OddLocalComponents<Tint>(s, p)) {
      if (c.rank > 0) {
        target.push_back(c);
      }
    }
    std::sort(target.begin(), target.end());
    if (sum != target) {
      return false;
    }
  }
  return true;
}

/*
  Whether the odd local symbols of g fit in those of s at every odd prime p
  outside skip: for each scale, the rank of g at most that of s. Necessary
  for a primitive sublattice of genus g of a lattice of genus s whose glue
  with its complement is supported on the primes of skip, as then s_p is
  the orthogonal sum of g_p and of the complement.
 */
template <typename Tint>
bool OddSymbolFitsIn(GenusSymbol<Tint> const &g, GenusSymbol<Tint> const &s,
                     std::set<Tint> const &skip) {
  std::set<Tint> primes;
  using GRef = std::reference_wrapper<GenusSymbol<Tint> const>;
  for (GenusSymbol<Tint> const &x : std::array<GRef, 2>{g, s}) {
    for (auto const &kv : x.sym_odd) {
      if (skip.count(kv.first) == 0) {
        primes.insert(kv.first);
      }
    }
  }
  for (Tint const &p : primes) {
    std::unordered_map<int, int> rank_s;
    for (auto const &c : OddLocalComponents<Tint>(s, p)) {
      rank_s[c.scale] += c.rank;
    }
    for (auto const &c : OddLocalComponents<Tint>(g, p)) {
      if (c.rank > rank_s[c.scale]) {
        return false;
      }
    }
  }
  return true;
}

//
// The symbol as a symbol over the order Z (LocalSymbol.h)
//

/*
  The local symbol of g at p: at 2 the canonical 2-adic symbol, the norm
  of a block its scale for type I and its scale + 1 for type II, the det
  its sign and the oddity that of the symbol; at an odd p its components
  (OddLocalComponents).
 */
template <typename Tint>
LocalSymbol GenusSymbolLocal(GenusSymbol<Tint> const &g, Tint const &p) {
  LocalSymbol res;
  if (p == 2) {
    for (auto const &c : g.sym2) {
      res.blocks.push_back({c.scale, c.rank, c.sign});
      res.norms.push_back(c.type == 1 ? c.scale : c.scale + 1);
      res.oddities.push_back(c.oddity);
    }
    return res;
  }
  res.blocks = OddLocalComponents<Tint>(g, p);
  return res;
}

// g as a genus symbol over the order Z: the prime 2 and the odd primes of
// its determinant, each named by itself.
template <typename Tint>
OrderGenusSymbol<Tint> OrderGenusSymbolOfGenusSymbol(GenusSymbol<Tint> const &g) {
  OrderGenusSymbol<Tint> res;
  res.m = g.rank;
  res.entries.push_back({Tint(2), "2", GenusSymbolLocal<Tint>(g, Tint(2))});
  for (auto const &kv : g.sym_odd) {
    std::ostringstream os;
    os << kv.first;
    res.entries.push_back({kv.first, os.str(), GenusSymbolLocal<Tint>(g, kv.first)});
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_GENUSSYMBOL_H_
// clang-format on
