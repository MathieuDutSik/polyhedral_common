// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_BINARYINDEFINITE_H_
#define SRC_GENERA_BINARYINDEFINITE_H_

// clang-format off
#include "GenusSymbol.h"
#include "ArithmeticFunctions.h"
#include <set>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_BINARY_INDEFINITE
#endif

/*
  The classes of the genus of an indefinite binary lattice over Z, where the
  spinor genera of GenusIndefinite.h do not apply (a spinor genus of rank 2
  may have several classes): by the reduction theory of the indefinite
  binary quadratic forms.

  The lattice of Gram matrix G = [[a, h], [h, c]], det G < 0, is the form
  f = (a, 2h, c), f(x, y) = a x^2 + 2h x y + c y^2, of discriminant
  Delta = 4 (h^2 - a c) = -4 det G > 0, and two lattices are isometric iff
  their forms are GL_2(Z)-equivalent. A GL_2(Z)-class is the union of the
  SL_2(Z)-classes of f and of f o diag(1, -1) = (a, -2h, c), properly
  equivalent to (c, 2h, a) by (x, y) -> (y, -x). Every form of discriminant
  Delta has an even middle coefficient (b^2 = Delta mod 4), so the forms of
  discriminant -4 det G are exactly the lattices of determinant det G.

  - Delta not a square: the reduced forms, 0 < b < sqrt(Delta) and
    |sqrt(Delta) - 2|a|| < b, are finitely many, the reduction operator rho
    permutes them, and two reduced forms are properly equivalent iff they
    are in the same cycle of rho (Gauss; Cohen, Section 5.6). A class is
    keyed by the smallest form of the union of the cycles of f and of
    (c, b, a), which is reduced with f.
  - Delta = s^2 a square: f has two rational root lines. A primitive root
    v completed to a basis (v, w) of determinant 1 gives (0, B, C), B = +-s,
    the two root lines giving the two signs; with B = s, the substitutions
    (x, y) -> (x + k y, y) fixing the line of v change C by k s, so every
    proper class has a form (0, s, C), 0 <= C < s, and only one, since a
    proper equivalence between two of them maps the root line of sign +s to
    that of sign +s.

  The classes of the genus are those of the forms of discriminant Delta
  whose genus symbol (GenusSymbolOfGram) is that of G: the reduced forms
  are listed by b, then |a| within the bounds of the reduction, about
  Delta / 2 steps, or the s values of C.

  References:
  - H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138,
    Springer, 1993. (Section 5.6.1, Definition 5.6.2 and Proposition 5.6.6:
    the reduced indefinite forms, the operator rho and its cycles)
  - J. Buchmann and U. Vollmer, Binary Quadratic Forms, Springer, 2007.
    (Chapter 6, the cycles of reduced forms)
 */

// The form a x^2 + b x y + c y^2.
template <typename Tint> struct BinaryForm {
  Tint a;
  Tint b;
  Tint c;
};

// The lexicographic order of (a, b, c), the order of the class keys.
template <typename Tint>
bool operator==(BinaryForm<Tint> const &f, BinaryForm<Tint> const &g) {
  return f.a == g.a && f.b == g.b && f.c == g.c;
}
template <typename Tint>
bool operator!=(BinaryForm<Tint> const &f, BinaryForm<Tint> const &g) {
  return !(f == g);
}
template <typename Tint>
bool operator<(BinaryForm<Tint> const &f, BinaryForm<Tint> const &g) {
  if (f.a != g.a) {
    return f.a < g.a;
  }
  if (f.b != g.b) {
    return f.b < g.b;
  }
  return f.c < g.c;
}

template <typename Tint>
BinaryForm<Tint> BinaryFormOfGram(MyMatrix<Tint> const &G) {
  return {G(0, 0), Tint(2) * G(0, 1), G(1, 1)};
}

template <typename Tint>
MyMatrix<Tint> GramOfBinaryForm(BinaryForm<Tint> const &f) {
  MyMatrix<Tint> G(2, 2);
  G(0, 0) = f.a;
  G(0, 1) = f.b / Tint(2);
  G(1, 0) = f.b / Tint(2);
  G(1, 1) = f.c;
  return G;
}

template <typename Tint> Tint BinaryFormDiscriminant(BinaryForm<Tint> const &f) {
  return f.b * f.b - Tint(4) * f.a * f.c;
}

// The discriminant Delta > 0 and r = floor(sqrt(Delta)); Delta is a square
// iff r^2 = Delta.
template <typename Tint> struct BinaryDiscriminant {
  Tint delta;
  Tint r;
  bool is_square() const { return r * r == delta; }
};

template <typename Tint>
BinaryDiscriminant<Tint> MakeBinaryDiscriminant(Tint const &delta) {
  return {delta, IntegerSquareRoot(delta)};
}

/*
  Delta not a square. f is reduced iff 0 < b < sqrt(Delta) and
  sqrt(Delta) - b < 2|a| < sqrt(Delta) + b, that is, sqrt(Delta) being
  irrational, b <= r and r - b + 1 <= 2|a| <= r + b.
 */
template <typename Tint>
bool BinaryFormIsReduced(BinaryForm<Tint> const &f,
                         BinaryDiscriminant<Tint> const &D) {
  Tint two_a = Tint(2) * T_abs(f.a);
  return f.b > 0 && f.b <= D.r && two_a >= D.r - f.b + Tint(1) &&
         two_a <= D.r + f.b;
}

/*
  The normalization of (A, B, C): B is replaced by the B + 2 k A in the
  window (-|A|, |A|] when |A| > sqrt(Delta), in (sqrt(Delta) - 2|A|,
  sqrt(Delta)) = [r - 2|A| + 1, r] otherwise, and C by (B^2 - Delta) / 4A.
 */
template <typename Tint>
BinaryForm<Tint> BinaryFormNormalize(BinaryForm<Tint> const &f,
                                     BinaryDiscriminant<Tint> const &D) {
  Tint m = Tint(2) * T_abs(f.a);
  Tint abs_a = T_abs(f.a);
  Tint lo = (abs_a > D.r) ? Tint(Tint(1) - abs_a) : Tint(D.r - m + Tint(1));
  // the B = f.b mod m in [lo, lo + m)
  Tint B = lo + ResInt(Tint(f.b - lo), m);
  Tint C = (B * B - D.delta) / (Tint(4) * f.a);
  return {f.a, B, C};
}

// rho(a, b, c), the normalization of (c, -b, a).
template <typename Tint>
BinaryForm<Tint> BinaryFormRho(BinaryForm<Tint> const &f,
                               BinaryDiscriminant<Tint> const &D) {
  return BinaryFormNormalize<Tint>({f.c, -f.b, f.a}, D);
}

// A reduced form properly equivalent to f, by rho (Delta not a square).
template <typename Tint>
BinaryForm<Tint> BinaryFormReduce(BinaryForm<Tint> f,
                                  BinaryDiscriminant<Tint> const &D) {
  if (f.a == 0) {
    // not with Delta not a square, but the swap of a and c is proper
    f = {f.c, -f.b, f.a};
  }
  f = BinaryFormNormalize(f, D);
  while (!BinaryFormIsReduced(f, D)) {
    f = BinaryFormRho(f, D);
  }
  return f;
}

// The cycle of rho of the reduced form f.
template <typename Tint>
std::vector<BinaryForm<Tint>> BinaryFormCycle(BinaryForm<Tint> const &f,
                                              BinaryDiscriminant<Tint> const &D) {
  std::vector<BinaryForm<Tint>> cycle{f};
  BinaryForm<Tint> g = BinaryFormRho(f, D);
  while (g != f) {
#ifdef SANITY_CHECK_BINARY_INDEFINITE
    if (!BinaryFormIsReduced(g, D)) {
      std::cerr << "BININDEF: rho of a reduced form is not reduced\n";
      throw TerminalException{1};
    }
#endif
    cycle.push_back(g);
    g = BinaryFormRho(g, D);
  }
  return cycle;
}

/*
  Delta = s^2. The form (0, s, C), 0 <= C < s, properly equivalent to f:
  from the root v of f for which the completed basis gives B = s.
 */
template <typename Tint>
BinaryForm<Tint> BinaryFormSquareNormal(BinaryForm<Tint> const &f,
                                        BinaryDiscriminant<Tint> const &D) {
  Tint const &s = D.r;
  // the primitive roots (p, q), f(p, q) = 0
  struct Root {
    Tint p;
    Tint q;
  };
  std::vector<Root> roots;
  auto add_root = [&](Tint const &x, Tint const &y) -> void {
    Tint g = GcdPair(x, y);
    roots.push_back({x / g, y / g});
  };
  if (f.a == 0) {
    add_root(Tint(1), Tint(0));
    // b x + c y = 0
    add_root(f.c, -f.b);
  } else {
    add_root(-f.b + s, Tint(2) * f.a);
    add_root(-f.b - s, Tint(2) * f.a);
  }
  for (auto const &[p, q] : roots) {
    PairGCD_dot<Tint> pg = ComputePairGcdDot(p, q);
    // w = (-pg.b, pg.a), det [[p, w0], [q, w1]] = p pg.a + q pg.b = 1
    Tint w0 = -pg.b, w1 = pg.a;
    Tint B = Tint(2) * f.a * p * w0 + f.b * (p * w1 + q * w0) +
             Tint(2) * f.c * q * w1;
    Tint C = f.a * w0 * w0 + f.b * w0 * w1 + f.c * w1 * w1;
    if (B == s) {
      return {Tint(0), s, ResInt(C, s)};
    }
  }
#ifdef SANITY_CHECK_BINARY_INDEFINITE
  std::cerr << "BININDEF: no root line of the form gives the coefficient +s\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

// The key of the GL_2(Z)-class of f: the smallest form of the proper
// classes of f and of f o diag(1, -1).
template <typename Tint>
BinaryForm<Tint> BinaryFormClassKey(BinaryForm<Tint> const &f,
                                    BinaryDiscriminant<Tint> const &D) {
  BinaryForm<Tint> f_bar{f.a, -f.b, f.c};
  if (D.is_square()) {
    return std::min(BinaryFormSquareNormal(f, D),
                    BinaryFormSquareNormal(f_bar, D));
  }
  BinaryForm<Tint> best = f;
  bool first = true;
  for (auto const &g : {f, f_bar}) {
    for (auto const &h : BinaryFormCycle(BinaryFormReduce(g, D), D)) {
      if (first || h < best) {
        best = h;
        first = false;
      }
    }
  }
  return best;
}

// The keys of all the GL_2(Z)-classes of the forms of discriminant Delta.
template <typename Tint>
std::set<BinaryForm<Tint>> BinaryFormAllClassKeys(BinaryDiscriminant<Tint> const &D) {
  std::set<BinaryForm<Tint>> keys;
  if (D.is_square()) {
    for (Tint C(0); C < D.r; C += Tint(1)) {
      keys.insert(BinaryFormClassKey<Tint>({Tint(0), D.r, C}, D));
    }
    return keys;
  }
  // the reduced forms: b = Delta mod 2, 0 < b <= r, a c = (b^2 - Delta) / 4
  // and r - b + 1 <= 2|a| <= r + b
  std::set<BinaryForm<Tint>> seen;
  Tint b_start = (ResInt(D.delta, Tint(2)) == 0) ? Tint(2) : Tint(1);
  for (Tint b = b_start; b <= D.r; b += Tint(2)) {
    Tint N = (D.delta - b * b) / Tint(4);
    Tint a_lo = QuoInt(Tint(D.r - b + Tint(2)), Tint(2));
    Tint a_hi = QuoInt(Tint(D.r + b), Tint(2));
    if (a_lo < Tint(1)) {
      a_lo = Tint(1);
    }
    for (Tint a = a_lo; a <= a_hi; a += Tint(1)) {
      if (ResInt(N, a) != 0) {
        continue;
      }
      for (Tint const &sa : {a, Tint(-a)}) {
        BinaryForm<Tint> f{sa, b, -N / sa};
        if (seen.count(f) > 0) {
          continue;
        }
        // the class of f: its cycle, and that of (c, b, a)
        BinaryForm<Tint> key = BinaryFormClassKey(f, D);
        for (auto const &g : {f, BinaryForm<Tint>{f.c, f.b, f.a}}) {
          for (auto const &h : BinaryFormCycle(g, D)) {
            seen.insert(h);
          }
        }
        keys.insert(key);
      }
    }
  }
  return keys;
}

/*
  The representatives of the classes of the genus of the indefinite binary
  lattice of Gram matrix G (det G < 0): G first, then the reduced Gram
  matrices of the other classes.
 */
template <typename T, typename Tint>
std::vector<MyMatrix<Tint>>
BinaryIndefiniteGenusRepresentatives(MyMatrix<Tint> const &G) {
  BinaryForm<Tint> f = BinaryFormOfGram(G);
  BinaryDiscriminant<Tint> D =
      MakeBinaryDiscriminant(BinaryFormDiscriminant(f));
  GenusSymbol<Tint> s =
      GenusSymbolOfGram<T, Tint>(UniversalMatrixConversion<T, Tint>(G));
  BinaryForm<Tint> key_G = BinaryFormClassKey(f, D);
  std::vector<MyMatrix<Tint>> res{G};
  for (auto const &key : BinaryFormAllClassKeys(D)) {
    if (key == key_G) {
      continue;
    }
    MyMatrix<Tint> M = GramOfBinaryForm(key);
    if (GenusSymbolOfGram<T, Tint>(UniversalMatrixConversion<T, Tint>(M)) == s) {
      res.push_back(M);
    }
  }
#ifdef SANITY_CHECK_BINARY_INDEFINITE
  if (BinaryFormAllClassKeys(D).count(key_G) == 0) {
    std::cerr << "BININDEF: the class of the given lattice is not listed\n";
    throw TerminalException{1};
  }
#endif
  return res;
}

// clang-format off
#endif  // SRC_GENERA_BINARYINDEFINITE_H_
// clang-format on
