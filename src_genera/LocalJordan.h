// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LOCALJORDAN_H_
#define SRC_GENERA_LOCALJORDAN_H_

// clang-format off
#include "PrimeDecomposition.h"
#include "FieldGram.h"
#include "LocalSymbol.h"
#include "Valuation.h"
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_LOCAL_JORDAN
#endif

/*
  The Jordan splittings of a Gram matrix over a number field at a prime P,
  the valuation v_P given as a function (or by a PrimeIdealLocal): a symmetric bilinear form
  (quadratic lattices over a totally real field K) or a Hermitian form
  (over a CM field E, for the conjugation of E).

  Both repeat the same step: an entry of minimal valuation gives a pivot
  block of rank one (on the diagonal) or two (off it), every other basis
  vector is made orthogonal to the block by the congruence x_l <- x_l -
  c_1 x_i - c_2 x_j (the coefficients P-integral, the block having the
  smallest valuation), and the block is a piece of the component of its
  scale. The scales do not decrease along the splitting, so the components
  come by increasing scale. The rules of the pivot:
  - Quadratic, as jordan_decomposition of Hecke.jl (Lattices.jl): the
    diagonal first; an off-diagonal entry of smaller valuation is moved to
    the diagonal by x_i <- x_i + x_j, except at a dyadic prime, where it
    gives a block of rank two normalized to an off-diagonal entry pi^v
    (pi the uniformizer of P);
  - Hermitian: a block of rank two when an off-diagonal entry has a
    smaller valuation than the diagonal ones, the diagonal first among
    the entries of equal valuation.
  The splittings over Q itself, on rational matrices, are those of
  SiegelSeries.h and GenusSymbol.h; the Jordan data from the lattice with
  its isometry (orders of kernels, at the unramified primes) are in the
  Hermitian masses.

  References:
  - O. T. O'Meara, Introduction to Quadratic Forms, Grundlehren 117,
    Springer, 1963. (Section 91C: Jordan splittings; Theorem 91:9: two Jordan
    splittings have the same type)
  - R. Jacobowitz, Hermitian forms over local fields, Amer. J. Math. 84 (1962),
    441-465. (Jordan splittings of Hermitian lattices)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language, ISSAC
    2017, 157-164. (jordan_decomposition)
 */

template <typename T> struct LocalJordanComponent {
  int s;
  std::vector<FieldGram<T>> pieces;
  int rank() const {
    int r = 0;
    for (auto const &G : pieces) {
      r += UniversalScalarConversion<int, size_t>(G.n);
    }
    return r;
  }
};

enum class JordanForm { Quadratic, Hermitian };

// The determinant of a component, the product over its pieces.
template <typename T>
inline ElemE<T> LocalComponentDet(LocalJordanComponent<T> const &C,
                                  NumberField<T> const &K) {
  ElemE<T> det = EOne(K);
  for (auto const &G : C.pieces) {
    det = EMul(det, G.determinant(K), K);
  }
  return det;
}

/*
  The splitting, for the valuation val (a Valuation of an ElemE) of a prime
  dyadic or not. pi is the uniformizer of P, used by the quadratic form at
  a dyadic prime only (std::nullopt otherwise).
 */
template <typename T, typename Fval>
inline std::vector<LocalJordanComponent<T>>
LocalJordanSplitVal(FieldGram<T> G, NumberField<T> const &K, Fval const &val,
                    bool dyadic, JordanForm form,
                    std::optional<std::type_identity_t<ElemE<T>>> const &pi) {
  bool hermitian = (form == JordanForm::Hermitian);
  std::vector<LocalJordanComponent<T>> res;
  auto add_piece = [&](int s, std::vector<size_t> const &idx) {
    if (res.empty() || res.back().s != s) {
      res.push_back({s, {}});
    }
    res.back().pieces.push_back(G.principal_submatrix(idx));
  };
  // the vectors done: k of them in front (quadratic, the pivots swapped
  // there as in Hecke), or removed (Hermitian), so that the remaining ones
  // keep the order of the two former splittings
  size_t k = 0;
  // the other vectors made orthogonal to the pivot block on idx, by
  // x_l <- x_l - c_1 x_i - c_2 x_j
  auto clear_against = [&](std::vector<size_t> const &idx) {
    size_t n = G.n;
    if (idx.size() == 1) {
      size_t i0 = idx[0];
      ElemE<T> ninv = EInv(G(i0, i0), K);
      for (size_t l = k; l < n; l++) {
        if (l != i0) {
          // c = -G(l, i0) / G(i0, i0)
          G.add_multiple(l, i0, ENeg(EMul(G(l, i0), ninv, K), K), K, hermitian);
        }
      }
      return;
    }
    size_t i0 = idx[0], j0 = idx[1];
    ElemE<T> a11 = G(i0, i0), a12 = G(i0, j0), a21 = G(j0, i0),
             a22 = G(j0, j0);
    ElemE<T> dinv = EInv(ESub(EMul(a11, a22, K), EMul(a12, a21, K), K), K);
    for (size_t l = k; l < n; l++) {
      if (l == i0 || l == j0) {
        continue;
      }
      // (c_1, c_2) = (G(l, i0), G(l, j0)) times the inverse of the block
      ElemE<T> x1 = G(l, i0), x2 = G(l, j0);
      ElemE<T> c1 = EMul(ESub(EMul(x1, a22, K), EMul(x2, a21, K), K), dinv, K);
      ElemE<T> c2 = EMul(ESub(EMul(x2, a11, K), EMul(x1, a12, K), K), dinv, K);
      G.add_multiple(l, i0, ENeg(c1, K), K, hermitian);
      G.add_multiple(l, j0, ENeg(c2, K), K, hermitian);
    }
  };
  while (k < G.n) {
    size_t n = G.n;
    // the pivot: an entry of minimal valuation, the first diagonal one if
    // the minimum is reached on the diagonal, else the first off the
    // diagonal (k = 0 in the Hermitian case, the vectors done being
    // removed; the quadratic form is symmetric, so j >= i suffices there)
    Valuation vmin = Valuation::infinite();
    size_t bi = n, bj = n;
    for (size_t i = k; i < n; i++) {
      for (size_t j = hermitian ? k : i; j < n; j++) {
        Valuation v = val(G(i, j));
        if (v < vmin || (v == vmin && i == j && bi != bj)) {
          vmin = v;
          bi = i;
          bj = j;
        }
      }
    }
#ifdef SANITY_CHECK_LOCAL_JORDAN
    if (bi == n) {
      std::cerr << "LOCAL_JORDAN: degenerate Gram matrix\n";
      throw TerminalException{1};
    }
#endif
    // a nondegenerate form: an entry is nonzero
    int s = vmin.value();
    if (bi != bj && !hermitian && !dyadic) {
      // the small off-diagonal entry moved to the diagonal
      G.add_multiple(bi, bj, EOne(K), K, false);
      bj = bi;
    }
    if (bi == bj) {
      if (hermitian) {
        clear_against({bi});
        add_piece(s, {bi});
        G.remove({bi});
      } else {
        G.swap(bi, k);
        clear_against({k});
        add_piece(s, {k});
        k++;
      }
      continue;
    }
    if (!hermitian) {
      // the pair to the front, as in Hecke
      G.swap(bi, k);
      G.swap(bj == k ? bi : bj, k + 1);
      bi = k;
      bj = k + 1;
      // dyadic: x_i <- pi^v / G_ij x_i, the off-diagonal entry pi^v
      int v12 = val(G(bi, bj)).value();
      ElemE<T> c = EInv(G(bi, bj), K);
      for (int i = 0; i < v12; i++) {
        c = EMul(c, *pi, K);
      }
      ElemE<T> pinv = EInv(*pi, K);
      for (int i = 0; i < -v12; i++) {
        c = EMul(c, pinv, K);
      }
      G.scale(bi, c, K, false);
    }
    clear_against({bi, bj});
    add_piece(s, {bi, bj});
    if (hermitian) {
      G.remove({bi, bj});
    } else {
      k += 2;
    }
  }
  return res;
}

// The splitting at the prime P, on the powers of its local generator.
template <typename T>
inline std::vector<LocalJordanComponent<T>>
LocalJordanSplit(FieldGram<T> G, PrimeIdealLocal<T> &P, JordanForm form) {
  auto val = [&](ElemE<T> const &x) -> Valuation { return LocalVal(x, P); };
  return LocalJordanSplitVal<T>(std::move(G), P.K, val, P.ell == 2, form,
                                P.pi);
}

// clang-format off
#endif  // SRC_GENERA_LOCALJORDAN_H_
// clang-format on
