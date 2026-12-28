// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_FIELDGRAM_H_
#define SRC_GENERA_FIELDGRAM_H_

// clang-format off
#include "ScalarNumberField.h"
#include <algorithm>
#include <utility>
#include <vector>
// clang-format on

/*
  A square matrix over a number field E (ScalarNumberField.h), mostly the
  Gram matrix of a symmetric bilinear or a Hermitian form on a basis x_0,
  ..., x_{n-1}. The product of two elements needs the field, so the
  operations take it: they are not those of an Eigen matrix.

  The changes of basis are congruences G <- U G U^*, U^* the transpose
  for a bilinear form and the conjugate transpose (for the involution of
  E) for a Hermitian one, selected by the flag hermitian: the row of x_l
  is changed first, then its column, the products being c G(k, u) on the
  row and G(u, k) c-bar on the column.

  The entries are stored by rows, entries[i * n + j] = G(i, j).
 */
template <typename T> struct FieldGram {
  size_t n = 0;
  std::vector<ElemE<T>> entries;

  FieldGram() = default;
  // The zero matrix of dimension dim over K.
  FieldGram(size_t dim, NumberField<T> const &K)
      : n(dim), entries(dim * dim, EZero(K)) {}
  ElemE<T> &operator()(size_t i, size_t j) { return entries[i * n + j]; }
  ElemE<T> const &operator()(size_t i, size_t j) const {
    return entries[i * n + j];
  }

  // x_l <- x_l + c x_k, as a congruence.
  void add_multiple(size_t l, size_t k, ElemE<T> const &c,
                    NumberField<T> const &K, bool hermitian) {
    ElemE<T> cc = hermitian ? EConj(c, K) : c;
    for (size_t u = 0; u < n; u++) {
      (*this)(l, u) = EAdd((*this)(l, u), EMul(c, (*this)(k, u), K), K);
    }
    for (size_t u = 0; u < n; u++) {
      (*this)(u, l) = EAdd((*this)(u, l), EMul((*this)(u, k), cc, K), K);
    }
  }

  // x_k <- c x_k, as a congruence.
  void scale(size_t k, ElemE<T> const &c, NumberField<T> const &K,
             bool hermitian) {
    ElemE<T> cc = hermitian ? EConj(c, K) : c;
    for (size_t u = 0; u < n; u++) {
      (*this)(k, u) = EMul(c, (*this)(k, u), K);
    }
    for (size_t u = 0; u < n; u++) {
      (*this)(u, k) = EMul((*this)(u, k), cc, K);
    }
  }

  // The exchange of x_a and x_b.
  void swap(size_t a, size_t b) {
    if (a == b) {
      return;
    }
    swap_rows(a, b);
    for (size_t u = 0; u < n; u++) {
      std::swap((*this)(u, a), (*this)(u, b));
    }
  }

  // The form restricted to the x_i with i not in idx.
  void remove(std::vector<size_t> const &idx) {
    std::vector<bool> keep(n, true);
    for (size_t i : idx) {
      keep[i] = false;
    }
    std::vector<size_t> kept;
    for (size_t i = 0; i < n; i++) {
      if (keep[i]) {
        kept.push_back(i);
      }
    }
    *this = principal_submatrix(kept);
  }

  // The matrix of the entries (idx[a], idx[b]).
  FieldGram principal_submatrix(std::vector<size_t> const &idx) const {
    FieldGram res;
    res.n = idx.size();
    res.entries.reserve(res.n * res.n);
    for (size_t i : idx) {
      for (size_t j : idx) {
        res.entries.push_back((*this)(i, j));
      }
    }
    return res;
  }

  // The matrix without the row i and the column j.
  FieldGram without_row_column(size_t i, size_t j) const {
    FieldGram res;
    res.n = n - 1;
    res.entries.reserve(res.n * res.n);
    for (size_t a = 0; a < n; a++) {
      if (a == i) {
        continue;
      }
      for (size_t b = 0; b < n; b++) {
        if (b != j) {
          res.entries.push_back((*this)(a, b));
        }
      }
    }
    return res;
  }

  // The form times the scalar c (every entry multiplied by c).
  FieldGram scaled(ElemE<T> const &c, NumberField<T> const &K) const {
    FieldGram res = *this;
    for (auto &x : res.entries) {
      x = EMul(x, c, K);
    }
    return res;
  }

  /*
    The row operations, not congruences, of the eliminations: the exchange
    of two rows, and the row l minus c times the row k on the columns from
    j0 on.
   */
  void swap_rows(size_t a, size_t b) {
    std::swap_ranges(entries.begin() + a * n, entries.begin() + (a + 1) * n,
                     entries.begin() + b * n);
  }
  void subtract_row_multiple(size_t l, size_t k, ElemE<T> const &c,
                             NumberField<T> const &K, size_t j0) {
    for (size_t j = j0; j < n; j++) {
      (*this)(l, j) = ESub((*this)(l, j), EMul(c, (*this)(k, j), K), K);
    }
  }

  /*
    The determinant: the closed formula in dimension 1 and 2, else the
    Gaussian elimination by rows, the pivot of a column being its first
    nonzero entry from the diagonal down. 0 for a degenerate matrix.
   */
  ElemE<T> determinant(NumberField<T> const &K) const {
    if (n == 0) {
      return EOne(K);
    }
    if (n == 1) {
      return (*this)(0, 0);
    }
    if (n == 2) {
      return ESub(EMul((*this)(0, 0), (*this)(1, 1), K),
                  EMul((*this)(0, 1), (*this)(1, 0), K), K);
    }
    FieldGram G = *this;
    ElemE<T> det = EOne(K);
    for (size_t c = 0; c < n; c++) {
      size_t piv = c;
      while (piv < n && EIsZero(G(piv, c), K)) {
        piv++;
      }
      if (piv == n) {
        return EZero(K);
      }
      if (piv != c) {
        G.swap_rows(piv, c);
        det = ENeg(det, K);
      }
      det = EMul(det, G(c, c), K);
      ElemE<T> inv = EInv(G(c, c), K);
      for (size_t r = c + 1; r < n; r++) {
        G.subtract_row_multiple(r, c, EMul(G(r, c), inv, K), K, c);
      }
    }
    return det;
  }

  // The discriminant (-1)^{n(n-1)/2} det.
  ElemE<T> discriminant(NumberField<T> const &K) const {
    ElemE<T> det = determinant(K);
    return ((n * (n - 1) / 2) % 2 == 1) ? ENeg(det, K) : det;
  }
};

// The block diagonal matrix of the blocks l, in order.
template <typename T>
FieldGram<T> FieldGramBlockDiagonal(std::vector<FieldGram<T>> const &l,
                                    NumberField<T> const &K) {
  size_t n = 0;
  for (auto const &M : l) {
    n += M.n;
  }
  FieldGram<T> res(n, K);
  size_t pos = 0;
  for (auto const &M : l) {
    for (size_t i = 0; i < M.n; i++) {
      for (size_t j = 0; j < M.n; j++) {
        res(pos + i, pos + j) = M(i, j);
      }
    }
    pos += M.n;
  }
  return res;
}

/*
  The matrix U G U^*, the rows of U the new basis vectors: U^* the transpose
  of U for a bilinear form, its conjugate transpose (for the involution of
  K) for a Hermitian one (flag hermitian).
 */
template <typename T>
FieldGram<T> FieldGramCongruence(FieldGram<T> const &U, FieldGram<T> const &G,
                                 NumberField<T> const &K, bool hermitian) {
  size_t n = G.n;
  FieldGram<T> UG(n, K);
  for (size_t i = 0; i < n; i++) {
    for (size_t k = 0; k < n; k++) {
      if (EIsZero(U(i, k), K)) {
        continue;
      }
      for (size_t j = 0; j < n; j++) {
        UG(i, j) = EAdd(UG(i, j), EMul(U(i, k), G(k, j), K), K);
      }
    }
  }
  FieldGram<T> res(n, K);
  for (size_t i = 0; i < n; i++) {
    for (size_t j = 0; j < n; j++) {
      for (size_t k = 0; k < n; k++) {
        if (!EIsZero(U(j, k), K)) {
          res(i, j) = EAdd(
              res(i, j),
              EMul(UG(i, k), hermitian ? EConj(U(j, k), K) : U(j, k), K), K);
        }
      }
    }
  }
  return res;
}

// clang-format off
#endif  // SRC_GENERA_FIELDGRAM_H_
// clang-format on
