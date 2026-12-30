// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GROUP_PERMUTALIBRUSTHASH_H_
#define SRC_GROUP_PERMUTALIBRUSTHASH_H_

// clang-format off
#include "Permutation.h"
#include "PermutationElt.h"
#include "RustHash.h"
#include <type_traits>
// clang-format on

/*
  The hashing (RustHash.h) of the element types of permutalib, so that the
  objects built on them (a std::pair of a matrix and a permutation, a
  TcombPair, ...) are RustHashable. They are written here, not in
  permutalib, which keeps its own hashing: the rust_hash are global
  functions, found by the argument-dependent lookup on the hasher.

  A permutation is the list of its images, a sequence its list of indices,
  as their equalities compare them (nothing for SequenceType<true>, whose
  sequences are all equal). A PermutationElt is its permutation,
  then its element.

  permutalib specializes std::hash for these types, which the hash tables
  of them use: they are excluded from the std::hash of RustHash.h.
 */
template <typename Tidx, RustHasher H>
void rust_hash(permutalib::SingleSidedPerm<Tidx> const &x, H &h) {
  rust_hash(x.getListVal(), h);
}

template <typename Tidx, RustHasher H>
void rust_hash(permutalib::DoubleSidedPerm<Tidx> const &x, H &h) {
  rust_hash(x.getListVal(), h);
}

template <typename Tidx, typename Telt, RustHasher H>
  requires RustHashableWith<Telt, H>
void rust_hash(permutalib::PermutationElt<Tidx, Telt> const &x, H &h) {
  rust_hash(x.getListVal(), h);
  rust_hash(x.elt, h);
}

template <bool always_equal, RustHasher H>
void rust_hash(permutalib::SequenceType<always_equal> const &x, H &h) {
  // with always_equal, all the sequences are equal: nothing to write
  if constexpr (!always_equal) {
    rust_hash(x.getVect(), h);
  }
}

template <typename Tidx>
struct rust_hash_std_excluded<permutalib::SingleSidedPerm<Tidx>>
    : std::true_type {};
template <typename Tidx>
struct rust_hash_std_excluded<permutalib::DoubleSidedPerm<Tidx>>
    : std::true_type {};
template <typename Tidx, typename Telt>
struct rust_hash_std_excluded<permutalib::PermutationElt<Tidx, Telt>>
    : std::true_type {};
template <bool always_equal>
struct rust_hash_std_excluded<permutalib::SequenceType<always_equal>>
    : std::true_type {};

// clang-format off
#endif  // SRC_GROUP_PERMUTALIBRUSTHASH_H_
// clang-format on
