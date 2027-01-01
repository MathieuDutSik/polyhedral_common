// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_LINESPACEORBITS_H_
#define SRC_GENERA_LINESPACEORBITS_H_

// clang-format off
#include "OrderLattice.h"
#include "FiniteFieldProjective.h"
#include "ResidueModInteger.h"
#include "ScalarFiniteField.h"
#include "Boost_bitset.h"
#include "MAT_MatrixModPrime.h"
#include "Basic_random.h"
#include <algorithm>
#include <cstdint>
#include <bit>
#include <functional>
#include <optional>
#include <random>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_LINE_SPACE_ORBITS
#endif

/*
  The lines of L / C L for a lattice L over an order (OrderLattice.h) and a
  prime C of it, and the orbits of a group of automorphisms of L on them:
  the points of the neighbor methods (GenusEnumeration.h, the Z-lattices
  and the lattices over an order, OrderLatticeNeighbor.h). For a Z-lattice
  and a prime p the line space is P^{n-1}(F_p) on the coordinates of L,
  with the indexing of FiniteFieldProjective.h and a faster orbit code
  (ProjectiveLineOrbitRepresentatives), at p = 2 on bit masks.
 */

/*
  The projective points to visit, one per orbit of the automorphism group,
  as INDICES in the order of ProjectiveLineOfIndex. Without the orbits the
  rank-14 enumeration would canonicalize 16383 neighbors per lattice at
  p = 2; the orbits cut that by the order of the group acting.

  Nothing of the size of the projective space is materialized: the images
  under the generators are computed point by point through the index
  bijection, and the visited set is one bit per point (190 MB at p = 5,
  n = 14, where the point count is 1.5 x 10^9 and the earlier
  materialization of the lines, the index map and one permutation table
  per generator was the memory explosion of 2026-10-25).

  Generators acting trivially on the projective space -- the scalar
  matrices mod p, in particular -Id, which is a generator of every
  automorphism group here -- are discarded first. When nothing remains the
  group acts trivially, every point is its own representative, and the
  selection says so through all = true rather than materializing
  0, ..., n_line - 1.
 */
struct ProjectiveLineSelection {
  // true: every index in [0, n_line) is a representative; ListRepr empty.
  bool all;
  size_t n_line;
  std::vector<size_t> ListRepr;
  // the number of points of the orbit of ListRepr[i]
  std::vector<size_t> ListOrbitSize;
  size_t size() const { return all ? n_line : ListRepr.size(); }
  size_t at(size_t i) const { return all ? i : ListRepr[i]; }
  size_t orbit_size(size_t i) const { return all ? 1 : ListOrbitSize[i]; }
};

template <typename Tint>
bool IsScalarModP(MyMatrix<Tint> const &eGen, T_small_prime p) {
  int n = eGen.rows();
  T_residue diag = ResModOf(eGen(0, 0), p);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      T_residue res = ResModOf(eGen(i, j), p);
      if (i == j && res != diag) {
        return false;
      }
      if (i != j && res != 0) {
        return false;
      }
    }
  }
  return true;
}

/*
  The rows of the matrix g modulo 2 as bit masks, the bit j of the row i
  being g(i, j) mod 2, for g of size at most the number of bits of Tmask;
  and the image x g of the row vector of mask x, the XOR of the rows over
  the bits of x.
 */
template <typename Tmask, typename Tint>
std::vector<Tmask> RowMasksModTwo(MyMatrix<Tint> const &g) {
  int n = g.rows();
  std::vector<Tmask> rows(n, 0);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if (ResModOf(g(i, j), T_residue(2)) != 0) {
        rows[i] |= Tmask(1) << j;
      }
    }
  }
  return rows;
}

template <typename Tmask>
Tmask RowMaskImage(Tmask x, std::vector<Tmask> const &rows) {
  Tmask w = 0;
  for (size_t i = 0; i < rows.size(); i++) {
    if ((x >> i) & 1) {
      w ^= rows[i];
    }
  }
  return w;
}

template <typename Tint>
ProjectiveLineSelection
ProjectiveLineOrbitRepresentativesGeneric(
    int n, T_small_prime p, std::vector<MyMatrix<Tint>> const &ListGen) {
  size_t n_line = NumberProjectiveLines(n, p);
  ProjectiveLineCoder coder(n, p);
  // the generators reduced mod p, scalars dropped
  std::vector<std::vector<ProjectiveLineCoder::T_coord>> ListGenRed;
  for (auto &eGen : ListGen) {
    if (!IsScalarModP(eGen, p)) {
      ListGenRed.push_back(
          coder.coords(FlattenModMatrix(ModMatrixOfMatrix(eGen, p))));
    }
  }
  if (ListGenRed.empty()) {
    return {true, n_line, {}, {}};
  }
  std::vector<ProjectiveLineCoder::T_coord> v(n), w(n);
  Face status(n_line);
  std::vector<size_t> ListRepr;
  std::vector<size_t> ListOrbitSize;
  std::vector<size_t> ListActive;
  for (size_t i_line = 0; i_line < n_line; i_line++) {
    if (status[i_line]) {
      continue;
    }
    ListRepr.push_back(i_line);
    status[i_line] = 1;
    ListActive.push_back(i_line);
    size_t orbit_size = 0;
    while (!ListActive.empty()) {
      size_t pos = ListActive.back();
      ListActive.pop_back();
      orbit_size++;
      coder.decode(pos, v);
      for (auto const &gred : ListGenRed) {
        size_t img = coder.image(v, gred, w);
        if (!status[img]) {
          status[img] = 1;
          ListActive.push_back(img);
        }
      }
    }
    ListOrbitSize.push_back(orbit_size);
  }
  return {false, n_line, std::move(ListRepr), std::move(ListOrbitSize)};
}

/*
  The same at p = 2, for n <= 31, with the points as bitmasks. A point of
  P^{n-1}(F_2) is a nonzero vector of F_2^n, the bit i of the mask being its
  coordinate i, and the generator g acts on it as the row vector v -> v g.
  The image is the XOR of the rows of g mod 2 over the bits of v, read with
  one table of 256 entries per byte of the mask and per generator: ceil(n/8)
  lookups per image, no allocation and no conversion. The generic code
  builds the vector of every point and multiplies it in n^2 operations; at
  rank 19 the orbits took 82% of the full expansions of a genus of 28 528
  classes. Only the representatives are converted to the indices of
  ProjectiveLineOfIndex. The orbits are those of the generic code, possibly
  with other representatives and in another order.

  With n_random > 0 the generators are replaced by n_random random products
  of 20 of them, formed on the rows mod 2. They generate a subgroup H of the
  image of the group, so an orbit of H lies in an orbit of the group and the
  expansion over the orbits of H is still exact: an unlucky draw only splits
  orbits, at the cost of more neighbors. On two genera of rank 16 and 19,
  2 to 4 random products gave the orbits of the 8 to 20 generators in most
  classes, and the orbits 3 times faster; the orbits are a negligible part of
  an expansion, so this is disabled by default.
 */
// the number of generators multiplied in each random product
int const LINE_ORBIT_RANDOM_PRODUCT_LENGTH = 20;

template <typename Tint>
ProjectiveLineSelection
ProjectiveLineOrbitRepresentativesP2(
    int n, std::vector<MyMatrix<Tint>> const &ListGen, int n_random,
    std::optional<std::reference_wrapper<std::mt19937_64>> const &rng,
    std::optional<std::reference_wrapper<std::vector<uint64_t> const>> const
        &subset) {
  size_t n_line = NumberProjectiveLines(n, 2);
  int n_byte = (n + 7) / 8;
  // the generators as the masks of their rows mod 2, the identity dropped
  std::vector<std::vector<uint32_t>> ListRows;
  for (auto &eGen : ListGen) {
    if (!IsScalarModP(eGen, 2)) {
      ListRows.push_back(RowMasksModTwo<uint32_t>(eGen));
    }
  }
  // v (g1 g2) = (v g1) g2: the rows of g1 g2 are the images of the rows of g1
  if (n_random > 0 && !ListRows.empty()) {
    std::vector<std::vector<uint32_t>> ListProd;
    for (int k = 0; k < n_random; k++) {
      std::vector<uint32_t> prod(n);
      for (int i = 0; i < n; i++) {
        prod[i] = uint32_t(1) << i;
      }
      for (int step = 0; step < LINE_ORBIT_RANDOM_PRODUCT_LENGTH; step++) {
        std::vector<uint32_t> const &g =
            ListRows[random_index(rng->get(), ListRows.size())];
        for (int i = 0; i < n; i++) {
          prod[i] = RowMaskImage(prod[i], g);
        }
      }
      bool is_identity = true;
      for (int i = 0; i < n; i++) {
        if (prod[i] != (uint32_t(1) << i)) {
          is_identity = false;
        }
      }
      if (!is_identity) {
        ListProd.push_back(std::move(prod));
      }
    }
    // all the products trivial: keep the generators, rather than the action
    // of the trivial group
    if (!ListProd.empty()) {
      ListRows = std::move(ListProd);
    }
  }
  // per generator, per byte of the mask, the XOR of the rows of the bits
  std::vector<std::vector<uint32_t>> ListTable;
  for (auto &rows : ListRows) {
    std::vector<uint32_t> table(n_byte * 256, 0);
    for (int b = 0; b < n_byte; b++) {
      for (int x = 1; x < 256; x++) {
        // x with its lowest set bit removed, plus the row of that bit
        int low = __builtin_ctz(UniversalScalarConversion<unsigned, int>(x));
        int i = 8 * b + low;
        uint32_t row = (i < n) ? rows[i] : 0;
        table[b * 256 + x] = table[b * 256 + (x & (x - 1))] ^ row;
      }
    }
    ListTable.push_back(std::move(table));
  }
  if (ListTable.empty()) {
    return {true, n_line, {}, {}};
  }
  auto image = [&](uint32_t mask, std::vector<uint32_t> const &table)
      -> uint32_t {
    uint32_t w = 0;
    for (int b = 0; b < n_byte; b++) {
      w ^= table[b * 256 + ((mask >> (8 * b)) & 0xff)];
    }
    return w;
  };
  // visited[mask], for the masks 1 .. 2^n - 1
  uint32_t n_mask =
      UniversalScalarConversion<uint32_t, uint64_t>((uint64_t(1) << n) - 1);
  std::vector<uint64_t> visited((n_mask >> 6) + 1, 0);
  auto is_visited = [&](uint32_t m) -> bool {
    return (visited[m >> 6] >> (m & 63)) & 1;
  };
  auto set_visited = [&](uint32_t m) -> void {
    visited[m >> 6] |= uint64_t(1) << (m & 63);
  };
  std::vector<size_t> ListRepr;
  std::vector<size_t> ListOrbitSize;
  std::vector<uint32_t> ListActive;
  ModVector v(n);
  auto in_subset = [&](uint32_t m) -> bool {
    return !subset || ((subset->get()[m >> 6] >> (m & 63)) & 1);
  };
  for (uint32_t m0 = 1; m0 <= n_mask; m0++) {
    if (is_visited(m0) || !in_subset(m0)) {
      continue;
    }
    for (int i = 0; i < n; i++) {
      v[i] = (m0 >> i) & 1;
    }
    ListRepr.push_back(IndexOfProjectiveLine(v, 2));
    set_visited(m0);
    ListActive.push_back(m0);
    size_t orbit_size = 0;
    while (!ListActive.empty()) {
      uint32_t m = ListActive.back();
      ListActive.pop_back();
      orbit_size++;
      for (auto &table : ListTable) {
        uint32_t img = image(m, table);
#ifdef SANITY_CHECK_LINE_SPACE_ORBITS
        if (!in_subset(img)) {
          std::cerr << "LINEORB: the subset of the points at p=2 is not "
                       "preserved by the group\n";
          throw TerminalException{1};
        }
#endif
        if (!is_visited(img)) {
          set_visited(img);
          ListActive.push_back(img);
        }
      }
    }
    ListOrbitSize.push_back(orbit_size);
  }
  return {false, n_line, std::move(ListRepr), std::move(ListOrbitSize)};
}

/*
  n_random and rng: see ProjectiveLineOrbitRepresentativesP2 (p = 2 only).
  subset (p = 2 only): a set of points preserved by the group, as a bitmap
  indexed by the masks of ProjectiveLineOrbitRepresentativesP2, the bit m of
  word m / 64 for the point of mask m. Only the orbits of its points are
  then computed, and the others not visited; with it, the selection is of
  the orbits of the subset, or of more points where the generic code runs
  (p odd, n > 31). Its caller tests every representative anyway. The
  enumeration of the genus passes the points that give a neighbor, about
  half of the points of P^{n-1}(F_2).
 */
template <typename Tint>
ProjectiveLineSelection
ProjectiveLineOrbitRepresentatives(
    int n, T_small_prime p, std::vector<MyMatrix<Tint>> const &ListGen,
    int n_random = 0,
    std::optional<std::reference_wrapper<std::mt19937_64>> const &rng = {},
    std::optional<std::reference_wrapper<std::vector<uint64_t> const>> const
        &subset = {}) {
#ifdef SANITY_CHECK_LINE_SPACE_ORBITS
  CheckProjectiveLineIndexing(n, p);
#endif
  if (p != 2 || n > 31) {
    return ProjectiveLineOrbitRepresentativesGeneric<Tint>(n, p, ListGen);
  }
  ProjectiveLineSelection sel = ProjectiveLineOrbitRepresentativesP2<Tint>(
      n, ListGen, n_random, rng, subset);
#ifdef SANITY_CHECK_LINE_SPACE_ORBITS
  if (subset && !sel.all) {
    // the orbits partition the subset
    size_t total = 0, n_subset = 0;
    for (size_t i = 0; i < sel.size(); i++) {
      total += sel.orbit_size(i);
    }
    for (uint64_t w : subset->get()) {
      n_subset += std::popcount(w);
    }
    if (total != n_subset) {
      std::cerr << "LINEORB: the orbits of the subset at p=2 cover " << total
                << " points of its " << n_subset << "\n";
      throw TerminalException{1};
    }
  }
#endif
  if (subset) {
    // the comparison below is of the orbits of all the points
    return sel;
  }
#ifdef SANITY_CHECK_LINE_SPACE_ORBITS_EXTENSIVE
  std::cerr << "LINEORB: SANITY_CHECK_LINE_SPACE_ORBITS_EXTENSIVE, the orbits "
               "at p=2 against the generic code\n";
  ProjectiveLineSelection gen =
      ProjectiveLineOrbitRepresentativesGeneric<Tint>(n, p, ListGen);
  std::vector<size_t> sz1, sz2;
  for (size_t i = 0; i < sel.size(); i++) {
    sz1.push_back(sel.orbit_size(i));
  }
  for (size_t i = 0; i < gen.size(); i++) {
    sz2.push_back(gen.orbit_size(i));
  }
  std::sort(sz1.begin(), sz1.end());
  std::sort(sz2.begin(), sz2.end());
  if (n_random == 0) {
    if (sel.all != gen.all || sz1 != sz2) {
      std::cerr << "LINEORB: the orbits at p=2 differ from the generic ones: "
                << sz1.size() << " against " << sz2.size() << " orbits\n";
      throw TerminalException{1};
    }
  } else {
    // the orbits of a subgroup: a partition of all the points, at least as
    // fine as that of the group
    size_t total = 0;
    for (size_t i = 0; i < sel.size(); i++) {
      total += sel.orbit_size(i);
    }
    if (total != NumberProjectiveLines(n, 2) || sel.size() < gen.size()) {
      std::cerr << "LINEORB: the orbits of the random products at p=2 are not "
                << "a refinement: " << sel.size() << " orbits of total "
                << total << " against " << gen.size() << " orbits\n";
      throw TerminalException{1};
    }
  }
  std::cerr << "LINEORB: SANITY_CHECK_LINE_SPACE_ORBITS_EXTENSIVE, done\n";
#endif
  return sel;
}

/*
  The lines of L / C L over F_q = O_E / C: the rows of C L / ell L, then an
  F_q-basis v_j given as the z^t v_j over F_ell, inverted modulo ell. The
  interface is that of a projective space over F_q: codes of F_q, the
  lines of P^{m-1}(F_q) by ProjectiveLineOfIndex.
 */
struct OrderLineSpace {
  int n = 0;
  int m = 0;
  int n_sub = 0;
  FiniteField F;
  std::vector<int64_t> basis;
  std::vector<int64_t> basis_inv;
  int64_t ell() const { return ResToSigned(F.p); }
  // P^{n-1}(F_ell) on the coordinates of L: the indexing of
  // FiniteFieldProjective.h
  bool is_standard() const {
    if (F.f != 1 || n_sub != 0) {
      return false;
    }
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        if (basis[i * n + j] != (i == j ? 1 : 0)) {
          return false;
        }
      }
    }
    return true;
  }
  size_t n_line() const {
    FqCheckCodes(F);
    return NumberProjectiveLines(m, F.q);
  }
  std::vector<uint64_t> coordinates(std::vector<int64_t> const &z) const {
    int64_t p = ell();
    std::vector<int64_t> y(n);
    ResidueRowTimesMatrix(z, basis_inv, n, p, y);
    std::vector<uint64_t> c(m, 0);
    for (int j = 0; j < m; j++) {
      uint64_t code = 0, pw = 1;
      for (int t = 0; t < F.f; t++) {
        code +=
            UniversalScalarConversion<uint64_t, int64_t>(y[n_sub + j * F.f + t]) *
            pw;
        pw *= UniversalScalarConversion<uint64_t, int64_t>(p);
      }
      c[j] = code;
    }
    return c;
  }
  std::optional<size_t> line_index(std::vector<int64_t> const &z) const {
    std::vector<uint64_t> c = coordinates(z);
    int ipos = 0;
    while (ipos < m && c[ipos] == 0) {
      ipos++;
    }
    if (ipos == m) {
      return {};
    }
    FiniteFieldCodes C = MakeFiniteFieldCodes(F);
    uint64_t scal = EInv(c[ipos], C);
    ModVector v(m);
    for (int j = 0; j < m; j++) {
      v[j] = EMul(c[j], scal, C);
    }
    return IndexOfProjectiveLine(v, F.q);
  }
  // The residues of the line idx, for the action of matrices modulo ell
  // (ResidueRowTimesMatrix, line_index).
  std::vector<int64_t> line_residues(size_t idx) const {
    return residues_of_codes(ProjectiveLineOfIndex(m, F.q, idx));
  }
  // The line idx as a vector of L.
  template <typename Tint> MyVector<Tint> line_vector(size_t idx) const {
    return lift_residues<Tint>(line_residues(idx));
  }
  // The vector of coordinates c (codes of F_q) on the F_q-basis, as a
  // vector of L.
  template <typename Tint>
  MyVector<Tint> vector_of_codes(ModVector const &c) const {
    return lift_residues<Tint>(residues_of_codes(c));
  }
  // The residues z in [0, ell) as a vector of L: where the residues of the
  // line spaces (int64_t) become the vectors of the lattices (Tint).
  template <typename Tint>
  static MyVector<Tint> lift_residues(std::vector<int64_t> const &z) {
    return VectorFromStdVector(UniversalStdVectorScalarConversion<Tint, int64_t>(z));
  }
  // the residues of the vector of coordinates c on the F_q-basis
  std::vector<int64_t> residues_of_codes(ModVector const &c) const {
    int64_t p = ell();
    uint64_t p_u = UniversalScalarConversion<uint64_t, int64_t>(p);
    std::vector<int64_t> y(n, 0);
    for (int j = 0; j < m; j++) {
      uint64_t code = c[j];
      for (int t = 0; t < F.f; t++) {
        y[n_sub + j * F.f + t] =
            UniversalScalarConversion<int64_t, uint64_t>(code % p_u);
        code /= p_u;
      }
    }
    std::vector<int64_t> z(n);
    ResidueRowTimesMatrix(y, basis, n, p, z);
    return z;
  }
};

template <typename T, typename Tint>
OrderLineSpace OrderLineSpaceOf(OrderLattice<T, Tint> const &L,
                               PrimeIdeal<Tint> const &C) {
  int n = L.n();
  int64_t ell = ResToSigned(C.F.p);
  Tint const &ell_T = C.ell;
  OrderLineSpace ls;
  ls.n = n;
  ls.F = C.F;
  MyMatrix<Tint> CL = OrderIdealTimesLattice(L, C.ideal);
  // the rows of C L independent modulo ell
  std::vector<std::vector<int64_t>> rows;
  auto rank_of = [&](std::vector<std::vector<int64_t>> const &R) -> int {
    if (R.empty()) {
      return 0;
    }
    return UniversalScalarConversion<int, size_t>(R.size()) -
           UniversalScalarConversion<int, Eigen::Index>(
               NullspaceMatMod(RowsToMatrix<Tint>(R, n), ell_T).rows());
  };
  for (int i = 0; i < CL.rows(); i++) {
    std::vector<int64_t> r(n);
    for (int k = 0; k < n; k++) {
      r[k] = order_residue(CL(i, k), ell);
    }
    rows.push_back(r);
    if (rank_of(rows) < UniversalScalarConversion<int, size_t>(rows.size())) {
      rows.pop_back();
    }
  }
  ls.n_sub = UniversalScalarConversion<int, size_t>(rows.size());
  int f = C.f;
#ifdef SANITY_CHECK_LINE_SPACE_ORBITS
  if ((n - ls.n_sub) % f != 0) {
    std::cerr << "LINEORB: L / C L has no F_q-structure\n";
    throw TerminalException{1};
  }
#endif
  ls.m = (n - ls.n_sub) / f;
  MyMatrix<Tint> Mz = L.mult_of(C.z);
  for (int k = 0; k < n && UniversalScalarConversion<int, size_t>(rows.size()) < n; k++) {
    std::vector<std::vector<int64_t>> cand = rows;
    MyVector<Tint> v = ZeroVector<Tint>(n);
    v(k) = 1;
    for (int t = 0; t < f; t++) {
      std::vector<int64_t> r(n);
      for (int j = 0; j < n; j++) {
        r[j] = order_residue(v(j), ell);
      }
      cand.push_back(r);
      v = Mz.transpose() * v;
    }
    if (rank_of(cand) == UniversalScalarConversion<int, size_t>(cand.size())) {
      rows = cand;
    }
  }
#ifdef SANITY_CHECK_LINE_SPACE_ORBITS
  if (UniversalScalarConversion<int, size_t>(rows.size()) != n) {
    std::cerr << "LINEORB: no F_q-basis of L / C L\n";
    throw TerminalException{1};
  }
#endif
  ls.basis.resize(n * n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      ls.basis[i * n + j] = rows[i][j];
    }
  }
  // the inverse modulo ell, from the echelon form of (basis | Id)
  ModMatrix Ext = ZeroMatrix<T_residue>(n, 2 * n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      Ext(i, j) = UniversalScalarConversion<T_residue, int64_t>(rows[i][j]);
    }
    Ext(i, n + i) = 1;
  }
  RowSpaceModP rs = ComputeRowSpaceModP(Ext, C.F.p);
#ifdef SANITY_CHECK_LINE_SPACE_ORBITS
  if (rs.pivots[n - 1] != UniversalScalarConversion<size_t, int>(n - 1)) {
    std::cerr << "LINEORB: the adapted basis is not invertible\n";
    throw TerminalException{1};
  }
#endif
  ls.basis_inv.resize(n * n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      ls.basis_inv[i * n + j] = ResToSigned(rs.basis(i, n + j));
    }
  }
  return ls;
}

/*
  The orbits of the group generated by l_gen (matrices on the coordinates
  of L) on the lines of the line space ls, as a ProjectiveLineSelection:
  the representative of an orbit is its first line in the order of the
  indices. When ls is P^{n-1}(F_ell) on the coordinates of L (the order Z,
  or any prime of degree 1 with C L = ell L), the code of the Z-lattices
  above. The generators scalar modulo ell act trivially and are dropped.
 */
template <typename Tint>
ProjectiveLineSelection
LineSpaceOrbitRepresentatives(OrderLineSpace const &ls,
                              std::vector<MyMatrix<Tint>> const &l_gen) {
  int n = ls.n;
  int64_t ell = ls.ell();
  T_small_prime p_u = ls.F.p;
  if (ls.is_standard()) {
    return ProjectiveLineOrbitRepresentatives<Tint>(n, p_u, l_gen);
  }
  size_t n_line = ls.n_line();
  std::vector<std::vector<int64_t>> gen_red;
  for (auto const &g : l_gen) {
    if (IsScalarModP(g, p_u)) {
      continue;
    }
    std::vector<int64_t> gr(n * n);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        gr[i * n + j] = order_residue(g(i, j), ell);
      }
    }
    gen_red.push_back(gr);
  }
  if (gen_red.empty()) {
    return {true, n_line, {}, {}};
  }
  Face seen(n_line);
  std::vector<size_t> ListRepr;
  std::vector<size_t> ListOrbitSize;
  std::vector<size_t> stack;
  std::vector<int64_t> w(n);
  for (size_t idx = 0; idx < n_line; idx++) {
    if (seen[idx]) {
      continue;
    }
    seen[idx] = 1;
    stack.push_back(idx);
    size_t size = 0;
    while (!stack.empty()) {
      size_t cur = stack.back();
      stack.pop_back();
      size++;
      std::vector<int64_t> z = ls.line_residues(cur);
      for (auto const &gr : gen_red) {
        ResidueRowTimesMatrix(z, gr, n, ell, w);
        std::optional<size_t> opt = ls.line_index(w);
#ifdef SANITY_CHECK_LINE_SPACE_ORBITS
        if (!opt) {
          std::cerr << "LINEORB: a generator does not act on L / C L\n";
          throw TerminalException{1};
        }
#endif
        if (!seen[*opt]) {
          seen[*opt] = 1;
          stack.push_back(*opt);
        }
      }
    }
    ListRepr.push_back(idx);
    ListOrbitSize.push_back(size);
  }
  return {false, n_line, std::move(ListRepr), std::move(ListOrbitSize)};
}

// clang-format off
#endif  // SRC_GENERA_LINESPACEORBITS_H_
// clang-format on
