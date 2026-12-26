// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_LATT_LATTICEROOTDECOMPOSITION_H_
#define SRC_LATT_LATTICEROOTDECOMPOSITION_H_

// clang-format off
#include "MAT_Matrix.h"
#include "MAT_MatrixInt.h"
#include "Shvec_exact.h"
#include "LatticeStabEquiCan.h"
#include "LatticeRootSystem.h"
#include "InvariantVectorFamily.h"
#include "ClassicLLL.h"
#include <optional>
#include <unordered_set>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_LATTICE_ROOT_DECOMPOSITION
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION
#endif

#ifdef TIMINGS
#define TIMINGS_LATTICE_ROOT_DECOMPOSITION
#endif

/*
  Decomposition of a positive definite lattice along its root system, the
  computational skeleton of the canonical form in three steps:

    (1) the root sublattice R, spanned by the vectors of norm 2;
    (2) its orthogonal complement R^perp in L, root free;
    (3) the glue that reconstructs L from R (+) R^perp.

  This mirrors the decomposition of Aut(L) as W(R) rtimes Aut(L, rho)
  (Vinberg; Conway-Sloane): the two orthogonal pieces are canonicalized
  by the graph based ComputeCanonicalForm of src_latt/LatticeStabEquiCan.h,
  and the glue is canonicalized by
  LinPolytopeIntegral_Canonicalization_Subspaces of src_group/MatrixGroup.h.
  No Dynkin classification is required: the canonical form of the root
  sublattice is the canonical form of the small configuration of its
  norm 2 vectors.

  This header provides the decomposition itself, validated, and the
  canonical forms of the two components. The glue assembly into a single
  canonical Gram of L is the remaining step; the function to use is named
  in the comment at the end.
 */

template <typename T, typename Tint> struct RootDecomposition {
  // Basis (rows) of the root sublattice R and of its orthogonal
  // complement R^perp in L, in the coordinates of L.
  MyMatrix<Tint> RootBasis;
  MyMatrix<Tint> PerpBasis;
  // Gram matrices of the two components in those bases.
  MyMatrix<T> RootGram;
  MyMatrix<T> PerpGram;
  // The roots, one per antipodal pair, as GetLatticeRoots gives them.
  MyMatrix<Tint> Roots;
  // The number of roots (norm 2 vectors up to sign), the rank of the
  // root sublattice, and the glue index [L : R (+) R^perp].
  int n_roots;
  int root_rank;
  Tint glue_index;
};

/*
  The integral orthogonal complement in L of the sublattice spanned by
  the rows of RootBasis, for the form GramMat: the vectors x of L with
  <x, r> = 0 for every root r, i.e. x (G R^T) = 0 over Z.
 */
template <typename T, typename Tint>
MyMatrix<Tint> IntegralOrthogonalComplement(MyMatrix<T> const &GramMat,
                                            MyMatrix<Tint> const &RootBasis) {
  MyMatrix<T> RootBasis_T = UniversalMatrixConversion<T, Tint>(RootBasis);
  // G R^T is n x root_rank; the left integral nullspace are the x with
  // x (G R^T) = 0.
  MyMatrix<T> Prod_T = GramMat * RootBasis_T.transpose();
  MyMatrix<Tint> Prod = UniversalMatrixConversion<Tint, T>(Prod_T);
  return NullspaceIntMat(Prod);
}

/*
  The decomposition from the roots of GetLatticeRoots, for a caller that
  also needs them elsewhere (ComputeRootSystemFromRoots) and enumerates them
  once.
 */
template <typename T, typename Tint>
RootDecomposition<T, Tint>
ComputeRootDecompositionFromRoots(MyMatrix<T> const &GramMat,
                                  MyMatrix<Tint> const &Roots,
                                  [[maybe_unused]] std::ostream &os) {
  int n = GramMat.rows();
  RootDecomposition<T, Tint> dec;

  // (1) The roots: vectors of norm 2, up to sign. For an even lattice of
  // minimum 2 these are the shortest vectors.
  dec.Roots = Roots;
  dec.n_roots = Roots.rows();
#ifdef DEBUG_LATTICE_ROOT_DECOMPOSITION
  os << "ROOTDEC: n_roots=" << dec.n_roots << "\n";
#endif

  if (dec.n_roots == 0) {
    // Root free: R is trivial, R^perp = L.
    dec.RootBasis = MyMatrix<Tint>(0, n);
    dec.PerpBasis = IdentityMat<Tint>(n);
    dec.RootGram = MyMatrix<T>(0, 0);
    dec.PerpGram = GramMat;
    dec.root_rank = 0;
    dec.glue_index = Tint(1);
    return dec;
  }

  // The root sublattice basis (a Z-basis of the span of the roots).
  dec.RootBasis = GetZbasis(Roots);
  dec.root_rank = dec.RootBasis.rows();

  // (2) The orthogonal complement.
  dec.PerpBasis = IntegralOrthogonalComplement<T, Tint>(GramMat, dec.RootBasis);
#ifdef SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION
  if (dec.RootBasis.rows() + dec.PerpBasis.rows() != n) {
    std::cerr << "ROOTDEC: rank(R)=" << dec.RootBasis.rows()
              << " + rank(R^perp)=" << dec.PerpBasis.rows()
              << " != n=" << n << "\n";
    throw TerminalException{1};
  }
#endif

  // Component Gram matrices.
  MyMatrix<T> RootBasis_T = UniversalMatrixConversion<T, Tint>(dec.RootBasis);
  MyMatrix<T> PerpBasis_T = UniversalMatrixConversion<T, Tint>(dec.PerpBasis);
  dec.RootGram = RootBasis_T * GramMat * RootBasis_T.transpose();
  dec.PerpGram = PerpBasis_T * GramMat * PerpBasis_T.transpose();

  // (3) The glue index [L : R (+) R^perp]. The concatenated basis spans
  // R (+) R^perp; its index in L is |det| of the concatenation expressed
  // in the basis of L, which is L = Z^n here (identity basis matrix).
  MyMatrix<Tint> Concat(n, n);
  for (int i = 0; i < dec.RootBasis.rows(); i++) {
    Concat.row(i) = dec.RootBasis.row(i);
  }
  for (int i = 0; i < dec.PerpBasis.rows(); i++) {
    Concat.row(dec.RootBasis.rows() + i) = dec.PerpBasis.row(i);
  }
  dec.glue_index = T_abs(DeterminantMat(Concat));
#ifdef DEBUG_LATTICE_ROOT_DECOMPOSITION
  os << "ROOTDEC: root_rank=" << dec.root_rank
     << " perp_rank=" << dec.PerpBasis.rows()
     << " glue_index=" << dec.glue_index << "\n";
#endif
  return dec;
}

// The reduction says whether GramMat is LLL-reduced already, as for
// ComputeRootSystem.
template <typename T, typename Tint, typename Tgroup>
RootDecomposition<T, Tint> ComputeRootDecomposition(MyMatrix<T> const &GramMat,
                                                    GramReduction reduction,
                                                    std::ostream &os) {
  MyMatrix<Tint> Roots = GetLatticeRoots<T, Tint>(GramMat, reduction, os);
  return ComputeRootDecompositionFromRoots<T, Tint>(GramMat, Roots, os);
}

/*
  The canonical forms of the two components (step (1) and step (2) of the
  three step method), through the graph based canonical form. Returns the
  canonical Gram matrices of R and of R^perp; two isometric lattices have
  isometric components, so equal canonical component Grams are a necessary
  condition for isometry, and the pair (canonical RootGram, canonical
  PerpGram) is already a strong isometry invariant.

  Step (3), assembling these together with the glue into a single
  canonical Gram of L, is done by
  LinPolytopeIntegral_Canonicalization_Subspaces
  (src_group/MatrixGroup.h): it canonicalizes the position of L relative
  to the spanning family R (+) R^perp under the product of the component
  automorphism groups. That assembly, and the validation that the whole
  is an isometry invariant agreeing with ComputeCanonicalForm, is the
  remaining work.
 */
template <typename T, typename Tint, typename Tgroup>
std::pair<MyMatrix<T>, MyMatrix<T>>
CanonicalComponentGrams(RootDecomposition<T, Tint> const &dec,
                        std::ostream &os) {
  auto canon = [&](MyMatrix<T> const &Gram) -> MyMatrix<T> {
    if (Gram.rows() == 0) {
      return Gram;
    }
    MyMatrix<Tint> B = ComputeCanonicalForm<T, Tint, Tgroup>(Gram, os);
    MyMatrix<T> B_T = UniversalMatrixConversion<T, Tint>(B);
    return B_T * Gram * B_T.transpose();
  };
  return {canon(dec.RootGram), canon(dec.PerpGram)};
}

/*
  The decomposed characteristic vector family of L: the roots (a
  characteristic family for the root sublattice R) together with a
  characteristic full-rank family of the complement R^perp, lifted from
  the coordinates of R^perp into those of L. The family is invariant
  under Aut(L) --- the roots are, and R^perp with its characteristic
  vectors is canonically determined --- and of full rank, but spans only
  R (+) R^perp, i.e. it has index glue_index in L.

  The point is conditioning and size: for a lattice whose successive
  minima are spread out, the monolithic characteristic family of L climbs
  to high norms, whereas the complement R^perp, being root free and of
  smaller rank, has a small well-conditioned characteristic family of its
  own. On TestData/SlowCanonic this is the difference between a graph the
  canonical labelling can handle and one it cannot.
 */
template <typename T, typename Tint>
MyMatrix<Tint>
DecomposedCharacteristicFamily(MyMatrix<T> const &GramMat,
                               RootDecomposition<T, Tint> const &dec,
                               std::ostream &os) {
  int n = GramMat.rows();
  // The roots, in the coordinates of L, with both signs: fixed_norm_vectors
  // returns one vector per antipodal pair, and which one depends on the
  // basis, so only the full root system is an isometry invariant. The
  // decomposition already holds them.
  MyMatrix<Tint> const &Roots = dec.Roots;
  // The characteristic family of R^perp, lifted to L: a vector u in the
  // basis PerpBasis becomes u * PerpBasis in the coordinates of L.
  std::vector<MyVector<Tint>> family;
  std::unordered_set<MyVector<Tint>> seen;
  for (int i = 0; i < Roots.rows(); i++) {
    MyVector<Tint> v = GetMatrixRow(Roots, i);
    MyVector<Tint> v_neg = -v;
    for (MyVector<Tint> const &w : {v, v_neg}) {
      if (seen.insert(w).second) {
        family.push_back(w);
      }
    }
  }
  if (dec.PerpBasis.rows() > 0) {
    CanonicVectorFamily<Tint> perpFam =
        GetCanonicVectorFamily<T, Tint>(dec.PerpGram, os);
    MyMatrix<Tint> perpFull = perpFam.get_full();
    for (int i = 0; i < perpFull.rows(); i++) {
      MyVector<Tint> u = GetMatrixRow(perpFull, i);
      MyVector<Tint> uL = dec.PerpBasis.transpose() * u;
      family.push_back(uL);
    }
  }
  return MatrixFromVectorFamilyDim(n, family);
}

/*
  The canonical form of L assembled along the root decomposition: build
  the decomposed characteristic family and hand it to the full-rank
  canonical form of LatticeStabEquiCan.h, which canonically orders the
  family (steps 1 and 2, the two components) and canonicalizes the
  position of L relative to the sublattice it spans (step 3, the glue,
  through LinPolytopeIntegral_Canonicalization_Subspaces of
  src_group/MatrixGroup.h).

  The returned matrix B lies in GL_n(Z) and B * GramMat * B^T is the
  canonical Gram. As for every characteristic-set canonical form, the
  value depends on the family, so this canonical form may only be
  compared with another produced by this same function, never with
  ComputeCanonicalForm.
 */
template <typename T, typename Tint, typename Tgroup>
MyMatrix<Tint>
ComputeCanonicalFormRootDecomposed(MyMatrix<T> const &GramMat,
                                   std::ostream &os) {
  // GramMat is LLL-reduced by the caller (LatticeCanonicalBasis).
  RootDecomposition<T, Tint> dec = ComputeRootDecomposition<T, Tint, Tgroup>(
      GramMat, GramReduction::AlreadyReduced, os);
  if (dec.n_roots == 0) {
    // Root free: no decomposition to exploit, fall back to the monolithic
    // characteristic-set canonical form.
    return ComputeCanonicalForm<T, Tint, Tgroup>(GramMat, os);
  }
  MyMatrix<Tint> family =
      DecomposedCharacteristicFamily<T, Tint>(GramMat, dec, os);
#ifdef SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION
  if (RankMat(family) != GramMat.rows()) {
    std::cerr << "ROOTDEC: the decomposed family is not of full rank\n";
    throw TerminalException{1};
  }
#endif
  std::vector<MyMatrix<T>> ListMat{GramMat};
  return ComputeCanonicalFormFullRank_family<T, Tint, Tgroup>(ListMat, family,
                                                              os);
}

/*
  The Weyl-reduced family of L (Brandhorst-Hofmann, Automorphisms and
  canonical forms of integer lattices, Prop. 7.6): the simple roots E_rho of
  a positive system, with both signs, together with the characteristic
  family of R^perp lifted to L. It replaces the whole root system of
  DecomposedCharacteristicFamily by 2 * rank(R) vectors, so the graph and
  the automorphism group of the configuration lose the Weyl group W(R).

  The family depends on the chosen Weyl vector rho, but only up to
  isometry: an isometry f from L to L' maps rho to a Weyl vector of L',
  which is w rho' for some w in W(R'), and w fixes R'^perp pointwise, so
  w^{-1} f maps the family of (L, rho) onto that of (L', rho'). The
  canonical form of a lattice together with a family depends only on the
  isometry class of the pair, hence the choice of rho drops out.

  Both signs are needed because CanonicallyReorder_SHV_kernel requires a
  centrally symmetric family. The family has full rank and spans only
  R (+) R^perp; the glue is canonicalized by
  ComputeCanonicalFormFullRank_family as for the decomposed family.
 */
template <typename T, typename Tint>
MyMatrix<Tint>
WeylReducedCharacteristicFamily(RootSystemData<Tint> const &rs,
                                RootDecomposition<T, Tint> const &dec,
                                std::ostream &os) {
  int n = rs.SimpleRoots.cols();
  std::vector<MyVector<Tint>> family;
  for (int i = 0; i < rs.SimpleRoots.rows(); i++) {
    MyVector<Tint> v = GetMatrixRow(rs.SimpleRoots, i);
    family.push_back(v);
    family.push_back(-v);
  }
  if (dec.PerpBasis.rows() > 0) {
    CanonicVectorFamily<Tint> perpFam =
        GetCanonicVectorFamily<T, Tint>(dec.PerpGram, os);
    MyMatrix<Tint> perpFull = perpFam.get_full();
    for (int i = 0; i < perpFull.rows(); i++) {
      MyVector<Tint> u = GetMatrixRow(perpFull, i);
      family.push_back(dec.PerpBasis.transpose() * u);
    }
  }
  return MatrixFromVectorFamilyDim(n, family);
}

/*
  The canonical form of L from the Weyl-reduced family. Its values are not
  comparable with those of ComputeCanonicalFormRootDecomposed or of
  ComputeCanonicalForm, only with other values of this function.
 */
template <typename T, typename Tint, typename Tgroup>
MyMatrix<Tint>
ComputeCanonicalFormWeylReduced(MyMatrix<T> const &GramMat, std::ostream &os) {
#ifdef TIMINGS_LATTICE_ROOT_DECOMPOSITION
  MicrosecondTime time;
#endif
  // GramMat is LLL-reduced by the caller (LatticeCanonicalBasis).
  RootDecomposition<T, Tint> dec = ComputeRootDecomposition<T, Tint, Tgroup>(
      GramMat, GramReduction::AlreadyReduced, os);
  if (dec.n_roots == 0) {
    return ComputeCanonicalForm<T, Tint, Tgroup>(GramMat, os);
  }
  RootSystemData<Tint> rs =
      ComputeRootSystemFromRoots<T, Tint>(GramMat, dec.Roots, os);
#ifdef TIMINGS_LATTICE_ROOT_DECOMPOSITION
  os << "|ROOTDEC: WeylReduced, decomposition and root system|=" << time
     << "\n";
#endif
  MyMatrix<Tint> family =
      WeylReducedCharacteristicFamily<T, Tint>(rs, dec, os);
#ifdef TIMINGS_LATTICE_ROOT_DECOMPOSITION
  os << "|ROOTDEC: WeylReduced, family of " << family.rows()
     << " vectors|=" << time << "\n";
#endif
#ifdef SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION
  if (RankMat(family) != GramMat.rows()) {
    std::cerr << "ROOTDEC: the Weyl-reduced family is not of full rank\n";
    throw TerminalException{1};
  }
#endif
  std::vector<MyMatrix<T>> ListMat{GramMat};
  MyMatrix<Tint> B = ComputeCanonicalFormFullRank_family<T, Tint, Tgroup>(
      ListMat, family, os);
#ifdef TIMINGS_LATTICE_ROOT_DECOMPOSITION
  os << "|ROOTDEC: WeylReduced, canonical form|=" << time << "\n";
#endif
  return B;
}

/*
  The Weyl-chamber family of L (Brandhorst-Hofmann, Prop. 7.6 and Lemma 7.5):
  for a Z-spanning characteristic family V of L, the vectors of V lying in
  the closed fundamental chamber P_rho that are not roots, together with the
  simple roots E_rho, all with both signs.

  V is invariant under Aut(L), hence under the Weyl group, and P_rho is a
  fundamental domain for W(R), so V and (V cap P_rho) span the same lattice
  modulo the root lattice <E_rho>, and the family spans L itself (Lemma
  7.5). The canonical basis is then the Hermite normal form of the
  canonically ordered family, as for ComputeCanonicalForm: neither the
  automorphism group of the configuration nor the glue step is needed. The
  choice of rho drops out for the reason given at
  WeylReducedCharacteristicFamily: an isometry carries chamber to chamber,
  and the Weyl group moves chambers onto each other while preserving V.

  With simple_both_signs the family is centrally symmetric, as the canonical
  form needs; its symmetries can then include -1 and elements of W(R)
  fixing the non-root part. Without it the only roots of the family are
  E_rho, so a symmetry preserves E_rho, hence rho, and the symmetry group
  is exactly Aut(L, rho), which is what the automorphism group and the
  isometry test need. Both versions span L.

  V is the Z-spanning root-iterated-shortest family of
  InvariantVectorFamily.h. V cap P_rho is computed directly (Remark 7.8),
  without forming V: at the top level of the recursion, the closest vector
  problems in the root lattice R and in its saturation are replaced by
  Lemma 4.1. The coset y + R has a unique vector of minimal norm in P_rho,
  the minuscule one, and it is reached from y by reflecting into the chamber
  and subtracting a positive root delta whenever <y, delta> >= 2, which
  shortens y; both moves stay in y + R.

  GramMat is LLL-reduced by every caller, and is not reduced again.
 */
template <typename T, typename Tint>
MyMatrix<Tint> WeylChamberCharacteristicFamily(MyMatrix<T> const &GramMat,
                                               RootSystemData<Tint> const &rs,
                                               bool simple_both_signs,
                                               std::ostream &os) {
  using Tfield = typename overlying_field<T>::field_type;
  int n = GramMat.rows();
  int k = rs.SimpleRoots.rows();
  int n_pos = rs.PositiveRoots.rows();
  MyMatrix<Tint> G = UniversalMatrixConversion<Tint, T>(GramMat);
  // Columns: the linear forms x -> <x, e> for the simple roots.
  MyMatrix<Tint> GE = G * rs.SimpleRoots.transpose();
  // Babai rounding modulo R: z - round(c) E, with c the coordinates of the
  // projection of z on R in the basis E of simple roots. It brings the
  // component of z in R into a bounded box, so that the descent below takes
  // few steps whatever the basis; without it the descent subtracts one root
  // at a time from a component that can be huge in a non-reduced basis.
  // c = C^{-1} (E G z), with C = E G E^T the Cartan matrix, is computed over
  // the integers as CinvNum (E G z) / Cinv_den. The rounding only decides
  // where the descent starts, not where it ends: the minimal vector of the
  // coset in the chamber is unique.
  MyMatrix<Tint> Cartan = rs.SimpleRoots * GE;
  FractionMatrixRing<Tfield> fr_inv = RemoveFractionMatrixPlusCoeffRing(
      Inverse(UniversalMatrixConversion<Tfield, Tint>(Cartan)));
  using Tring = typename underlying_ring<Tfield>::ring_type;
  MyMatrix<Tint> CinvNum =
      UniversalMatrixConversion<Tint, Tring>(fr_inv.TheMat);
  Tint Cinv_den = UniversalScalarConversion<Tint, Tfield>(fr_inv.TheMult);
  // The descent only reads the products w = E G z of z with the simple
  // roots, which it keeps up to date: a reflection in e_i changes w by a row
  // of the Cartan matrix, the subtraction of the positive root p_j by the
  // row j of PE = P G E^T, and <z, p_j> = Pcoord(j) . w, with Pcoord(j) the
  // coordinates of p_j in the simple roots.
  MyMatrix<Tint> PE = rs.PositiveRoots * GE;
  MyMatrix<Tint> PcoordNum = PE * CinvNum;
  MyMatrix<Tint> Pcoord(n_pos, k);
  for (int j = 0; j < n_pos; j++) {
    for (int i = 0; i < k; i++) {
      Pcoord(j, i) = QuoInt(PcoordNum(j, i), Cinv_den);
#ifdef SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION
      if (Pcoord(j, i) * Cinv_den != PcoordNum(j, i)) {
        std::cerr << "ROOTDEC: a positive root is not an integral "
                     "combination of the simple roots\n";
        throw TerminalException{1};
      }
#endif
    }
  }
  /*
    The descent from z0, over the scalar type Tval. It follows the products
    w = E G z with the simple roots and the coefficients c with z = z0 - c E:
    a reflection in e_i adds w(i) to c(i), the subtraction of a positive root
    adds its simple-root coordinates, and z itself is formed once at the end,
    over the ring. Tval is Tint, or the deferred-overflow TryInt64, whose
    flag is checked on every pass so that no wrapped value decides a move or
    reaches the result. The moves are those of the descent over Tint.
   */
  auto descent = [&]<typename Tval>(
      MyVector<Tint> const &z0, MyMatrix<Tval> const &GE_v,
      MyMatrix<Tval> const &CinvNum_v, Tval const &Cinv_den_v,
      MyMatrix<Tval> const &Cartan_v, MyMatrix<Tval> const &Pcoord_v,
      MyMatrix<Tval> const &PE_v) -> MyVector<Tint> {
    MyVector<Tval> z0_v(n);
    if constexpr (std::is_same_v<Tval, Tint>) {
      z0_v = z0;
    } else {
      Tint scratch;
      for (int u = 0; u < n; u++) {
        z0_v(u) = ConvertToTryInt64<Tval>(z0(u), scratch);
      }
    }
    MyVector<Tval> w(k);
    for (int i = 0; i < k; i++) {
      Tval sum(0);
      for (int u = 0; u < n; u++) {
        sum += z0_v(u) * GE_v(u, i);
      }
      w(i) = sum;
    }
    MyVector<Tval> c = ZeroVector<Tval>(k);
    // The Babai rounding, with C^{-1} w as CinvNum w / Cinv_den.
    Tval two_den_v = 2 * Cinv_den_v;
    MyVector<Tval> w_start = w;
    for (int i = 0; i < k; i++) {
      Tval num(0);
      for (int j = 0; j < k; j++) {
        num += CinvNum_v(i, j) * w_start(j);
      }
      // The nearest integer to num / Cinv_den, Cinv_den > 0.
      Tval num_shift = 2 * num + Cinv_den_v;
      Tval ci = QuoInt(num_shift, two_den_v);
      if (ci != 0) {
        c(i) += ci;
        for (int j = 0; j < k; j++) {
          w(j) -= ci * Cartan_v(i, j);
        }
      }
    }
    while (true) {
      bool moved = true;
      while (moved) {
        terminate_in_arithmetic_error<Tval>();
        moved = false;
        for (int i = 0; i < k; i++) {
          Tval sc = w(i);
          if (sc < 0) {
            // The reflection in e_i: z - <z, e_i> e_i.
            c(i) += sc;
            for (int j = 0; j < k; j++) {
              w(j) -= sc * Cartan_v(i, j);
            }
            moved = true;
          }
        }
      }
      bool shortened = false;
      for (int j = 0; j < n_pos && !shortened; j++) {
        Tval sc(0);
        for (int i = 0; i < k; i++) {
          sc += Pcoord_v(j, i) * w(i);
        }
        if (sc >= 2) {
          for (int i = 0; i < k; i++) {
            c(i) += Pcoord_v(j, i);
            w(i) -= PE_v(j, i);
          }
          shortened = true;
        }
      }
      terminate_in_arithmetic_error<Tval>();
      if (!shortened) {
        break;
      }
    }
    MyVector<Tint> c_int(k);
    if constexpr (std::is_same_v<Tval, Tint>) {
      c_int = c;
    } else {
      for (int i = 0; i < k; i++) {
        c_int(i) = ConvertFromTryInt64<Tint>(c(i));
      }
    }
    return z0 - rs.SimpleRoots.transpose() * c_int;
  };
  // The data of the descent over TryInt64, when it fits.
  using Ttry = TryInt64;
  std::optional<std::vector<MyMatrix<Ttry>>> opt_try;
  Ttry Cinv_den_try(0);
  if constexpr (use_try_int64<Tint>::value) {
    try {
      Tint scratch;
      Cinv_den_try = ConvertToTryInt64<Ttry>(Cinv_den, scratch);
      opt_try = std::vector<MyMatrix<Ttry>>{
          ConvertMatrixToTryInt64<Ttry>(GE),
          ConvertMatrixToTryInt64<Ttry>(CinvNum),
          ConvertMatrixToTryInt64<Ttry>(Cartan),
          ConvertMatrixToTryInt64<Ttry>(Pcoord),
          ConvertMatrixToTryInt64<Ttry>(PE)};
    } catch (TryIntException const &) {
      opt_try.reset();
    }
  }
  auto reduce = [&](MyVector<Tint> const &z0) -> MyVector<Tint> {
    if (opt_try) {
      std::vector<MyMatrix<Ttry>> const &D = *opt_try;
      try {
        return descent.template operator()<Ttry>(z0, D[0], D[1], Cinv_den_try,
                                                  D[2], D[3], D[4]);
      } catch (TryIntException const &) {
      }
    }
    return descent.template operator()<Tint>(z0, GE, CinvNum, Cinv_den,
                                              Cartan, Pcoord, PE);
  };
  std::optional<InnerSpanChamber<Tint>> chamber =
      [&](MyVector<Tint> const &y, std::vector<MyVector<Tint>> const &reps)
      -> std::vector<MyVector<Tint>> {
    std::vector<MyVector<Tint>> best;
    Tint best_norm(0);
    for (auto &x : reps) {
      MyVector<Tint> z = reduce(y + x);
      Tint norm = z.dot(G * z);
      if (best.empty() || norm < best_norm) {
        best.clear();
        best_norm = norm;
      }
      if (norm == best_norm) {
        best.push_back(z);
      }
    }
    return best;
  };
  MyMatrix<Tfield> GramMat_F = UniversalMatrixConversion<Tfield, T>(GramMat);
  // The top block of the recursion is the root system, both signs, which rs
  // already holds, and the simple roots are a Z-basis of the lattice it
  // spans.
  std::optional<MyMatrix<Tint>> roots_pm =
      matrix_duplication(rs.PositiveRoots);
  std::optional<MyMatrix<Tint>> simple_roots = rs.SimpleRoots;
  std::vector<MyVector<Tint>> cvL =
      inner_span_iterated_shortest_rec<Tfield, Tint>(
          GramMat_F, true, GramReduction::AlreadyReduced, os, chamber,
          roots_pm, simple_roots);
  std::vector<MyVector<Tint>> family;
  std::unordered_set<MyVector<Tint>> seen;
  auto insert_pm = [&](MyVector<Tint> const &v) -> void {
    MyVector<Tint> v_neg = -v;
    for (MyVector<Tint> const &w : {v, v_neg}) {
      if (seen.insert(w).second) {
        family.push_back(w);
      }
    }
  };
  for (int i = 0; i < k; i++) {
    MyVector<Tint> e = GetMatrixRow(rs.SimpleRoots, i);
    if (simple_both_signs) {
      insert_pm(e);
    } else {
      seen.insert(e);
      family.push_back(e);
    }
  }
  for (auto &v : cvL) {
    insert_pm(v);
  }
#ifdef SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION_EXTENSIVE
  std::cerr << "ROOTDEC: SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION_EXTENSIVE, "
               "comparing with the chamber filter of the whole family\n";
  {
    MyMatrix<Tint> V = inner_span_root_iterated_shortest<T, Tint>(
        GramMat, GramReduction::Reduce, os);
    std::unordered_set<MyVector<Tint>> filtered;
    for (int i = 0; i < k; i++) {
      MyVector<Tint> e = GetMatrixRow(rs.SimpleRoots, i);
      filtered.insert(e);
      if (simple_both_signs) {
        filtered.insert(-e);
      }
    }
    for (int i = 0; i < V.rows(); i++) {
      MyVector<Tint> v = GetMatrixRow(V, i);
      if (v.dot(G * v) == Tint(2)) {
        continue;
      }
      bool in_chamber = true;
      for (int j = 0; j < k; j++) {
        if (v.dot(GE.col(j)) < 0) {
          in_chamber = false;
        }
      }
      if (in_chamber) {
        filtered.insert(v);
        filtered.insert(-v);
      }
    }
    if (filtered != seen) {
      std::cerr << "ROOTDEC: the direct chamber family has " << seen.size()
                << " vectors, the filtered one " << filtered.size() << "\n";
      throw TerminalException{1};
    }
  }
  std::cerr << "ROOTDEC: SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION_EXTENSIVE, "
               "done\n";
#endif
#ifdef DEBUG_LATTICE_ROOT_DECOMPOSITION
  os << "ROOTDEC: WeylChamber |cvL|=" << cvL.size()
     << " |family|=" << family.size() << "\n";
#endif
  return MatrixFromVectorFamilyDim(n, family);
}

/*
  The canonical basis of the Weyl-chamber method for the reduced form
  GramMat, or nothing when the lattice has no roots. Tint is the integer
  type of the whole computation: the caller runs it over TryInt64 first.
 */
template <typename T, typename Tint>
std::optional<MyMatrix<Tint>>
ComputeCanonicalFormWeylChamber_kernel(MyMatrix<T> const &GramRed,
                                       std::ostream &os) {
#ifdef TIMINGS_LATTICE_ROOT_DECOMPOSITION
  MicrosecondTime time;
#endif
  RootSystemData<Tint> rs =
      ComputeRootSystem<T, Tint>(GramRed, GramReduction::AlreadyReduced, os);
  terminate_in_arithmetic_error<Tint>();
  if (rs.n_roots == 0) {
    return {};
  }
#ifdef TIMINGS_LATTICE_ROOT_DECOMPOSITION
  os << "|ROOTDEC: WeylChamber, LLL and root system|=" << time << "\n";
#endif
  MyMatrix<Tint> family =
      WeylChamberCharacteristicFamily<T, Tint>(GramRed, rs, true, os);
#ifdef TIMINGS_LATTICE_ROOT_DECOMPOSITION
  os << "|ROOTDEC: WeylChamber, family of " << family.rows()
     << " vectors|=" << time << "\n";
#endif
#ifdef SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION
  terminate_in_arithmetic_error<Tint>();
  MyMatrix<Tint> Zbasis = GetZbasis(family);
  terminate_in_arithmetic_error<Tint>();
  if (Zbasis.rows() != GramRed.rows() ||
      T_abs(DeterminantMatBareiss(Zbasis)) != Tint(1)) {
    terminate_in_arithmetic_error<Tint>();
    std::cerr << "ROOTDEC: the Weyl-chamber family does not span L\n";
    throw TerminalException{1};
  }
#endif
  std::vector<MyMatrix<T>> ListMat{GramRed};
  MyMatrix<Tint> B_red =
      ComputeCanonicalForm_inner<T, Tint>(ListMat, family, os);
  terminate_in_arithmetic_error<Tint>();
#ifdef TIMINGS_LATTICE_ROOT_DECOMPOSITION
  os << "|ROOTDEC: WeylChamber, canonical form|=" << time << "\n";
#endif
  return B_red;
}

/*
  GramMat is LLL-reduced by the caller (LatticeCanonicalBasis reduces its
  input): the canonical form does not depend on the basis, but the cost of
  the closest vector problems and of the Hermite normal form does.

  The computation is first run over TryInt64, the int64_t with deferred
  overflow detection of basic_common_cpp: any overflow, or a vector that
  does not fit, raises TryIntException and the computation is rerun over
  Tint. The two runs do the same operations on the same values, so the
  canonical form does not depend on which one succeeded.
 */
template <typename T, typename Tint, typename Tgroup>
MyMatrix<Tint> ComputeCanonicalFormWeylChamber(MyMatrix<T> const &GramMat,
                                               std::ostream &os) {
  std::optional<MyMatrix<Tint>> opt;
  bool done = false;
  if constexpr (use_try_int64<Tint>::value) {
    try {
      std::optional<MyMatrix<TryInt64>> opt_try =
          ComputeCanonicalFormWeylChamber_kernel<T, TryInt64>(GramMat, os);
      if (opt_try) {
        opt = UniversalMatrixConversion<Tint, TryInt64>(*opt_try);
      }
      done = true;
#ifdef SANITY_CHECK_LATTICE_ROOT_DECOMPOSITION
      if (ComputeCanonicalFormWeylChamber_kernel<T, Tint>(GramMat, os) != opt) {
        std::cerr << "ROOTDEC: WeylChamber, the canonical forms over TryInt64 "
                     "and over Tint differ\n";
        throw TerminalException{1};
      }
#endif
    } catch (TryIntException const &) {
#ifdef DEBUG_LATTICE_ROOT_DECOMPOSITION
      os << "ROOTDEC: WeylChamber, overflow of TryInt64, rerun over Tint\n";
#endif
    }
  }
  if (!done) {
    opt = ComputeCanonicalFormWeylChamber_kernel<T, Tint>(GramMat, os);
  }
  if (!opt) {
    return ComputeCanonicalForm<T, Tint, Tgroup>(GramMat, os);
  }
  return *opt;
}

// clang-format off
#endif  // SRC_LATT_LATTICEROOTDECOMPOSITION_H_
// clang-format on
