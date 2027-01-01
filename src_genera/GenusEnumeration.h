// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_GENUSENUMERATION_H_
#define SRC_GENERA_GENUSENUMERATION_H_

// clang-format off
#include "FiniteFieldProjective.h"
#include "Valuation.h"
#include "OrderLatticeNeighbor.h"
#include "ArithmeticFunctions.h"
#include "PrimeSets.h"
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include "Boost_bitset.h"
#include "MAT_Matrix.h"
#include "MAT_MatrixInt.h"
#include "MAT_MatrixInverse.h"
#include "LatticeStabEquiCan.h"
#include "LatticeMethods.h"
#include "LatticeRootDecomposition.h"
#include "LatticeAutomorphismVinberg.h"
#include "LatticePleskenSouvignier.h"
#include "InvariantVectorFamily.h"
#include "LatticeInvariantBV.h"
#include "ClassicLLL.h"
#include "Positivity.h"
#include "Namelist.h"
#include "Arithmetic_dispatch_types.h"
#include "Basic_random.h"
#include "RustHash.h"
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <cmath>
#include <map>
#include <optional>
#include <random>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_GENUS_ENUMERATION
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_GENUS_ENUMERATION
#endif

#ifdef TIMINGS
# define TIMINGS_GENUS_ENUMERATION
#endif

#ifdef TRACK_INFO
# define TRACK_INFO_GENUS_ENUMERATION
#endif

/*
  Enumeration of the isometry classes of a genus of even positive definite
  lattices, by Kneser p-neighbors. The same engine enumerates the lattices
  over an order of a number field with an involution, Hermitian or
  quadratic (OrderLattice.h): see GenusOrderData, the driver being
  HermitianEnumeration.h. The Z-lattices keep their own data (Gram
  matrices, the p-neighbors below, the recognition of GenusMethods); the
  lattices over Z are also the case O_E = Z of OrderLattice.h, which
  SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE uses to check the p-neighbors
  at the odd primes against OrderLatticeNeighbors.

  The scheme is NOT the adjacency-decomposition scheme of src_perfect and
  src_delaunay, and deliberately does not use their DataFunc machinery. There
  the orbits are joined by a geometric adjacency relation and the enumeration
  terminates when the orbit list is closed under it. Here every lattice of the
  genus is adjacent to a fixed lattice through some p-neighbor, so there is no
  useful notion of a facet, and the termination criterion is arithmetic: the
  Smith-Minkowski-Siegel mass

      mass(G) = sum over the classes L of the genus of 1 / |Aut(L)| .

  The enumeration stops when the accumulated sum reaches the mass supplied on
  input. That also certifies completeness independently of the enumeration, so
  a bug in the neighbor construction cannot silently return a short list: it
  shows up as a mass that never closes.

  Two facts govern the design.

  (1) The p-neighbor graph is connected on a SPINOR genus, not on a genus. A
  genus with several spinor genera therefore needs one seed lattice per spinor
  genus; with a single seed the enumeration converges to a proper subset and
  the mass falls short. The program reports that rather than pretending to be
  complete, and accepts several seeds on input.

  (2) The deduplication is by canonical form (src_latt/LatticeStabEquiCan.h),
  so testing whether a new neighbor is already known is a hash lookup rather
  than an isometry test against every class found so far. That is the point of
  doing this here: the pairwise scheme is quadratic in the class number.

  References:
  - M. Kneser, Klassenzahlen definiter quadratischer Formen, Arch. Math. 8
    (1957), 241-250. (the p-neighbors)
  - C. L. Siegel, Über die analytische Theorie der quadratischen Formen, Ann. of
    Math. (2) 36 (1935), 527-606. (the mass)
  - J. H. Conway and N. J. A. Sloane, Sphere Packings, Lattices and Groups,
    3rd ed., Grundlehren 290, Springer, 1999. (Chapter 15, Section 7.8: the
    genus symbol; Section 9: the spinor genus)
  - W. Plesken and B. Souvignier, Computing isometries of lattices, J. Symbolic
    Comput. 24 (1997), 327-334. (the isometry test)
  - C. Fieker, W. Hart, T. Hofmann and F. Johansson, Nemo/Hecke: computer
    algebra and number theory packages for the Julia programming language, ISSAC
    2017, 157-164. (the isomorphism strategy)
  - G. Chenevier and O. Taïbi, Unimodular lattices of rank 29 and related even
    genera of small determinant, arXiv:2601.19780 (2026). (the class recognition
    by invariants)
  - S. Brandhorst and T. Hofmann, Finite subgroups of automorphisms of K3
    surfaces, Forum Math. Sigma 11 (2023), e54. (Prop. 7.6, the Weyl-chamber
    methods)
  - S. Muller, DefLatDB: a database of genera of definite integer lattices,
    https://github.com/StevellM/DefLatDB. (the genus labels)
 */

/*
  How the neighbor primes are scheduled.

  OutPrime: one prime for the whole run -- the one given, or the smallest
  prime NOT dividing the determinant (below rank 3 none is known to connect
  the genus, and the program takes the schedule of Iterate instead, see
  ReadGenusEnumerationInput). At such a prime the neighbor graph
  is connected on the spinor genus (Kneser), so the enumeration terminates
  with the full list; the cost is that an even determinant forces p >= 5
  and the projective space grows as p^{n-1}.

  Iterate: primes 2, 3, 5, 7, ... in order, including those dividing the
  determinant. A p-neighbor is in the genus for EVERY p (Schulze-Pillot,
  properties (i)-(iv): same determinant, integral, even, same genus), so
  every class found is genuine at any prime; what is lost at p | det is
  only the guarantee that one prime connects the graph. The scheduler
  always works at the smallest prime that still has unexpanded classes, so
  classes discovered at an expensive prime are expanded at the cheap
  primes first, and a new prime enters only when every known class has
  been expanded at every prime in play and the mass has not closed.
  Deterministic, and termination is inherited from OutPrime: the schedule
  eventually reaches a prime not dividing the determinant.

  RandomWalk: most neighbors of the full expansion are classes already
  known, so each new class is first treated by random 2-neighbors. A class
  with |Aut| = g gets the number b, the smallest integer with g < 2^b, and
  the bound max(1, ceil(hits_factor * b)); random projective lines mod 2 are
  drawn (uniformly, so an orbit is hit in proportion to its size and no
  orbit computation is needed) and their neighbors inserted, until that
  many of them are known classes. A new class never stops the walk. A line
  need not give a neighbor, and a class may have no 2-neighbor at all, so
  the draws that give none are bounded by failed_draws_factor * b.
  The walk is at p = 2 by default. With walk_prime_max > 2, every draw takes
  instead a prime uniformly among those of [walk_prime_min, walk_prime_max]
  not dividing 2 det, and an isotropic line at that prime: a neighbor costs
  the same at any prime, at such a prime the neighbor graph is connected on
  the spinor genus (Kneser), which p = 2 is not, and the neighbors at a
  large prime are spread much more widely over the genus.
  The pending classes are treated by decreasing |Aut|. If the mass closes in
  this first phase the enumeration is over. Otherwise the full expansion
  follows, at 2, then 3, 5, ... as in Iterate, and every new class it finds
  is again treated by the random walk first. In both phases the class with
  the largest |Aut| goes first. Deterministic for a given seed, and
  terminating since the second phase is Iterate.
 */
/*
  TwoPlusJumps: p = 2, the cheapest prime by far, does most of
  the work, and other primes come in only to reach the classes that the
  2-neighbor graph does not. Every known class is expanded at 2. When all
  of them have been and the mass is open, a round of jumps follows: random
  neighbors of random known classes at the small odd primes up to the
  largest jump prime, those dividing det included (an admissible neighbor
  stays in the genus), until one of them is a new class, which is then
  expanded at 2 in turn. When a whole round of jump_draws draws finds
  nothing, the next jump prime comes in for full expansions, and then, as a
  safety net, further primes as in Iterate. The jump primes (jump_primes,
  computed by GENUS_Enumerate from the spinor genera, see GenusSpinor.h) are
  the smallest primes not dividing 2 det whose classes generate the group of
  the spinor genera: their neighbor graphs together are connected on the
  genus (Kneser), whatever the 2-neighbor graph does, so the full
  expansions at them complete the enumeration. For an odd det and one
  spinor genus the 2-neighbor graph is connected and no jump is ever made.
  Termination and the certificate are those of Iterate.
 */
enum class NeighborStrategy { OutPrime, Iterate, RandomWalk, TwoPlusJumps };

/*
  The order of the full expansions at a prime, among the classes not yet
  expanded there:
    Creation: discovery order.
    Deficit: the largest Hecke deficit first, the number of points giving a
      neighbor that the classes already expanded do not account for (see
      GenusEnumerationState). When the mass has not closed, the missing
      classes are neighbors of the classes with a positive deficit only.
    Aut: the largest |Aut| first. The classes of large |Aut| are rarely
      reached from the generic ones (few of their points lead to them), but
      are neighbors of each other, and have few orbits of points, so their
      expansions are cheap. On the genus of det 90 and rank 19 with 28 528
      classes, the deficit order expanded 1103 classes and found the last
      one, A12 D5 with |Aut| = 2.4 10^13, through 9 of the 262 143 points of
      A4 A8 D4; 6188 points of the never expanded A16 lead to it.
    Mixed: mixed_deficit picks by deficit, then mixed_aut picks by |Aut|,
      in turn.
  Ties go to the larger |Aut|, then to the earlier class. Deficit and Mixed
  switch the Hecke bookkeeping on.
 */
enum class GenusExpansionOrder { Creation, Deficit, Aut, Mixed };

struct GenusOrderOptions {
  GenusExpansionOrder order = GenusExpansionOrder::Mixed;
  int mixed_deficit = 1;
  int mixed_aut = 1;
};

/*
  When an enumeration is over. With use_mass, when the accumulated mass
  reaches the mass of the genus. Without it, a debugging tool for the mass
  formulas that does not rely on them: when every class found has been fully
  expanded at each of connecting_primes, primes whose neighbor graphs
  together are connected on the genus (rank >= 3, the primes not dividing
  the determinant, their classes generating the group of the spinor genera).
  With no connecting prime known the enumeration is never complete.
 */
template <typename Tint> struct GenusStopOptions {
  bool use_mass = true;
  std::vector<Tint> connecting_primes;
};

// The parameters of the random neighbors: the random walk phase of the
// RandomWalk strategy, and the jumps of the TwoPlusJumps strategy.
template <typename Tint> struct GenusRandomWalkOptions {
  uint64_t seed = 1;
  double hits_factor = 0.25;
  size_t failed_draws_factor = 16;
  Tint walk_prime_min = Tint(2);
  Tint walk_prime_max = Tint(2);
  // TwoPlusJumps: the primes of the full expansions after 2, in increasing
  // order, and the number of draws of a round of jumps
  std::vector<Tint> jump_primes;
  size_t jump_draws = 100;
};

/*
  The accumulated result of an enumeration.

  Three different kinds of number meet here and none of them is the others.
  The Gram matrices are over T. The group orders are counts, so they are of
  the integer type the group itself counts with, Tgroup::Tint, and not of the
  type the matrices happen to have. The mass is a sum of 1 / |Aut(L)| and its
  target is read as a fraction, so it lives in the field over the orders.
 */
template <typename T, typename Tint, typename Tgroup>
struct GenusEnumerationResult {
  using TintGroup = typename Tgroup::Tint;
  using Tmass = typename overlying_field<TintGroup>::field_type;
  std::vector<MyMatrix<T>> ListGram;
  std::vector<TintGroup> ListAutOrder;
  // The generators of the automorphism groups of the classes of ListGram, in
  // their bases, for the callers that work on the classes afterwards (the
  // odd genera, GenusEnumerationOdd.h) and would otherwise compute the groups
  // again. Filled by GenusEnumeration; empty, or of another size, when the
  // result was put together otherwise (the MPI enumeration), and the caller
  // then computes the groups.
  std::vector<std::vector<MyMatrix<Tint>>> ListAutGen;
  // For lattices over an order (GenusOrderData): the bases of the classes,
  // rows in the realified space; ListGram holds their trace forms.
  std::vector<MyMatrix<T>> ListBasis;
  Tmass accumulated_mass;
  Tmass target_mass;
  // Whether the enumeration is certified complete: by the mass, or without
  // use_mass by the expansions, see GenusStopOptions.
  bool complete;
  bool use_mass = true;
  // The primes the neighbor steps used, in the order they came into play,
  // and how many new classes the neighbors at each of them produced. The
  // seeds are not counted. With the out_prime strategy there is one entry.
  std::vector<Tint> ListPrimeUsed;
  std::vector<size_t> ListNewClassPerPrime;
  // The cost in neighbors: how many the full expansion built, and how many
  // the random walk built and how many new classes those gave. Whether the
  // mass closed during the first, random walk only, phase.
  size_t n_neighbor_full = 0;
  // The expansions started, and those the Hecke bookkeeping skipped.
  size_t n_expansion = 0;
  size_t n_expansion_skipped = 0;
  // The random walks run, one per class treated by the random walk.
  size_t n_walk = 0;
  size_t n_neighbor_random = 0;
  size_t n_new_random = 0;
  bool closed_in_random_walk = false;
  // Whether the enumeration was stopped by max_runtime_second.
  bool stopped_by_runtime = false;
};

// A count of objects in RAM (points, orbit sizes) as a mass or a group
// order. Through uint64_t, which every arithmetic converts from, size_t
// being a distinct type on some platforms.
template <typename Tout> Tout GenusCountAs(size_t n) {
  return UniversalScalarConversion<Tout, uint64_t>(
      UniversalScalarConversion<uint64_t, size_t>(n));
}

/*
  The p-neighbor of the lattice with Gram matrix G attached to an isotropic
  point v of P^{n-1}(F_p):

      N = { y in L : (y, v) = 0 mod p }  +  Z (v/p) .

  For N to be an even lattice one needs v_p((v,v)) >= e + 2 with e = v_p(2),
  that is (v,v) = 0 mod p^2 for odd p and mod 8 for p = 2. A point that is
  isotropic mod p only gives valuation e + 1 in general, and is corrected here
  by v <- v - a p u for a suitable u; that correction is the whole of the p = 2
  difficulty, and is invisible for odd p.

  Returns nothing when v lies in the radical mod p, or when the valuation is
  too small to be corrected (which can only happen for p = 2).
 */
/*
  The neighbor before reduction: Bp, whose rows divided by p are a basis of
  N in the coordinates of L, and the Gram matrix of that basis. Split from
  GenusNeighbor so that the enumeration of lattices with an isometry
  (GenusEnumerationGroup.h) can carry the isometry over to N; GenusNeighbor
  does the same work as before.
 */
template <typename T, typename Tint> struct GenusNeighborBasis {
  MyMatrix<Tint> Bp;
  MyMatrix<T> GramN;
};

// What the neighbor construction needs of the point v: the lift, its linear
// form, a pivot of that form mod p, and the norm with its valuation.
template <typename Tint> struct GenusNeighborLine {
  MyVector<Tint> v;
  MyVector<Tint> w;
  int jpiv;
  Tint nrm;
  // v_p(nrm), +infinity for an isotropic v
  Valuation val;
};

/*
  The point v of P^{n-1}(F_p) gives a neighbor exactly when it is not in the
  radical of the form mod p and v_p((v,v)) > e, e = v_p(2): the valuation
  e + 1 is corrected by GenusNeighbor, a smaller one is not. This test is
  cheap, and it is what the Hecke bookkeeping counts the lines with.
 */
template <typename Tint>
std::optional<GenusNeighborLine<Tint>>
GenusNeighborLineData(MyMatrix<Tint> const &G, ModVector const &v_line,
                      T_small_prime p) {
  int n = G.rows();
  MyVector<Tint> v = VectorFromStdVector(
      UniversalStdVectorScalarConversion<Tint, T_residue>(v_line));
  // w = G v, the linear form y -> (y, v)
  MyVector<Tint> w = G * v;
  int jpiv = -1;
  for (int i = 0; i < n; i++) {
    if (ResModOf(w(i), p) != 0) {
      jpiv = i;
      break;
    }
  }
  if (jpiv == -1) {
    // v lies in the radical of the form mod p: no neighbor from it
    return {};
  }
  int e = (p == 2) ? 1 : 0;
  Tint nrm = v.dot(w);
  // an isotropic v (nrm = 0, which only an indefinite form has) is of
  // infinite valuation: v / p is then in the neighbor as it is
  Valuation val = (nrm == 0) ? Valuation::infinite() : Valuation(IntegerValuation(nrm, p));
  if (val <= e) {
    return {};
  }
  return GenusNeighborLine<Tint>{v, w, jpiv, nrm, val};
}

/*
  The points of P^{n-1}(F_2) that give a neighbor (GenusNeighborLineData,
  p = 2), as the bitmap of the subset of ProjectiveLineOrbitRepresentatives:
  the masks v with G v != 0 mod 2 and (v, v) = 0 mod 4. They are listed in
  the order of a Gray code, which changes one bit i at a time, so that
      (v +- e_i, v +- e_i) = (v, v) + 2 (G v)_i + G_ii  mod 4
  and G v mod 2 changes by the column i: O(1) per point. The set is
  preserved by the automorphism group, and holds about half of the points:
  the orbits of the others, which give no neighbor, are not computed.
 */
template <typename Tint>
std::vector<uint64_t> GenusNeighborMasksP2(MyMatrix<Tint> const &G) {
  int n = G.rows();
  uint32_t n_mask =
      UniversalScalarConversion<uint32_t, uint64_t>((uint64_t(1) << n) - 1);
  std::vector<uint64_t> bits((n_mask >> 6) + 1, 0);
  std::vector<uint32_t> col(n, 0);
  std::vector<uint32_t> diag4(n);
  for (int i = 0; i < n; i++) {
    diag4[i] = UniversalScalarConversion<uint32_t, T_residue>(
        ResModOf(G(i, i), T_residue(4)));
    for (int j = 0; j < n; j++) {
      if (ResModOf(G(j, i), T_residue(2)) != 0) {
        col[i] |= uint32_t(1) << j;
      }
    }
  }
  uint32_t m = 0, Gv = 0, q = 0;
  for (uint32_t k = 1; k <= n_mask; k++) {
    int i = std::countr_zero(k);
    q = (q + 2 * ((Gv >> i) & 1) + diag4[i]) & 3;
    Gv ^= col[i];
    m ^= uint32_t(1) << i;
    if (Gv != 0 && q == 0) {
      bits[m >> 6] |= uint64_t(1) << (m & 63);
    }
  }
#ifdef SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE
  std::cerr << "GENUS: SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE, the points "
               "of GenusNeighborMasksP2 against GenusNeighborLineData\n";
  for (uint32_t mask = 1; mask <= n_mask; mask++) {
    ModVector v(n);
    for (int i = 0; i < n; i++) {
      v[i] = (mask >> i) & 1;
    }
    bool in_bits = (bits[mask >> 6] >> (mask & 63)) & 1;
    if (in_bits != GenusNeighborLineData(G, v, T_small_prime(2)).has_value()) {
      std::cerr << "GENUS: GenusNeighborMasksP2 is wrong at the mask " << mask
                << "\n";
      throw TerminalException{1};
    }
  }
  std::cerr << "GENUS: SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE, done\n";
#endif
  return bits;
}

/*
  The correction of a vector v of norm q = (v, v) of valuation e + 1,
  e = v_p(2), into v - a p u, u a vector with b = (v, u) a p-adic unit
  (u = e_jpiv in GenusNeighborKernel, an eigenvector modulo p^2 in
  GenusEnumerationGroup.h):
      (v - a p u, v - a p u) = q - 2 a p b + a^2 p^2 (u, u) ,
  whose first two terms cancel modulo p^{e+2} for
      a = (q / p^{e+1}) / (2 b / p^e) mod p ,
  and the last one has valuation >= e + 2 as (u, u) is even. Both q and
  2 p b have valuation e + 1, so the ratio is a p-adic unit.
 */
template <typename Tint>
T_residue GenusIsotropyCorrection(Tint const &q, Tint const &b,
                                  T_small_prime p) {
  PrimeField const F_p{p};
  int e = (p == 2) ? 1 : 0;
  Tint p_T = UniversalScalarConversion<Tint, T_small_prime>(p);
  Tint q_red = q / MyPow<Tint>(p_T, e + 1);
  Tint twob_red = (Tint(2) * b) / MyPow<Tint>(p_T, e);
  return EMul(ResModOf(q_red, p), EInv(ResModOf(twob_red, p), F_p), F_p);
}

template <typename T, typename Tint>
std::optional<GenusNeighborBasis<T, Tint>>
GenusNeighborKernel(MyMatrix<Tint> const &G, ModVector const &v_line,
                    T_small_prime p, [[maybe_unused]] std::ostream &os) {
  int n = G.rows();
  Tint p_T = UniversalScalarConversion<Tint, T_small_prime>(p);
  std::optional<GenusNeighborLine<Tint>> opt_line =
      GenusNeighborLineData(G, v_line, p);
  if (!opt_line) {
    return {};
  }
  MyVector<Tint> v = opt_line->v;
  MyVector<Tint> w = opt_line->w;
  int jpiv = opt_line->jpiv;
  Tint nrm = opt_line->nrm;
  Valuation val = opt_line->val;
  int e = (p == 2) ? 1 : 0;
  if (val == e + 1) {
    // correct v so that the valuation rises to at least e + 2, by
    // v - a p e_jpiv with (v, e_jpiv) = w(jpiv) a unit, see
    // GenusIsotropyCorrection
    T_residue a = GenusIsotropyCorrection(nrm, w(jpiv), p);
    v(jpiv) -= UniversalScalarConversion<Tint, T_residue>(a) * p_T;
    w = G * v;
    nrm = v.dot(w);
#ifdef SANITY_CHECK_GENUS_ENUMERATION
    if (nrm != 0 && IntegerValuation(nrm, p) < e + 2) {
      std::cerr << "GENUS: the correction of the isotropic vector failed, "
                << "valuation is " << IntegerValuation(nrm, p) << " and should be at "
                << "least " << (e + 2) << "\n";
      throw TerminalException{1};
    }
#endif
  }
  /*
    A basis of L_v = { y : (y, v) = 0 mod p }: with c_i = w_i / w_jpiv mod p,
    the vectors e_i - c_i e_jpiv for i != jpiv, together with p e_jpiv. That is
    a triangular basis of determinant p, so the index is p as it must be.
   */
  PrimeField const F_p{p};
  T_residue inv_pivot = EInv(ResModOf(w(jpiv), p), F_p);
  MyMatrix<Tint> Bsub = ZeroMatrix<Tint>(n, n);
  for (int i = 0; i < n; i++) {
    if (i == jpiv) {
      Bsub(i, jpiv) = p_T;
    } else {
      T_residue c = EMul(ResModOf(w(i), p), inv_pivot, F_p);
      Bsub(i, i) = Tint(1);
      Bsub(i, jpiv) = -UniversalScalarConversion<Tint, T_residue>(c);
    }
  }
  /*
    N = L_v + Z (v/p), so p N = p L_v + Z v. Take a Z-basis of the lattice
    generated by the rows of p * Bsub together with v, then divide by p.
   */
  MyMatrix<Tint> Agen = ConcatenateMatVec(MyMatrix<Tint>(p_T * Bsub), v);
#ifdef TIMINGS_GENUS_ENUMERATION
  MicrosecondTime time_zb;
#endif
  MyMatrix<Tint> Bp = GetZbasis(Agen);
#ifdef TIMINGS_GENUS_ENUMERATION
  os << "|GENUS: neighbor GetZbasis|=" << time_zb << "\n";
#endif
#ifdef SANITY_CHECK_GENUS_ENUMERATION
  if (Bp.rows() != n) {
    std::cerr << "GENUS: the neighbor basis has " << Bp.rows()
              << " rows instead of " << n << "\n";
    throw TerminalException{1};
  }
#endif
  // Gram of the neighbor: (Bp/p) G (Bp/p)^T = Bp G Bp^T / p^2
  MyMatrix<Tint> Prod = Bp * G * Bp.transpose();
  Tint p2 = p_T * p_T;
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
#ifdef SANITY_CHECK_GENUS_ENUMERATION
      if (Prod(i, j) % p2 != 0) {
        std::cerr << "GENUS: the neighbor Gram matrix is not integral at ("
                  << i << "," << j << ")\n";
        throw TerminalException{1};
      }
#endif
      Prod(i, j) /= p2;
    }
  }
  MyMatrix<T> GramN = UniversalMatrixConversion<T, Tint>(Prod);
#ifdef SANITY_CHECK_GENUS_ENUMERATION
  T two(2);
  for (int i = 0; i < n; i++) {
    if (ResInt(GramN(i, i), two) != T(0)) {
      std::cerr << "GENUS: the neighbor lattice is not even at " << i << "\n";
      throw TerminalException{1};
    }
  }
  if (DeterminantMat(GramN) !=
      UniversalScalarConversion<T, Tint>(DeterminantMat(G))) {
    std::cerr << "GENUS: the neighbor has a different determinant\n";
    throw TerminalException{1};
  }
#endif
#ifdef SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE
  if (p != 2) {
    // The Z-lattice over the order Z: the neighbor of the type Trivial of
    // OrderLatticeNeighbors at the odd prime p is that of the line of v.
    std::cerr << "GENUS: SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE, the "
                 "neighbor against OrderLatticeNeighbors over Z\n";
    static NumberFieldOrder<T, Tint> const ord_Z =
        NumberFieldOrderRationals<T, Tint>(os);
    OrderLattice<T, Tint> L_Z = OrderLatticeOfGram(ord_Z, G);
    std::vector<PrimeIdeal<Tint>> l_p = PrimeIdealsAbove(ord_Z, p_T);
    NeighborPrime<T, Tint> np = GetNeighborPrime(ord_Z, l_p, 0);
    MyVector<Tint> w(n);
    for (int i = 0; i < n; i++) {
      w(i) = ResInt(opt_line->v(i), p_T);
    }
    std::vector<MyMatrix<T>> l_N = OrderLatticeNeighbors(L_Z, np, w);
    MyMatrix<T> N1 = UniversalMatrixConversion<T, Tint>(Bp) /
                     UniversalScalarConversion<T, Tint>(p_T);
    if (l_N.size() != 1) {
      std::cerr << "GENUS: OrderLatticeNeighbors gives " << l_N.size()
                << " neighbors of a line at p=" << p << " instead of 1\n";
      throw TerminalException{1};
    }
    MyMatrix<T> U = N1 * Inverse(l_N[0]);
    if (!IsIntegralMatrix(U) || T_abs(DeterminantMat(U)) != 1) {
      std::cerr << "GENUS: the neighbor at p=" << p
                << " differs from that of OrderLatticeNeighbors\n";
      throw TerminalException{1};
    }
    std::cerr << "GENUS: SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE, done\n";
  }
#endif
  return GenusNeighborBasis<T, Tint>{std::move(Bp), std::move(GramN)};
}

template <typename T, typename Tint>
std::optional<MyMatrix<T>>
GenusNeighbor(MyMatrix<Tint> const &G, ModVector const &v_line,
              T_small_prime p, std::ostream &os) {
  std::optional<GenusNeighborBasis<T, Tint>> opt =
      GenusNeighborKernel<T, Tint>(G, v_line, p, os);
  if (!opt) {
    return {};
  }
  /*
    Not reduced here. The basis coming out of GetZbasis and divided by p is
    arbitrary and can be very skewed, and everything downstream starts by
    enumerating short vectors, where a skewed basis is punishing: the
    canonical form, the isometry and the automorphism group of
    LatticeMethods.h reduce their input, once.
   */
  return std::move(opt->GramN);
}

/*
  How the classes are told apart and their automorphism groups computed, by
  the methods of src_latt/LatticeMethods.h.

  GenusRecognition::Canonical: a canonical Gram matrix per neighbor
  (canonical), and a known class is a dictionary lookup.
  GenusRecognition::Isomorphism: the neighbors are bucketed by a cheap
  isometry invariant (that of GenusIsoInvariant, or the BV invariant of
  src_latt/LatticeInvariantBV.h with bucket_bv) and, within a bucket, told
  apart by the isometry test (isomorphism), as in the isomorphism strategy
  of Hecke.jl; the Plesken-Souvignier test is pruned by the automorphism
  group of the known class.
  GenusRecognition::Invariant: a neighbor is a known class iff its BV
  invariant is that of a known class, with no isometry test, as Chenevier
  and Taibi do. Different invariants prove that the classes are distinct,
  so the classes found are pairwise non-isometric and the mass never
  overshoots; two classes with the same invariant would be counted once, the
  mass would fall short and the result would be reported incomplete. When
  the mass closes, the list is therefore certified complete, whatever the
  quality of the invariant.
  The automorphism groups (automorphism) give the orders for the mass and
  the generators for the orbits of projective points.

  The defaults are the Weyl-chamber methods (Brandhorst-Hofmann, Prop. 7.6)
  for both: the characteristic vectors in one Weyl chamber and the simple
  roots, a family spanning the lattice. On the classes of the genera of
  determinant 30 (rank 19) and 210 (rank 15), the canonical form takes 46 ms
  against 94 for weyl, 249 for vinberg and 4.8 s for plesken_souvignier, and
  the automorphism group 38 and 16 ms against 73 and 35 for vinberg, the
  next fastest.
 */
enum class GenusRecognition { Canonical, Isomorphism, Invariant };

// With the recognition Isomorphism, the classes are bucketed by
// GenusIsoInvariant (ShortestFamily) or by the BV invariant (BV).
enum class IsomorphismBucket { ShortestFamily, BV };

struct GenusMethods {
  GenusRecognition recognition = GenusRecognition::Canonical;
  IsomorphismBucket bucket = IsomorphismBucket::ShortestFamily;
  LatticeBVOptions bv;
  LatticeMethodChoice canonical = LatticeStabCanIsomMethod::WeylChamber;
  LatticeMethodChoice isomorphism = LatticeStabCanIsomMethod::PleskenSouvignier;
  LatticeMethodChoice automorphism = LatticeStabCanIsomMethod::WeylChamber;
  // At p = 2, the orbits of points of an expansion with this many random
  // products of the generators in place of the generators, 0 for the
  // generators themselves (see ProjectiveLineOrbitRepresentativesP2).
  int orbit_random_generators = 0;
};

/*
  The automorphism data of one lattice: the order, needed for the mass, and
  matrix generators, needed to cut the projective points into orbits. Both are
  derived from a single invariant vector family, since extracting it is the
  expensive part and computing them separately would do it twice.
 */
// The order is a count, so it is of the type the group counts with.
template <typename T, typename Tint, typename Tgroup> struct LatticeAutInfo {
  typename Tgroup::Tint order;
  std::vector<MyMatrix<Tint>> ListGenMat;
};

template <typename T, typename Tint, typename Tgroup>
LatticeAutInfo<T, Tint, Tgroup>
GetLatticeAutInfo(MyMatrix<T> const &GramMat, GenusMethods const &methods,
                  std::ostream &os) {
#ifdef TIMINGS_GENUS_ENUMERATION
  MicrosecondTime time;
#endif
  std::vector<MyMatrix<T>> ListMat{GramMat};
  IntAutomorphismGroup<Tint, Tgroup> aut =
      LatticeAutomorphismGroup<T, Tint, Tgroup>(ListMat, methods.automorphism,
                                                os);
  LatticeAutInfo<T, Tint, Tgroup> info;
  info.order = aut.order;
  info.ListGenMat = std::move(aut.ListGen);
#ifdef DEBUG_GENUS_ENUMERATION
  os << "GENUS: |Aut|=" << info.order << ", " << info.ListGenMat.size()
     << " generators\n";
#endif
#ifdef TIMINGS_GENUS_ENUMERATION
  os << "|GENUS: GetLatticeAutInfo|=" << time << "\n";
#endif
  return info;
}

/*
  The canonical Gram matrix, used as the key of the dictionary of classes.

  ComputeCanonicalForm chooses the invariant vector family, which is what
  governs the cost here: the weight matrix is quadratic in the size of the
  family and the canonical labelling worse than quadratic, so a family that
  is one shell too large is fatal. On TestData/SlowCanonic/slow_canonic_2 the
  shells give 16942 vectors, which is a graph with 3.8 billion edges that
  nauty cannot allocate, against 238 for V_cv.
 */
template <typename T, typename Tint, typename Tgroup>
MyMatrix<T> GenusCanonicalGram(MyMatrix<T> const &GramMat,
                               LatticeMethodChoice const &method,
                               std::ostream &os) {
  // Every class of the enumeration uses this same method, so the
  // deduplication stays consistent; the keys are not comparable with those
  // of another method.
#ifdef TIMINGS_GENUS_ENUMERATION
  MicrosecondTime time_can;
#endif
  MyMatrix<T> GramCan = LatticeCanonicalGram<T, Tint, Tgroup>(GramMat, method, os);
#ifdef TIMINGS_GENUS_ENUMERATION
  os << "|GENUS: GenusCanonicalGram|=" << time_can << "\n";
#endif
  return GramCan;
}

/*
  The smallest prime not dividing the determinant. Taking 2 whenever the
  determinant is odd matters a great deal: the number of projective points is
  (p^n - 1)/(p - 1), so in rank 16 the choice p = 2 gives 65535 of them while
  p = 3 gives 21523360, and in rank 14 it is 16383 against 2391484. The p = 2
  case needs the valuation correction in GenusNeighbor, which is exactly why
  that correction is there.

  Connectivity of the p-neighbor graph on a spinor genus is the reason for
  excluding the primes dividing the determinant. It is not relied upon blindly:
  if the graph fails to be connected the accumulated mass simply stops short of
  the target and the program reports the enumeration as incomplete.
 */
template <typename T, typename Tint> Tint ChooseNeighborPrime(T const &det) {
  // the primes in turn: one of them does not divide det != 0
  for (Tint p(2);; p = NextPrimeAfter(p)) {
    T p_T = UniversalScalarConversion<T, Tint>(p);
    // Divisibility, not an exact division: over a ring "det / p" truncates
    // and would say that every prime divides the determinant. ResInt is
    // defined over both.
    if (ResInt(det, p_T) != T(0)) {
      return p;
    }
  }
}

/*
  A cheap isometry invariant: the multiset of norms of the iterated-shortest
  vector family. It is an invariant of the lattice and, unlike a theta
  series, cheap to build even on the root-rich classes where the norm-ball
  explodes. Two lattices with different invariants are certainly not
  isometric, so only the equal-invariant ones need the isometry test.
 */
template <typename T, typename Tint>
std::map<T, int> GenusIsoInvariant(MyMatrix<T> const &GramMat,
                                   std::ostream &os) {
  MyMatrix<Tint> SHV = IteratedShortestVectorFamilyHalf<T, Tint>(GramMat, os);
  std::map<T, int> inv;
  for (int i = 0; i < SHV.rows(); i++) {
    MyVector<Tint> v = GetMatrixRow(SHV, i);
    inv[EvaluationQuadForm<T, Tint>(GramMat, v)]++;
  }
  return inv;
}

/*
  The lattices over an order in the enumeration (OrderLattice.h): Hermitian
  lattices over a CM field, quadratic lattices over a totally real field.
  The schedules, the mass, the Hecke bookkeeping and the time limit are
  those of the Z-lattices; what differs is held here:
  - a class is held by its basis A in the realified space of ring, and is
    recognized by the canonical form of the pair (G, G W^T) of
    OrderPairOfBasis on the LLL-reduced lattice (an E-linear map preserving
    the trace form preserves h); its automorphism group is that of the
    pair, the unitary or orthogonal group of the lattice, whose order enters
    the mass. The recognition of GenusMethods is not used.
  - the neighbor primes are the prime ideals of schedule, the i-th of
    ListPrimeUsed being the i-th of schedule (ListPrimeUsed holds the
    rational prime under it), and the points of an expansion are the lines
    of L / C L (LineSpaceOrbits.h) with their neighbors
    (OrderLatticeNeighbors), several for a line at an inert or ramified
    prime: the counts of the Hecke bookkeeping are those of the pairs (line,
    neighbor), the neighbors of L at P being in bijection with those pairs.
    The bookkeeping needs the neighbor relation to be symmetric: at a split
    prime the neighbors at P are the reversed edges of those at conj(P), so
    it is not done there (hecke_at).
  - f_check_class and f_check_neighbor, when set, check a new class and a
    neighbor (the local symbols, HermitianEnumeration.h): the symbols are
    not known to the enumeration.
 */
template <typename T, typename Tint> struct GenusOrderData {
  std::reference_wrapper<NumberFieldOrder<T, Tint> const> ord;
  std::reference_wrapper<RealifiedRing<T, Tint> const> ring;
  MyMatrix<T> B_T;
  MyMatrix<T> W_T;
  NeighborPrimeSchedule<T, Tint> schedule;
  std::function<void(OrderLattice<T, Tint> const &)> f_check_class;
  std::function<void(OrderLattice<T, Tint> const &,
                     OrderLattice<T, Tint> const &,
                     std::vector<PrimeIdeal<Tint>> const &)>
      f_check_neighbor;
  GenusOrderData(NumberFieldOrder<T, Tint> const &_ord,
                 RealifiedRing<T, Tint> const &_ring, MyMatrix<T> const &A_seed,
                 Tint const &max_prime)
      : ord(_ord), ring(_ring),
        B_T(UniversalMatrixConversion<T, Tint>(_ring.B)),
        W_T(UniversalMatrixConversion<T, Tint>(_ring.W)),
        schedule(_ord, OrderLatticeOfBasis(_ord, _ring, A_seed), max_prime) {}
};

// The outcome of the insertion of a lattice into the classes found: its
// index, and whether its class was new (added by this insertion).
struct GenusInsertion {
  bool is_new;
  size_t index;
};

/*
  The state of an enumeration, shared by the two neighbor schedules: the
  classes found so far with their automorphism data, the structure that
  recognizes a known class, and the accumulated mass. The two operations on
  it, inserting a lattice and expanding a known class at one prime, are the
  same for every schedule; what differs is only the order of the expansions,
  see GenusEnumerationOutPrime and GenusEnumerationIterate.
 */
template <typename T, typename Tint, typename Tgroup>
struct GenusEnumerationState {
  using Tmass = typename GenusEnumerationResult<T, Tint, Tgroup>::Tmass;
  using TintGroup = typename Tgroup::Tint;
  int n;
  GenusMethods methods;
  // the random products of methods.orbit_random_generators, with a fixed
  // seed so that a run is reproducible
  std::mt19937_64 orbit_rng{1};
  Tmass const &TotalMass;
  std::ostream &os;
  GenusEnumerationResult<T, Tint, Tgroup> result;
  // The classes are held in canonical form, so recognizing an already known
  // one is a dictionary lookup rather than a comparison against every class
  // found so far. That is the whole point of canonicalizing: the pairwise
  // scheme is quadratic in the class number.
  // Canonical recognition: classes held by canonical Gram, so a known one
  // is a dictionary lookup. Isomorphism recognition: classes bucketed by
  // the cheap invariant, a bucket holding the indices of the classes with
  // that invariant.
  std::unordered_map<MyMatrix<T>, size_t> MapCanonic;
  // the key, GenusIsoInvariant, stays a std::map: its hash is that of its
  // ordered entries
  std::unordered_map<std::map<T, int>, std::vector<size_t>> MapInvariant;
  // the buckets by the BV invariant (Isomorphism with the bucket BV), and the
  // classes by their BV invariant (Invariant)
  std::unordered_map<LatticeBVInvariant<T>, std::vector<size_t>> MapBucketBV;
  std::unordered_map<LatticeBVInvariant<T>, size_t> MapBV;
  // Lattices over an order (see GenusOrderData): its data, absent for the
  // Z-lattices, the bases of the classes, and the classes by the canonical
  // pair (G, W) of their basis.
  std::optional<std::reference_wrapper<GenusOrderData<T, Tint>>>
      order_data;
  std::vector<MyMatrix<T>> ListBasisWork;
  struct CanonicPair {
    MyMatrix<T> G;
    MyMatrix<T> W;
    bool operator==(CanonicPair const &) const = default;
    template <RustHasher H>
    friend void rust_hash(CanonicPair const &x, H &h) {
      rust_hash(x.G, h);
      rust_hash(x.W, h);
    }
  };
  std::unordered_map<CanonicPair, size_t> MapCanonicPair;
  std::vector<MyMatrix<T>> ListGramWork;
  // The automorphism data is kept alongside: it is the expensive part, it is
  // needed twice (the order for the mass, the generators for the orbits of
  // projective points), and recomputing it in the neighbor loop doubles the
  // cost of the whole enumeration. The generators also prune the isometry
  // test of the isomorphism strategy.
  std::vector<LatticeAutInfo<T, Tint, Tgroup>> ListAutInfo;
  // Diagnostic counters for the discriminating power of the cheap isometry
  // invariant: how many isometry tests are run, and how many return a match.
  // tests_per_positive close to 1 means the invariant is almost perfect (a
  // duplicate is found with a single test); larger means the buckets carry
  // non-isometric collisions that cost extra tests.
  size_t n_iso_test = 0;
  size_t n_iso_positive = 0;
  /*
    The Hecke bookkeeping. At a prime p, write T(M, L) for the number of
    points of P^{n-1}(F_p) whose neighbor of M is isometric to L. Counting
    the neighboring pairs up to isometry gives

        T(M, L) / |Aut M| = T(L, M) / |Aut L| ,

    so the expansions already done tell part of the neighbors of every other
    class: hecke_in[i][L] is the sum of T(M, L) / |Aut M| over the classes
    M != L expanded at the i-th prime. When |Aut L| hecke_in[i][L] is the
    number of points of L that give a neighbor, every neighbor of L is a
    class already expanded, and the expansion of L can be skipped: it would
    find nothing new, and its neighbors towards the classes expanded later
    are zero by the same identity, so the counts stay exact. hecke_row[i][M]
    is the row T(M, .) of an expanded class, kept for the checks only.
   */
  bool hecke;
  GenusOrderOptions order;
  // the number of picks done, for the alternation of the Mixed order
  size_t n_pick = 0;
  std::vector<std::vector<Tmass>> hecke_in;
  // hecke_npoint[i]: the number of points giving a neighbor at the i-th
  // prime, once computed. Whether a point gives a neighbor depends
  // on L / p^2 L only, so on L (x) Z_p, which is the same for all the
  // classes of the genus: one number per prime.
  std::vector<std::optional<size_t>> hecke_npoint;
#ifdef SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE
  std::vector<std::unordered_map<size_t, std::unordered_map<size_t, size_t>>>
      hecke_row;
#endif

  // The time limit: 0 for none. When it is reached the enumeration stops as
  // if it were over, and the classes found so far are the result, with
  // complete false.
  int max_runtime_second = 0;
  std::chrono::steady_clock::time_point time_start =
      std::chrono::steady_clock::now();

  GenusEnumerationState(int _n, GenusMethods const &_methods,
                        Tmass const &_TotalMass,
                        bool _hecke, GenusOrderOptions const &_order,
                        std::ostream &_os)
      // the deficit and mixed orders need the bookkeeping, so they switch
      // it on
      : n(_n), methods(_methods), TotalMass(_TotalMass), os(_os),
        hecke(_hecke || _order.order == GenusExpansionOrder::Deficit ||
              _order.order == GenusExpansionOrder::Mixed),
        order(_order) {
    result.target_mass = TotalMass;
    result.accumulated_mass = Tmass(0);
    result.complete = false;
  }

  // The end of the enumeration, and for each prime the number of classes
  // fully expanded at it (a class is expanded once per prime).
  GenusStopOptions<Tint> stop;
  std::unordered_map<Tint, size_t> n_class_expanded;

  bool is_mass_closed() const { return result.accumulated_mass == TotalMass; }

  // Never without use_mass, where the mass decides nothing.
  bool is_mass_exceeded() const {
    return stop.use_mass && result.accumulated_mass > TotalMass;
  }

  // Whether the enumeration is complete, see GenusStopOptions.
  bool is_closed() const {
    if (stop.use_mass) {
      return is_mass_closed();
    }
    if (ListGramWork.empty() || stop.connecting_primes.empty()) {
      return false;
    }
    for (Tint const &p : stop.connecting_primes) {
      auto iter = n_class_expanded.find(p);
      if (iter == n_class_expanded.end() ||
          iter->second < ListGramWork.size()) {
        return false;
      }
    }
    return true;
  }

  // The distributed enumeration (GenusEnumerationMPI.h): every node holds
  // the classes it owns, the neighbors of its expansions are handed to
  // f_route (which inserts them here or sends them to their owner, and
  // returns the insertion result only in the first case), and the stop is
  // decided by the coordinator from the masses of all the nodes, not from
  // the local mass.
  bool distributed = false;
  bool stop_requested = false;
  std::function<std::optional<GenusInsertion>(
      MyMatrix<T> const &, size_t, size_t, size_t)>
      f_route;

  // The enumeration is complete, or the time limit is reached; in the distributed
  // enumeration, the coordinator asked to stop.
  bool is_finished() {
    if (distributed) {
      if (stop_requested) {
        return true;
      }
    } else if (is_closed()) {
      return true;
    }
    if (max_runtime_second > 0 && !result.stopped_by_runtime) {
      auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(
                         std::chrono::steady_clock::now() - time_start)
                         .count();
      if (elapsed >= max_runtime_second) {
        result.stopped_by_runtime = true;
      }
    }
    return result.stopped_by_runtime;
  }

  // Records a new class and its automorphism data; returns its index.
  size_t add(MyMatrix<T> const &StoreGram,
             LatticeAutInfo<T, Tint, Tgroup> const &info,
             std::optional<MyMatrix<T>> const &basis = {}) {
    size_t idx = result.ListGram.size();
    result.ListGram.push_back(StoreGram);
    if (basis) {
      result.ListBasis.push_back(*basis);
      ListBasisWork.push_back(*basis);
    }
    result.ListAutOrder.push_back(info.order);
    result.accumulated_mass +=
        Tmass(1) / UniversalScalarConversion<Tmass, TintGroup>(info.order);
    ListGramWork.push_back(StoreGram);
    ListAutInfo.push_back(info);
#ifdef DEBUG_GENUS_ENUMERATION
    os << "GENUS: class " << result.ListGram.size() << ", |Aut|=" << info.order
       << ", mass " << result.accumulated_mass << " / " << TotalMass << "\n";
#endif
    return idx;
  }

  // Inserts the lattice if its class is not known yet; returns whether it
  // was new.
  bool insert(MyMatrix<T> const &GramMat) {
    return insert_index(GramMat).is_new;
  }

  // The class of a canonical Gram matrix (recognition Canonical), known
  // or added.
  GenusInsertion insert_canonical(MyMatrix<T> const &GramCan) {
    // One search of the map: the entry is created here and its index
    // filled in once the class is added.
    auto [iter, is_new] = MapCanonic.try_emplace(GramCan, 0);
    if (!is_new) {
      return {false, iter->second};
    }
    LatticeAutInfo<T, Tint, Tgroup> info =
        GetLatticeAutInfo<T, Tint, Tgroup>(iter->first, methods, os);
    iter->second = add(iter->first, info);
    return {true, iter->second};
  }

  // The class of a lattice of BV invariant bv (recognition Invariant), known
  // or added, see GenusMethods.
  GenusInsertion insert_with_bv(MyMatrix<T> const &GramMat,
                                LatticeBVInvariant<T> const &bv) {
    auto [iter, is_new] = MapBV.try_emplace(bv, 0);
    if (!is_new) {
      return {false, iter->second};
    }
    LatticeAutInfo<T, Tint, Tgroup> info =
        GetLatticeAutInfo<T, Tint, Tgroup>(GramMat, methods, os);
    iter->second = add(GramMat, info);
    return {true, iter->second};
  }

  // The class of a lattice, new or known, by the recognition of methods:
  // whether it is new and its index. The lattice need not be reduced: the
  // methods of LatticeMethods.h reduce their input.
  GenusInsertion insert_index(MyMatrix<T> const &GramMat) {
    if (methods.recognition == GenusRecognition::Canonical) {
      return insert_canonical(
          GenusCanonicalGram<T, Tint, Tgroup>(GramMat, methods.canonical, os));
    }
    if (methods.recognition == GenusRecognition::Invariant) {
      return insert_with_bv(GramMat,
                            LatticeBV<T, Tint>(GramMat, methods.bv, os));
    }
    // By isometry: bucket by the cheap invariant, then run the isometry
    // test against the same-invariant classes, with the automorphism
    // generators of the known class.
    std::vector<size_t> &bucket =
        methods.bucket == IsomorphismBucket::BV
            ? MapBucketBV[LatticeBV<T, Tint>(GramMat, methods.bv, os)]
            : MapInvariant[GenusIsoInvariant<T, Tint>(GramMat, os)];
    for (size_t idx : bucket) {
      std::vector<MyMatrix<T>> LM1{GramMat};
      std::vector<MyMatrix<T>> LM2{result.ListGram[idx]};
      bool is_isometric = LatticeIsometry<T, Tint, Tgroup>(
                            LM1, LM2, ListAutInfo[idx].ListGenMat,
                            methods.isomorphism, os)
                            .has_value();
      n_iso_test++;
      if (is_isometric) {
        n_iso_positive++;
#ifdef DEBUG_GENUS_ISO_STATS
        if (n_iso_positive % 100 == 0) {
          os << "GENUS_ISO: tests=" << n_iso_test
             << " positive=" << n_iso_positive << " ratio="
             << (UniversalScalarConversion<double, size_t>(n_iso_test) /
                 UniversalScalarConversion<double, size_t>(n_iso_positive))
             << "\n";
        }
#endif
        return {false, idx};
      }
    }
    LatticeAutInfo<T, Tint, Tgroup> info =
        GetLatticeAutInfo<T, Tint, Tgroup>(GramMat, methods, os);
    size_t idx_new = add(GramMat, info);
    bucket.push_back(idx_new);
    return {true, idx_new};
  }

  // The class of the lattice of basis A_in over an order (see
  // GenusOrderData), known or added.
  /*
    The canonical basis Ac of the lattice of basis A_in, its Gram matrix
    GramC = Ac B Ac^T and the matrix Ac W Ac^{-1} of the multiplication by
    the generator of the ring. Over the rationals the products are done
    over the integers, with A_in = A_r / m (one common denominator m): the
    Gram matrices are (X B X^T) / m^2, and Ac W Ac^{-1} = Ac_r W adj(Ac_r)
    / det(Ac_r) is free of m; without the normalization of a fraction at
    every operation, 11% of the enumeration of s5abm4 (rank 4 over
    Q(sqrt 5)) was in these products and the inverse over the field.
   */
  struct CanonicalBasisData {
    MyMatrix<T> A;
    MyMatrix<T> Ac;
    MyMatrix<T> GramC;
    MyMatrix<T> Wc;
    MyMatrix<Tint> Pc;
    std::vector<MyMatrix<T>> l_mat;
  };

  CanonicalBasisData canonical_basis_field(MyMatrix<T> const &A_in) {
    GenusOrderData<T, Tint> const &od = order_data->get();
    CanonicalBasisData cb;
    LLLreduction<T, Tint> rec = LLLreducedBasis<T, Tint>(
        A_in * od.B_T * A_in.transpose(), os);
    cb.A = UniversalMatrixConversion<T, Tint>(rec.Pmat) * A_in;
    cb.l_mat = OrderPairOfBasis(od.ring.get(), cb.A);
    cb.Pc = ComputeCanonicalFormMultiple<T, Tint, Tgroup>(cb.l_mat, os);
    cb.Ac = UniversalMatrixConversion<T, Tint>(cb.Pc) * cb.A;
    cb.GramC = cb.Ac * od.B_T * cb.Ac.transpose();
    cb.Wc = cb.Ac * od.W_T * Inverse(cb.Ac);
    return cb;
  }

  CanonicalBasisData canonical_basis(MyMatrix<T> const &A_in) {
    if constexpr (is_implementation_of_Q<T>::value) {
      using Tring = typename underlying_ring<T>::ring_type;
      GenusOrderData<T, Tint> const &od = order_data->get();
      CanonicalBasisData cb;
      FractionMatrixRing<T> fa = RemoveFractionMatrixPlusCoeffRing(A_in);
      MyMatrix<Tring> B_r = UniversalMatrixConversion<Tring, T>(od.B_T);
      T scale = fa.TheMult * fa.TheMult;
      auto gram_of = [&](MyMatrix<Tring> const &X) -> MyMatrix<T> {
        MyMatrix<Tring> P = X * B_r * X.transpose();
        return UniversalMatrixConversion<T, Tring>(P) / scale;
      };
      auto basis_of = [&](MyMatrix<Tring> const &X) -> MyMatrix<T> {
        return UniversalMatrixConversion<T, Tring>(X) / fa.TheMult;
      };
      LLLreduction<T, Tint> rec =
          LLLreducedBasis<T, Tint>(gram_of(fa.TheMat), os);
      MyMatrix<Tring> A_r =
          UniversalMatrixConversion<Tring, Tint>(rec.Pmat) * fa.TheMat;
      cb.A = basis_of(A_r);
      cb.l_mat = OrderPairOfBasis(od.ring.get(), cb.A);
      cb.Pc = ComputeCanonicalFormMultiple<T, Tint, Tgroup>(cb.l_mat, os);
      MyMatrix<Tring> Ac_r =
          UniversalMatrixConversion<Tring, Tint>(cb.Pc) * A_r;
      cb.Ac = basis_of(Ac_r);
      cb.GramC = gram_of(Ac_r);
      std::pair<MyMatrix<Tring>, Tring> adj = AdjugateDeterminant(Ac_r);
      MyMatrix<Tring> Wc_r =
          Ac_r * UniversalMatrixConversion<Tring, T>(od.W_T) * adj.first;
      cb.Wc = UniversalMatrixConversion<T, Tring>(Wc_r) /
              UniversalScalarConversion<T, Tring>(adj.second);
#ifdef SANITY_CHECK_GENUS_ENUMERATION
      CanonicalBasisData cb_f = canonical_basis_field(A_in);
      if (cb_f.A != cb.A || cb_f.Ac != cb.Ac || cb_f.GramC != cb.GramC ||
          cb_f.Wc != cb.Wc) {
        std::cerr << "GENUS: the canonical basis over the ring differs from "
                     "the one over the field\n";
        throw TerminalException{1};
      }
#endif
      return cb;
    } else {
      return canonical_basis_field(A_in);
    }
  }

  GenusInsertion insert_basis(MyMatrix<T> const &A_in) {
    GenusOrderData<T, Tint> const &od = order_data->get();
    CanonicalBasisData cb = canonical_basis(A_in);
    std::vector<MyMatrix<T>> const &l_mat = cb.l_mat;
    MyMatrix<T> Pc_T = UniversalMatrixConversion<T, Tint>(cb.Pc);
    MyMatrix<T> const &Ac = cb.Ac;
    MyMatrix<T> const &GramC = cb.GramC;
    auto [iter, is_new] =
        MapCanonicPair.try_emplace(CanonicPair{GramC, cb.Wc}, 0);
    if (!is_new) {
      return {false, iter->second};
    }
    IntAutomorphismGroup<Tint, Tgroup> aut =
        ArithmeticAutomorphismGroupMultiple<T, Tint, Tgroup>(l_mat, os);
    LatticeAutInfo<T, Tint, Tgroup> info;
    info.order = aut.order;
    // the generators on the coordinates of Ac
    MyMatrix<T> Pc_inv = Inverse(Pc_T);
    for (auto const &g : aut.ListGen) {
      MyMatrix<T> gc = Pc_T * UniversalMatrixConversion<T, Tint>(g) * Pc_inv;
      info.ListGenMat.push_back(UniversalMatrixConversion<Tint, T>(gc));
    }
    if (od.f_check_class) {
      od.f_check_class(OrderLatticeOfBasis(od.ord.get(), od.ring.get(), Ac));
    }
    iter->second = add(GramC, info, Ac);
    return {true, iter->second};
  }

  // The next prime of the iterate and random_walk schedules: the prime
  // after the last one for the Z-lattices; over an order the next neighbor
  // prime (its rational prime is returned), nothing when there is none.
  std::optional<Tint> next_prime() {
    std::vector<Tint> const &l_used = result.ListPrimeUsed;
    if (order_data) {
      return order_data->get().schedule.ell_of(l_used.size());
    }
    return l_used.empty() ? Tint(2) : NextPrimeAfter(l_used.back());
  }

  // Whether the Hecke bookkeeping is done at the i-th prime: not at a split
  // prime of an order (see GenusOrderData).
  bool hecke_at(size_t i_prime) const {
    if (!hecke) {
      return false;
    }
    return !order_data || order_data->get().schedule.l_np[i_prime].P.type !=
                              PrimeIdealType::Split;
  }

  // The class of the lattice of basis A_in over an order, with a random
  // line at the first neighbor prime: the insertions of its neighbors, none
  // when the line has none.
  template <typename Tengine>
  std::vector<GenusInsertion> random_order_neighbors(size_t pos,
                                                     Tengine &engine) {
    GenusOrderData<T, Tint> const &od = order_data->get();
    ExpansionSite site;
    site.A = ListBasisWork[pos];
    site.L = OrderLatticeOfBasis(od.ord.get(), od.ring.get(), site.A);
    site.ls = OrderLineSpaceOf(*site.L, od.schedule.l_np[0].C);
    size_t idx = random_index(engine, site.ls->n_line());
    std::vector<GenusInsertion> l_ins;
    for (auto const &A_n : site_neighbors(site, 0, idx)) {
      l_ins.push_back(insert_basis(A_n));
      if (is_finished()) {
        break;
      }
    }
    return l_ins;
  }

  /*
    The lines of the class pos at the i-th prime p, one per orbit of its
    automorphism group (with the random generators of
    orbit_random_generators when random_gens), and what their neighbors
    need: for a Z-lattice its Gram matrix and p, for a lattice over an
    order the lattice, its basis and its line space at the i-th neighbor
    prime.
   */
  struct ExpansionSite {
    ProjectiveLineSelection sel;
    T_small_prime p_u = 0;
    MyMatrix<Tint> G_int;
    MyMatrix<T> A;
    std::optional<OrderLattice<T, Tint>> L;
    std::optional<OrderLineSpace> ls;
  };

  ExpansionSite get_site(size_t pos, Tint const &p, size_t i_prime,
                         bool random_gens) {
    ExpansionSite site;
    std::vector<MyMatrix<Tint>> const &ListGenMat = ListAutInfo[pos].ListGenMat;
    if (order_data) {
      site.A = ListBasisWork[pos];
      site.L = OrderLatticeOfBasis(order_data->get().ord.get(),
                                   order_data->get().ring.get(), site.A);
      site.ls = OrderLineSpaceOf(*site.L, order_data->get().schedule.l_np[i_prime].C);
      site.sel = LineSpaceOrbitRepresentatives(*site.ls, ListGenMat);
      return site;
    }
    site.p_u = UniversalScalarConversion<T_small_prime, Tint>(p);
    site.G_int = UniversalMatrixConversion<Tint, T>(ListGramWork[pos]);
    // at p = 2, the orbits of the points that give a neighbor only, where
    // the bitmask code of the orbits runs (n <= 31)
    std::optional<std::vector<uint64_t>> subset;
    if (site.p_u == 2 && n <= 31) {
      subset = GenusNeighborMasksP2(site.G_int);
    }
    std::optional<std::reference_wrapper<std::vector<uint64_t> const>>
        subset_ref;
    if (subset) {
      subset_ref = std::cref(*subset);
    }
    site.sel = random_gens
                   ? ProjectiveLineOrbitRepresentatives<Tint>(
                         n, site.p_u, ListGenMat,
                         methods.orbit_random_generators, std::ref(orbit_rng),
                         subset_ref)
                   : ProjectiveLineOrbitRepresentatives<Tint>(
                         n, site.p_u, ListGenMat, 0, {}, subset_ref);
    return site;
  }

  // The neighbors of the line idx of a site over an order, as bases in the
  // realified space, checked by f_check_neighbor when it is set.
  std::vector<MyMatrix<T>> site_neighbors(ExpansionSite const &site,
                                          size_t i_prime, size_t idx) {
    GenusOrderData<T, Tint> const &od = order_data->get();
    std::vector<MyMatrix<T>> l_A;
    for (auto const &Bn :
         OrderLatticeNeighbors(*site.L, od.schedule.l_np[i_prime],
                               site.ls->template line_vector<Tint>(idx))) {
      MyMatrix<T> A_n = Bn * site.A;
      if (od.f_check_neighbor) {
        od.f_check_neighbor(*site.L, OrderLatticeOfBasis(od.ord.get(), od.ring.get(), A_n),
                            od.schedule.l_above[i_prime]);
      }
      l_A.push_back(std::move(A_n));
    }
    return l_A;
  }

  // The number of points of a site giving a neighbor, from the orbits of
  // its automorphism group: the lines with a neighbor for a Z-lattice, the
  // pairs (line, neighbor) over an order (see GenusOrderData).
  size_t count_points(ExpansionSite const &site, size_t i_prime) {
    size_t n_point = 0;
    for (size_t i_orbit = 0; i_orbit < site.sel.size(); i_orbit++) {
      size_t n_here = 0;
      if (order_data) {
        n_here = OrderLatticeNeighbors(*site.L,
                                       order_data->get().schedule.l_np[i_prime],
                                       site.ls->template line_vector<Tint>(site.sel.at(i_orbit)))
                     .size();
      } else {
        ModVector eLine = ProjectiveLineOfIndex(n, site.p_u, site.sel.at(i_orbit));
        if (GenusNeighborLineData(site.G_int, eLine, site.p_u)) {
          n_here = 1;
        }
      }
      n_point += n_here * site.sel.orbit_size(i_orbit);
    }
    return n_point;
  }

  // The number of points giving a neighbor at the i-th prime p, the same
  // for all the classes; computed on the class pos the first time.
  size_t n_point_genus(size_t pos, Tint const &p, size_t i_prime) {
    if (hecke_npoint.size() <= i_prime) {
      hecke_npoint.resize(i_prime + 1);
    }
    if (!hecke_npoint[i_prime]) {
      ExpansionSite site = get_site(pos, p, i_prime, false);
      hecke_npoint[i_prime] = count_points(site, i_prime);
    }
    return *hecke_npoint[i_prime];
  }

  // The Hecke deficit of the class pos at p: its points giving a neighbor
  // that the classes expanded at p do not account for.
  Tmass deficit(size_t pos, Tint const &p, size_t i_prime) {
    size_t n_point = n_point_genus(pos, p, i_prime);
    Tmass in(0);
    if (hecke_in.size() > i_prime && hecke_in[i_prime].size() > pos) {
      in = hecke_in[i_prime][pos];
    }
    Tmass order_mass =
        UniversalScalarConversion<Tmass, TintGroup>(result.ListAutOrder[pos]);
    return GenusCountAs<Tmass>(n_point) - in * order_mass;
  }

  // The class to expand next among the unexpanded ones at the i-th prime p,
  // which are listed in increasing order, by the order (see
  // GenusExpansionOrder).
  size_t pick(std::vector<size_t> const &unexpanded, Tint const &p,
              size_t i_prime) {
    GenusExpansionOrder kind = order.order;
    if (kind == GenusExpansionOrder::Mixed) {
      size_t period = UniversalScalarConversion<size_t, int>(
          order.mixed_deficit + order.mixed_aut);
      kind = (n_pick % period <
              UniversalScalarConversion<size_t, int>(order.mixed_deficit))
                 ? GenusExpansionOrder::Deficit
                 : GenusExpansionOrder::Aut;
    }
    n_pick++;
    if (kind == GenusExpansionOrder::Deficit && !hecke_at(i_prime)) {
      kind = GenusExpansionOrder::Aut;
    }
    if (kind == GenusExpansionOrder::Creation) {
      return unexpanded[0];
    }
    size_t best = unexpanded[0];
    if (kind == GenusExpansionOrder::Aut) {
      for (size_t i = 1; i < unexpanded.size(); i++) {
        size_t pos = unexpanded[i];
        if (result.ListAutOrder[pos] > result.ListAutOrder[best]) {
          best = pos;
        }
      }
      return best;
    }
    Tmass best_def = deficit(best, p, i_prime);
    for (size_t i = 1; i < unexpanded.size(); i++) {
      size_t pos = unexpanded[i];
      Tmass def = deficit(pos, p, i_prime);
      if (def > best_def ||
          (def == best_def &&
           result.ListAutOrder[pos] > result.ListAutOrder[best])) {
        best = pos;
        best_def = def;
      }
    }
    return best;
  }

  // Expands one known class at one prime: the orbits of projective points,
  // the neighbor of each representative, insertion of the new classes.
  // Stops early when the mass closes. i_prime is the index of p in
  // result.ListPrimeUsed, for the count of the new classes. f_new is called
  // on the index of every new class, as soon as it is inserted.
  void expand_at(size_t pos, Tint const &p, size_t i_prime) {
    expand_at(pos, p, i_prime, [](size_t) -> void {});
  }

  template <typename Fnew>
  void expand_at(size_t pos, Tint const &p, size_t i_prime, Fnew f_new) {
#ifdef TIMINGS_GENUS_ENUMERATION
    MicrosecondTime time_orb;
#endif
    ExpansionSite site = get_site(pos, p, i_prime, true);
    // the lines and the neighbors are in residues modulo p
    T_small_prime p_u = site.p_u;
    MyMatrix<Tint> const &G_int = site.G_int;
    ProjectiveLineSelection const &ListRepr = site.sel;
    bool hecke_p = hecke_at(i_prime);
#ifdef TIMINGS_GENUS_ENUMERATION
    os << "|GENUS: ProjectiveLineOrbits|=" << time_orb << "\n";
#endif
#ifdef DEBUG_GENUS_ENUMERATION
    os << "GENUS: lattice " << (pos + 1) << " has " << ListRepr.size()
       << " orbits of projective points at p=" << p << "\n";
#endif
    result.n_expansion++;
    Tmass order_mass =
        UniversalScalarConversion<Tmass, TintGroup>(result.ListAutOrder[pos]);
    [[maybe_unused]] bool would_skip = false;
    if (hecke_p) {
      if (hecke_in.size() <= i_prime) {
        hecke_in.resize(i_prime + 1);
      }
      hecke_in[i_prime].resize(ListGramWork.size(), Tmass(0));
      // the points of the lattice that give a neighbor
      size_t n_point = n_point_genus(pos, p, i_prime);
#ifdef SANITY_CHECK_GENUS_ENUMERATION
      size_t n_point_here = count_points(site, i_prime);
      if (n_point_here != n_point) {
        std::cerr << "GENUS: lattice " << (pos + 1) << " has " << n_point_here
                  << " points giving a neighbor at p=" << p
                  << " against " << n_point << " for the genus\n";
        throw TerminalException{1};
      }
#endif
      Tmass accounted = hecke_in[i_prime][pos] * order_mass;
      Tmass n_point_mass = GenusCountAs<Tmass>(n_point);
#ifdef SANITY_CHECK_GENUS_ENUMERATION
      if (accounted > n_point_mass) {
        std::cerr << "GENUS: the expanded classes account for " << accounted
                  << " neighbors of lattice " << (pos + 1) << " at p=" << p
                  << " which has only " << n_point << "\n";
        throw TerminalException{1};
      }
#endif
      if (accounted == n_point_mass) {
#ifdef DEBUG_GENUS_ENUMERATION
        os << "GENUS: lattice " << (pos + 1) << " skipped at p=" << p
           << ", its " << n_point << " neighbors are all expanded classes\n";
#endif
#ifdef SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE
        // the expansion is done anyway, and checked below
        would_skip = true;
#else
        result.n_expansion_skipped++;
        n_class_expanded[p]++;
        return;
#endif
      }
    }
    // the row T(pos, .) of the expansion, for the bookkeeping
    std::unordered_map<size_t, size_t> row;
    // the representatives are indices; the line vectors are instantiated
    // one at a time, so nothing of the size of the projective space exists
    auto record = [&](GenusInsertion const &ins, size_t i_orbit) -> void {
      if (hecke_p) {
        row[ins.index] += ListRepr.orbit_size(i_orbit);
      }
      if (ins.is_new) {
        result.ListNewClassPerPrime[i_prime]++;
        f_new(ins.index);
      }
    };
    for (size_t i_orbit = 0; i_orbit < ListRepr.size(); i_orbit++) {
#ifdef DEBUG_GENUS_ENUMERATION
      os << "GENUS: lattice " << (pos + 1) << " orbit " << (i_orbit + 1)
         << " / " << ListRepr.size() << "\n";
#endif
      if (order_data) {
        for (auto const &A_n :
             site_neighbors(site, i_prime, ListRepr.at(i_orbit))) {
          result.n_neighbor_full++;
          record(insert_basis(A_n), i_orbit);
          if (is_finished()) {
            return;
          }
        }
        continue;
      }
      ModVector eLine = ProjectiveLineOfIndex(n, p_u, ListRepr.at(i_orbit));
      std::optional<MyMatrix<T>> opt =
          GenusNeighbor<T, Tint>(G_int, eLine, p_u, os);
      if (opt) {
#ifdef DEBUG_GENUS_ENUMERATION
        os << "GENUS:   neighbor built, testing against known classes\n";
#endif
#ifdef TRACK_INFO_GENUS_ENUMERATION
        // With GENUS_NEIGHBOUR_DUMP set, the Gram matrix of every neighbor
        // is written to that file before it is canonicalized, each write
        // replacing the last. When a canonicalization dies (time, memory),
        // the file holds the Gram matrix that killed it, which is otherwise
        // unrecoverable: the neighbor is a function of the whole run state.
        static const char *dump_file = std::getenv("GENUS_NEIGHBOUR_DUMP");
        if (dump_file) {
          WriteMatrixFile(std::string(dump_file), *opt);
        }
#endif
        result.n_neighbor_full++;
        // In the distributed enumeration a neighbor owned by another node
        // is sent to it, with its Hecke contribution, and gives no result
        // here.
        std::optional<GenusInsertion> opt_ins =
            f_route ? f_route(*opt, pos, i_prime, ListRepr.orbit_size(i_orbit))
                    : std::optional<GenusInsertion>(insert_index(*opt));
        if (opt_ins) {
          record(*opt_ins, i_orbit);
        }
        if (is_finished()) {
          return;
        }
      }
    }
    if (hecke_p) {
      std::vector<Tmass> &vin = hecke_in[i_prime];
      vin.resize(ListGramWork.size(), Tmass(0));
      for (auto &kv : row) {
        if (kv.first != pos) {
          vin[kv.first] += GenusCountAs<Tmass>(kv.second) / order_mass;
        }
      }
#ifdef SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE
      std::cerr << "GENUS: SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE, the Hecke "
                   "identity for lattice "
                << (pos + 1) << " at p=" << p << "\n";
      if (hecke_row.size() <= i_prime) {
        hecke_row.resize(i_prime + 1);
      }
      auto &rows = hecke_row[i_prime];
      auto get = [](std::unordered_map<size_t, size_t> const &m,
                    size_t k) -> size_t {
        auto iter = m.find(k);
        return iter == m.end() ? 0 : iter->second;
      };
      for (auto &kv : rows) {
        size_t other = kv.first;
        Tmass order_other = UniversalScalarConversion<Tmass, TintGroup>(
            result.ListAutOrder[other]);
        Tmass lhs = GenusCountAs<Tmass>(get(row, other)) / order_mass;
        Tmass rhs = GenusCountAs<Tmass>(get(kv.second, pos)) / order_other;
        if (lhs != rhs) {
          std::cerr << "GENUS: Hecke identity fails between lattices "
                    << (pos + 1) << " and " << (other + 1) << " at p=" << p
                    << ": T=" << get(row, other) << " |Aut|=" << order_mass
                    << " against T=" << get(kv.second, pos)
                    << " |Aut|=" << order_other << "\n";
          throw TerminalException{1};
        }
      }
      if (would_skip) {
        for (auto &kv : row) {
          if (kv.first != pos && rows.count(kv.first) == 0) {
            std::cerr << "GENUS: lattice " << (pos + 1) << " would have been "
                      << "skipped at p=" << p << " but has the unexpanded "
                      << "neighbor " << (kv.first + 1) << "\n";
            throw TerminalException{1};
          }
        }
        result.n_expansion_skipped++;
      }
      rows[pos] = row;
      std::cerr << "GENUS: SANITY_CHECK_GENUS_ENUMERATION_EXTENSIVE, done\n";
#endif
    }
    n_class_expanded[p]++;
  }
};

/*
  The schedules with several primes work at the first prime in play that
  has an unexpanded class: is_expanded[i][pos] tells whether the class pos
  has been expanded at the i-th prime in play, the n_class classes known
  (those found since the last call are marked unexpanded). Returns the
  index of that prime, with its unexpanded classes in unexpanded, in
  increasing order, or is_expanded.size() when every class has been
  expanded at every prime in play.
 */
inline size_t
GenusFirstUnexpandedPrime(std::vector<std::vector<bool>> &is_expanded,
                          size_t n_class, std::vector<size_t> &unexpanded) {
  unexpanded.clear();
  for (size_t i = 0; i < is_expanded.size(); i++) {
    is_expanded[i].resize(n_class, false);
    for (size_t pos = 0; pos < n_class; pos++) {
      if (!is_expanded[i][pos]) {
        unexpanded.push_back(pos);
      }
    }
    if (!unexpanded.empty()) {
      return i;
    }
  }
  return is_expanded.size();
}

/*
  The out_prime schedule: see NeighborStrategy. Every known class, in
  the order of GenusExpansionOrder, is expanded at
  the one prime until the mass closes.
 */
template <typename T, typename Tint, typename Tgroup>
void GenusEnumerationOutPrime(GenusEnumerationState<T, Tint, Tgroup> &state,
                              Tint const &prime) {
  auto &result = state.result;
  result.ListPrimeUsed.push_back(prime);
  result.ListNewClassPerPrime.push_back(0);
  std::vector<bool> is_expanded;
  while (!state.is_finished()) {
    size_t n_class = state.ListGramWork.size();
    is_expanded.resize(n_class, false);
    std::vector<size_t> unexpanded;
    for (size_t pos = 0; pos < n_class; pos++) {
      if (!is_expanded[pos]) {
        unexpanded.push_back(pos);
      }
    }
    if (unexpanded.empty()) {
      break;
    }
    size_t pos = state.pick(unexpanded, prime, 0);
    is_expanded[pos] = true;
    state.expand_at(pos, prime, 0);
  }
}

/*
  The iterate schedule: see NeighborStrategy. ListPrimeUsed holds the
  primes in play in increasing order; is_expanded[i][pos] tells whether the
  class pos has been expanded at ListPrimeUsed[i]. At a prime the classes go
  in the order of GenusExpansionOrder.
  The invariant exits: the mass closes (complete), or the accumulated
  mass passes the target (impossible for genuine neighbors, so it
  would witness a programming error and stops the run as incomplete
  rather than spinning), or NumberProjectiveLines overflows at an
  absurd prime (an exception, equally a witness that something is
  wrong with the genus data).
 */
template <typename T, typename Tint, typename Tgroup>
void GenusEnumerationIterate(GenusEnumerationState<T, Tint, Tgroup> &state) {
  auto &result = state.result;
  std::vector<Tint> &ListPrimeUsed = result.ListPrimeUsed;
  std::vector<std::vector<bool>> is_expanded;
  while (!state.is_finished()) {
    if (state.is_mass_exceeded()) {
      break;
    }
    size_t n_class = state.ListGramWork.size();
    std::vector<size_t> unexpanded;
    size_t i_work = GenusFirstUnexpandedPrime(is_expanded, n_class, unexpanded);
    if (i_work == ListPrimeUsed.size()) {
      std::optional<Tint> opt_p = state.next_prime();
      if (!opt_p) {
        break;
      }
      Tint p_new = *opt_p;
      ListPrimeUsed.push_back(p_new);
      result.ListNewClassPerPrime.push_back(0);
      is_expanded.push_back(std::vector<bool>(n_class, false));
#ifdef DEBUG_GENUS_ENUMERATION
      state.os << "GENUS: iterate strategy brings in prime " << p_new << "\n";
#endif
      continue;
    }
    Tint p = ListPrimeUsed[i_work];
    size_t pos = state.pick(unexpanded, p, i_work);
    is_expanded[i_work][pos] = true;
    state.expand_at(pos, p, i_work);
  }
}

/*
  A random line mod p for a p-neighbor of the integral Gram matrix G_int: at
  p = 2 a uniform projective line, most of them giving a neighbor; at an odd
  prime an isotropic point, by rejection: about p draws of O(n^2) each,
  nothing next to the canonical form of the neighbor, and exactly uniform
  over the isotropic points. A form without isotropic point mod p (rank
  <= 2) gives nothing after 64 p tries.
 */
template <typename Tint, typename Tengine>
std::optional<ModVector> GenusRandomNeighborLine(MyMatrix<Tint> const &G_int,
                                                 T_small_prime p,
                                                 Tengine &engine) {
  int n = G_int.rows();
  if (p == 2) {
    return ProjectiveLineOfIndex(
        n, 2, random_index(engine, NumberProjectiveLines(n, 2)));
  }
  // about p draws: such a p is far below the bound under which the sums of a
  // residue and a product of two of them are in 64 bits
  if (p >= (T_small_prime(1) << 31)) {
    std::cerr << "GENUS: no random isotropic lines for p=" << p
              << " beyond 2^31\n";
    throw TerminalException{1};
  }
  ModVector G_mod = FlattenModMatrix(ModMatrixOfMatrix(G_int, p));
  ModVector v(n);
  // about one draw in p is isotropic when the form has isotropic points,
  // so that 64 p draws all miss them with a probability about e^{-64}
  T_small_prime const max_try = 64 * p;
  for (T_small_prime i_try = 0; i_try < max_try; i_try++) {
    bool is_zero = true;
    for (int i = 0; i < n; i++) {
      v[i] = random_index(engine, p);
      if (v[i] != 0) {
        is_zero = false;
      }
    }
    if (is_zero) {
      continue;
    }
    T_residue q = 0;
    for (int i = 0; i < n; i++) {
      T_residue row = 0;
      for (int j = 0; j < n; j++) {
        row = (row + G_mod[i * n + j] * v[j]) % p;
      }
      q = (q + row * v[i]) % p;
    }
    if (q == 0) {
      return v;
    }
  }
  return {};
}

// The smallest b with g < 2^b, for a class with |Aut| = g: the scale of the
// number of known classes the random walk must hit from that class before
// it counts as treated.
template <typename TintGroup>
size_t GenusRandomWalkLogOrder(TintGroup const &order) {
  size_t b = 0;
  TintGroup pow(1);
  while (pow <= order) {
    pow *= 2;
    b++;
  }
  return b;
}

/*
  The primes of the random walk with walk_prime_max > 2, for a genus of
  determinant det: those of [walk_prime_min, walk_prime_max] not dividing
  2 det. Empty when there is none, which ReadGenusEnumerationInput rejects.
 */
template <typename T, typename Tint>
std::vector<Tint> GenusWalkPrimes(T const &det,
                                  GenusRandomWalkOptions<Tint> const &rw) {
  std::vector<Tint> res;
  Tint p_before(2);
  if (rw.walk_prime_min > Tint(3)) {
    p_before = rw.walk_prime_min - Tint(1);
  }
  for (Tint p = NextPrimeAfter(p_before); p <= rw.walk_prime_max; p = NextPrimeAfter(p)) {
    if (ResInt(det, UniversalScalarConversion<T, Tint>(p)) != T(0)) {
      res.push_back(p);
    }
  }
  return res;
}

/*
  The random_walk schedule: see NeighborStrategy. The classes waiting for
  their random walk are in pending, the full expansion is scheduled as in
  GenusEnumerationIterate except that, at a given prime, the unexpanded class
  with the largest |Aut| goes first. A class found by either phase is put in
  pending and the random walks are run before the full expansion goes on.
 */
template <typename T, typename Tint, typename Tgroup>
void GenusEnumerationRandomWalk(GenusEnumerationState<T, Tint, Tgroup> &state,
                                GenusRandomWalkOptions<Tint> const &rw) {
  auto &result = state.result;
  std::mt19937_64 engine(rw.seed);
  // The primes of the walk. At p = 2 the lines are drawn uniformly and most
  // of them give a neighbor; at an odd prime only about one line in p is
  // isotropic, so the isotropic ones are drawn directly.
  // Over an order the walk is at the first neighbor prime
  // (random_order_neighbors), and walk_primes is not used.
  std::vector<T_small_prime> walk_primes;
  if (state.order_data) {
    if (!state.order_data->get().schedule.ell_of(0)) {
      return;
    }
  } else if (rw.walk_prime_max <= Tint(2)) {
    walk_primes.push_back(2);
  } else {
    // the residue arithmetic of the draws starts here
    for (Tint const &p :
         GenusWalkPrimes<T, Tint>(DeterminantMat(state.ListGramWork[0]), rw)) {
      walk_primes.push_back(UniversalScalarConversion<T_small_prime, Tint>(p));
    }
  }
#ifdef SANITY_CHECK_GENUS_ENUMERATION
  if (walk_primes.empty() && !state.order_data) {
    std::cerr << "GENUS: no prime of [" << rw.walk_prime_min << ", "
              << rw.walk_prime_max << "] for the random walk does not divide "
              << "2 det, which ReadGenusEnumerationInput checks\n";
    throw TerminalException{1};
  }
#endif
  auto draw_line = [&](MyMatrix<Tint> const &G_int,
                       T_small_prime p) -> std::optional<ModVector> {
    return GenusRandomNeighborLine(G_int, p, engine);
  };
  // The position, among the indices in vec, of the class of largest |Aut|,
  // the first discovered among the ties.
  auto get_max_aut = [&](std::vector<size_t> const &vec) -> size_t {
    size_t i_best = 0;
    for (size_t i = 1; i < vec.size(); i++) {
      if (result.ListAutOrder[vec[i]] > result.ListAutOrder[vec[i_best]]) {
        i_best = i;
      }
    }
    return i_best;
  };
  std::vector<size_t> pending;
  auto random_walk = [&](size_t pos) -> void {
    result.n_walk++;
    MyMatrix<Tint> G_int =
        state.order_data
            ? MyMatrix<Tint>()
            : UniversalMatrixConversion<Tint, T>(state.ListGramWork[pos]);
    size_t log_order = GenusRandomWalkLogOrder(result.ListAutOrder[pos]);
    // a heuristic count, not an exact quantity: hits_factor is a double
    size_t bound = std::max(
        size_t(1),
        UniversalScalarConversion<size_t, double>(std::ceil(
            rw.hits_factor * UniversalScalarConversion<double, size_t>(log_order))));
    size_t max_failed = rw.failed_draws_factor * log_order;
    size_t n_hit = 0;
    size_t n_failed = 0;
    while (n_hit < bound && n_failed < max_failed) {
      if (state.order_data) {
        std::vector<GenusInsertion> l_ins =
            state.random_order_neighbors(pos, engine);
        if (l_ins.empty()) {
          n_failed++;
          continue;
        }
        for (auto const &ins : l_ins) {
          result.n_neighbor_random++;
          if (ins.is_new) {
            result.n_new_random++;
            pending.push_back(ins.index);
          } else {
            n_hit++;
          }
        }
        if (state.is_finished()) {
          return;
        }
        continue;
      }
      // with one prime no draw, so that the p = 2 walk keeps its sequence
      T_small_prime p =
          (walk_primes.size() == 1)
              ? walk_primes[0]
              : walk_primes[random_index(engine, walk_primes.size())];
      std::optional<ModVector> opt_line = draw_line(G_int, p);
      if (!opt_line) {
        n_failed++;
        continue;
      }
      std::optional<MyMatrix<T>> opt =
          GenusNeighbor<T, Tint>(G_int, *opt_line, p, state.os);
      if (!opt) {
        n_failed++;
        continue;
      }
      result.n_neighbor_random++;
      if (state.insert(*opt)) {
        result.n_new_random++;
        pending.push_back(state.ListGramWork.size() - 1);
        if (state.is_finished()) {
          return;
        }
      } else {
        n_hit++;
      }
    }
#ifdef DEBUG_GENUS_ENUMERATION
    state.os << "GENUS: random walk on lattice " << (pos + 1) << " |Aut|="
             << result.ListAutOrder[pos] << " bound=" << bound
             << " failed=" << n_failed
             << " hits=" << n_hit << "\n";
#endif
  };
  auto run_pending = [&]() -> void {
    while (!pending.empty() && !state.is_finished()) {
      size_t i_best = get_max_aut(pending);
      size_t pos = pending[i_best];
      pending.erase(pending.begin() + i_best);
      random_walk(pos);
    }
  };
  for (size_t pos = 0; pos < state.ListGramWork.size(); pos++) {
    pending.push_back(pos);
  }
  run_pending();
  if (state.is_finished()) {
    result.closed_in_random_walk = state.is_mass_closed();
    return;
  }
#ifdef DEBUG_GENUS_ENUMERATION
  state.os << "GENUS: random walk phase over with "
           << state.ListGramWork.size() << " classes, full expansion\n";
#endif
  // The full expansion: is_expanded[i][pos] tells whether the class pos has
  // been expanded at ListPrimeUsed[i].
  std::vector<Tint> &ListPrimeUsed = result.ListPrimeUsed;
  std::vector<std::vector<bool>> is_expanded;
  while (!state.is_finished()) {
    if (state.is_mass_exceeded()) {
      break;
    }
    size_t n_class = state.ListGramWork.size();
    std::vector<size_t> unexpanded;
    size_t i_work = GenusFirstUnexpandedPrime(is_expanded, n_class, unexpanded);
    if (i_work == ListPrimeUsed.size()) {
      std::optional<Tint> opt_p = state.next_prime();
      if (!opt_p) {
        break;
      }
      Tint p_new = *opt_p;
      ListPrimeUsed.push_back(p_new);
      result.ListNewClassPerPrime.push_back(0);
      is_expanded.push_back(std::vector<bool>(n_class, false));
#ifdef DEBUG_GENUS_ENUMERATION
      state.os << "GENUS: random walk strategy brings in prime " << p_new
               << "\n";
#endif
      continue;
    }
    size_t pos = state.pick(unexpanded, ListPrimeUsed[i_work], i_work);
    is_expanded[i_work][pos] = true;
    // A new class found by the expansion gets its random walk at once,
    // before the expansion goes on.
    state.expand_at(pos, ListPrimeUsed[i_work], i_work,
                    [&](size_t idx) -> void {
                      pending.push_back(idx);
                      run_pending();
                    });
  }
}

/*
  The two_plus_jumps schedule: see NeighborStrategy. The primes in play
  are ListPrimeUsed, 2 first, then the jump primes, then further primes; at
  each step the first prime with an unexpanded class is worked on, so 2 has
  priority. When every class is expanded at every prime in play and the mass
  is open, one round of jumps is made before a new prime comes in, unless
  no new class has appeared since the last round, which found nothing.
 */
template <typename T, typename Tint, typename Tgroup>
void GenusEnumerationTwoPlusJumps(
    GenusEnumerationState<T, Tint, Tgroup> &state,
    GenusRandomWalkOptions<Tint> const &rw) {
  auto &result = state.result;
  std::mt19937_64 engine(rw.seed);
  // the primes of the jumps: the odd primes up to the largest jump prime
  Tint p_max_jump(3);
  for (Tint const &p : rw.jump_primes) {
    p_max_jump = std::max(p_max_jump, p);
  }
  std::vector<T_small_prime> jump_draw_primes;
  for (Tint p(3); p <= p_max_jump; p = NextPrimeAfter(p)) {
    jump_draw_primes.push_back(UniversalScalarConversion<T_small_prime, Tint>(p));
  }
  // the primes of the full expansions, in their order of entry
  std::vector<Tint> ListPrimeOrder{Tint(2)};
  for (Tint const &p : rw.jump_primes) {
    if (std::find(ListPrimeOrder.begin(), ListPrimeOrder.end(), p) ==
        ListPrimeOrder.end()) {
      ListPrimeOrder.push_back(p);
    }
  }
  std::vector<Tint> &ListPrimeUsed = result.ListPrimeUsed;
  std::vector<std::vector<bool>> is_expanded;
  auto bring_in_prime = [&]() -> void {
    Tint p_new;
    if (ListPrimeUsed.size() < ListPrimeOrder.size()) {
      p_new = ListPrimeOrder[ListPrimeUsed.size()];
    } else {
      Tint p_last = *std::max_element(ListPrimeUsed.begin(), ListPrimeUsed.end());
      p_new = NextPrimeAfter(p_last);
    }
    ListPrimeUsed.push_back(p_new);
    result.ListNewClassPerPrime.push_back(0);
    is_expanded.push_back(std::vector<bool>(state.ListGramWork.size(), false));
#ifdef DEBUG_GENUS_ENUMERATION
    state.os << "GENUS: two_plus_jumps brings in prime " << p_new << "\n";
#endif
  };
  // A round of jumps: whether it found a new class.
  auto jump_round = [&]() -> bool {
    result.n_walk++;
    for (size_t i_draw = 0; i_draw < rw.jump_draws; i_draw++) {
      size_t pos = random_index(engine, state.ListGramWork.size());
      T_small_prime p =
          jump_draw_primes[random_index(engine, jump_draw_primes.size())];
      MyMatrix<Tint> G_int =
          UniversalMatrixConversion<Tint, T>(state.ListGramWork[pos]);
      std::optional<ModVector> opt_line =
          GenusRandomNeighborLine(G_int, p, engine);
      if (!opt_line) {
        continue;
      }
      std::optional<MyMatrix<T>> opt =
          GenusNeighbor<T, Tint>(G_int, *opt_line, p, state.os);
      if (!opt) {
        continue;
      }
      result.n_neighbor_random++;
      if (state.insert(*opt)) {
        result.n_new_random++;
#ifdef DEBUG_GENUS_ENUMERATION
        state.os << "GENUS: a jump at p=" << p << " from lattice " << (pos + 1)
                 << " found a new class after " << (i_draw + 1) << " draws\n";
#endif
        return true;
      }
    }
    return false;
  };
  bring_in_prime();
  bool jump_due = true;
  while (!state.is_finished()) {
    if (state.is_mass_exceeded()) {
      break;
    }
    size_t n_class = state.ListGramWork.size();
    std::vector<size_t> unexpanded;
    size_t i_work = GenusFirstUnexpandedPrime(is_expanded, n_class, unexpanded);
    if (i_work == ListPrimeUsed.size()) {
      // every class expanded at every prime in play
      if (jump_due) {
        jump_due = false;
        if (jump_round()) {
          jump_due = true;
          continue;
        }
      }
      bring_in_prime();
      continue;
    }
    Tint p = ListPrimeUsed[i_work];
    size_t pos = state.pick(unexpanded, p, i_work);
    is_expanded[i_work][pos] = true;
    state.expand_at(pos, p, i_work,
                    [&](size_t) -> void { jump_due = true; });
  }
}

/*
  The enumeration itself. Starts from the seed lattices, forms p-neighbors
  on the schedule of the strategy, keeps the new ones (recognized either by
  canonical form or by the isomorphism strategy), and stops when the
  accumulated mass reaches the target, or as told by stop.
 */
template <typename T, typename Tint, typename Tgroup>
GenusEnumerationResult<T, Tint, Tgroup>
GenusEnumeration(std::vector<MyMatrix<T>> const &ListSeed,
                 typename GenusEnumerationResult<T, Tint, Tgroup>::Tmass const
                     &TotalMass,
                 Tint const &prime, GenusMethods const &methods,
                 NeighborStrategy strategy,
                 GenusRandomWalkOptions<Tint> const &rw, bool hecke,
                 GenusOrderOptions const &order, GenusStopOptions<Tint> const &stop,
                 int max_runtime_second, std::ostream &os) {
#ifdef TIMINGS_GENUS_ENUMERATION
  MicrosecondTime time_total;
#endif
  int n = ListSeed[0].rows();
  GenusEnumerationState<T, Tint, Tgroup> state(n, methods, TotalMass, hecke,
                                               order, os);
  state.max_runtime_second = max_runtime_second;
  state.stop = stop;
  state.result.use_mass = stop.use_mass;
  for (auto &eSeed : ListSeed) {
    if (state.is_finished()) {
      break;
    }
    (void)state.insert(eSeed);
  }
  if (strategy == NeighborStrategy::OutPrime) {
    GenusEnumerationOutPrime(state, prime);
  } else if (strategy == NeighborStrategy::Iterate) {
    GenusEnumerationIterate(state);
  } else if (strategy == NeighborStrategy::TwoPlusJumps) {
    GenusEnumerationTwoPlusJumps(state, rw);
  } else {
    GenusEnumerationRandomWalk(state, rw);
  }
  GenusEnumerationResult<T, Tint, Tgroup> &result = state.result;
  result.complete = state.is_closed();
  result.ListAutGen.clear();
  for (auto &info : state.ListAutInfo) {
    result.ListAutGen.push_back(std::move(info.ListGenMat));
  }
#ifdef DEBUG_GENUS_ISO_STATS
  os << "GENUS_ISO: FINAL isometry_tests=" << state.n_iso_test
     << " positive=" << state.n_iso_positive << " tests_per_positive="
     << (state.n_iso_positive > 0
             ? UniversalScalarConversion<double, size_t>(state.n_iso_test) /
                   UniversalScalarConversion<double, size_t>(
                       state.n_iso_positive)
             : 0.0)
     << "\n";
#endif
#ifdef TIMINGS_GENUS_ENUMERATION
  os << "|GENUS: GenusEnumeration|=" << time_total << "\n";
#endif
  return std::move(result);
}

//
// Input and output
//

// The method of an enumeration, read from the namelist. `prime` is the prime
// of the out_prime strategy; 0 means "choose the smallest prime not dividing
// det". The other strategies ignore it.
template <typename Tint> struct GenusSpec {
  Tint prime;
  NeighborStrategy strategy;
  GenusMethods methods;
  GenusRandomWalkOptions<Tint> rw;
  bool hecke;
  GenusOrderOptions order;
  // connecting_primes is filled in by ReadGenusEnumerationInput
  GenusStopOptions<Tint> stop;
};

/*
  The namelist of GENUS_Enumerate. The genus is given by its seed lattices,
  one per spinor genus, and its mass; the rest chooses the method.
 */
inline FullNamelist NAMELIST_GetStandard_GENUS_ENUMERATE() {
  std::map<std::string, SingleBlock> ListBlock;
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    // gmp, or flint in a build without gmp (DISABLE_GMP_ARITHMETIC)
    ListStringValues_doc["arithmetic"] =
        "Default: " + default_rational_integer_arithmetic_by_library() +
        "\nThe arithmetic of the Gram matrices";
    ListStringValues_doc["GenusSymbol"] = "Default: unset (required)\n\
The genus to enumerate, as a Conway-Sloane symbol in the notation of the\n\
DefLatDB labels, e.g. II{1}^{8}_{II}{2}^{2}_{2}{5}^{2} or\n\
I[{1}^{-8}{2}^{2}]_{4}{3}^{1}, optionally prefixed by\n\
rank.n_plus.det.level. (see GenusSymbol.h). GENUS_GetGenusFromLattice\n\
gives the symbol of a lattice. The seed of the enumeration is built from\n\
it, and the mass is computed from that seed. With out_prime and prime = 0,\n\
when the genus has several spinor genera, a prime connecting them is\n\
picked if there is one (GenusSpinor.h); otherwise iterate and random_walk,\n\
which bring in further primes, reach them from the one seed";
    ListBlock["DATA"].setListStringValues_doc(ListStringValues_doc);
  }
  // METHOD
  {
    std::map<std::string, std::string> ListStringValues_doc;
    std::map<std::string, std::string> ListIntValues_doc;
    std::map<std::string, std::string> ListBoolValues_doc;
    ListStringValues_doc["strategy"] = "Default: out_prime\n\
The schedule of the neighbor steps, see NeighborStrategy:\n\
two_plus_jumps: full expansions at 2; when they are exhausted and the mass\n\
  is open, random neighbors at small odd primes (jumps) to reach the other\n\
  components of the 2-neighbor graph, and full expansions at the jump\n\
  primes, computed from the spinor genera, when the jumps find nothing\n\
out_prime: one prime, the given one or the smallest not dividing det\n\
iterate: the primes 2, 3, 5, ... in order, including those dividing det,\n\
  cheapest first, until the mass closes\n\
random_walk: every new class is first treated by random neighbors (the\n\
  RANDOM_WALK block), then the expansion of iterate";
    ListIntValues_doc["prime"] = "Default: 0\n\
The prime of out_prime, 0 for the smallest prime not dividing det (below\n\
rank 3, where no prime is known to connect the genus, 0 means the schedule\n\
of iterate). Ignored by the other strategies";
    ListIntValues_doc["jump_draws"] = "Default: 100\n\
With two_plus_jumps, the number of random neighbors of a round of jumps\n\
before the next jump prime comes in for full expansions";
    ListStringValues_doc["recognition"] = "Default: canonical\n\
How a known class is recognized, see GenusMethods: canonical (by the\n\
canonical form of canonical_method), isomorphism (by the isometry test\n\
of isomorphism_method within the buckets of a cheap invariant, see\n\
isomorphism_bucket) or invariant (by the BV invariant alone, with no\n\
isometry test: the result is certified when the mass closes, and reported\n\
incomplete if two classes share an invariant)";
    ListStringValues_doc["isomorphism_bucket"] = "Default: shortest_family\n\
The invariant of the buckets of recognition isomorphism: shortest_family\n\
(the norms of the iterated shortest vector family) or bv (the BV\n\
invariant of src_latt/LatticeInvariantBV.h, finer and cubic in the number\n\
of short vectors)";
    ListStringValues_doc["bv_function"] = "Default: parity\n\
The function of the inner products in the BV invariant: parity (b mod 2,\n\
bit operations), absolute (|b|) or modular (+-b mod bv_modulus)";
    ListIntValues_doc["bv_modulus"] = "Default: 3\n\
The modulus of bv_function modular";
    ListIntValues_doc["bv_min_vectors"] = "Default: 0\n\
The BV invariant uses the vectors of norm at most M, up to sign, for the\n\
least M giving at least this many of them; 0 for twice the rank";
    ListIntValues_doc["bv_max_vectors"] = "Default: 20000\n\
Above this number of vectors the BV invariant stops with an error rather\n\
than take a cubic time";
    ListStringValues_doc["canonical_method"] =
        "Default: weyl_chamber\nThe method of the canonical form, with "
        "recognition canonical. The methods are:" +
        DocLatticeStabCanIsomMethods();
    ListStringValues_doc["isomorphism_method"] =
        "Default: plesken_souvignier\nThe method of the isometry test, with "
        "recognition isomorphism. The methods are:" +
        DocLatticeStabCanIsomMethods();
    ListIntValues_doc["orbit_random_generators"] = "Default: 0\n\
At p = 2, the number of random products of the automorphism generators\n\
used for the orbits of points of an expansion, 0 for the generators\n\
themselves. The orbits stay exact (a subgroup only splits them); 2 to 4\n\
products make them about 3 times faster, a negligible part of the time";
    ListStringValues_doc["automorphism_method"] =
        "Default: weyl_chamber\nThe method of the automorphism group of every "
        "class. The methods are:" +
        DocLatticeStabCanIsomMethods();
    ListBoolValues_doc["hecke"] = "Default: F\n\
Whether to skip the expansions whose neighbors are all expanded classes,\n\
by the Hecke bookkeeping of GenusEnumerationState";
    ListBoolValues_doc["use_mass"] = "Default: T\n\
Whether the enumeration stops when the mass of the genus is reached. F is\n\
for checking the mass formula, or the enumeration against it: the mass\n\
decides nothing, and the enumeration is complete when every class has been\n\
expanded at primes whose neighbor graphs connect the genus, known from the\n\
spinor genera. It needs a rank of at least 3, is not possible with\n\
recognition invariant nor in GENUS_MPI_Enumerate, and is slower";
    ListStringValues_doc["order"] = "Default: mixed\n\
The order of the full expansions at a prime, see GenusExpansionOrder:\n\
creation: discovery order\n\
deficit: the largest Hecke deficit first (implies hecke)\n\
aut: the largest |Aut| first\n\
mixed: mixed_deficit picks by deficit, then mixed_aut picks by |Aut|, in\n\
  turn (implies hecke)";
    ListIntValues_doc["mixed_deficit"] = "Default: 1\n\
With order mixed, the number of picks by deficit in each turn";
    ListIntValues_doc["mixed_aut"] = "Default: 1\n\
With order mixed, the number of picks by |Aut| in each turn";
    ListBlock["METHOD"].setListStringValues_doc(ListStringValues_doc);
    ListBlock["METHOD"].setListIntValues_doc(ListIntValues_doc);
    ListBlock["METHOD"].setListBoolValues_doc(ListBoolValues_doc);
  }
  // RANDOM_WALK
  {
    std::map<std::string, std::string> ListIntValues_doc;
    std::map<std::string, std::string> ListDoubleValues_doc;
    ListIntValues_doc["seed"] = "Default: 1\n\
The seed of the random walk";
    ListDoubleValues_doc["hits_factor"] = "Default: 0.25\n\
A class with |Aut| = g, and b the smallest integer with g < 2^b, is treated\n\
when max(1, ceil(hits_factor * b)) of its random neighbors are known\n\
classes";
    ListIntValues_doc["failed_draws_factor"] = "Default: 16\n\
The draws giving no neighbor are bounded by failed_draws_factor * b";
    ListIntValues_doc["walk_prime_min"] = "Default: 2\n\
The smallest prime of the random walk";
    ListIntValues_doc["walk_prime_max"] = "Default: 2\n\
The largest prime of the random walk: 2 for the walk at p = 2, otherwise\n\
the primes of [walk_prime_min, walk_prime_max] not dividing 2 det";
    ListBlock["RANDOM_WALK"].setListIntValues_doc(ListIntValues_doc);
    ListBlock["RANDOM_WALK"].setListDoubleValues_doc(ListDoubleValues_doc);
  }
  // SYSTEM
  {
    std::map<std::string, std::string> ListStringValues_doc;
    ListStringValues_doc["OutFormat"] = "Default: GAP\n\
GAP: a record with the Gram matrices, the group orders, the mass and the\n\
  counters of the enumeration\n\
CPP: the list of Gram matrices\n\
Summary: the class number, the mass check and the counters";
    ListStringValues_doc["OutFile"] = "Default: stderr\n\
The file of the output, or stderr, or stdout";
    std::map<std::string, std::string> ListIntValues_doc;
    ListIntValues_doc["max_runtime_second"] = "Default: 0\n\
The maximum runtime of the enumeration in seconds (0 = unlimited). When it\n\
is reached the classes found so far are written, with complete false";
    ListBlock["SYSTEM"].setListStringValues_doc(ListStringValues_doc);
    ListBlock["SYSTEM"].setListIntValues_doc(ListIntValues_doc);
  }
  return FullNamelist(ListBlock);
}

template <typename T, typename Tint, typename Tgroup>
void WriteGenusEnumerationResult(
    std::ostream &os, GenusEnumerationResult<T, Tint, Tgroup> const &result,
    std::string const &OutFormat, Tint const &prime) {
  if (OutFormat == "Summary") {
    os << "prime = " << prime << "\n";
    os << "primes used (new classes found):";
    for (size_t i = 0; i < result.ListPrimeUsed.size(); i++) {
      os << " " << result.ListPrimeUsed[i] << " ("
         << result.ListNewClassPerPrime[i] << ")";
    }
    os << "\n";
    os << "class number = " << result.ListGram.size() << "\n";
    os << "accumulated mass = " << result.accumulated_mass << "\n";
    os << "target mass = " << result.target_mass << "\n";
    os << "neighbors built: full expansion " << result.n_neighbor_full
       << ", random walk " << result.n_neighbor_random << " ("
       << result.n_new_random << " new classes)\n";
    os << "random walks: " << result.n_walk << "\n";
    os << "expansions: " << result.n_expansion << " ("
       << result.n_expansion_skipped << " skipped by the Hecke bookkeeping)\n";
    os << "closed in the random walk phase = "
       << (result.closed_in_random_walk ? "true" : "false") << "\n";
    os << "stopped by max_runtime_second = "
       << (result.stopped_by_runtime ? "true" : "false") << "\n";
    if (!result.use_mass) {
      os << "use_mass = false\n";
      os << "mass agrees = "
         << (result.accumulated_mass == result.target_mass ? "true" : "false")
         << "\n";
    }
    os << "complete = " << (result.complete ? "true" : "false") << "\n";
    if (!result.complete && !result.use_mass) {
      os << "The classes have not all been expanded at primes known to connect "
         << "the genus: either the time limit was reached or the prime of "
         << "out_prime divides the determinant or does not connect the spinor "
         << "genera.\n";
    } else if (!result.complete) {
      os << "The accumulated mass is short of the target. Either the genus "
         << "has several spinor genera and one seed per spinor genus is "
         << "needed, or the prime is not suitable, or, with recognition "
         << "invariant, two classes share their BV invariant.\n";
    }
    return;
  }
  if (OutFormat == "CPP") {
    os << result.ListGram.size() << "\n";
    for (auto &eGram : result.ListGram) {
      WriteMatrix(os, eGram);
    }
    return;
  }
  if (OutFormat == "GAP") {
    os << "return rec(ListGram:=[";
    for (size_t i = 0; i < result.ListGram.size(); i++) {
      if (i > 0) {
        os << ",\n";
      }
      WriteMatrixGAP(os, result.ListGram[i]);
    }
    os << "],\n ListAutOrder:=[";
    for (size_t i = 0; i < result.ListAutOrder.size(); i++) {
      if (i > 0) {
        os << ", ";
      }
      os << result.ListAutOrder[i];
    }
    os << "],\n accumulated_mass:=" << result.accumulated_mass
       << ",\n target_mass:=" << result.target_mass
       << ",\n use_mass:=" << (result.use_mass ? "true" : "false")
       << ",\n complete:=" << (result.complete ? "true" : "false")
       << ",\n stopped_by_runtime:="
       << (result.stopped_by_runtime ? "true" : "false")
       << ",\n prime:=" << prime << ",\n ListPrimeUsed:=[";
    for (size_t i = 0; i < result.ListPrimeUsed.size(); i++) {
      os << (i > 0 ? ", " : "") << result.ListPrimeUsed[i];
    }
    os << "],\n ListNewClassPerPrime:=[";
    for (size_t i = 0; i < result.ListNewClassPerPrime.size(); i++) {
      os << (i > 0 ? ", " : "") << result.ListNewClassPerPrime[i];
    }
    os << "],\n n_neighbor_full:=" << result.n_neighbor_full
       << ",\n n_neighbor_random:=" << result.n_neighbor_random
       << ",\n n_new_random:=" << result.n_new_random
       << ",\n n_expansion:=" << result.n_expansion
       << ",\n n_expansion_skipped:=" << result.n_expansion_skipped
       << ",\n n_walk:=" << result.n_walk
       << ",\n closed_in_random_walk:="
       << (result.closed_in_random_walk ? "true" : "false") << ");\n";
    return;
  }
#ifdef SANITY_CHECK_GENUS_ENUMERATION
  std::cerr << "GENUS: failed to find a matching entry for OutFormat="
            << OutFormat << ", which ReadGenusEnumerationInput checks\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

#endif  //  SRC_GENERA_GENUSENUMERATION_H_
