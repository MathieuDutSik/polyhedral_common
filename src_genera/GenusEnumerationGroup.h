// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_GENUSENUMERATIONGROUP_H_
#define SRC_GENERA_GENUSENUMERATIONGROUP_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "MatrixUtilities.h"
#include "ResidueArithmetic.h"
#include "RingDescription.h"
#include "MatrixFiniteOrder.h"
#include "MAT_MatrixPolynomial.h"
#include "GenusEnumeration.h"
#include "LatticeOrbitSplitCanonical.h"
#include "GroupNeighborModP.h"
#include "RustHash.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <compare>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_GENUS_ENUMERATION_GROUP
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_GENUS_ENUMERATION_GROUP
#endif

#ifdef TIMINGS
# define TIMINGS_GENUS_ENUMERATION_GROUP
#endif

/*
  Enumeration of the classes of pairs (L, sigma) in the genus of a pair:
  L even positive definite, sigma an isometry of L of finite order m, two
  pairs isometric when an isometry of the lattices conjugates the
  isometries. The termination is by the mass

      mass = sum over the classes of 1 / |C_{O(L)}(sigma)| ,

  which GENUS_IsometryMass computes. This is the cyclic case of the
  enumeration of the lattices of a genus with a prescribed symmetry
  (Section 6 of the paper on the genus enumeration).

  Conventions. Internally sigma acts on the row vectors by x -> x P, with P
  A P^T = A; on input and output it is the matrix g = P^T acting on the
  columns, g^T A g = A.

  The neighbors. At a good prime p (p not dividing m det), L (x) Z_p is
  the direct sum of the eigenlattices of sigma for the eigenvalues in Z_p
  and of the other primary components. The sigma-stable p-neighbors are
  the neighbors N = L_v + Z v/p of the eigenvectors v:
  - for lambda != +-1 every eigenvector is isotropic;
  - for lambda = +-1 the isotropic ones.
  The vector has to be an eigenvector modulo p^2, not only modulo p. It is
  obtained by the projector E_lambda = R(P) / R(lambda'), lambda' the
  Teichmueller lift of lambda to Z/p^2 and R = (x^m - 1) / (x - lambda'):
  x^m - 1 kills P, and R(lambda') = m lambda'^{m-1} is a unit since p does
  not divide m. For lambda = +-1 the correction to an isotropic vector
  modulo p^2 is done inside the eigenlattice, which keeps it an
  eigenvector. The centralizer C_{O(L)}(sigma) acts on each eigenspace
  modulo p, and the neighbors are taken over its orbits on the projective
  space of the eigenspace, visited one orbit at a time.

  The classes. A pair is told apart by the canonical form of the pair of
  forms (A, A P^T) (the second one not symmetric), and C_{O(L)}(sigma) is
  the automorphism group of that pair of forms, both by the
  Plesken-Souvignier engine, whose backtrack the second form prunes. For
  sigma = +-I the centralizer is O(L) and the lattice alone is used.

  Finite abelian groups. For G = <P_1, ..., P_k> commuting, of exponent m,
  the G-stable neighbors are those of the common eigenvectors, the
  eigenvectors of a character chi of G with values in F_p (p = 1 mod m,
  p not dividing m det). The projector on the chi-eigenspace modulo p^2 is
  the product of the projectors of the P_i for the eigenvalues chi(P_i),
  and the isotropy correction is needed only for the real characters. The
  classes are told apart by the forms (A, A P_1^T, ..., A P_k^T), whose
  automorphism group is C_{O(L)}(G); the mass is that of GENUS_IsometryMass
  group.

  References:
  - M. Kneser, Klassenzahlen definiter quadratischer Formen, Arch. Math. 8
    (1957), 241-250. (p-neighbors)
  - W. Plesken and B. Souvignier, Computing isometries of lattices, J. Symbolic
    Comput. 24 (1997), 327-334. (automorphism groups and canonical forms)
 */

// A lattice with isometries: its Gram matrix and isometries of it (on the
// columns or on the rows, as said where it is used).
template <typename T> struct GramIsometries {
  MyMatrix<T> gram;
  std::vector<MyMatrix<T>> isometries;
};

template <typename T, typename Tint, typename Tgroup>
struct GenusEnumerationGroupResult {
  using TintGroup = typename Tgroup::Tint;
  using Tmass = typename overlying_field<TintGroup>::field_type;
  std::vector<MyMatrix<T>> ListGram;
  // the isometries, acting on the columns: g^T A g = A, one list per class
  std::vector<std::vector<MyMatrix<T>>> ListListIsom;
  std::vector<TintGroup> ListCentralizerOrder;
  Tmass accumulated_mass;
  Tmass target_mass;
  bool complete;
  std::vector<Tint> ListPrimeUsed;
  std::vector<size_t> ListNewClassPerPrime;
  // the classes found weigh more than the target: the target mass is
  // wrong (or two classes were not recognized as isometric)
  bool mass_exceeded() const { return accumulated_mass > target_mass; }
};

/*
  The target mass in the field Tmass of the group orders, from the rational
  type T of the computation of the mass. The two need not have a direct
  conversion (boost rationals and mpq_class), so the numerator and the
  denominator go through their decimal writing, as the mass files do
  (ReadMassFile).
 */
template <typename Tmass, typename T> Tmass MassToGroupField(T const &x) {
  auto convert = [](auto const &z) -> Tmass {
    std::ostringstream os;
    os << z;
    std::istringstream is(os.str());
    Tmass res;
    if (!(is >> res)) {
      std::cerr << "GENUS_GROUP: failed to convert " << os.str() << "\n";
      throw TerminalException{1};
    }
    return res;
  };
  return convert(GetNumerator_z(x)) / convert(GetDenominator_z(x));
}

/*
  How the classes of pairs are recognized and their centralizers computed.
  A pair (A, G) is the tuple of forms (A, A g_1^T, ..., A g_k^T) of
  PairForms, so these are the computations of LatticeMethods.h on tuples.

  recognition is the algorithm that decides whether a neighbor is a known
  class:
  * canonical: the canonical form of the tuple by canonical_method, a
    dictionary lookup;
  * isomorphism: isometry tests of the tuple, by isomorphism_method, against
    the known classes whose lattices may be isometric to its lattice (a
    bucket), pruned by their centralizers;
  * auto: not a third algorithm but a policy, which runs both on the first
    neighbors and then the one with the smaller average time. Neither is
    better in general: the canonical form takes 99% of the time for W(A3)
    on E8+E8 (a centralizer of order 10^12), while for two reflections it
    is cheaper than the isometry tests.
  A pair whose isometries are all scalar (+-1) is its lattice, and is
  always recognized by the canonical form, of the lattice alone.

  automorphism_method computes the centralizer of every new class. The
  three methods are method choices of LatticeMethods.h (NAME or
  plesken_souvignier:KIND), heuristic by default.
 */
enum class ClassRecognition { Canonical, Isomorphism, Auto };

struct PairMethods {
  ClassRecognition recognition;
  LatticeMethodChoice canonical;
  LatticeMethodChoice isomorphism;
  LatticeMethodChoice automorphism;
};

inline PairMethods DefaultPairMethods() {
  return {ClassRecognition::Auto, LatticeStabCanIsomMethod::Heuristic,
          LatticeStabCanIsomMethod::Heuristic,
          LatticeStabCanIsomMethod::Heuristic};
}

/*
  An enumeration of a genus of pairs that did not close its mass. The
  programs write the result first, so that the classes found are kept,
  then call CheckGenusEnumerationGroupResult, which throws:
  - GenusMassExceededException when the classes found weigh more than the
    target: the target mass is wrong (or two isometric classes were not
    recognized as such);
  - GenusMassNotClosedException when they weigh less: the primes or the
    rounds were exhausted, and another prime or another seed is needed.
  The main functions turn them into the exit statuses 3 and 2.
 */
struct GenusMassExceededException {};
struct GenusMassNotClosedException {};
int const GENUS_EXIT_MASS_NOT_CLOSED = 2;
int const GENUS_EXIT_MASS_EXCEEDED = 3;

template <typename T, typename Tint, typename Tgroup>
void CheckGenusEnumerationGroupResult(
    GenusEnumerationGroupResult<T, Tint, Tgroup> const &result) {
  if (result.mass_exceeded()) {
    throw GenusMassExceededException{};
  }
  if (!result.complete) {
    throw GenusMassNotClosedException{};
  }
}

/*
  The data of one eigenvalue at p: lambda modulo p, its lift modulo p^2,
  the projector E_lambda modulo p^2 (on the row vectors) and the eigenspace
  modulo p.
 */
struct EigenspaceData {
  T_residue lambda;
  T_residue lambda2;
  ModMatrix E;
  RowSpaceModP space;
  // the character takes only the values +-1, so the vectors need not be
  // isotropic
  bool is_real;
};


/*
  The eigenspaces of P over F_p, with their projectors modulo p^2, for p
  not dividing the order of P. The minimal polynomial mu of P is a product
  of distinct Phi_d, p not dividing d, so it is separable modulo p: the
  eigenvalues are its roots lambda in F_p, lambda2 = lambda^p is the root
  of mu modulo p^2 above lambda (the m-th root of unity above lambda, m the
  order of P), and the projector on the eigenspace is R(P) / R(lambda2),
  R = mu / (x - lambda2). Its degree is at most n, whatever the order of P.
 */
template <typename Tint>
std::vector<EigenspaceData> ComputeEigenspaces(MyMatrix<Tint> const &P,
                                               T_small_prime p) {
  PrimeField const F_p{p};
  std::vector<EigenspaceData> res;
  int n = P.rows();
  T_residue p2 = ResiduePrimePower(p, 2);
  ResidueRing const R_p2{p2};
  if (IsScalarMatrix(P)) {
    // every vector is an eigenvector, for any p (p = 2 included)
    ModMatrix Id = ModMatrixIdentity(n);
    T_residue c = ResModOf(P(0, 0), p2);
    RowSpaceModP space = ComputeRowSpaceModP(Id, p);
    res.push_back({c % p, c, std::move(Id), std::move(space), true});
    return res;
  }
  ModMatrix P2 = ModMatrixOfMatrix(P, p2);
  using Tfield = typename overlying_field<Tint>::field_type;
  // mu, monic with integral coefficients (its roots are roots of unity),
  // modulo p^2
  std::vector<Tfield> mu_f =
      MinimalPolynomialCoeffs(UniversalMatrixConversion<Tfield, Tint>(P));
  size_t deg = mu_f.size() - 1;
  std::vector<T_residue> mu(deg + 1);
  for (size_t k = 0; k <= deg; k++) {
    mu[k] = ResModOf(UniversalScalarConversion<Tint, Tfield>(mu_f[k]), p2);
  }
  // the value of a polynomial of coefficients c at x, by Horner
  auto poly_eval = [](std::vector<T_residue> const &c, T_residue x,
                      auto const &R) -> T_residue {
    T_residue val = 0;
    for (size_t k = c.size(); k-- > 0;) {
      val = EAdd(EMul(val, x, R), c[k], R);
    }
    return val;
  };
  std::vector<T_residue> mu_p(deg + 1);
  for (size_t k = 0; k <= deg; k++) {
    mu_p[k] = mu[k] % p;
  }
  for (T_residue lambda = 1; lambda < p; lambda++) {
    if (poly_eval(mu_p, lambda, F_p) != 0) {
      continue;
    }
    T_residue lambda2 = EPow(lambda, p, R_p2);
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    if (poly_eval(mu, lambda2, R_p2) != 0) {
      std::cerr << "GENUS_GROUP: lambda^p is not a root of the minimal "
                   "polynomial modulo p^2\n";
      throw TerminalException{1};
    }
#endif
    // R = mu / (x - lambda2) = sum_k r_k x^k, r_{deg-1} = 1,
    // r_{k-1} = mu_k + lambda2 r_k
    std::vector<T_residue> r(deg, 0);
    r[deg - 1] = 1;
    for (size_t k = deg - 1; k >= 1; k--) {
      r[k - 1] = EAdd(mu[k], EMul(lambda2, r[k], R_p2), R_p2);
    }
    // R(P) by Horner
    ModMatrix RP = ZeroMatrix<T_residue>(n, n);
    for (size_t k = deg; k-- > 0;) {
      RP = ModMatrixProduct(RP, P2, p2);
      for (int i = 0; i < n; i++) {
        RP(i, i) = EAdd(RP(i, i), r[k], R_p2);
      }
    }
    // R(lambda2) = mu'(lambda2), a unit as mu is separable modulo p
    T_residue inv = EInv(poly_eval(r, lambda2, R_p2), R_p2);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        RP(i, j) = EMul(RP(i, j), inv, R_p2);
      }
    }
    RowSpaceModP space = ComputeRowSpaceModP(RP, p);
    if (space.basis.rows() == 0) {
      continue;
    }
    bool is_real = (lambda == 1 || lambda == p - 1);
    res.push_back({lambda, lambda2, std::move(RP), std::move(space), is_real});
  }
  return res;
}

/*
  The joint eigenspaces of commuting P_i of finite orders prime to p: the
  products of their projectors modulo p^2, which commute and are
  idempotent, so the product is the projector on the intersection.
 */
template <typename Tint>
std::vector<EigenspaceData>
ComputeJointEigenspaces(std::vector<MyMatrix<Tint>> const &ListP,
                        T_small_prime p) {
  std::vector<EigenspaceData> res = ComputeEigenspaces(ListP[0], p);
  T_residue p2 = ResiduePrimePower(p, 2);
  for (size_t i = 1; i < ListP.size(); i++) {
    if (IsScalarMatrix(ListP[i])) {
      continue;
    }
    std::vector<EigenspaceData> ListEig = ComputeEigenspaces(ListP[i], p);
    std::vector<EigenspaceData> next;
    for (auto const &ed1 : res) {
      for (auto const &ed2 : ListEig) {
        ModMatrix E = ModMatrixProduct(ed1.E, ed2.E, p2);
        RowSpaceModP space = ComputeRowSpaceModP(E, p);
        if (space.basis.rows() == 0) {
          continue;
        }
        next.push_back({ed1.lambda, ed1.lambda2, std::move(E),
                        std::move(space), ed1.is_real && ed2.is_real});
      }
    }
    res = std::move(next);
  }
  return res;
}

// The action of h (on the row vectors) on the eigenspace, in its basis.
template <typename Tint>
MyMatrix<Tint> EigenspaceAction(EigenspaceData const &ed, MyMatrix<Tint> const &h,
                                T_small_prime p) {
  int k = ed.space.basis.rows();
  ModMatrix img = ModMatrixProduct(ed.space.basis, ModMatrixOfMatrix(h, p), p);
  MyMatrix<Tint> M(k, k);
  for (int i = 0; i < k; i++) {
    for (int j = 0; j < k; j++) {
      M(i, j) = UniversalScalarConversion<Tint, T_residue>(
          img(i, UniversalScalarConversion<int, size_t>(ed.space.pivots[j])));
    }
  }
  return M;
}

/*
  The eigenvector modulo p^2 for the coefficient vector c of the
  eigenspace, made isotropic modulo p^2. Nothing for an anisotropic line of
  the eigenvalues +-1.
 */
template <typename Tint>
std::optional<ModVector>
EigenvectorNeighborVector(EigenspaceData const &ed, ModVector const &c,
                          MyMatrix<Tint> const &G, T_small_prime p) {
  PrimeField const F_p{p};
  int n = G.rows();
  T_residue p2 = ResiduePrimePower(p, 2);
  ResidueRing const R_p2{p2};
  int k = ed.space.basis.rows();
  ModVector x(n, 0);
  for (int i = 0; i < k; i++) {
    if (c[i] != 0) {
      T_residue c_i = c[i];
      for (int a = 0; a < n; a++) {
        x[a] = EAdd(x[a], EMul(c_i, ed.space.basis(i, a), F_p), F_p);
      }
    }
  }
  auto apply_E = [&](ModVector const &y) -> ModVector {
    ModVector z(n, 0);
    for (int a = 0; a < n; a++) {
      if (y[a] != 0) {
        for (int b = 0; b < n; b++) {
          z[b] = EAdd(z[b], EMul(y[a], ed.E(a, b), R_p2), R_p2);
        }
      }
    }
    return z;
  };
  auto bilinear = [&](ModVector const &u, ModVector const &v) -> Tint {
    MyVector<Tint> v_T = VectorFromStdVector(
        UniversalStdVectorScalarConversion<Tint, T_residue>(v));
    Tint sum(0);
    for (int a = 0; a < n; a++) {
      if (u[a] != 0) {
        Tint u_a = UniversalScalarConversion<Tint, T_residue>(u[a]);
        for (int b = 0; b < n; b++) {
          sum += u_a * G(a, b) * v_T(b);
        }
      }
    }
    return sum;
  };
  ModVector v = apply_E(x);
  Tint q = bilinear(v, v);
  // e = v_p(2): the neighbor needs v_p((v, v)) >= e + 2, the isotropy
  // modulo p is v_p >= e + 1, and the valuation e + 1 is corrected.
  int e = (p == 2) ? 1 : 0;
  int val = (q == 0) ? e + 2 : IntegerValuation(q, p);
  if (val < e + 1) {
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    if (!ed.is_real) {
      std::cerr << "GENUS_GROUP: an eigenvector of an eigenvalue != +-1 is "
                   "not isotropic\n";
      throw TerminalException{1};
    }
#endif
    return {};
  }
  if (val == e + 1) {
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    if (!ed.is_real) {
      std::cerr << "GENUS_GROUP: an eigenvector of an eigenvalue != +-1 is "
                   "not isotropic modulo p^2\n";
      throw TerminalException{1};
    }
#endif
    /*
      v <- v - a p u with u an eigenvector modulo p^2 and (v, u) a unit,
      a of GenusIsotropyCorrection. The correction stays in the
      eigenlattice, so v remains an eigenvector.
     */
    std::optional<ModVector> opt_u;
    Tint bvu;
    for (int i = 0; i < k && !opt_u; i++) {
      ModVector u_row(n);
      for (int a = 0; a < n; a++) {
        u_row[a] = ed.space.basis(i, a);
      }
      ModVector u = apply_E(u_row);
      Tint b = bilinear(v, u);
      if (ResModOf(b, p) != 0) {
        opt_u = u;
        bvu = b;
      }
    }
    if (!opt_u) {
      // v is in the radical of the eigenlattice modulo p, impossible for a
      // unimodular L_p
      return {};
    }
    T_residue a = GenusIsotropyCorrection(q, bvu, p);
    // a p u_i is below p^4, which 64 bits do not hold for every p
    T_residue ap = EMul(a, p, R_p2);
    for (int i = 0; i < n; i++) {
      v[i] = ESub(v[i], EMul(ap, (*opt_u)[i], R_p2), R_p2);
    }
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    Tint q_new = bilinear(v, v);
    if (q_new != 0 && IntegerValuation(q_new, p) < e + 2) {
      std::cerr << "GENUS_GROUP: the correction to an isotropic vector "
                   "failed\n";
      throw TerminalException{1};
    }
#endif
  }
  return v;
}

/*
  The orbits of the projective space of dimension n - 1 over F_p, visited
  one at a time: f receives the index of the representative of an orbit as
  soon as that orbit is closed and returns true to stop. Unlike
  ProjectiveLineOrbitRepresentatives, the enumeration of pairs usually
  closes its mass after a few orbits, and the rest of the space is never
  traversed.

  form (n x n, or empty) is the quadratic form of the lattice on the
  coordinates, modulo form_mod (p, or 4 at p = 2): a line with
  c form c^T != 0 modulo form_mod is anisotropic and gives no neighbor, and
  so does its whole orbit, the group acting by isometries. Those lines are
  tested one by one and their orbits never built: on an eigenspace of
  +-1 they are most of the space, and the test costs one image while an
  orbit costs one image per generator and point.
 */
template <typename Tint, typename F>
void ProjectiveLineOrbitForEach(int n, T_small_prime p,
                                std::vector<MyMatrix<Tint>> const &ListGen,
                                ModMatrix const &form, T_residue form_mod,
                                F f) {
  size_t n_line = NumberProjectiveLines(n, p);
  std::vector<std::vector<T_residue>> ListGenRed;
  for (auto &eGen : ListGen) {
    if (!IsScalarModP(eGen, p)) {
      ModVector gred = FlattenModMatrix(ModMatrixOfMatrix(eGen, p));
      ListGenRed.push_back(gred);
    }
  }
  ProjectiveLineCoder coder(n, p);
  std::vector<ProjectiveLineCoder::T_coord> v(n), w(n);
  std::vector<uint64_t> form_flat;
  if (form.rows() > 0) {
    form_flat = FlattenModMatrix(form);
  }
  // the coordinates are below p < 2^20 and the entries below 4 p
  auto is_anisotropic = [&](std::vector<ProjectiveLineCoder::T_coord> const &c)
      -> bool {
    if (form_flat.empty()) {
      return false;
    }
    uint64_t s = 0;
    for (int i = 0; i < n; i++) {
      if (c[i] != 0) {
        uint64_t t = 0;
        for (int j = 0; j < n; j++) {
          t += form_flat[i * n + j] * c[j];
        }
        s = (s + c[i] * (t % form_mod)) % form_mod;
      }
    }
    return s != 0;
  };
  if (ListGenRed.empty()) {
    for (size_t i_line = 0; i_line < n_line; i_line++) {
      coder.decode(i_line, v);
      if (!is_anisotropic(v) && f(i_line)) {
        return;
      }
    }
    return;
  }
  std::vector<std::vector<ProjectiveLineCoder::T_coord>> ListGenCoord;
  for (auto const &gred : ListGenRed) {
    ListGenCoord.push_back(coder.coords(gred));
  }
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
  // the coder against ProjectiveLineOfIndex and IndexOfProjectiveLine
  PrimeField const F_p{p};
  for (size_t i_line = 0; i_line < std::min(n_line, size_t(1000)); i_line++) {
    coder.decode(i_line, v);
    ModVector v_ref = ProjectiveLineOfIndex(n, p, i_line);
    for (size_t i_gen = 0; i_gen < ListGenRed.size(); i_gen++) {
      ModVector const &gred = ListGenRed[i_gen];
      ModVector w_ref(n, 0);
      for (int j = 0; j < n; j++) {
        T_residue sum = 0;
        for (int i = 0; i < n; i++) {
          sum = EAdd(sum, EMul(v_ref[i], gred[i * n + j], F_p), F_p);
        }
        w_ref[j] = sum;
      }
      if (coder.image(v, ListGenCoord[i_gen], w) !=
          IndexOfProjectiveLine(w_ref, p)) {
        std::cerr << "GENUS_GROUP: the projective line coder disagrees\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  Face status(n_line);
  std::vector<size_t> ListActive;
  for (size_t i_line = 0; i_line < n_line; i_line++) {
    if (status[i_line]) {
      continue;
    }
    coder.decode(i_line, v);
    if (is_anisotropic(v)) {
      continue;
    }
    status[i_line] = 1;
    ListActive.push_back(i_line);
    while (!ListActive.empty()) {
      size_t pos = ListActive.back();
      ListActive.pop_back();
      coder.decode(pos, v);
      for (auto const &g : ListGenCoord) {
        size_t img = coder.image(v, g, w);
        if (!status[img]) {
          status[img] = 1;
          ListActive.push_back(img);
        }
      }
    }
    if (f(i_line)) {
      return;
    }
  }
}

/*
  A neighbor pair: the reduced Gram matrix of N and the isometry carried
  over to its reduced basis (on the row vectors).
 */
template <typename T, typename Tint>
std::optional<GramIsometries<T>>
GenusNeighborPair(MyMatrix<Tint> const &G, std::vector<MyMatrix<T>> const &ListP,
                  ModVector const &v, T_small_prime p, std::ostream &os) {
  std::optional<GenusNeighborBasis<T, Tint>> opt =
      GenusNeighborKernel<T, Tint>(G, v, p, os);
  if (!opt) {
    return {};
  }
  LLLreduction<T, Tint> rec = LLLreducedBasis<T, Tint>(opt->GramN, os);
  // the reduced basis of N in the coordinates of L, times p
  MyMatrix<T> Bred = UniversalMatrixConversion<T, Tint>(rec.Pmat * opt->Bp);
  MyMatrix<T> BredInv = Inverse(Bred);
  std::vector<MyMatrix<T>> ListS;
  for (auto const &P : ListP) {
    MyMatrix<T> S = Bred * P * BredInv;
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    if (!IsIntegralMatrix(S)) {
      std::cerr << "GENUS_GROUP: the neighbor is not stable under the "
                   "isometry\n";
      throw TerminalException{1};
    }
#endif
    ListS.push_back(S);
  }
  return GramIsometries<T>{rec.GramMatRed, ListS};
}

template <typename T>
std::vector<MyMatrix<T>> PairForms(MyMatrix<T> const &A,
                                   std::vector<MyMatrix<T>> const &ListP) {
  std::vector<MyMatrix<T>> ListMat{A};
  for (auto const &P : ListP) {
    ListMat.push_back(A * P.transpose());
  }
  return ListMat;
}

template <typename T>
bool AllScalarIsometries(std::vector<MyMatrix<T>> const &ListP) {
  for (auto const &P : ListP) {
    if (!IsScalarMatrix(P)) {
      return false;
    }
  }
  return true;
}

/*
  The canonical basis B of the pair (A, ListP) by the method: B A B^T and
  the B P B^{-1} are the canonical pair. PairCanonicalForms gives its forms,
  a key that two pairs share exactly when they are isometric.
 */
template <typename T, typename Tint, typename Tgroup>
MyMatrix<Tint> PairCanonicalBasis(MyMatrix<T> const &A,
                                  std::vector<MyMatrix<T>> const &ListP,
                                  LatticeMethodChoice const &choice,
                                  std::ostream &os) {
  return LatticeCanonicalBasisMultiple<T, Tint, Tgroup>(PairForms(A, ListP),
                                                        choice, os);
}

template <typename T, typename Tint, typename Tgroup>
std::vector<MyMatrix<T>>
PairCanonicalForms(MyMatrix<T> const &A, std::vector<MyMatrix<T>> const &ListP,
                   LatticeMethodChoice const &choice, std::ostream &os) {
  std::vector<MyMatrix<T>> ListMat = PairForms(A, ListP);
  MyMatrix<Tint> B = PairCanonicalBasis<T, Tint, Tgroup>(A, ListP, choice, os);
  MyMatrix<T> B_T = UniversalMatrixConversion<T, Tint>(B);
  std::vector<MyMatrix<T>> ListMatCan;
  for (auto const &M : ListMat) {
    ListMatCan.push_back(B_T * M * B_T.transpose());
  }
  return ListMatCan;
}

// The centralizer of the pair: the common automorphisms of its forms,
// generators g with g A g^T = A, by automorphism_method.
template <typename T, typename Tint, typename Tgroup>
IntAutomorphismGroup<Tint, Tgroup>
PairCentralizer(MyMatrix<T> const &A, std::vector<MyMatrix<T>> const &ListP,
                LatticeMethodChoice const &choice, std::ostream &os) {
  return LatticeAutomorphismGroup<T, Tint, Tgroup>(PairForms(A, ListP), choice,
                                                   os);
}

/*
  A good prime: p does not divide m det. Then L_p is unimodular and sigma is
  semisimple modulo p. The prime 2 is good when m and det are odd; there
  only the eigenvalue 1 is in F_2, but the projective space of the fixed
  space over F_2 is the cheapest of all. For sigma = +-I every sublattice
  is stable and only det matters.
 */
template <typename T, typename Tint>
bool IsGoodNeighborPrime(Tint const &p, Tint const &m, T const &det,
                         bool scalar) {
  // for sigma = +-I, the ordinary neighbors at any p not dividing det
  if (!scalar && ResInt(m, p) == Tint(0)) {
    return false;
  }
  return ResInt(det, UniversalScalarConversion<T, Tint>(p)) != T(0);
}

// The number of points of the projective spaces of the joint eigenspaces
// over F_p, which the eigenvector neighbors at p visit; 0 when there is no
// eigenspace over F_p.
template <typename Tint>
double EigenNeighborCost(std::vector<MyMatrix<Tint>> const &ListP_int,
                         Tint const &p) {
  double cost = 0;
  T_small_prime p_u = UniversalScalarConversion<T_small_prime, Tint>(p);
  double p_d = UniversalScalarConversion<double, T_small_prime>(p_u);
  for (auto const &ed : ComputeJointEigenspaces(ListP_int, p_u)) {
    double k =
        UniversalScalarConversion<double, Eigen::Index>(ed.space.basis.rows());
    cost += (std::pow(p_d, k) - 1) / (p_d - 1);
  }
  return cost;
}

/*
  A prime p = 1 mod m moved, or added, in second position of the ordered
  primes res, m > 2: the first one of res, or else the first prime beyond
  them for which is_usable holds. See OrderedNeighborPrimes.
 */
template <typename Tint, typename F>
void GenusGroupFullySplitPrimeSecond(std::vector<Tint> &res, Tint const &m,
                                     F is_usable) {
  size_t i_full = res.size();
  for (size_t i2 = 0; i2 < res.size(); i2++) {
    if (ResInt(res[i2], m) == Tint(1)) {
      i_full = i2;
      break;
    }
  }
  if (i_full == res.size()) {
    Tint q = res.empty() ? Tint(1) : *std::max_element(res.begin(), res.end());
    while (true) {
      q = NextPrimeAfter(q);
      if (ResInt(q, m) == Tint(1) && is_usable(q)) {
        break;
      }
    }
    res.push_back(q);
    i_full = res.size() - 1;
  }
  if (i_full > 1) {
    Tint q = res[i_full];
    res.erase(res.begin() +
              UniversalScalarConversion<std::ptrdiff_t, size_t>(i_full));
    res.insert(res.begin() + 1, q);
  }
}

/*
  The numbers of good primes whose costs are compared by
  OrderedNeighborPrimes and OrderedNeighborPrimesModule. The second is
  smaller as the cost of a prime is a decomposition of L/pL into isotypic
  parts there, against the eigenspaces only for the first.
 */
size_t const GENUS_GROUP_EIGEN_CANDIDATE_PRIMES = 12;
size_t const GENUS_GROUP_MODULE_CANDIDATE_PRIMES = 8;

// A candidate neighbor prime p and the cost of its neighbors.
template <typename Tint> struct NeighborPrimeCost {
  double cost;
  Tint p;
};

// By increasing cost, the primes of equal cost staying in their order.
template <typename Tint>
void SortNeighborPrimeCosts(std::vector<NeighborPrimeCost<Tint>> &l_cost) {
  std::stable_sort(l_cost.begin(), l_cost.end(),
                   [](NeighborPrimeCost<Tint> const &a,
                      NeighborPrimeCost<Tint> const &b) -> bool {
                     return a.cost < b.cost;
                   });
}

/*
  The good primes in the order of the cost of their neighbors: the number
  of points sum_chi (p^k_chi - 1) / (p - 1) of the projective spaces of the
  joint eigenspaces defined over F_p, of dimensions k_chi. At p != 1 mod m
  only the characters with values in F_p contribute; their neighbors may
  already reach every class, and far more cheaply: for E8+E8 with a group
  of order 6 whose fixed lattice has rank 13, p = 5 visits P^12(F_5) where
  p = 7 visits P^12(F_7), 50 times larger. A prime with no eigenspace over
  F_p gives no neighbor and is left out. The genus fixes the dimensions,
  so the first class gives them.
 */
template <typename T, typename Tint>
std::vector<Tint> OrderedNeighborPrimes(std::vector<MyMatrix<T>> const &ListP,
                                        Tint const &m, T const &det,
                                        bool scalar) {
  std::vector<MyMatrix<Tint>> ListP_int =
      UniversalStdVectorMatrixConversion<Tint, T>(ListP);
  // the first good primes with an eigenspace over F_p
  std::vector<NeighborPrimeCost<Tint>> ListCost;
  Tint p(1);
  while (ListCost.size() < GENUS_GROUP_EIGEN_CANDIDATE_PRIMES) {
    p = NextPrimeAfter(p);
    if (!IsGoodNeighborPrime(p, m, det, scalar)) {
      continue;
    }
    double cost = EigenNeighborCost<Tint>(ListP_int, p);
    if (cost == 0) {
      continue;
    }
    ListCost.push_back({cost, p});
  }
  SortNeighborPrimeCosts(ListCost);
  std::vector<Tint> res;
  for (auto const &pc : ListCost) {
    res.push_back(pc.p);
  }
  /*
    The neighbors at p realize only the moves of the characters with
    values in F_p (the primes of degree one of their fields): at p != 1 mod
    m the components of a unitary (CM) part are not connected, and an
    enumeration with only such primes can stop short of the mass (C3 on a
    lattice of rank 8 and determinant 324: the primes 5, 11, ..., 41, all
    inert in Q(zeta_3), miss a class that p = 7 finds). So a prime p = 1 mod
    m, where every character has its values in F_p, comes second, the
    cheapest one among the candidates or the next one beyond them.
   */
  if (m > 2) {
    GenusGroupFullySplitPrimeSecond(res, m, [&](Tint const &q) -> bool {
      return IsGoodNeighborPrime(q, m, det, scalar) &&
             !ComputeJointEigenspaces(
                  ListP_int, UniversalScalarConversion<T_small_prime, Tint>(q))
                  .empty();
    });
  }
  return res;
}

/*
  The elements of a finite matrix group, with inverses[i] the inverse of
  elements[i].
 */
template <typename T> struct GroupElementsWithInverses {
  std::vector<MyMatrix<T>> elements;
  std::vector<MyMatrix<T>> inverses;
};

/*
  The elements of the finite group generated by the ListP (on the rows),
  with their inverses, by closure.
 */
template <typename T>
GroupElementsWithInverses<T>
GroupElementsAndInverses(std::vector<MyMatrix<T>> const &ListP) {
  // the group is finite and listed in full: no bound
  std::vector<MyMatrix<T>> elts =
      *GroupElementsClosure(ListP, std::numeric_limits<size_t>::max());
  std::vector<MyMatrix<T>> inv;
  for (auto const &x : elts) {
    inv.push_back(Inverse(x));
  }
  return {std::move(elts), std::move(inv)};
}

/*
  The G-module data of a class at the prime p: the irreducible types of
  L/pL and the elements of G modulo p and p^2.
 */
struct GroupModuleAtPrime {
  std::vector<IrreducibleType> types;
  std::vector<ModMatrix> gens;
  std::vector<ModMatrix> elt2;
  std::vector<ModMatrix> eltinv2;
  ModMatrix A;
};

/*
  Q(x) = b(x, x) / 2 = 0 mod 2 for the row x of X, entries in {0, 1}: b(x, x) mod 4,
  A8 the Gram matrix modulo 8 (an even lattice). With b(x, y) = 0 mod 2 on
  a basis this makes the span totally singular.
 */
inline bool IsSingularModTwo(ModMatrix const &X, int i, ModMatrix const &A8) {
  int n = X.cols();
  T_residue v = 0;
  for (int a = 0; a < n; a++) {
    if ((X(i, a) & 1) != 0) {
      for (int b = 0; b < n; b++) {
        if ((X(i, b) & 1) != 0) {
          v += A8(a, b);
        }
      }
    }
  }
  return v % 4 == 0;
}

template <typename T>
GroupModuleAtPrime ComputeGroupModuleAtPrime(MyMatrix<T> const &A,
                                             std::vector<MyMatrix<T>> const &ListP,
                                             T_small_prime p) {
  GroupModuleAtPrime gm;
  GroupElementsWithInverses<T> ei = GroupElementsAndInverses(ListP);
  std::vector<ModMatrix> elt, eltinv;
  T_residue p2 = ResiduePrimePower(p, 2);
  for (size_t i = 0; i < ei.elements.size(); i++) {
    elt.push_back(ModMatrixOfMatrix(ei.elements[i], p));
    eltinv.push_back(ModMatrixOfMatrix(ei.inverses[i], p));
    gm.elt2.push_back(ModMatrixOfMatrix(ei.elements[i], p2));
    gm.eltinv2.push_back(ModMatrixOfMatrix(ei.inverses[i], p2));
  }
  for (auto const &P : ListP) {
    gm.gens.push_back(ModMatrixOfMatrix(P, p));
  }
  // modulo 8 at p = 2: the norms of the lifts are read modulo 8
  gm.A = ModMatrixOfMatrix(A, (p == 2) ? 8 : p2);
  ModMatrix A_p = ModMatrixOfMatrix(A, p);
  // a fixed seed: the decomposition is deterministic for a given input
  std::mt19937_64 rng(p * 1000003ULL +
                      UniversalScalarConversion<uint64_t, Eigen::Index>(A.rows()));
  gm.types = IrreducibleTypes(A.rows(), gm.gens, elt,
                              eltinv, A_p, p, rng);
  if (p == 2) {
    // totally isotropic for b mod 2 is not enough: the isotypic part is
    // all singular only when Q(x) = b(x, x) / 2 mod 2 vanishes on a basis
    for (auto &tp : gm.types) {
      if (!tp.isotypic_isotropic) {
        continue;
      }
      std::vector<ModMatrix> theta_pow = ThetaPowers(tp, p);
      for (auto const &X : tp.Phi) {
        for (auto const &tp_a : theta_pow) {
          ModMatrix Y = ModMatrixProduct(tp_a, X, p);
          for (int i = 0; i < Y.rows(); i++) {
            if (!IsSingularModTwo(Y, i, gm.A)) {
              tp.isotypic_isotropic = false;
            }
          }
        }
      }
    }
  }
  return gm;
}

inline double TypeCost(IrreducibleType const &tp, T_small_prime p) {
  double q = std::pow(UniversalScalarConversion<double, T_small_prime>(p), tp.f);
  double m = UniversalScalarConversion<double, size_t>(tp.Phi.size());
  return (std::pow(q, m) - 1) / (q - 1);
}

// The number of points sum_tau (q^m_tau - 1) / (q - 1) of the projective
// spaces that the module neighbors at p visit.
template <typename T, typename Tint>
double ModuleNeighborCost(MyMatrix<T> const &A,
                          std::vector<MyMatrix<T>> const &ListP,
                          Tint const &p) {
  T_small_prime p_u = UniversalScalarConversion<T_small_prime, Tint>(p);
  GroupModuleAtPrime gm = ComputeGroupModuleAtPrime(A, ListP, p_u);
  double cost = 0;
  for (auto const &tp : gm.types) {
    cost += TypeCost(tp, p_u);
  }
  return cost;
}

/*
  The good primes (2 included when |G| and det are odd) for the module
  neighbors, in the order of the number of points of their projective
  spaces.
 */
template <typename T, typename Tint>
std::vector<Tint>
OrderedNeighborPrimesModule(MyMatrix<T> const &A,
                            std::vector<MyMatrix<T>> const &ListP,
                            Tint const &m, T const &det) {
  std::vector<NeighborPrimeCost<Tint>> ListCost;
  // 2 included: it is good when |G| and det are odd
  Tint p(1);
  while (ListCost.size() < GENUS_GROUP_MODULE_CANDIDATE_PRIMES) {
    p = NextPrimeAfter(p);
    if (!IsGoodNeighborPrime(p, m, det, false)) {
      continue;
    }
    ListCost.push_back({ModuleNeighborCost(A, ListP, p), p});
  }
  SortNeighborPrimeCosts(ListCost);
  std::vector<Tint> res;
  for (auto const &pc : ListCost) {
    res.push_back(pc.p);
  }
  // a prime p = 1 mod m second, as in OrderedNeighborPrimes: at the primes
  // inert in the center of a unitary component the local unitary group is
  // compact and its neighbors do not connect the classes
  if (m > 2) {
    GenusGroupFullySplitPrimeSecond(res, m, [&](Tint const &q) -> bool {
      return IsGoodNeighborPrime(q, m, det, false);
    });
  }
  return res;
}

/*
  The orbits of a finite set of n_point indices under maps image(i_gen,
  idx), visited one at a time as in ProjectiveLineOrbitForEach.
 */
template <typename Fimage, typename F>
void IndexOrbitForEach(size_t n_point, size_t n_gen, Fimage image, F f) {
  Face status(n_point);
  std::vector<size_t> ListActive;
  for (size_t i = 0; i < n_point; i++) {
    if (status[i]) {
      continue;
    }
    status[i] = 1;
    ListActive.push_back(i);
    while (!ListActive.empty()) {
      size_t pos = ListActive.back();
      ListActive.pop_back();
      for (size_t i_gen = 0; i_gen < n_gen; i_gen++) {
        size_t img = image(i_gen, pos);
        if (!status[img]) {
          status[img] = 1;
          ListActive.push_back(img);
        }
      }
    }
    if (f(i)) {
      return;
    }
  }
}

/*
  The neighbor of the lattice with Gram matrix A for the lifted submodule
  St: the reduced Gram matrix and the isometries in its basis.
 */
template <typename T, typename Tint>
GramIsometries<T>
GroupNeighborPair(MyMatrix<T> const &A, std::vector<MyMatrix<T>> const &ListP,
                  ModMatrix const &St, ModMatrix const &A2, T_small_prime p,
                  std::ostream &os) {
  int n = A.rows();
  MyMatrix<Tint> Gen = UniversalMatrixConversion<Tint, T_residue>(
      GroupNeighborGenerators(St, A2, p));
  MyMatrix<Tint> Bz = GetZbasis(Gen);
  MyMatrix<T> B = UniversalMatrixConversion<T, Tint>(Bz) /
                  UniversalScalarConversion<T, T_small_prime>(p);
  MyMatrix<T> GramN = B * A * B.transpose();
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
  if (!IsIntegralMatrix(GramN)) {
    std::cerr << "GENUS_GROUP: the module neighbor is not integral\n";
    throw TerminalException{1};
  }
#endif
  for (int i = 0; i < n; i++) {
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    if (!IsInteger(GramN(i, i) / T(2))) {
      std::cerr << "GENUS_GROUP: the module neighbor is not even\n";
      throw TerminalException{1};
    }
#endif
  }
  LLLreduction<T, Tint> rec = LLLreducedBasis<T, Tint>(GramN, os);
  MyMatrix<T> Bred = UniversalMatrixConversion<T, Tint>(rec.Pmat) * B;
  MyMatrix<T> BredInv = Inverse(Bred);
  std::vector<MyMatrix<T>> ListS;
  for (auto const &P : ListP) {
    MyMatrix<T> S = Bred * P * BredInv;
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    if (!IsIntegralMatrix(S)) {
      std::cerr << "GENUS_GROUP: the module neighbor is not G-stable\n";
      throw TerminalException{1};
    }
#endif
    ListS.push_back(S);
  }
  return {rec.GramMatRed, ListS};
}

/*
  A seed (A, isometries g on the columns) as GenusEnumerationAbelianGroup
  uses it: the isometries P = g^T on the rows, the lcm of their orders
  (in Tint, an unbounded integer), whether they commute, and det A.
 */
template <typename T, typename Tint> struct GroupSeedData {
  std::vector<MyMatrix<T>> ListP;
  Tint m_gen;
  bool commuting;
  T det;
};

template <typename T, typename Tint>
GroupSeedData<T, Tint>
ComputeGroupSeedData(MyMatrix<T> const &A,
                     std::vector<MyMatrix<T>> const &ListIsom) {
  GroupSeedData<T, Tint> sd{{}, Tint(1), true, DeterminantMat(A)};
  for (auto const &g : ListIsom) {
    MyMatrix<T> P = g.transpose();
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    if (P * A * P.transpose() != A) {
      std::cerr << "GENUS_GROUP: a seed isometry does not preserve its "
                   "Gram matrix, which the callers ensure\n";
      throw TerminalException{1};
    }
#endif
    for (auto const &Q : sd.ListP) {
      if (P * Q != Q * P) {
        sd.commuting = false;
      }
    }
    sd.m_gen = LCMpair(sd.m_gen, Tint(FiniteMatrixOrder(P)));
    sd.ListP.push_back(P);
  }
  return sd;
}

/*
  The data of the group G that all the seeds share: its exponent m (the
  lcm of the orders of all the elements, as those of the generators do not
  see the primes of |G| when they do not commute), the number of
  generators, det, whether the generators are all scalar and whether they
  commute. They are those of the first seed.
 */
template <typename T, typename Tint> struct GroupSeedInvariants {
  Tint m;
  size_t n_gen;
  T det;
  bool scalar;
  bool abelian;
};

template <typename T, typename Tint>
GroupSeedInvariants<T, Tint>
GroupSeedInvariantsOfFirst(GroupSeedData<T, Tint> const &sd) {
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
  if (sd.ListP.empty()) {
    std::cerr << "GENUS_GROUP: a seed has no isometry, which the "
                 "callers ensure\n";
    throw TerminalException{1};
  }
#endif
  Tint m = sd.m_gen;
  if (!sd.commuting) {
    for (auto const &x : GroupElementsAndInverses(sd.ListP).elements) {
      m = LCMpair(m, Tint(FiniteMatrixOrder(x)));
    }
  }
  return {m, sd.ListP.size(), sd.det, AllScalarIsometries(sd.ListP),
          sd.commuting};
}

// Whether a further seed has the invariants of the first one (the exponent
// is compared from the generators when they commute).
template <typename T, typename Tint>
bool GroupSeedMatchesInvariants(GroupSeedInvariants<T, Tint> const &inv,
                                GroupSeedData<T, Tint> const &sd) {
  return sd.commuting == inv.abelian && (!inv.abelian || sd.m_gen == inv.m) &&
         sd.ListP.size() == inv.n_gen && sd.det == inv.det;
}

/*
  The reason why the seeds and the prime cannot be given to
  GenusEnumerationAbelianGroup, for the programs to check their input
  before the enumeration; empty when they can. The seeds must be present,
  each with at least one isometry, and share the exponent of their group
  (when it is abelian), the number of isometries and the determinant; a
  prime != 0 must not divide m det (IsGoodNeighborPrime).
 */
template <typename T, typename Tint>
std::optional<std::string> GenusEnumerationAbelianGroupInputError(
    std::vector<GramIsometries<T>> const
        &ListSeed,
    Tint const &prime) {
  if (ListSeed.empty()) {
    return "there is no seed";
  }
  std::optional<GroupSeedInvariants<T, Tint>> inv;
  for (auto const &eSeed : ListSeed) {
    if (eSeed.isometries.empty()) {
      return "a seed has no isometry";
    }
    GroupSeedData<T, Tint> sd =
        ComputeGroupSeedData<T, Tint>(eSeed.gram, eSeed.isometries);
    if (!inv) {
      inv = GroupSeedInvariantsOfFirst(sd);
    } else if (!GroupSeedMatchesInvariants(*inv, sd)) {
      return "the seeds have different exponents, numbers of isometries or "
             "determinants";
    }
  }
  if (prime != Tint(0) &&
      !IsGoodNeighborPrime(prime, inv->m, inv->det, inv->scalar)) {
    std::ostringstream os;
    os << "the prime " << prime << " divides m det (m = " << inv->m
       << " the exponent of the group)";
    return os.str();
  }
  return {};
}

// The key of a bucket of GenusEnumerationAbelianGroup without roots: the
// largest norm of the family and its size.
template <typename T> struct GenusGroupFreeKey {
  T max_norm;
  size_t n_vect;
  bool operator==(GenusGroupFreeKey const &) const = default;
};

template <typename T, RustHasher H>
void rust_hash(GenusGroupFreeKey<T> const &x, H &h) {
  rust_hash(x.max_norm, h);
  rust_hash(x.n_vect, h);
}

/*
  The enumeration. ListSeed holds pairs (Gram, isometries on the columns),
  the isometries commuting and generating a finite abelian group G of
  exponent m. With prime != 0 only that prime is used (any good prime).
  With prime = 0 the good primes are brought in one after the other in the
  order of OrderedNeighborPrimes, as in the iterate strategy of
  GenusEnumeration, at most max_n_prime of them.
 */
template <typename T, typename Tint, typename Tgroup>
GenusEnumerationGroupResult<T, Tint, Tgroup> GenusEnumerationAbelianGroup(
    std::vector<GramIsometries<T>> const
        &ListSeed,
    typename GenusEnumerationGroupResult<T, Tint, Tgroup>::Tmass const &TotalMass,
    Tint const &prime, size_t max_n_prime, PairMethods const &methods,
    std::ostream &os) {
  using Tresult = GenusEnumerationGroupResult<T, Tint, Tgroup>;
  using Tmass = typename Tresult::Tmass;
  using TintGroup = typename Tgroup::Tint;
#ifdef TIMINGS_GENUS_ENUMERATION_GROUP
  MicrosecondTime time_total;
#endif
  Tresult result;
  result.target_mass = TotalMass;
  result.accumulated_mass = Tmass(0);
  result.complete = false;
  // the work list: the canonical pairs (Gram, isometries on the rows)
  std::vector<GramIsometries<T>> ListPairWork;
  std::vector<IntAutomorphismGroup<Tint, Tgroup>> ListAutInfo;
  std::unordered_map<std::vector<MyMatrix<T>>, size_t> MapCanonic;
  // m: the exponent of the group, an unbounded integer: a least common
  // multiple of element orders; m, det, scalar and abelian are those of
  // the first seed (GroupSeedInvariantsOfFirst)
  Tint m(-1);
  T det(0);
  bool scalar = false;
  // commuting generators: the eigenvectors; otherwise the G-submodules
  bool abelian = true;
  /*
    The projective spaces are visited in rounds. Building the orbits costs
    the size of the space, as the first orbit covers most of it
    (P^13(F_5) for the fixed lattice of rank 14 of W(A_2) on E8+E8 has 1.5
    10^9 points), while random points find the frequent classes at once
    but may take long to hit a rare one. So: up to small_space points the
    orbits are built; up to large_space points random points come first,
    and the orbits are built before a further prime is brought in, if the
    mass has not closed (the cheapest prime is exhausted first); beyond,
    only random points, four times as many in each final round. The seeds
    are fixed per round. The mass, not the visit, certifies completeness.

    A medium space of a class with a large centralizer has few orbits, at
    least n_point / |C| and close to it: when that bound is at most
    orbit_budget its orbits are built at once rather than deferred, after
    n_sample_before_orbits random points (which close the genera with few
    classes before a traversal costing up to tens of seconds: E8+E8 with
    S3 diagonal on two A2 takes 23 s against 2 s). Random
    points reach a class with a probability proportional to its mass, while
    by m(L) N(L -> L') = m(L') N(L' -> L) the rare classes are the
    neighbors of the rare ones: (E8^3, i) found 15 of its 28 classes, 99.7%
    of the mass, in 40 minutes of random points at p = 5. The spaces up to
    large_space = 4 10^8 points are those of the eigenspaces of rank 12 at
    p = 5 (6.1 10^7 points) and of P^11(F_4) (5.6 10^6 points); the visited
    points are a bitset.
   */
  size_t const small_space = 5000000;
  size_t const large_space = 400000000;
  size_t const orbit_budget = 2000;
  // a few random points first, which close at once the genera with few
  // classes before a traversal of up to 4 10^8 points
  size_t const n_sample_before_orbits = 20;
  // the (class, prime index, space) whose space was cut into orbits, small
  // or medium, at once or in an orbit phase: there is nothing left to visit
  // in it
  struct SpaceRef {
    size_t pos;
    size_t i_prime;
    size_t i_space;
    auto operator<=>(SpaceRef const &) const = default;
  };
  std::set<SpaceRef> orbits_done;
  // the random points of a space in the first round, multiplied by
  // sample_growth in each further round, of which there are at most
  // max_final_rounds
  size_t n_sample = 200;
  size_t const sample_growth = 4;
  size_t const max_final_rounds = 6;
  size_t i_round = 0;
  bool more_rounds = false;
  // the medium spaces whose orbits were deferred, by prime index
  std::vector<uint8_t> deferred;
  bool orbit_phase = false;
  size_t i_prime_cur = 0;
  // 0: nothing to do, 1: build the orbits, 2: random points, 3: a few
  // random points then the orbits
  auto visit_mode = [&](size_t n_point, size_t pos, size_t i_space) -> int {
    if (n_point <= large_space) {
      SpaceRef space{pos, i_prime_cur, i_space};
      if (orbits_done.count(space) > 0) {
        return 0;
      }
      // also the spaces of the classes found by the last rounds of random
      // points, which come after the orbit phases
      if (n_point <= small_space || orbit_phase || i_round > 0) {
        orbits_done.insert(space);
        return 1;
      }
      // in TintGroup: the order of the centralizer is unbounded
      TintGroup bound =
          GenusCountAs<TintGroup>(orbit_budget) * ListAutInfo[pos].order;
      if (GenusCountAs<TintGroup>(n_point) <= bound) {
        orbits_done.insert(space);
        return 3;
      }
      if (deferred.size() <= i_prime_cur) {
        deferred.resize(i_prime_cur + 1, 0);
      }
      deferred[i_prime_cur] = 1;
      return 2;
    }
    if (orbit_phase) {
      return 0;
    }
    more_rounds = true;
    return 2;
  };
  // The random points of the modes 2 and 3 of visit_mode in a space of
  // n_point points of the class pos at p, given to visit until it returns
  // true. The seed is fixed per round.
  auto visit_random = [&](int mode, size_t pos, T_small_prime p,
                          size_t n_point, auto &visit) -> void {
    if (mode != 2 && mode != 3) {
      return;
    }
    std::mt19937_64 rng_point(UniversalScalarConversion<uint64_t, size_t>(pos) * 7919ULL +
                              p * 104729ULL + i_round);
    size_t n_draw = (mode == 3) ? n_sample_before_orbits : n_sample;
    for (size_t i_s = 0; i_s < n_draw; i_s++) {
      if (visit(random_index(rng_point, n_point))) {
        break;
      }
    }
  };
  /*
    The data of the two algorithms of recognition (see PairMethods): the
    canonical keys of the classes (MapCanonic), and the buckets of the
    isometry tests. A bucket holds the classes whose lattices may be
    isometric. When the tests are made by Plesken-Souvignier every pair
    carries its forms in a reduced basis and an invariant family
    (shells_zbasis by default). The bucket of an integral lattice whose
    vectors of norm at most 2 have full rank is keyed by its Weyl-chamber
    canonical form Akey = B A B^T: every pair of the bucket is moved by B,
    then by a fixed LLL reduction R of Akey, so that all of them share one
    Gram matrix and one family, computed once per bucket. Another lattice
    has no fast canonical form (no method gives one of the Leech lattice in
    minutes, and the Weyl-chamber one of a lattice whose roots do not have
    full rank built a graph beyond 5 GB in seconds in the genus of A2^12):
    its pairs are kept in the LLL-reduced basis of the lattice with their
    own family, in a bucket keyed by the largest norm and the size of the
    family, both invariants. A class gets the data of an algorithm when that
    algorithm first meets it, so both always see all the classes.
   */
  using FamPtr = std::shared_ptr<MyMatrix<Tint> const>;
  struct PairBucket {
    // with roots: the reduction R of Akey and the family of the bucket
    MyMatrix<Tint> Rmat;
    FamPtr fam;
    std::vector<size_t> classes;
  };
  std::unordered_map<MyMatrix<T>, PairBucket> MapBucketRoot;
  using FreeKey = GenusGroupFreeKey<T>;
  std::unordered_map<FreeKey, PairBucket> MapBucketFree;
  std::vector<std::vector<MyMatrix<Tint>>> ListFormsRed;
  std::vector<std::vector<MyMatrix<Tint>>> ListAutRed;
  std::vector<FamPtr> ListFamRed;
  // the multiset of the values (v^T F v)_F of the forms on the family, an
  // invariant of the pair since the family is: unequal values rule a class
  // out before the backtrack, which on non-isometric pairs searches to the
  // end
  using FormValues = std::unordered_map<std::vector<Tint>, size_t>;
  std::vector<FormValues> ListValues;
  std::vector<uint8_t> ListInBucket;
  std::vector<uint8_t> ListHasKey;
  double t_can = 0, t_iso = 0;
  size_t n_can = 0, n_iso = 0;
  using CanonKey = std::vector<MyMatrix<T>>;
  auto canon_key = [&](MyMatrix<T> const &A,
                       std::vector<MyMatrix<T>> const &ListP) -> CanonKey {
    return PairCanonicalForms<T, Tint, Tgroup>(A, ListP, methods.canonical, os);
  };
  // the bucket data of a pair: its bucket, the basis change M to the
  // basis of the bucket, its forms and its family in that basis
  struct BucketData {
    bool with_roots;
    MyMatrix<T> Akey;
    FreeKey key_free;
    MyMatrix<Tint> M;
    std::vector<MyMatrix<Tint>> forms;
    FamPtr fam;
    FormValues values;
  };
  auto form_values = [&](std::vector<MyMatrix<Tint>> const &forms,
                         MyMatrix<Tint> const &fam) -> FormValues {
    int m = fam.rows();
    int n = fam.cols();
    size_t nbMat = forms.size();
    std::vector<std::vector<Tint>> vals(m, std::vector<Tint>(nbMat));
    // |v^T F v| <= n^2 max|v|^2 max|F| bounds the products and their sums
    Tint maxV(0), maxF(0);
    for (int j = 0; j < m; j++) {
      for (int i = 0; i < n; i++) {
        maxV = std::max(maxV, T_abs(fam(j, i)));
      }
    }
    for (auto const &F : forms) {
      for (int i = 0; i < n; i++) {
        for (int k = 0; k < n; k++) {
          maxF = std::max(maxF, T_abs(F(i, k)));
        }
      }
    }
    Tint n_T = UniversalScalarConversion<Tint, int>(n);
    Tint bound = n_T * n_T * maxV * maxV * maxF;
    if (bound < UniversalScalarConversion<Tint, int64_t>(int64_t(1) << 62)) {
      MyMatrix<int64_t> fam64 = UniversalMatrixConversion<int64_t, Tint>(fam);
      for (size_t iMat = 0; iMat < nbMat; iMat++) {
        MyMatrix<int64_t> W =
            fam64 * UniversalMatrixConversion<int64_t, Tint>(forms[iMat]);
        for (int j = 0; j < m; j++) {
          vals[j][iMat] = UniversalScalarConversion<Tint, int64_t>(
              W.row(j).dot(fam64.row(j)));
        }
      }
    } else {
      for (size_t iMat = 0; iMat < nbMat; iMat++) {
        MyMatrix<Tint> W = fam * forms[iMat];
        for (int j = 0; j < m; j++) {
          vals[j][iMat] = W.row(j).dot(fam.row(j));
        }
      }
    }
    FormValues res;
    for (auto &v : vals) {
      res[v] += 1;
    }
    return res;
  };
  // Plesken-Souvignier (also the choice of the heuristic for tuples) runs
  // on families kept per bucket, with the data of a neighbor computed once
  // for all its tests; another method goes through LatticeIsometry.
  bool use_ps =
      methods.isomorphism.method ==
          LatticeStabCanIsomMethod::PleskenSouvignier ||
      methods.isomorphism.method == LatticeStabCanIsomMethod::Heuristic;
  InvariantFamilyKind ps_family =
      methods.isomorphism.family ? *methods.isomorphism.family
                                 : InvariantFamilyKind::ShellsZbasis;
  // whether the lattice is integral and its vectors of norm at most 2 have
  // full rank, an isometry invariant
  auto has_roots = [&](MyMatrix<T> const &GramRed) -> bool {
    if (!IsIntegralMatrix(GramRed)) {
      return false;
    }
    std::vector<MyVector<Tint>> roots =
        computeLevel_GramMat<T, Tint>(GramRed, T(2), os);
    if (UniversalScalarConversion<int, size_t>(roots.size()) < GramRed.rows()) {
      return false;
    }
    MyMatrix<T> M =
        UniversalMatrixConversion<T, Tint>(MatrixFromVectorFamily(roots));
    return RankMat(M) == GramRed.rows();
  };
  auto bucket_data = [&](MyMatrix<T> const &A,
                         std::vector<MyMatrix<T>> const &ListP) -> BucketData {
    BucketData bd;
    LLLreduction<T, Tint> rec = LLLreducedBasis<T, Tint>(A, os);
    bd.with_roots = has_roots(rec.GramMatRed);
    if (bd.with_roots) {
      MyMatrix<Tint> B = LatticeCanonicalBasis<T, Tint, Tgroup>(
          A, LatticeStabCanIsomMethod::WeylChamber, os);
      MyMatrix<T> B_T = UniversalMatrixConversion<T, Tint>(B);
      bd.Akey = B_T * A * B_T.transpose();
      auto iter = MapBucketRoot.find(bd.Akey);
      if (iter == MapBucketRoot.end()) {
        PairBucket bucket;
        LLLreduction<T, Tint> recK = LLLreducedBasis<T, Tint>(bd.Akey, os);
        bucket.Rmat = recK.Pmat;
        if (use_ps) {
          bucket.fam = std::make_shared<MyMatrix<Tint> const>(
              InvariantFamilyHalf<T, Tint>(
                  recK.GramMatRed, ps_family, os));
        }
        iter = MapBucketRoot.emplace(bd.Akey, bucket).first;
      }
      bd.M = iter->second.Rmat * B;
      bd.fam = iter->second.fam;
    } else {
      MyMatrix<Tint> fam = InvariantFamilyHalf<T, Tint>(
          rec.GramMatRed, ps_family, os);
      bd.M = rec.Pmat;
      bd.fam = std::make_shared<MyMatrix<Tint> const>(std::move(fam));
    }
    MyMatrix<T> M_T = UniversalMatrixConversion<T, Tint>(bd.M);
    // Plesken-Souvignier needs symmetric or antisymmetric forms: A P^T is
    // replaced by A P^T + P A and A P^T - P A, preserved by g exactly when
    // A P^T is. The split is the same for every pair, so that the forms of
    // two pairs correspond.
    std::vector<MyMatrix<T>> ListF = PairForms(A, ListP);
    for (size_t i = 0; i < ListF.size(); i++) {
      MyMatrix<T> F_M = M_T * ListF[i] * M_T.transpose();
      if (i == 0) {
        bd.forms.push_back(UniversalMatrixConversion<Tint, T>(F_M));
      } else {
        MyMatrix<T> F_Mtr = F_M.transpose();
        bd.forms.push_back(UniversalMatrixConversion<Tint, T>(F_M + F_Mtr));
        bd.forms.push_back(UniversalMatrixConversion<Tint, T>(F_M - F_Mtr));
      }
    }
    if (bd.fam) {
      bd.values = form_values(bd.forms, *bd.fam);
    }
    if (!bd.with_roots) {
      // the largest norm of the family (the first form, of the reduced
      // basis, is the first value), an invariant like its size
      Tint max_norm(0);
      for (auto const &kv : bd.values) {
        max_norm = std::max(max_norm, kv.first[0]);
      }
      bd.key_free = {UniversalScalarConversion<T, Tint>(max_norm),
                     UniversalScalarConversion<size_t, Eigen::Index>(bd.fam->rows())};
    }
    return bd;
  };
  auto bucket_of = [&](BucketData const &bd) -> PairBucket & {
    return bd.with_roots ? MapBucketRoot[bd.Akey] : MapBucketFree[bd.key_free];
  };
  auto put_in_bucket = [&](size_t idx, BucketData const &bd) -> void {
    MyMatrix<Tint> Minv = Inverse(bd.M);
    std::vector<MyMatrix<Tint>> gens_red;
    for (auto const &h : ListAutInfo[idx].ListGen) {
      gens_red.push_back(bd.M * h * Minv);
    }
    ListFormsRed[idx] = bd.forms;
    ListAutRed[idx] = gens_red;
    ListFamRed[idx] = bd.fam;
    ListValues[idx] = bd.values;
    ListInBucket[idx] = 1;
    bucket_of(bd).classes.push_back(idx);
  };
  auto add_class = [&](MyMatrix<T> const &A,
                       std::vector<MyMatrix<T>> const &ListP) -> size_t {
    IntAutomorphismGroup<Tint, Tgroup> info =
        PairCentralizer<T, Tint, Tgroup>(A, ListP, methods.automorphism, os);
    size_t idx = ListPairWork.size();
    ListPairWork.push_back({A, ListP});
    ListAutInfo.push_back(info);
    ListFormsRed.push_back({});
    ListAutRed.push_back({});
    ListFamRed.push_back({});
    ListValues.push_back({});
    ListInBucket.push_back(0);
    ListHasKey.push_back(0);
    result.ListGram.push_back(A);
    std::vector<MyMatrix<T>> ListIsom;
    for (auto const &P : ListP) {
      ListIsom.push_back(P.transpose());
    }
    result.ListListIsom.push_back(ListIsom);
    result.ListCentralizerOrder.push_back(info.order);
    result.accumulated_mass +=
        Tmass(1) / UniversalScalarConversion<Tmass, TintGroup>(info.order);
#ifdef DEBUG_GENUS_ENUMERATION_GROUP
    os << "GENUS_GROUP: class " << ListPairWork.size()
       << ", |C(sigma)|=" << info.order << ", mass " << result.accumulated_mass
       << " / " << TotalMass << "\n";
#endif
    return idx;
  };
  auto f_insert_canonical = [&](MyMatrix<T> const &A,
                                std::vector<MyMatrix<T>> const &ListP) -> bool {
    for (size_t idx = 0; idx < ListPairWork.size(); idx++) {
      if (!ListHasKey[idx]) {
        MapCanonic[canon_key(ListPairWork[idx].gram,
                             ListPairWork[idx].isometries)] = idx;
        ListHasKey[idx] = 1;
      }
    }
    CanonKey key = canon_key(A, ListP);
    if (MapCanonic.count(key) == 1) {
      return false;
    }
    size_t idx = add_class(A, ListP);
    MapCanonic[key] = idx;
    ListHasKey[idx] = 1;
    return true;
  };
  auto f_insert_isometry = [&](MyMatrix<T> const &A,
                               std::vector<MyMatrix<T>> const &ListP) -> bool {
    for (size_t idx = 0; idx < ListPairWork.size(); idx++) {
      if (!ListInBucket[idx]) {
        put_in_bucket(idx, bucket_data(ListPairWork[idx].gram,
                                       ListPairWork[idx].isometries));
      }
    }
    BucketData bd = bucket_data(A, ListP);
    PairBucket &bucket = bucket_of(bd);
    auto forms_T = [](std::vector<MyMatrix<Tint>> const &L)
        -> std::vector<MyMatrix<T>> {
      std::vector<MyMatrix<T>> res =
          UniversalStdVectorMatrixConversion<T, Tint>(L);
      return res;
    };
    // the data of the neighbor, the searched side of every test
    std::optional<PSSearchData<Tint>> sd;
    if (use_ps && !bucket.classes.empty()) {
      sd = PleskenSouvignierSearchData<Tint>(bd.forms, *bd.fam, os);
    }
    for (size_t i_b = 0; i_b < bucket.classes.size(); i_b++) {
      size_t idx = bucket.classes[i_b];
      std::optional<MyMatrix<Tint>> opt;
      if (use_ps) {
        if (ListValues[idx] != bd.values) {
          continue;
        }
        opt = PleskenSouvignierIsometry<Tint>(
            bd.forms, *bd.fam, ListFormsRed[idx], *ListFamRed[idx],
            ListAutRed[idx],
            PSIsometryOptions<Tint>{.depth = 0,
                                    .basis_data1 = sd->basis_data,
                                    .fingerprint1 = sd->fingerprint},
            os);
      } else {
        opt = LatticeIsometry<T, Tint, Tgroup>(
            forms_T(bd.forms), forms_T(ListFormsRed[idx]), ListAutRed[idx],
            methods.isomorphism, os);
      }
      if (opt) {
        // the class matched last is tried first next time
        std::swap(bucket.classes[i_b], bucket.classes[0]);
        return false;
      }
    }
    size_t idx = add_class(A, ListP);
    put_in_bucket(idx, bd);
    return true;
  };
  auto f_insert = [&](MyMatrix<T> const &A,
                      std::vector<MyMatrix<T>> const &ListP) -> bool {
    bool use_canonical;
    if (AllScalarIsometries(ListP)) {
      use_canonical = true;
    } else if (methods.recognition != ClassRecognition::Auto) {
      use_canonical = methods.recognition == ClassRecognition::Canonical;
    } else if (n_can + n_iso < 6) {
      use_canonical = (n_can <= n_iso);
    } else {
      use_canonical = (t_can / UniversalScalarConversion<double, size_t>(n_can) <=
                       t_iso / UniversalScalarConversion<double, size_t>(n_iso));
    }
    auto start = std::chrono::steady_clock::now();
    bool res = use_canonical ? f_insert_canonical(A, ListP)
                             : f_insert_isometry(A, ListP);
    double dt = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - start)
                    .count();
    if (use_canonical) {
      t_can += dt;
      n_can++;
    } else {
      t_iso += dt;
      n_iso++;
    }
    return res;
  };
  // the seeds and the prime are checked by the callers
  // (GenusEnumerationAbelianGroupInputError when they come from the input)
  bool first_seed = true;
  for (auto &eSeed : ListSeed) {
    MyMatrix<T> const &A = eSeed.gram;
    GroupSeedData<T, Tint> sd =
        ComputeGroupSeedData<T, Tint>(A, eSeed.isometries);
    if (first_seed) {
      GroupSeedInvariants<T, Tint> inv = GroupSeedInvariantsOfFirst(sd);
      m = inv.m;
      det = inv.det;
      scalar = inv.scalar;
      abelian = inv.abelian;
      first_seed = false;
    }
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    if (!GroupSeedMatchesInvariants(
            GroupSeedInvariants<T, Tint>{m, ListSeed[0].isometries.size(), det,
                                         scalar, abelian},
            sd)) {
      std::cerr << "GENUS_GROUP: the seeds have different exponents, numbers "
                   "of isometries or determinants, which the callers check\n";
      throw TerminalException{1};
    }
#endif
    if (result.accumulated_mass >= TotalMass) {
      break;
    }
    (void)f_insert(A, sd.ListP);
  }
  auto expand_at_module = [&](size_t pos, T_small_prime p, size_t i_prime) -> void {
    MyMatrix<T> A = ListPairWork[pos].gram;
    std::vector<MyMatrix<T>> ListP = ListPairWork[pos].isometries;
    GroupModuleAtPrime gm = ComputeGroupModuleAtPrime(A, ListP, p);
    ModMatrix A_p = ModMatrixOfMatrix(A, p);
    std::vector<size_t> order(gm.types.size());
    for (size_t i = 0; i < order.size(); i++) {
      order[i] = i;
    }
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      return TypeCost(gm.types[a], p) < TypeCost(gm.types[b], p);
    });
    std::vector<ModMatrix> ListCent;
    for (auto const &h : ListAutInfo[pos].ListGen) {
      ListCent.push_back(ModMatrixOfMatrix(h, p));
    }
    for (size_t i_type : order) {
      IrreducibleType const &tp = gm.types[i_type];
      // the elements of F_q are coded by integers below q
      FiniteField F = MakeFiniteField(p, tp.mu);
      FqCheckCodes(F);
      int mdim = UniversalScalarConversion<int, size_t>(tp.Phi.size());
      std::vector<ModMatrix> theta_pow = ThetaPowers(tp, p);
      std::vector<std::vector<std::vector<FqElt>>> ListAct;
      for (auto const &h : ListCent) {
        ListAct.push_back(ActionOnHom(tp, theta_pow, h, p));
      }
      size_t n_point = NumberProjectivePointsFq(mdim, F.q);
      // for a small field the products are read in tables
      bool tables = UniversalScalarConversion<size_t, uint64_t>(F.q) <= fq_tables_max_q;
      FqTables tb;
      std::vector<std::vector<int>> ListActCodes;
      if (tables) {
        tb = BuildFqTables(F);
        for (auto const &act : ListAct) {
          ListActCodes.push_back(ActionOnHomCodes(act, F));
        }
      }
      std::vector<int> x_codes(mdim), y_codes(mdim);
      auto image = [&](size_t i_gen, size_t idx) -> size_t {
        if (tables) {
          ProjectivePointCodesOfIndex(mdim, idx, x_codes, tb);
          ApplyActionOnHomCodes(mdim, ListActCodes[i_gen], x_codes, y_codes, tb);
          return IndexOfProjectivePointCodes(mdim, y_codes, tb);
        }
        std::vector<FqElt> alpha =
            ProjectivePointFqOfIndex(mdim, idx, F);
        return IndexOfProjectivePointFq(mdim, ApplyActionOnHom(ListAct[i_gen], alpha, F), F);
      };
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
      // the tables against the action on F_q, on the first points (checking
      // every image costs the computation without the tables)
      if (tables) {
        for (size_t idx = 0; idx < std::min(n_point, size_t(1000)); idx++) {
          std::vector<FqElt> alpha = ProjectivePointFqOfIndex(mdim, idx, F);
          for (size_t i_gen = 0; i_gen < ListAct.size(); i_gen++) {
            if (image(i_gen, idx) !=
                IndexOfProjectivePointFq(mdim, ApplyActionOnHom(ListAct[i_gen], alpha, F), F)) {
              std::cerr << "GENUS_GROUP: the tables of F_q disagree\n";
              throw TerminalException{1};
            }
          }
        }
      }
#endif
#ifdef DEBUG_GENUS_ENUMERATION_GROUP
      size_t n_orbit = 0;
#endif
      bool closed = false;
      auto visit = [&](size_t idx) -> bool {
#ifdef DEBUG_GENUS_ENUMERATION_GROUP
        n_orbit++;
#endif
        std::vector<FqElt> alpha =
            ProjectivePointFqOfIndex(mdim, idx, F);
        ModMatrix S_rows = HomOfPoint(tp, theta_pow, alpha, p);
        if (!tp.isotypic_isotropic) {
          if (p == 2) {
            for (int i = 0; i < S_rows.rows(); i++) {
              if (!IsSingularModTwo(S_rows, i, gm.A)) {
                return false;
              }
            }
          }
          ModMatrix SAS = ModMatrixProduct(
              ModMatrixProduct(S_rows, A_p, p),
              ModMatrix(S_rows.transpose()), p);
          if (!SAS.isZero()) {
            return false;
          }
        }
        std::optional<ModMatrix> St =
            LiftIsotropicSubmodule(S_rows, gm.A, gm.elt2, gm.eltinv2, p);
        if (!St) {
          return false;
        }
        GramIsometries<T> nb =
            GroupNeighborPair<T, Tint>(A, ListP, *St, gm.A, p, os);
        if (f_insert(nb.gram, nb.isometries)) {
          result.ListNewClassPerPrime[i_prime]++;
        }
        closed = (result.accumulated_mass >= TotalMass);
        return closed;
      };
      int mode = visit_mode(n_point, pos, i_type);
      visit_random(mode, pos, p, n_point, visit);
      if (mode == 1 || (mode == 3 && !closed)) {
        IndexOrbitForEach(n_point, ListAct.size(), image, visit);
      }
#ifdef DEBUG_GENUS_ENUMERATION_GROUP
      os << "GENUS_GROUP: class " << (pos + 1) << " p=" << p << " type dim="
         << tp.S0.space.basis.rows() << " q=" << F.q << " m=" << mdim
         << " orbits visited=" << n_orbit << "\n";
#endif
      if (closed) {
        return;
      }
    }
  };
  /*
    The neighbors of a class are taken among the G-submodules (the module
    path, valid for any group) or, for an abelian group, among the joint
    eigenvectors (a special case, cheaper at the primes where the
    characters have their values in F_p but blind at the others). For an
    abelian group the module path is taken when its cheapest prime visits
    fewer points: C3 on A2^12 has no eigenvector over F_2 and its
    eigenspaces over F_7 have 2.3 10^9 points each, while the module
    neighbors at 2 visit P^11(F_4), 5.6 10^6 points, and close the genus.
   */
  bool module_path = !abelian;
  auto expand_at = [&](size_t pos, Tint const &p_T, size_t i_prime) -> void {
    // the residue arithmetic starts here
    T_small_prime p = UniversalScalarConversion<T_small_prime, Tint>(p_T);
    i_prime_cur = i_prime;
    if (module_path) {
      expand_at_module(pos, p, i_prime);
      return;
    }
    MyMatrix<T> A = ListPairWork[pos].gram;
    std::vector<MyMatrix<T>> ListP = ListPairWork[pos].isometries;
    MyMatrix<Tint> G_int = UniversalMatrixConversion<Tint, T>(A);
    std::vector<MyMatrix<Tint>> ListP_int =
        UniversalStdVectorMatrixConversion<Tint, T>(ListP);
    std::vector<EigenspaceData> ListEig =
        ComputeJointEigenspaces(ListP_int, p);
    // The small eigenspaces first: their projective spaces are cheap, and
    // the mass may close before a large one is ever cut into orbits.
    std::stable_sort(ListEig.begin(), ListEig.end(),
                     [](EigenspaceData const &x, EigenspaceData const &y) {
                       return x.space.basis.rows() < y.space.basis.rows();
                     });
    for (size_t i_space = 0; i_space < ListEig.size(); i_space++) {
      EigenspaceData &ed = ListEig[i_space];
      int k = UniversalScalarConversion<int, Eigen::Index>(ed.space.basis.rows());
      std::vector<MyMatrix<Tint>> ListGenEig;
      for (auto &h : ListAutInfo[pos].ListGen) {
        ListGenEig.push_back(EigenspaceAction(ed, h, p));
      }
#ifdef DEBUG_GENUS_ENUMERATION_GROUP
      size_t n_orbit = 0;
#endif
      bool closed = false;
      auto visit_line = [&](size_t i_line) -> bool {
#ifdef DEBUG_GENUS_ENUMERATION_GROUP
            n_orbit++;
#endif
            ModVector c =
                ProjectiveLineOfIndex(k, p, i_line);
            std::optional<ModVector> opt_v =
                EigenvectorNeighborVector(ed, c, G_int, p);
            if (!opt_v) {
              return false;
            }
            std::optional<GramIsometries<T>>
                opt = GenusNeighborPair<T, Tint>(G_int, ListP, *opt_v, p, os);
            if (!opt) {
              return false;
            }
            if (f_insert(opt->gram, opt->isometries)) {
              result.ListNewClassPerPrime[i_prime]++;
            }
            closed = (result.accumulated_mass >= TotalMass);
            return closed;
          };
      size_t n_line = NumberProjectiveLines(k, p);
      int mode = visit_mode(n_line, pos, i_space);
      visit_random(mode, pos, p, n_line, visit_line);
      if (mode == 1 || (mode == 3 && !closed)) {
        // the form on the coordinates, for the eigenvalues +-1 only: the
        // other eigenspaces are totally isotropic
        ModMatrix form(0, 0);
        T_residue form_mod = (p == 2) ? 4 : p;
        if (ed.is_real) {
          MyMatrix<Tint> B =
              UniversalMatrixConversion<Tint, T_residue>(ed.space.basis);
          form = ModMatrixOfMatrix(B * G_int * B.transpose(),
                                   form_mod);
        }
        ProjectiveLineOrbitForEach<Tint>(k, p, ListGenEig,
                                         form, form_mod, visit_line);
      }
#ifdef DEBUG_GENUS_ENUMERATION_GROUP
      os << "GENUS_GROUP: class " << (pos + 1) << " p=" << p
         << " lambda=" << ed.lambda << " dim=" << k << " orbits visited="
         << n_orbit << "\n";
#endif
      if (closed) {
        return;
      }
    }
  };
  // the primes that may be used, in this order
  std::vector<Tint> ListCandidate;
  size_t n_prime_max = max_n_prime;
  if (prime != Tint(0)) {
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
    if (!IsGoodNeighborPrime(prime, m, det, scalar)) {
      std::cerr << "GENUS_GROUP: the prime " << prime
                << " divides m det, which the callers check\n";
      throw TerminalException{1};
    }
#endif
    if (abelian) {
      std::vector<MyMatrix<Tint>> ListP_int =
          UniversalStdVectorMatrixConversion<Tint, T>(ListPairWork[0].isometries);
      module_path = EigenNeighborCost<Tint>(ListP_int, prime) == 0;
    }
    ListCandidate = {prime};
    n_prime_max = 1;
  } else {
    if (abelian) {
      std::vector<Tint> ListEigen = OrderedNeighborPrimes<T, Tint>(
          ListPairWork[0].isometries, m, det, scalar);
      std::vector<Tint> ListModule = OrderedNeighborPrimesModule<T, Tint>(
          ListPairWork[0].gram, ListPairWork[0].isometries, m, det);
      std::vector<MyMatrix<Tint>> ListP_int =
          UniversalStdVectorMatrixConversion<Tint, T>(ListPairWork[0].isometries);
      double cost_eigen =
          EigenNeighborCost<Tint>(ListP_int, ListEigen[0]);
      double cost_module = ModuleNeighborCost(
          ListPairWork[0].gram, ListPairWork[0].isometries, ListModule[0]);
      module_path = cost_module < cost_eigen;
      ListCandidate = module_path ? ListModule : ListEigen;
#ifdef DEBUG_GENUS_ENUMERATION_GROUP
      os << "GENUS_GROUP: abelian group, eigenvector neighbors at "
         << ListEigen[0] << " visit " << cost_eigen
         << " points, module neighbors at " << ListModule[0] << " visit "
         << cost_module << ", the " << (module_path ? "module" : "eigenvector")
         << " path\n";
#endif
    } else {
      ListCandidate = OrderedNeighborPrimesModule<T, Tint>(
          ListPairWork[0].gram, ListPairWork[0].isometries, m, det);
    }
  }
  std::vector<size_t> next_expand;
  while (result.accumulated_mass < TotalMass) {
    size_t i_work = result.ListPrimeUsed.size();
    for (size_t i = 0; i < result.ListPrimeUsed.size(); i++) {
      if (next_expand[i] < ListPairWork.size()) {
        i_work = i;
        break;
      }
    }
    if (i_work == result.ListPrimeUsed.size()) {
      // the deferred orbits of the medium spaces at the primes in use
      bool did_orbits = false;
      for (size_t i = 0; i < deferred.size() &&
                         result.accumulated_mass < TotalMass;
           i++) {
        if (!deferred[i]) {
          continue;
        }
        deferred[i] = 0;
        did_orbits = true;
        orbit_phase = true;
        size_t n_class = ListPairWork.size();
        for (size_t pos = 0;
             pos < n_class && result.accumulated_mass < TotalMass; pos++) {
          expand_at(pos, result.ListPrimeUsed[i], i);
        }
        orbit_phase = false;
      }
      if (did_orbits) {
        continue;
      }
      if (result.ListPrimeUsed.size() == n_prime_max ||
          result.ListPrimeUsed.size() == ListCandidate.size()) {
        break;
      }
      result.ListPrimeUsed.push_back(ListCandidate[i_work]);
      result.ListNewClassPerPrime.push_back(0);
      next_expand.push_back(0);
      continue;
    }
    expand_at(next_expand[i_work], result.ListPrimeUsed[i_work], i_work);
    next_expand[i_work]++;
  }
  // more random points while the mass is not closed
  while (more_rounds && result.accumulated_mass < TotalMass &&
         i_round < max_final_rounds) {
    i_round++;
    n_sample *= sample_growth;
    more_rounds = false;
    for (size_t i_prime = 0;
         i_prime < result.ListPrimeUsed.size() &&
         result.accumulated_mass < TotalMass;
         i_prime++) {
      for (size_t pos = 0;
           pos < ListPairWork.size() && result.accumulated_mass < TotalMass;
           pos++) {
        expand_at(pos, result.ListPrimeUsed[i_prime], i_prime);
      }
    }
  }
  result.complete = (result.accumulated_mass == TotalMass);
#ifdef TIMINGS_GENUS_ENUMERATION_GROUP
  os << "|GENUS_GROUP: GenusEnumerationGroup|=" << time_total << "\n";
#endif
  return result;
}

template <typename T, typename Tint, typename Tgroup>
void WriteGenusEnumerationGroupResult(
    std::ostream &os, GenusEnumerationGroupResult<T, Tint, Tgroup> const &result,
    std::string const &OutFormat) {
  if (OutFormat == "Summary") {
    os << "primes used (new classes found):";
    for (size_t i = 0; i < result.ListPrimeUsed.size(); i++) {
      os << " " << result.ListPrimeUsed[i] << " ("
         << result.ListNewClassPerPrime[i] << ")";
    }
    os << "\n";
    os << "classes of pairs = " << result.ListGram.size() << "\n";
    os << "accumulated mass = " << result.accumulated_mass << "\n";
    os << "target mass = " << result.target_mass << "\n";
    os << "complete = " << (result.complete ? "true" : "false") << "\n";
    if (result.mass_exceeded()) {
      // the classes found weigh more than the target: the target is wrong,
      // for a non-abelian group typically a local factor at p | |G|
      os << "mass exceeded = true\n";
    }
    return;
  }
  if (OutFormat == "GAP") {
    os << "return rec(ListGram:=[";
    for (size_t i = 0; i < result.ListGram.size(); i++) {
      os << (i > 0 ? ",\n" : "");
      WriteMatrixGAP(os, result.ListGram[i]);
    }
    // one isometry: ListIsom as in the cyclic case; otherwise the lists
    bool single = true;
    for (auto const &ListIsom : result.ListListIsom) {
      single = single && (ListIsom.size() == 1);
    }
    os << "],\n " << (single ? "ListIsom" : "ListListIsom") << ":=[";
    for (size_t i = 0; i < result.ListListIsom.size(); i++) {
      os << (i > 0 ? ",\n" : "");
      if (single) {
        WriteMatrixGAP(os, result.ListListIsom[i][0]);
      } else {
        os << "[";
        for (size_t j = 0; j < result.ListListIsom[i].size(); j++) {
          os << (j > 0 ? ", " : "");
          WriteMatrixGAP(os, result.ListListIsom[i][j]);
        }
        os << "]";
      }
    }
    os << "],\n ListCentralizerOrder:=[";
    for (size_t i = 0; i < result.ListCentralizerOrder.size(); i++) {
      os << (i > 0 ? ", " : "") << result.ListCentralizerOrder[i];
    }
    os << "],\n accumulated_mass:=" << result.accumulated_mass
       << ",\n target_mass:=" << result.target_mass
       << ",\n complete:=" << (result.complete ? "true" : "false")
       << ",\n mass_exceeded:=" << (result.mass_exceeded() ? "true" : "false")
       << ",\n ListPrimeUsed:=[";
    for (size_t i = 0; i < result.ListPrimeUsed.size(); i++) {
      os << (i > 0 ? ", " : "") << result.ListPrimeUsed[i];
    }
    os << "],\n ListNewClassPerPrime:=[";
    for (size_t i = 0; i < result.ListNewClassPerPrime.size(); i++) {
      os << (i > 0 ? ", " : "") << result.ListNewClassPerPrime[i];
    }
    os << "]);\n";
    return;
  }
#ifdef SANITY_CHECK_GENUS_ENUMERATION_GROUP
  std::cerr << "GENUS_GROUP: unknown OutFormat=" << OutFormat
            << " (Summary or GAP), which GENUS_EnumerateIsometry checks\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

// clang-format off
#endif  // SRC_GENERA_GENUSENUMERATIONGROUP_H_
// clang-format on
