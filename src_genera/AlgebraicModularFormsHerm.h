// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_ALGEBRAICMODULARFORMSHERM_H_
#define SRC_GENERA_ALGEBRAICMODULARFORMSHERM_H_

// clang-format off
#include "AlgebraicModularFormsZ.h"
#include "HermitianEnumeration.h"
#include "HermitianGenusMass.h"
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
# define DEBUG_ALGEBRAIC_MODULAR_FORMS_HERM
#endif

#ifdef TIMINGS
# define TIMINGS_ALGEBRAIC_MODULAR_FORMS_HERM
#endif

#ifdef SANITY_CHECK
# define SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
#endif

/*
  Algebraic modular forms of trivial weight for the unitary group of a
  genus of positive definite Hermitian lattices over a CM field E, from the
  list of its classes (GENUS_HermitianEnumerate, OutFormat CPP, read by
  GENUS_MPI_AlgebraicModularForms), with a level structure at an ideal n
  of O_E or none: the analogue over E of AlgebraicModularFormsZ.h, whose
  result type and checks it shares.

  The states are the pairs (L_j, O), O an orbit of U(L_j) on the level
  lines of L_j / n L_j, a single state per class without a level. A level
  line is a free summand O x + n L of rank one of L / n L (the submodule
  O x + n L / n L is isomorphic to O / n) that is the reduction of an
  isotropic vector, the analogue of the cusp of Gamma_0(n): h(x, x) is in
  the ideal I by which h(x, x) moves when x moves by n L, at the primes
  under n (HermLevelOfLattice). I is the trace ideal Tr_{E/K_0}(n) except
  at a ramified dyadic prime, where it can be larger, and the level lines
  are then a union of orbits of the local unitary group. At a split prime
  the condition is empty (all the lines), at an inert or odd ramified
  prime it is h(x, x) in P. At a prime level the lines are those of the projective space of
  L / P L (OrderLineSpace); otherwise they are enumerated in L / n L and
  keyed by the Hermite normal form of O x + n L.

  The Hecke operator T_P at a prime P of E where the genus is unimodular:
  the entry (L_i, O) -> (L_j, O') counts the pairs (x, l), x a line of
  L_i / C L_i and M one of its neighbors (OrderLatticeNeighbor.h: one for a
  split prime, several for an inert or ramified one) with M ~ L_j, l a line
  of O carried into O' by the isometry M -> L_j (M and L_i agree away from
  P, so M / N M = L_i / N L_i). Summed over the orbits X of U(L_i) on the
  lines, it is |X| / |O| times the number of l in O sent to O'. The
  neighbors are recognized by the decision tree of LatticeInvariantFamily.h
  on the pairs (G, G Omega^T) of OrderPairOfBasis, which separates the
  Hermitian classes. The adjoint of T_P for the inner product |O| / |U(L)|
  of the states is T_conj(P): T_P is self-adjoint at an inert or ramified
  prime, and T_P, T_conj(P) are both computed at a split one.

  References:
  - B. H. Gross, Algebraic modular forms, Israel J. Math. 113 (1999), 61-93.
    (algebraic modular forms)
  - M. Greenberg and J. Voight, Lattice methods for algebraic modular forms on
    classical groups, in: Computations with Modular Forms, Contrib. Math.
    Comput. Sci. 6, Springer, 2014, 147-179. (the lattice method, the levels)
  - A. Schiemann, Classification of Hermitian forms with the neighbour method,
    J. Symbolic Comput. 26 (1998), 487-508. (Hermitian neighbours)
  - R. Jacobowitz, Hermitian forms over local fields, Amer. J. Math. 84 (1962),
    441-465. (the local Hermitian spaces)
  - J. Yang, Wildly ramified unitary local models for special parahorics. The
    odd dimensional case, arXiv:2406.16774. (the offset between the trace and
    the norms)
  - S. Brandhorst and T. Hofmann, Generation of local unitary groups, with an
    appendix by S. Manthe, arXiv:2104.12529. (the generation of local unitary
    groups)
  - W. Landherr, Äquivalenz Hermitescher Formen über einem beliebigen
    algebraischen Zahlkörper, Abh. Math. Sem. Univ. Hamburg 11 (1935), 245-248.
    (the classification of Hermitian spaces)
 */

// The pair of OrderPairOfBasis in Tint (both are integral).
template <typename T, typename Tint>
std::pair<MyMatrix<Tint>, MyMatrix<Tint>>
OrderPairOfBasisInt(RealifiedRing<T, Tint> const &ring, MyMatrix<T> const &A) {
  std::vector<MyMatrix<T>> l_mat = OrderPairOfBasis(ring, A);
  return {UniversalMatrixConversion<Tint, T>(l_mat[0]),
          UniversalMatrixConversion<Tint, T>(l_mat[1])};
}

/*
  A level n = prod P_i^{e_i}: the Z-basis of n (in the coordinates of the
  basis of O_E), its norm N(n), which kills O_E / n, and for each P_i the
  valuation of Tr_{E/K_0}(n) O_E at P_i, replaced by that of the ideal I of
  HermLevelOfLattice once the lattice is known.
 */
template <typename Tint> struct HermLevel {
  std::vector<PrimeIdeal<Tint>> l_prime;
  std::vector<int> l_exp;
  MyMatrix<Tint> ideal;
  Tint norm = Tint(1);
  std::vector<int> l_tau;
  std::string name;
  bool is_prime() const { return l_prime.size() == 1 && l_exp[0] == 1; }
};

template <typename T, typename Tint>
HermLevel<Tint> HermGetLevel(NumberFieldOrder<T, Tint> const &ord,
                             std::vector<PrimeIdeal<Tint>> const &l_prime,
                             std::vector<int> const &l_exp) {
  int d = ord.deg;
  HermLevel<Tint> lev;
  lev.l_prime = l_prime;
  lev.l_exp = l_exp;
  lev.ideal = IdentityMat<Tint>(d);
  for (size_t i = 0; i < l_prime.size(); i++) {
    lev.name += (i > 0 ? " " : "") + l_prime[i].name;
    if (l_exp[i] > 1) {
      lev.name += "^" + std::to_string(l_exp[i]);
    }
    for (int k = 0; k < l_exp[i]; k++) {
      MyMatrix<Tint> const &P = l_prime[i].ideal;
      MyMatrix<Tint> Gen(lev.ideal.rows() * P.rows(), d);
      for (int a = 0; a < lev.ideal.rows(); a++) {
        for (int b = 0; b < P.rows(); b++) {
          MyVector<Tint> pr =
              ord.product(GetMatrixRow(lev.ideal, a), GetMatrixRow(P, b));
          for (int c = 0; c < d; c++) {
            Gen(a * P.rows() + b, c) = pr(c);
          }
        }
      }
      lev.ideal = GetZbasis(Gen);
      lev.norm *= MyPow<Tint>(l_prime[i].ell, l_prime[i].f);
    }
  }
  // Tr(n) is the Z-span of the traces of a Z-basis (it is an O_{K_0}
  // module), so its valuation is the least one of these traces.
  for (auto const &P : l_prime) {
    int tau = 1 << 28;
    for (int a = 0; a < lev.ideal.rows(); a++) {
      MyVector<Tint> b = GetMatrixRow(lev.ideal, a);
      MyVector<Tint> tr = b + ord.conjugate(b);
      tau = std::min(tau, PrimeIdealVal<T, Tint>(ord, P,
                                                UniversalVectorConversion<T, Tint>(tr)));
    }
    lev.l_tau.push_back(tau);
  }
  return lev;
}

// Whether h(x, x) is in the ideal of l_tau at the primes of n (Tr(n), or I
// after HermLevelOfLattice): x is isotropic mod n.
template <typename T, typename Tint>
bool HermLevelIsotropic(OrderLattice<T, Tint> const &L,
                        HermLevel<Tint> const &lev, std::vector<int64_t> const &z) {
  int n = L.n();
  MyVector<Tint> x(n);
  for (int k = 0; k < n; k++) {
    x(k) = UniversalScalarConversion<Tint, int64_t>(z[k]);
  }
  MyVector<T> hxx = L.form(x, x);
  for (size_t i = 0; i < lev.l_prime.size(); i++) {
    if (PrimeIdealVal<T, Tint>(*L.ord, lev.l_prime[i], hxx) < lev.l_tau[i]) {
      return false;
    }
  }
  return true;
}

/*
  The ideal I by which h(x, x) moves when x moves by n L: moving x by y in
  n L changes h(x, x) by Tr h(x, y) + h(y, y), so I = Tr(n) + the ideal of
  the h(y, y), y in n L, at the primes of n (h(y, y) is a sum of the terms
  h(y_a, y_a) and Tr h(y_a, y_b) over a Z-basis of n L, with integral
  coefficients, and Tr h(b, y) is in Tr(n s(L))). Wherever I = Tr(n) this
  changes nothing. At a ramified dyadic prime I can be larger: over
  Q(sqrt -2), with P the prime over 2 and L = O_E^4 with h = I, Tr(P) = 4 Z
  while x and x + sqrt(-2) e_1 have h(x, x) = 4 and 6 for x = e_1 + e_2 +
  e_3 + e_4, and I = 2 Z. The test h(x, x) in I is then defined on L / n L
  and kept by U(L_P), so the level lines form a set stable under the local
  unitary group, a valid level (Greenberg-Voight, Lattice methods for
  algebraic modular forms, section 2), possibly the union of several orbits
  of U(L_P). Bruhat-Tits theory in residue characteristic two works with
  the pseudo-quadratic form h(x, x) / 2 modulo the trace zero elements,
  whose offset is that between Tr and the norms (J. Yang, arXiv:2406.16774,
  section 2.2). I is a local invariant of L, the same in the whole genus.
  The function replaces the valuations l_tau of Tr(n) by those of I.
 */
template <typename T, typename Tint>
HermLevel<Tint> HermLevelOfLattice(OrderLattice<T, Tint> const &L,
                                   HermLevel<Tint> const &lev) {
  HermLevel<Tint> res = lev;
  int n = L.n();
  MyMatrix<Tint> nL = OrderIdealTimesLattice(L, lev.ideal);
  auto lower = [&](MyVector<T> const &x) -> void {
    for (size_t i = 0; i < res.l_prime.size(); i++) {
      res.l_tau[i] = std::min(res.l_tau[i],
                              PrimeIdealVal<T, Tint>(*L.ord, res.l_prime[i], x));
    }
  };
  // Tr h(u, v) = h(u, v) + h(v, u), as elements of E
  auto tr_h = [&](MyVector<Tint> const &u, MyVector<Tint> const &v) -> MyVector<T> {
    return L.form(u, v) + L.form(v, u);
  };
  for (int a = 0; a < nL.rows(); a++) {
    MyVector<Tint> ya = GetMatrixRow(nL, a);
    lower(L.form(ya, ya));
    for (int b = a + 1; b < nL.rows(); b++) {
      lower(tr_h(ya, GetMatrixRow(nL, b)));
    }
    for (int k = 0; k < n; k++) {
      MyVector<Tint> bk = ZeroVector<Tint>(n);
      bk(k) = 1;
      lower(tr_h(bk, ya));
    }
  }
  return res;
}

/*
  The lines of L / n L: at a prime level the projective space of L / P L
  (every line, the level ones found by HermLevelIsotropic), otherwise the
  level lines only, enumerated over the N(n)^m vectors of L / n L and keyed
  by the Hermite normal form of O x + n L (HnfKeyModM, modulo N(n)).
 */
struct HermLevelSpace {
  bool general = false;
  OrderLineSpace ls;
  int n = 0;
  int64_t M = 1;
  // n L in the coordinates of L, the multiplications by the basis of O_E,
  // modulo M
  std::vector<std::vector<int64_t>> rows_nL;
  std::vector<std::vector<int64_t>> l_mult;
  std::vector<std::vector<int64_t>> l_line;
  std::map<std::vector<int64_t>, size_t> map_line;
  int64_t modulus() const { return general ? M : ls.ell(); }
  size_t n_line() const { return general ? l_line.size() : ls.n_line(); }
  std::vector<int64_t> line_vector(size_t const &idx) const {
    return general ? l_line[idx] : ls.line_vector(idx);
  }
  std::vector<int64_t> line_key(std::vector<int64_t> const &z) const {
    std::vector<std::vector<int64_t>> rows = rows_nL;
    for (auto const &Om : l_mult) {
      std::vector<int64_t> zO(n, 0);
      for (int j = 0; j < n; j++) {
        int64_t sum = 0;
        for (int k = 0; k < n; k++) {
          sum = (sum + ResidueModPrime(z[k], M) * Om[k * n + j]) % M;
        }
        zO[j] = sum;
      }
      rows.push_back(zO);
    }
    return HnfKeyModM(rows, n, M);
  }
  std::optional<size_t> line_index(std::vector<int64_t> const &z) const {
    if (!general) {
      return ls.line_index(z);
    }
    auto iter = map_line.find(line_key(z));
    if (iter == map_line.end()) {
      return {};
    }
    return iter->second;
  }
};

template <typename T, typename Tint>
HermLevelSpace HermGetLevelSpace(OrderLattice<T, Tint> const &L,
                                 HermLevel<Tint> const &lev) {
  HermLevelSpace res;
  int n = L.n();
  res.n = n;
  if (lev.is_prime()) {
    res.ls = OrderLineSpaceOf(L, lev.l_prime[0]);
    return res;
  }
  res.general = true;
  // the N(n)^m vectors of L / n L are listed, and the products of two
  // residues modulo N(n) are in int64_t
  if (lev.norm >= Tint(1L << 31)) {
    std::cerr << "AMFH: the norm " << lev.norm
              << " of the level is beyond 2^31\n";
    throw TerminalException{1};
  }
  int64_t M = UniversalScalarConversion<int64_t, Tint>(lev.norm);
  res.M = M;
  MyMatrix<Tint> nL = OrderIdealTimesLattice(L, lev.ideal);
  for (int i = 0; i < nL.rows(); i++) {
    std::vector<int64_t> r(n);
    for (int j = 0; j < n; j++) {
      r[j] = order_residue(nL(i, j), M);
    }
    res.rows_nL.push_back(r);
  }
  for (auto const &Om : L.Omega) {
    std::vector<int64_t> om(n * n);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        om[i * n + j] = order_residue(Om(i, j), M);
      }
    }
    res.l_mult.push_back(om);
  }
  // a transversal of L / n L from the diagonal of the key of n L, and the
  // free lines: the index of O x + n L is N(n)^{m - 1}
  std::vector<int64_t> H = HnfKeyModM(res.rows_nL, n, M);
  int d = L.ord->deg;
  int m = n / d;
  Tint target = MyPow<Tint>(UniversalScalarConversion<Tint, int64_t>(M), m - 1);
  std::vector<int64_t> diag(n);
  for (int i = 0; i < n; i++) {
    diag[i] = H[i * n + i];
  }
  // the vectors of the transversal, which are all visited, by an odometer
  // on 0 <= z[i] < diag[i] (their number is not needed)
  std::vector<int64_t> z(n, 0);
  for (bool more = true; more;) {
    std::vector<int64_t> z_cur = z;
    more = false;
    for (int i = 0; i < n; i++) {
      z[i]++;
      if (z[i] < diag[i]) {
        more = true;
        break;
      }
      z[i] = 0;
    }
    std::vector<int64_t> const &zc = z_cur;
    std::vector<int64_t> key = res.line_key(zc);
    Tint index(1);
    for (int i = 0; i < n; i++) {
      index *= UniversalScalarConversion<Tint, int64_t>(key[i * n + i]);
    }
    if (index != target || res.map_line.count(key) == 1) {
      continue;
    }
    if (!HermLevelIsotropic(L, lev, zc)) {
      continue;
    }
    res.map_line[key] = res.l_line.size();
    res.l_line.push_back(zc);
  }
  return res;
}

/*
  The level orbits of a lattice: for each line of ls (the lines of L / n
  L), its orbit under the generators, -1 for a line that is not a level
  line, and the size of every orbit; no orbit when L / N L has no level
  line (the caller reports it).
 */
template <typename T, typename Tint>
AmfZLevelData HermAmfLevelOrbits(OrderLattice<T, Tint> const &L,
                                 HermLevelSpace const &ls,
                                 HermLevel<Tint> const &lev,
                                 std::vector<MyMatrix<Tint>> const &l_gen) {
  int n = L.n();
  int64_t ell = ls.modulus();
  size_t n_line = ls.n_line();
  // -2: a level line whose orbit is not known yet (the lines of a general
  // level space are all level lines)
  AmfZLevelData data;
  data.orbit_of_line.assign(n_line, -1);
  for (size_t idx = 0; idx < n_line; idx++) {
    if (ls.general || HermLevelIsotropic(L, lev, ls.line_vector(idx))) {
      data.orbit_of_line[idx] = -2;
    }
  }
  std::vector<std::vector<int64_t>> gen_red;
  for (auto const &g : l_gen) {
    std::vector<int64_t> gr(n * n);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        gr[i * n + j] = order_residue(g(i, j), ell);
      }
    }
    gen_red.push_back(gr);
  }
  std::vector<size_t> stack;
  std::vector<int64_t> w(n);
  for (size_t idx = 0; idx < n_line; idx++) {
    if (data.orbit_of_line[idx] != -2) {
      continue;
    }
    int64_t o = static_cast<int64_t>(data.orbit_size.size());
    data.orbit_of_line[idx] = o;
    stack.push_back(idx);
    size_t size = 0;
    while (!stack.empty()) {
      size_t cur = stack.back();
      stack.pop_back();
      size++;
      std::vector<int64_t> z = ls.line_vector(cur);
      for (auto const &gr : gen_red) {
        ResidueRowTimesMatrix(z, gr, n, ell, w);
        std::optional<size_t> opt = ls.line_index(w);
        if (opt && data.orbit_of_line[*opt] == -2) {
          data.orbit_of_line[*opt] = o;
          stack.push_back(*opt);
        }
      }
    }
    data.orbit_size.push_back(size);
  }
  return data;
}

/*
  The local part of the blocks of LevelBlocks (AmfStateBlocks): the orbits
  of the class L that a symmetry of L_P sends to each other, at the level
  primes P. The states of a block are the forms of the level given by one
  orbit of prod_{P | n} U(L_P) on the level lines. Two tools give it:
  - The neighbour isometries of the Hecke operators at q not dividing n are
    the identity at P, and by strong approximation for SU the walks in the
    q-neighbour graph are dense in SU(L_P): the support of the operators
    joins the states of one orbit of SU(L_P) (AmfStateBlocks).
  - The determinant: det U(L_P) = det S(L_P), S(L_P) generated by the
    symmetries S_{s, sigma}(x) = x - h(x, s) sigma^{-1} s, Tr sigma = h(s, s),
    h(L, s) in sigma O, of L_P (Brandhorst-Hofmann, Generation of local
    unitary groups, arXiv:2104.12529; the rescaled Eichler isometries that
    U(L_P) also needs when the residue field is F_2 have determinant 1).
    With L_P unimodular and n = P^k, P^k-adically: one may take s primitive
    (scaling s by pi^j and sigma by N(pi)^j), so h(L, s) = O and w = v(sigma)
    <= 0, and S = id modulo P^k L when w <= -k. For -k < w <= 0 the action
    of S on L / P^k L depends on s modulo P^M L, M = k + v(2), and on sigma
    modulo P^{k + 2 w}: moving s by d in P^M L moves h(x, s) sigma^{-1} s by
    P^{M - w} L and h(s, s) / 2, hence sigma, by P^{M - v(2)}; moving sigma
    by t moves sigma^{-1} by P^{v(t) - 2 w}. So every symmetry acts on L / n
    L as one with s in a transversal of L / P^M L and sigma = h(s, s) / 2 +
    c theta_0 (theta_0 = theta - conj(theta), c in Q) in a transversal of
    the classes of valuation w modulo P^{k + 2 w}. The s are scaled by an
    integer that is 1 at ell and kills L at the other primes of n, and c is
    a unit at them, so that S is the identity there.
  Over an imaginary quadratic field, with L unimodular at the level primes.
  At a split prime P with conj(P) not dividing n, U(L_P) = GL_m(Z_ell) and
  SL_m(Z_ell) = SU(L_P) is transitive on the lines: no symmetry is needed.
  The other cases are not done. max_vectors bounds the transversal.
 */
template <typename T, typename Tint>
void HermLevelLocalMerges(OrderLattice<T, Tint> const &L, size_t j,
                          HermLevelSpace const &ls, HermLevel<Tint> const &lev,
                          AmfZLevelData const &data, size_t max_vectors,
                          std::vector<std::array<size_t, 3>> &merges) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  int n = L.n();
  int d = ord.deg;
  if (d != 2) {
    std::cerr << "AMFH: LevelBlocks is done over an imaginary quadratic "
                 "field only, not over a field of degree " << d << "\n";
    throw TerminalException{1};
  }
  size_t n_prime = lev.l_prime.size();
  for (size_t i = 0; i < n_prime; i++) {
    if (!OrderLatticeIsUnimodularAt(L, lev.l_prime[i].ell)) {
      std::cerr << "AMFH: LevelBlocks needs the lattice unimodular at the "
                   "level prime " << lev.l_prime[i].name << "\n";
      throw TerminalException{1};
    }
    if (lev.l_prime[i].type == PrimeIdealType::Split) {
      for (size_t i2 = 0; i2 < n_prime; i2++) {
        if (i2 != i && lev.l_prime[i2].ell == lev.l_prime[i].ell) {
          std::cerr << "AMFH: LevelBlocks is not done when a split prime "
                       "and its conjugate divide the level\n";
          throw TerminalException{1};
        }
      }
    }
  }
  // the element a of E as a map of the realified lattice, x -> a x = x M
  auto mult_T = [&](MyVector<T> const &a) -> MyMatrix<T> {
    MyMatrix<T> M = ZeroMatrix<T>(n, n);
    for (int k = 0; k < d; k++) {
      if (a(k) != 0) {
        M += a(k) * UniversalMatrixConversion<T, Tint>(L.Omega[k]);
      }
    }
    return M;
  };
  // sigma^{-1} a in E: the product is x y = mult_matrix(x)^T y
  auto divide = [&](MyVector<T> const &a, MyVector<T> const &sigma) -> MyVector<T> {
    MyMatrix<T> Ms = ZeroMatrix<T>(d, d);
    for (int k = 0; k < d; k++) {
      Ms += sigma(k) * UniversalMatrixConversion<T, Tint>(ord.mult[k]);
    }
    return Inverse(MyMatrix<T>(Ms.transpose())) * a;
  };
  auto ceil_div = [](int a, int b) -> int {
    return (a >= 0) ? (a + b - 1) / b : -((-a) / b);
  };
  auto pow_T = [](T const &x, int e) -> T {
    T r(1);
    for (int k = 0; k < std::abs(e); k++) {
      r *= x;
    }
    return (e >= 0) ? r : T(1) / r;
  };
  int64_t mod_ls = ls.modulus();
  MyMatrix<T> G_T = UniversalMatrixConversion<T, Tint>(L.G);
  // the orbits of the class joined so far
  std::vector<size_t> parent(data.orbit_size.size());
  for (size_t o = 0; o < parent.size(); o++) {
    parent[o] = o;
  }
  auto find = [&](size_t o) -> size_t {
    while (parent[o] != o) {
      parent[o] = parent[parent[o]];
      o = parent[o];
    }
    return o;
  };
  MyVector<T> theta0(d);
  {
    MyVector<Tint> e1 = ZeroVector<Tint>(d);
    e1(1) = 1;
    theta0 = UniversalVectorConversion<T, Tint>(MyVector<Tint>(e1 - ord.conjugate(e1)));
  }
  for (size_t i = 0; i < n_prime; i++) {
    PrimeIdeal<Tint> const &P = lev.l_prime[i];
    if (P.type == PrimeIdealType::Split) {
      continue;
    }
    int k = lev.l_exp[i];
    Tint const &ell = P.ell;
    T ell_T = UniversalScalarConversion<T, Tint>(ell);
    MyVector<T> two = ZeroVector<T>(d);
    two(0) = 2;
    int v2 = PrimeIdealVal<T, Tint>(ord, P, two);
    int vtheta = PrimeIdealVal<T, Tint>(ord, P, theta0);
    int M = k + v2;
    HermLevel<Tint> levM = HermGetLevel<T, Tint>(ord, {P}, {M});
    if (levM.norm >= Tint(1L << 31)) {
      std::cerr << "AMFH: LevelBlocks, the norm " << levM.norm << " of P^" << M
                << " is beyond 2^31\n";
      throw TerminalException{1};
    }
    int64_t modM = UniversalScalarConversion<int64_t, Tint>(levM.norm);
    MyMatrix<Tint> PML = OrderIdealTimesLattice(L, levM.ideal);
    std::vector<std::vector<int64_t>> rows;
    for (int r = 0; r < PML.rows(); r++) {
      std::vector<int64_t> row(n);
      for (int c = 0; c < n; c++) {
        row[c] = order_residue(PML(r, c), modM);
      }
      rows.push_back(row);
    }
    std::vector<int64_t> H = HnfKeyModM(rows, n, modM);
    std::vector<int64_t> diag(n);
    Tint n_vect(1);
    for (int c = 0; c < n; c++) {
      diag[c] = H[c * n + c];
      n_vect *= UniversalScalarConversion<Tint, int64_t>(diag[c]);
    }
    if (n_vect > UniversalScalarConversion<Tint, size_t>(max_vectors)) {
      std::cerr << "AMFH: LevelBlocks, the " << n_vect << " vectors of L / "
                << P.name << "^" << M << " L are more than max_level_lines\n";
      throw TerminalException{1};
    }
    // the scaling a of s: 1 modulo ell^(M + 1), 0 modulo ell'^(k' + big) at
    // the other level primes, big covering the valuation of theta_0 there
    Tint a(1);
    std::vector<std::pair<Tint, int>> others;
    {
      Tint mod_ell = MyPow<Tint>(ell, M + 1);
      Tint mod_oth(1);
      for (size_t i2 = 0; i2 < n_prime; i2++) {
        if (lev.l_prime[i2].ell == ell) {
          continue;
        }
        Tint const &ell2 = lev.l_prime[i2].ell;
        int big = lev.l_exp[i2] + PrimeIdealVal<T, Tint>(ord, lev.l_prime[i2], theta0) + 2;
        others.push_back({ell2, lev.l_exp[i2]});
        mod_oth *= MyPow<Tint>(ell2, big);
      }
      a = chinese_remainder_theorem<Tint>({Tint(1), Tint(0)}, {mod_ell, mod_oth});
    }
    std::vector<int64_t> z(n, 0);
    std::vector<int64_t> wv(n);
    for (bool more = true; more;) {
      std::vector<int64_t> z_cur = z;
      more = false;
      for (int c = 0; c < n; c++) {
        z[c]++;
        if (z[c] < diag[c]) {
          more = true;
          break;
        }
        z[c] = 0;
      }
      MyVector<Tint> s0(n);
      for (int c = 0; c < n; c++) {
        s0(c) = UniversalScalarConversion<Tint, int64_t>(z_cur[c]);
      }
      // s primitive: h(L, s) = O
      int ws = 1 << 28;
      for (int b = 0; b < n; b++) {
        MyVector<Tint> eb = ZeroVector<Tint>(n);
        eb(b) = 1;
        ws = std::min(ws, PrimeIdealVal<T, Tint>(ord, P, L.form(eb, s0)));
      }
      if (ws != 0) {
        continue;
      }
      MyVector<Tint> s = a * s0;
      MyVector<T> s_T = UniversalVectorConversion<T, Tint>(s);
      MyVector<T> sigma0 = L.form(s, s) / T(2);
      int vsig0 = PrimeIdealVal<T, Tint>(ord, P, sigma0);
      for (int w = 0; w > -k; w--) {
        int prec = k + 2 * w;
        int lo = std::min(w, vsig0);
        int j0 = ceil_div(lo - vtheta, P.e);
        int j1 = std::max(j0, ceil_div(prec - vtheta, P.e));
        Tint n_rep = MyPow<Tint>(ell, j1 - j0);
        for (Tint r(0); r < n_rep; r += 1) {
          T c = pow_T(ell_T, j0) * UniversalScalarConversion<T, Tint>(r);
          // c + ell^j1 z, a unit at the other level primes
          T step = pow_T(ell_T, j1);
          bool found = others.empty();
          for (int zz = 0; !found; zz++) {
            T c2 = c + step * T(zz);
            bool ok = true;
            for (auto const &[ell2, k2] : others) {
              Tint num = GetNumerator_z(c2);
              if (num % ell2 == 0) {
                ok = false;
              }
            }
            if (ok) {
              c = c2;
              found = true;
            }
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
            if (!found && zz > 1000000) {
              std::cerr << "AMFH: no unit c at the other level primes\n";
              throw TerminalException{1};
            }
#endif
          }
          MyVector<T> sigma = sigma0 + c * theta0;
          if (IsZeroVector(sigma) || PrimeIdealVal<T, Tint>(ord, P, sigma) != w) {
            continue;
          }
          // S(x) = x - (sigma^{-1} h(x, s)) s, row b the image of e_b
          MyMatrix<T> S = IdentityMat<T>(n);
          for (int b = 0; b < n; b++) {
            MyVector<Tint> eb = ZeroVector<Tint>(n);
            eb(b) = 1;
            MyVector<T> cb = divide(L.form(eb, s), sigma);
            MyVector<T> img = mult_T(cb).transpose() * s_T;
            for (int c3 = 0; c3 < n; c3++) {
              S(b, c3) -= img(c3);
            }
          }
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
          if (S * G_T * S.transpose() != G_T) {
            std::cerr << "AMFH: a symmetry does not preserve the form\n";
            throw TerminalException{1};
          }
          for (auto const &[ell2, k2] : others) {
            T ell2_k = pow_T(UniversalScalarConversion<T, Tint>(ell2), k2);
            MyMatrix<T> D = S - IdentityMat<T>(n);
            for (int b = 0; b < n; b++) {
              for (int c3 = 0; c3 < n; c3++) {
                T q = D(b, c3) / ell2_k;
                if (GetNumerator_z(q) != 0 &&
                    GetDenominator_z(q) % ell2 == 0) {
                  std::cerr << "AMFH: a symmetry is not the identity at "
                               "another level prime\n";
                  throw TerminalException{1};
                }
              }
            }
          }
#endif
          std::vector<int64_t> S_red(n * n);
          for (int b = 0; b < n; b++) {
            for (int c3 = 0; c3 < n; c3++) {
              S_red[b * n + c3] = order_residue_rat(S(b, c3), mod_ls);
            }
          }
          for (size_t idx = 0; idx < data.orbit_of_line.size(); idx++) {
            int64_t o1 = data.orbit_of_line[idx];
            if (o1 < 0) {
              continue;
            }
            ResidueRowTimesMatrix(ls.line_vector(idx), S_red, n, mod_ls, wv);
            std::optional<size_t> opt = ls.line_index(wv);
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
            if (!opt || data.orbit_of_line[*opt] < 0) {
              std::cerr << "AMFH: a symmetry does not preserve the level "
                           "lines\n";
              throw TerminalException{1};
            }
#endif
            size_t r1 = find(static_cast<size_t>(o1));
            size_t r2 = find(static_cast<size_t>(data.orbit_of_line[*opt]));
            if (r1 != r2) {
              parent[std::max(r1, r2)] = std::min(r1, r2);
              merges.push_back({j, r1, r2});
            }
          }
        }
      }
    }
  }
}

/*
  Whether the Hermitian space E L is isotropic at P, a prime of E. Over
  the completion a Hermitian space is determined by its rank and the norm
  class of its determinant (Landherr, Jacobowitz), so it is isotropic in
  rank >= 3, never in rank 1, and in rank 2 when -det is a norm from E_P,
  the classes being multiplicative (the norms have index 2). At a split
  prime every space of rank >= 2 is isotropic.
 */
template <typename T, typename Tint>
bool HermLocalIsotropic(OrderLattice<T, Tint> const &L,
                        PrimeIdeal<Tint> const &P) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  int m = L.n() / ord.deg;
  if (m == 1) {
    return false;
  }
  if (m >= 3 || P.type == PrimeIdealType::Split) {
    return true;
  }
  std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, P.ell);
  std::optional<size_t> i_P;
  for (size_t j = 0; j < l_prime.size(); j++) {
    if (l_prime[j].ideal == P.ideal) {
      i_P = j;
    }
  }
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
  if (!i_P) {
    std::cerr << "AMFH: the prime " << P.name << " is not among those above "
              << P.ell << "\n";
    throw TerminalException{1};
  }
#endif
  int det_cls = LocalSymbolOfOrderLattice(L, l_prime, *i_P).det();
  MyVector<T> minus_one = ZeroVector<T>(ord.deg);
  minus_one(0) = T(-1);
  int minus_one_cls = HermLocalNormClass(ord, l_prime, *i_P, minus_one);
  return det_cls * minus_one_cls == 1;
}

/*
  Whether the lines of each orbit of U(L) on the level lines (data) are
  reductions of primitive isotropic vectors of L_P at every level prime P,
  the type Gamma_0 of their block (AmfStateBlocks): the property is kept
  by U(L_P) and by the Hecke moves, so it is one of the block. Decided on
  one line x0 per orbit, L being unimodular at P (HermLevelLocalMerges),
  so x0 is primitive there. With v = v_P, n = P^k and
      T = max(2 v(2) + 1, k + v(2)):
  - if y in P^k L has v(h(x, x)) >= T for x = x0 + y, x lifts: with
    h(x, z) = 1, x - (h(x, x) / 2) z has v(h) >= 2 v(h(x, x)) - 2 v(2),
    larger, and the corrections are in P^(v(h(x,x)) - v(2)) L, inside
    P^k L, so the Newton steps converge to an isotropic vector of
    x0 + P^k L (the scalar of the line does not matter, h(c x, c x) =
    N(c) h(x, x));
  - conversely an isotropic x' in x0 + P^k L has v(h(x', x')) >= T, and
    so has its class modulo P^T L (moving x' by d in P^T L moves h by Tr
    h(x', d) + h(d, d), of valuation >= T).
  So the search over a transversal of P^k L / P^T L decides it. At a
  split prime P (conj(P) not in n) every line lifts: x0 at P and 0 at
  conj(P) is isotropic and primitive. When E L is anisotropic at a level
  prime (HermLocalIsotropic) no line lifts and the search is skipped; it
  is run under the sanity check, which then requires it to find nothing.
 */
template <typename T, typename Tint>
std::vector<uint8_t> HermLevelOrbitIsotropic(OrderLattice<T, Tint> const &L,
                                             HermLevelSpace const &ls,
                                             HermLevel<Tint> const &lev,
                                             AmfZLevelData const &data,
                                             size_t max_vectors) {
  NumberFieldOrder<T, Tint> const &ord = *L.ord;
  int n = L.n();
  int d = ord.deg;
  size_t n_orbit = data.orbit_size.size();
  std::vector<uint8_t> result(n_orbit, 1);
  // one line of every orbit
  std::vector<std::optional<size_t>> repr(n_orbit);
  for (size_t idx = 0; idx < data.orbit_of_line.size(); idx++) {
    int64_t o = data.orbit_of_line[idx];
    if (o >= 0 && !repr[static_cast<size_t>(o)]) {
      repr[static_cast<size_t>(o)] = idx;
    }
  }
  for (size_t i = 0; i < lev.l_prime.size(); i++) {
    PrimeIdeal<Tint> const &P = lev.l_prime[i];
    if (P.type == PrimeIdealType::Split) {
      continue;
    }
    bool anisotropic = !HermLocalIsotropic(L, P);
#ifndef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
    if (anisotropic) {
      return std::vector<uint8_t>(n_orbit, 0);
    }
#endif
    int k = lev.l_exp[i];
    MyVector<T> two = ZeroVector<T>(d);
    two(0) = 2;
    int v2 = PrimeIdealVal<T, Tint>(ord, P, two);
    int T_val = std::max(2 * v2 + 1, k + v2);
    // a transversal of P^k L / P^T L: the box of the diagonal of the key of
    // P^T L in the coordinates of P^k L, the quotient being killed by
    // N(P^(T - k))
    MyMatrix<Tint> Bk = OrderIdealTimesLattice(L, HermGetLevel<T, Tint>(ord, {P}, {k}).ideal);
    MyMatrix<Tint> BT = OrderIdealTimesLattice(L, HermGetLevel<T, Tint>(ord, {P}, {T_val}).ideal);
    Tint mod_q = HermGetLevel<T, Tint>(ord, {P}, {T_val - k}).norm;
    if (mod_q >= Tint(1L << 31)) {
      std::cerr << "AMFH: LevelBlocks, the norm " << mod_q << " of P^"
                << (T_val - k) << " is beyond 2^31\n";
      throw TerminalException{1};
    }
    int64_t mod_q64 = UniversalScalarConversion<int64_t, Tint>(mod_q);
    MyMatrix<T> C = UniversalMatrixConversion<T, Tint>(BT) *
                    Inverse(UniversalMatrixConversion<T, Tint>(Bk));
    std::vector<std::vector<int64_t>> rows;
    for (int r = 0; r < C.rows(); r++) {
      std::vector<int64_t> row(n);
      for (int c = 0; c < n; c++) {
        row[c] = order_residue_rat(C(r, c), mod_q64);
      }
      rows.push_back(row);
    }
    std::vector<int64_t> H = HnfKeyModM(rows, n, mod_q64);
    std::vector<int64_t> diag(n);
    Tint n_vect(1);
    for (int c = 0; c < n; c++) {
      diag[c] = H[c * n + c];
      n_vect *= UniversalScalarConversion<Tint, int64_t>(diag[c]);
    }
    if (n_vect > UniversalScalarConversion<Tint, size_t>(max_vectors)) {
      std::cerr << "AMFH: LevelBlocks, the " << n_vect << " vectors of "
                << P.name << "^" << k << " L / " << P.name << "^" << T_val
                << " L are more than max_level_lines\n";
      throw TerminalException{1};
    }
    for (size_t o = 0; o < n_orbit; o++) {
      if (!result[o] || !repr[o]) {
        continue;
      }
      std::vector<int64_t> z0 = ls.line_vector(*repr[o]);
      MyVector<Tint> x0(n);
      for (int c = 0; c < n; c++) {
        x0(c) = UniversalScalarConversion<Tint, int64_t>(z0[c]);
      }
      bool found = false;
      std::vector<int64_t> z(n, 0);
      for (bool more = true; more && !found;) {
        MyVector<Tint> x = x0;
        for (int c = 0; c < n; c++) {
          if (z[c] != 0) {
            Tint zc = UniversalScalarConversion<Tint, int64_t>(z[c]);
            for (int c2 = 0; c2 < n; c2++) {
              x(c2) += zc * Bk(c, c2);
            }
          }
        }
        if (PrimeIdealVal<T, Tint>(ord, P, L.form(x, x)) >= T_val) {
          found = true;
        }
        more = false;
        for (int c = 0; c < n; c++) {
          z[c]++;
          if (z[c] < diag[c]) {
            more = true;
            break;
          }
          z[c] = 0;
        }
      }
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
      if (anisotropic && found) {
        std::cerr << "AMFH: an isotropic lift at " << P.name
                  << ", where the space is anisotropic\n";
        throw TerminalException{1};
      }
#endif
      result[o] = found ? 1 : 0;
    }
  }
  return result;
}

/*
  The row of the class i at the Hecke prime np. l_basis are the bases of
  the classes, family their decision tree (on the pairs), l_gen_i the
  generators of U(L_i). With a level, N is its ideal, level_ls the line
  spaces of L_j / N L_j and level the level orbits of every class.
 */
template <typename T, typename Tint, typename Tgroup>
AmfZRow<Tint> HermAmfComputeRow(NumberFieldOrder<T, Tint> const &ord,
                          RealifiedRing<T, Tint> const &ring,
                          std::vector<MyMatrix<T>> const &l_basis, size_t i,
                          NeighborPrime<T, Tint> const &np,
                          InvariantFamily<Tint> const &family,
                          std::vector<MyMatrix<Tint>> const &l_gen_i,
                          std::optional<HermLevel<Tint>> const &N,
                          std::vector<HermLevelSpace> const &level_ls,
                          std::vector<AmfZLevelData> const &level,
                          std::ostream &os) {
  MyMatrix<T> const &A_i = l_basis[i];
  OrderLattice<T, Tint> L = OrderLatticeOfBasis(ord, ring, A_i);
  int n = L.n();
#ifdef TIMINGS_ALGEBRAIC_MODULAR_FORMS_HERM
  MicrosecondTime time;
#endif
  OrderLineSpace ls = OrderLineSpaceOf(L, np.C);
  ProjectiveLineSelection l_orbit = LineSpaceOrbitRepresentatives(ls, l_gen_i);
#ifdef TIMINGS_ALGEBRAIC_MODULAR_FORMS_HERM
  os << "|AMFH: class " << i << " " << np.P.name << " line orbits|=" << time
     << "\n";
#endif
  // the sums of |X| times the number of lines of O sent to O2, divided by
  // |O| at the end
  std::map<std::tuple<size_t, size_t, size_t>, Tint> sums;
  AmfZRow<Tint> row;
  for (size_t i_orbit = 0; i_orbit < l_orbit.size(); i_orbit++) {
    size_t idx = l_orbit.at(i_orbit);
    size_t size = l_orbit.orbit_size(i_orbit);
    Tint size_X = UniversalScalarConversion<Tint, size_t>(size);
    for (auto const &Bn : OrderLatticeNeighbors(L, np, ls.line_vector(idx))) {
      row.n_neighbor += size;
      MyMatrix<T> A_M = Bn * A_i;
      std::pair<MyMatrix<Tint>, MyMatrix<Tint>> GS = OrderPairOfBasisInt(ring, A_M);
      size_t j =
          family_invariant_index<Tint, Tgroup>(family, GS.first, os, GS.second);
      if (!N) {
        sums[{0, j, 0}] += size_X;
        continue;
      }
      // An isometry Q: M -> L_j, Q {G_j, S_j} Q^T = {G_M, S_M}, then the
      // level lines of L_i in the coordinates of L_j: z -> z Bn^{-1} Q, the
      // denominators of Bn^{-1} being prime to N.
      std::vector<MyMatrix<T>> l_j = OrderPairOfBasis(ring, l_basis[j]);
      std::vector<MyMatrix<T>> l_M = OrderPairOfBasis(ring, A_M);
      std::optional<MyMatrix<Tint>> opt_iso =
          ArithmeticEquivalenceMultiple<T, Tint, Tgroup>(l_j, l_M, os);
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
      if (!opt_iso) {
        std::cerr << "AMFH: the neighbor recognized as the class " << j
                  << " is not isometric to it\n";
        throw TerminalException{1};
      }
#endif
      MyMatrix<T> Q = UniversalMatrixConversion<T, Tint>(*opt_iso);
      auto maps = [&](MyMatrix<T> const &U) -> bool {
        return U * l_j[0] * U.transpose() == l_M[0] &&
               U * l_j[1] * U.transpose() == l_M[1];
      };
      if (!maps(Q)) {
        // the isometry the other way
        Q = Inverse(Q);
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
        if (!maps(Q)) {
          std::cerr << "AMFH: the isometry does not map the class to the "
                       "neighbor\n";
          throw TerminalException{1};
        }
#endif
      }
      MyMatrix<T> R = Inverse(Bn) * Q;
      int64_t ellN = level_ls[i].modulus();
      std::vector<int64_t> R_red(n * n);
      for (int a = 0; a < n; a++) {
        for (int b = 0; b < n; b++) {
          R_red[a * n + b] = order_residue_rat(R(a, b), ellN);
        }
      }
      AmfZLevelData const &level_i = level[i];
      AmfZLevelData const &level_j = level[j];
      std::map<std::pair<size_t, size_t>, int64_t> count;
      std::vector<int64_t> w(n);
      for (size_t li = 0; li < level_i.orbit_of_line.size(); li++) {
        int64_t o = level_i.orbit_of_line[li];
        if (o < 0) {
          continue;
        }
        std::vector<int64_t> z = level_ls[i].line_vector(li);
        ResidueRowTimesMatrix(z, R_red, n, ellN, w);
        std::optional<size_t> opt = level_ls[j].line_index(w);
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
        if (!opt || level_j.orbit_of_line[*opt] < 0) {
          std::cerr << "AMFH: a level line is not sent to a level line\n";
          throw TerminalException{1};
        }
#endif
        count[{static_cast<size_t>(o),
               static_cast<size_t>(level_j.orbit_of_line[*opt])}]++;
      }
      for (auto const &[key, c] : count) {
        sums[{key.first, j, key.second}] += size_X * UniversalScalarConversion<Tint, int64_t>(c);
      }
    }
  }
  for (auto const &[key, s] : sums) {
    Tint size_O = UniversalScalarConversion<Tint, size_t>(
        level[i].orbit_size[std::get<0>(key)]);
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
    if (ResInt(s, size_O) != 0) {
      std::cerr << "AMFH: a Hecke matrix entry is not an integer\n";
      throw TerminalException{1};
    }
#endif
    row.entries[key] = QuoInt(s, size_O);
  }
#ifdef TIMINGS_ALGEBRAIC_MODULAR_FORMS_HERM
  os << "|AMFH: class " << i << " " << np.P.name << ", " << l_orbit.size()
     << " orbits|=" << time << "\n";
#endif
#ifdef DEBUG_ALGEBRAIC_MODULAR_FORMS_HERM
  os << "AMFH: class " << i << " " << np.P.name << " done, "
     << l_orbit.size() << " orbits of lines, " << row.n_neighbor
     << " neighbors\n";
#endif
  return row;
}

// clang-format off
#endif  // SRC_GENERA_ALGEBRAICMODULARFORMSHERM_H_
// clang-format on
