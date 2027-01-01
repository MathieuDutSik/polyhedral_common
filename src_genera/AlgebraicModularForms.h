// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_ALGEBRAICMODULARFORMS_H_
#define SRC_GENERA_ALGEBRAICMODULARFORMS_H_

// clang-format off
#include "OrderLatticeNeighbor.h"
#include "LineSpaceOrbits.h"
#include "ResidueModInteger.h"
#include "Namelist.h"
#include "Arithmetic_dispatch_types.h"
#include "Boost_bitset.h"
#include "RustHash.h"
#include <algorithm>
#include <array>
#include <compare>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS
#endif

/*
  Algebraic modular forms of trivial weight, the part common to the
  lattices over Z (the orthogonal group, AlgebraicModularFormsZ.h) and to
  the Hermitian lattices over a CM field (the unitary group,
  AlgebraicModularFormsHerm.h), as lattices over an order with involution
  (OrderLattice.h): the level orbits of a class, the row of a class for a
  Hecke operator from its neighbors (AmfRowOfNeighbors,
  OrderLatticeAmfNeighbors), the result, its checks and its output, and the
  namelist of
  GENUS_MPI_AlgebraicModularForms.

  The states are the pairs (L_j, O), O an orbit of the automorphism group
  of L_j on its level lines, a single state per class without a level. The
  Hecke operator at a prime P where the genus is unimodular: the entry
  (L_i, O) -> (L_j, O') counts the pairs (M, l), M a neighbor of L_i at P
  with M ~ L_j and l a line of O carried into O' by the isometry M -> L_j
  (M and L_i agree away from P). Summed over the orbits X
  of the group on the lines, it is |X| / |O| times the number of l in O
  sent to O'.

  References:
  - B. H. Gross, Algebraic modular forms, Israel J. Math. 113 (1999), 61-93.
    (algebraic modular forms)
  - M. Greenberg and J. Voight, Lattice methods for algebraic modular forms on
    classical groups, in: Computations with Modular Forms, Contrib. Math.
    Comput. Sci. 6, Springer, 2014, 147-179. (Hecke operators by neighbors)
 */

// The orbits of the automorphism group of a class on the lines of its
// level: the orbit of every line, -1 for a line that is not a level line,
// and the size of every orbit. A single orbit of size 1, and no line,
// without a level.
// The orbit_of_line of a line that is not a level line, and, during the
// computation of the orbits, of a level line not reached yet.
inline constexpr size_t AMF_NOT_LEVEL_LINE = std::numeric_limits<size_t>::max();
inline constexpr size_t AMF_LINE_NOT_REACHED = AMF_NOT_LEVEL_LINE - 1;

struct AmfLevelData {
  std::vector<size_t> orbit_of_line;
  std::vector<size_t> orbit_size;
};

namespace boost::serialization {
template <class Archive>
inline void serialize(Archive &ar, AmfLevelData &d,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("orbit_of_line", d.orbit_of_line);
  ar &make_nvp("orbit_size", d.orbit_size);
}
} // namespace boost::serialization

/*
  The row of the class L_i for one Hecke operator: the entries (o, j, o2)
  -> value, o an orbit of the level lines of L_i and o2 one of L_j, and the
  number of neighbors counted with the sizes of the orbits of lines.
 */
// The position (o, j, o2) of an entry of a row: o an orbit of the level
// lines of L_i, j a class and o2 an orbit of the level lines of L_j.
struct AmfEntryKey {
  size_t orbit_i;
  size_t j;
  size_t orbit_j;
  auto operator<=>(AmfEntryKey const &) const = default;
};

template <RustHasher H> void rust_hash(AmfEntryKey const &x, H &h) {
  rust_hash(x.orbit_i, h);
  rust_hash(x.j, h);
  rust_hash(x.orbit_j, h);
}

// An orbit o of the level lines of L_i and an orbit o2 of those of L_j.
struct AmfOrbitPair {
  size_t orbit_i;
  size_t orbit_j;
  bool operator==(AmfOrbitPair const &) const = default;
};

template <RustHasher H> void rust_hash(AmfOrbitPair const &x, H &h) {
  rust_hash(x.orbit_i, h);
  rust_hash(x.orbit_j, h);
}

template <typename Tint> struct AmfRow {
  std::map<AmfEntryKey, Tint> entries;
  size_t n_neighbor = 0;
};

/*
  The row of the class L_i from its neighbors, the same for the lattices
  over Z and over an order (AlgebraicModularFormsZ.h,
  AlgebraicModularFormsHerm.h):
  - for_each_neighbor(f) calls f(size, B, j) for each neighbor M of the
    representative of an orbit of lines (of size size) of L_i, B the basis
    of M in that of L_i and j the class of M;
  - with a level, isometry_to(j, B) is an isometry Q from L_j to M (Q
    Gram(L_j) Q^T = Gram(M)), and line_map(R, j) the map li -> the index of
    the image of the level line li of L_i by R = B^{-1} Q among the lines of
    L_j (std::nullopt if it is not one). M and L_i agree at the level, so R
    is integral there.
  The entry (o, j, o2) is the sum over the orbits X of |X| times the number
  of lines of o sent into o2, divided by |o|.
 */
template <typename T, typename Tint, typename Fneighbor, typename Fisometry,
          typename Fline>
AmfRow<Tint> AmfRowOfNeighbors(size_t i, std::vector<AmfLevelData> const &level,
                               bool has_level, Fneighbor for_each_neighbor,
                               Fisometry isometry_to, Fline line_map) {
  std::unordered_map<AmfEntryKey, Tint> sums;
  AmfRow<Tint> row;
  AmfLevelData const &level_i = level[i];
  auto f = [&](size_t size, MyMatrix<T> const &B, size_t j) -> void {
    row.n_neighbor += size;
    Tint size_X = UniversalScalarConversion<Tint, size_t>(size);
    if (!has_level) {
      sums[{0, j, 0}] += size_X;
      return;
    }
    MyMatrix<T> R = Inverse(B) * isometry_to(j, B);
    auto map = line_map(R, j);
    AmfLevelData const &level_j = level[j];
    std::unordered_map<AmfOrbitPair, size_t> count;
    for (size_t li = 0; li < level_i.orbit_of_line.size(); li++) {
      size_t o = level_i.orbit_of_line[li];
      if (o == AMF_NOT_LEVEL_LINE) {
        continue;
      }
      std::optional<size_t> opt = map(li);
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS
      if (!opt || level_j.orbit_of_line[*opt] == AMF_NOT_LEVEL_LINE) {
        std::cerr << "AMF: a level line is not sent to a level line\n";
        throw TerminalException{1};
      }
#endif
      count[{o, level_j.orbit_of_line[*opt]}]++;
    }
    for (auto const &[key, c] : count) {
      sums[{key.orbit_i, j, key.orbit_j}] +=
          size_X * UniversalScalarConversion<Tint, size_t>(c);
    }
  };
  for_each_neighbor(f);
  for (auto const &[key, s] : sums) {
    Tint size_O = UniversalScalarConversion<Tint, size_t>(
        level_i.orbit_size[key.orbit_i]);
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS
    if (ResInt(s, size_O) != 0) {
      std::cerr << "AMF: a Hecke matrix entry is not an integer\n";
      throw TerminalException{1};
    }
#endif
    row.entries[key] = QuoInt(s, size_O);
  }
  return row;
}

/*
  The neighbors of a lattice L over an order at the prime np, by the orbits
  of the group generated by l_gen on the lines of L / C L
  (LineSpaceOrbitRepresentatives): f(size, Bn) for each neighbor of the
  representative of an orbit of size size (OrderLatticeNeighbors, one at a
  split prime, several at an inert or ramified one), Bn its basis in that
  of L. Returns the number of orbits.
 */
template <typename T, typename Tint, typename F>
size_t OrderLatticeAmfNeighbors(OrderLattice<T, Tint> const &L,
                                NeighborPrime<T, Tint> const &np,
                                std::vector<MyMatrix<Tint>> const &l_gen,
                                F f) {
  OrderLineSpace ls = OrderLineSpaceOf(L, np.C);
  ProjectiveLineSelection l_orbit = LineSpaceOrbitRepresentatives(ls, l_gen);
  for (size_t i_orbit = 0; i_orbit < l_orbit.size(); i_orbit++) {
    size_t size = l_orbit.orbit_size(i_orbit);
    for (auto const &Bn :
         OrderLatticeNeighbors(L, np, ls.line_vector<Tint>(l_orbit.at(i_orbit)))) {
      f(size, Bn);
    }
  }
  return l_orbit.size();
}

// The position (row state, column state) of an entry of a Hecke matrix.
struct AmfStatePair {
  size_t row;
  size_t col;
  auto operator<=>(AmfStatePair const &) const = default;
};

/*
  The result: the Hecke matrices on the states, sparse, the states of the
  class j being offset[j], ..., offset[j] + n_orbit[j] - 1.
 */
template <typename Tint, typename TintGroup> struct AmfResult {
  using Tmass = typename overlying_field<TintGroup>::field_type;
  // the level (over a CM field the norm of the level ideal, whose factors
  // are level_name; empty over Z)
  Tint level;
  std::string level_name;
  std::vector<TintGroup> ListAutOrder;
  std::vector<size_t> ListNumberOrbit;
  // the size of every level orbit of every class
  std::vector<std::vector<size_t>> ListOrbitSize;
  std::vector<size_t> offset;
  size_t n_state = 0;
  Tmass mass;
  Tmass mass_formula;
  std::vector<Tint> ListPrime;
  // over a CM field (AlgebraicModularFormsHerm.h): the prime ideal of each
  // operator, and the index of its adjoint (the operator at the conjugate
  // prime); both empty over Z, where every operator is self-adjoint
  std::vector<std::string> ListPrimeName;
  std::vector<size_t> ListAdjoint;
  std::vector<size_t> ListNeighbor;
  // per prime, (row state, column state) -> entry
  std::vector<std::map<AmfStatePair, Tint>> ListHecke;
  // over a CM field with LevelBlocks: the block of every state, the orbit
  // of its lines under the local unitary groups at the level primes
  // (AmfStateBlocks); empty otherwise
  std::vector<size_t> ListBlock;
  // for every block, whether its lines are reductions of primitive
  // isotropic vectors of the L_P (type Gamma_0, HermLevelOrbitIsotropic)
  Face ListBlockIsotropic;
};

/*
  The classes of an equivalence relation on 0, ..., n - 1 by union-find,
  the root of a class being its smallest element.
 */
struct AmfUnionFind {
  std::vector<size_t> parent;
  explicit AmfUnionFind(size_t n) : parent(n) {
    for (size_t s = 0; s < n; s++) {
      parent[s] = s;
    }
  }
  size_t find(size_t s) {
    while (parent[s] != s) {
      parent[s] = parent[parent[s]];
      s = parent[s];
    }
    return s;
  }
  void unite(size_t s, size_t t) {
    size_t rs = find(s), rt = find(t);
    if (rs != rt) {
      parent[std::max(rs, rt)] = std::min(rs, rt);
    }
  }
};

/*
  The blocks of the states: the classes of the equivalence relation
  generated by the support of the Hecke operators and by the pairs
  local_merges (j, o1, o2), the orbits o1 and o2 of the class j being
  joined. An entry T(s, t) != 0 joins s and t, so every operator is block
  diagonal. The blocks are numbered by their first state.
 */
template <typename Tint, typename TintGroup>
void AmfStateBlocks(AmfResult<Tint, TintGroup> &res,
                    std::vector<std::array<size_t, 3>> const &local_merges,
                    std::vector<Face> const &orbit_isotropic) {
  AmfUnionFind uf(res.n_state);
  for (auto const &H : res.ListHecke) {
    for (auto const &[key, val] : H) {
      uf.unite(key.row, key.col);
    }
  }
  for (auto const &[j, o1, o2] : local_merges) {
    uf.unite(res.offset[j] + o1, res.offset[j] + o2);
  }
  std::unordered_map<size_t, size_t> index;
  res.ListBlock.resize(res.n_state);
  for (size_t s = 0; s < res.n_state; s++) {
    size_t r = uf.find(s);
    auto iter = index.find(r);
    if (iter == index.end()) {
      iter = index.emplace(r, index.size()).first;
    }
    res.ListBlock[s] = iter->second;
  }
  // the type Gamma_0 is kept by the local groups and the Hecke moves, so it
  // is the same on all the states of a block
  if (!orbit_isotropic.empty()) {
    res.ListBlockIsotropic = Face(index.size());
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS
    Face seen(index.size());
#endif
    for (size_t j = 0; j < orbit_isotropic.size(); j++) {
      for (size_t o = 0; o < orbit_isotropic[j].size(); o++) {
        size_t b = res.ListBlock[res.offset[j] + o];
        bool val = orbit_isotropic[j][o];
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS
        if (seen[b] && res.ListBlockIsotropic[b] != val) {
          std::cerr << "AMF: the block of the state " << (res.offset[j] + o)
                    << " has states with and without isotropic lifts\n";
          throw TerminalException{1};
        }
        seen[b] = true;
#endif
        res.ListBlockIsotropic[b] = val;
      }
    }
  }
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS
  // a block is an orbit of the local groups on the level lines, so it has
  // the same number of lines in every class
  size_t n_block = index.size();
  std::vector<size_t> n_line_block(n_block, 0);
  for (size_t j = 0; j < res.ListOrbitSize.size(); j++) {
    std::vector<size_t> cnt(n_block, 0);
    for (size_t o = 0; o < res.ListOrbitSize[j].size(); o++) {
      cnt[res.ListBlock[res.offset[j] + o]] += res.ListOrbitSize[j][o];
    }
    for (size_t b = 0; b < n_block; b++) {
      if (j > 0 && cnt[b] != n_line_block[b]) {
        std::cerr << "AMF: the block " << b << " has " << cnt[b]
                  << " lines in the class " << j << " and "
                  << n_line_block[b] << " in the first one\n";
        throw TerminalException{1};
      }
      n_line_block[b] = cnt[b];
    }
  }
#endif
}

template <typename Tint, typename TintGroup>
void WriteAmfResult(std::ostream &os, AmfResult<Tint, TintGroup> const &res,
                     std::string const &OutFormat) {
  if (OutFormat == "GAP") {
    os << "return rec(level:=" << res.level;
    if (!res.level_name.empty()) {
      os << ", level_ideal:=\"" << res.level_name << "\"";
    }
    os << ", n_class:=" << res.ListAutOrder.size()
       << ", n_state:=" << res.n_state << ",\nListAutOrder:=[";
    for (size_t j = 0; j < res.ListAutOrder.size(); j++) {
      os << (j > 0 ? ", " : "") << res.ListAutOrder[j];
    }
    os << "],\nListNumberOrbit:=[";
    for (size_t j = 0; j < res.ListNumberOrbit.size(); j++) {
      os << (j > 0 ? ", " : "") << res.ListNumberOrbit[j];
    }
    os << "],\nListOrbitSize:=[";
    for (size_t j = 0; j < res.ListOrbitSize.size(); j++) {
      os << (j > 0 ? ", " : "") << "[";
      for (size_t o = 0; o < res.ListOrbitSize[j].size(); o++) {
        os << (o > 0 ? "," : "") << res.ListOrbitSize[j][o];
      }
      os << "]";
    }
    os << "],\n";
    if (!res.ListBlock.empty()) {
      os << "ListBlock:=[";
      for (size_t st = 0; st < res.ListBlock.size(); st++) {
        os << (st > 0 ? ", " : "") << (res.ListBlock[st] + 1);
      }
      os << "],\n";
    }
    if (!res.ListBlockIsotropic.empty()) {
      os << "ListBlockIsotropic:=[";
      for (size_t b = 0; b < res.ListBlockIsotropic.size(); b++) {
        os << (b > 0 ? ", " : "")
           << (res.ListBlockIsotropic[b] ? "true" : "false");
      }
      os << "],\n";
    }
    os << "mass:=" << res.mass << ", mass_formula:=" << res.mass_formula
       << ",\nListHecke:=[";
    for (size_t ip = 0; ip < res.ListPrime.size(); ip++) {
      os << (ip > 0 ? ",\n" : "") << "rec(prime:=" << res.ListPrime[ip];
      if (!res.ListPrimeName.empty()) {
        os << ", ideal:=\"" << res.ListPrimeName[ip]
           << "\", adjoint:=" << (res.ListAdjoint[ip] + 1);
      }
      os << ", n_neighbor:=" << res.ListNeighbor[ip] << ", entries:=[";
      bool first = true;
      for (auto const &[key, val] : res.ListHecke[ip]) {
        os << (first ? "" : ",") << "[" << (key.row + 1) << ","
           << (key.col + 1) << "," << val << "]";
        first = false;
      }
      os << "])";
    }
    os << "]);\n";
    return;
  }
  // OutFormat is checked by the program
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS
  std::cerr << "AMF: unknown OutFormat=" << OutFormat
            << ", the allowed one is GAP\n";
  throw TerminalException{1};
#endif
}

/*
  The Hecke operators are self-adjoint for the inner product of the
  states, <(L_j, O), (L_j, O)> = |O| / |Aut(L_j)|: T(s, t) w(s) = T(t, s)
  w(t); over a CM field the adjoint of T_P is T_conj(P), T_P(s, t) w(s) =
  T_conj(P)(t, s) w(t). That is checked with SANITY_CHECK, and with the
  extensive check that the operators at the different primes commute,
  which is cubic in the number of states.
 */
template <typename Tint, typename TintGroup>
void AmfCheckResult([[maybe_unused]] AmfResult<Tint, TintGroup> const &res) {
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS
  using Tmass = typename AmfResult<Tint, TintGroup>::Tmass;
  std::vector<Tmass> weight;
  for (size_t j = 0; j < res.ListOrbitSize.size(); j++) {
    Tmass inv_aut =
        Tmass(1) / UniversalScalarConversion<Tmass, TintGroup>(res.ListAutOrder[j]);
    for (size_t size : res.ListOrbitSize[j]) {
      weight.push_back(UniversalScalarConversion<Tmass, size_t>(size) *
                       inv_aut);
    }
  }
  for (size_t ip = 0; ip < res.ListHecke.size(); ip++) {
    auto const &H = res.ListHecke[ip];
    auto const &H_adj =
        res.ListHecke[res.ListAdjoint.empty() ? ip : res.ListAdjoint[ip]];
    for (auto const &[key, val] : H) {
      auto iter = H_adj.find({key.col, key.row});
      Tint val_t = (iter == H_adj.end()) ? Tint(0) : iter->second;
      if (UniversalScalarConversion<Tmass, Tint>(val) * weight[key.row] !=
          UniversalScalarConversion<Tmass, Tint>(val_t) * weight[key.col]) {
        std::cerr << "AMF: the Hecke operator at p=" << res.ListPrime[ip]
                  << (res.ListPrimeName.empty() ? "" : " ")
                  << (res.ListPrimeName.empty() ? "" : res.ListPrimeName[ip])
                  << " is not self-adjoint at the states " << key.row
                  << ", " << key.col << "\n";
        throw TerminalException{1};
      }
    }
  }
#endif
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_EXTENSIVE
  std::cerr << "AMF: SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_EXTENSIVE, the "
               "Hecke operators commute\n";
  size_t S = res.n_state;
  auto dense = [&](size_t ip) -> MyMatrix<mpz_class> {
    MyMatrix<mpz_class> M = ZeroMatrix<mpz_class>(S, S);
    for (auto const &[key, val] : res.ListHecke[ip]) {
      M(key.row, key.col) = UniversalScalarConversion<mpz_class, Tint>(val);
    }
    return M;
  };
  for (size_t ip = 0; ip < res.ListHecke.size(); ip++) {
    MyMatrix<mpz_class> A = dense(ip);
    for (size_t iq = ip + 1; iq < res.ListHecke.size(); iq++) {
      MyMatrix<mpz_class> B = dense(iq);
      if (A * B != B * A) {
        std::cerr << "AMF: the Hecke operators at p=" << res.ListPrime[ip]
                  << " and p=" << res.ListPrime[iq] << " do not commute\n";
        throw TerminalException{1};
      }
    }
  }
  std::cerr << "AMF: SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_EXTENSIVE, "
               "done\n";
#endif
}

inline FullNamelist NAMELIST_GetStandard_AMF() {
  std::map<std::string, SingleBlock> ListBlock;
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    std::map<std::string, std::string> ListIntValues_doc;
    std::map<std::string, std::string> ListListIntValues_doc;
    ListStringValues_doc["arithmetic"] =
        "Default: " + default_rational_integer_arithmetic_by_library() +
        "\nThe arithmetic of the Gram matrices";
    ListStringValues_doc["Ring"] = "Default: Z\n\
Z: lattices over Z. Hermitian: Hermitian lattices over a CM field E\n\
(AlgebraicModularFormsHerm.h). Quadratic: quadratic lattices over a\n\
totally real field K (the identity involution), by the same code; the\n\
Hecke primes odd, no level";
    ListStringValues_doc["ClassesFile"] = "Default: unset (required)\n\
The classes of the genus. Over Z, in the CPP format of GENUS_Enumerate (the\n\
number of classes, then their Gram matrices), positive definite and even.\n\
Hermitian, Quadratic: in the CPP format of GENUS_HermitianEnumerate or\n\
GENUS_QuadraticEnumerate (the field, the form, the bases of the classes).\n\
They must be the whole genus: the mass is\n\
checked against the mass formula";
    ListListIntValues_doc["ListPrime"] = "Default: 2\n\
The primes of the Hecke operators, prime to the level and to the determinant.\n\
Hermitian: rational primes where the genus is unimodular, an operator for\n\
every prime of E above each (the dyadic ramified ones included).\n\
Quadratic: the same, the primes odd";
    ListIntValues_doc["level"] = "Default: 1\n\
1 for no level structure, or a prime N prime to the determinant: the states\n\
are then the orbits of the automorphism groups on the isotropic lines mod N.\n\
Over Z only (Hermitian: LevelIdeal)";
    ListStringValues_doc["LevelIdeal"] = "Default: 1\n\
Hermitian: 1 for no level structure, or an ideal n of O_E as a product of\n\
primes (ell,k) or prime powers (ell,k)^e, separated by spaces, (ell,k) the\n\
k-th prime above ell (the program prints them), at primes ell where the\n\
genus is unimodular. The states are the orbits on the level lines of\n\
L / n L: the free summands O x + n L of rank one with h(x, x) in the trace\n\
ideal of n (all the lines at a split prime)";
    ListIntValues_doc["max_level_lines"] = "Default: 100000000\n\
The largest number of lines mod N of a lattice, whose orbits are tabulated";
    std::map<std::string, std::string> ListBoolValues_doc;
    ListBoolValues_doc["LevelBlocks"] = "Default: F\n\
Ring = Hermitian with a level: the blocks of the states (ListBlock), each\n\
the forms of the level given by one orbit of the local unitary groups\n\
U(L_P), P | n, on the level lines; the operators are block diagonal.\n\
ListBlockIsotropic says whether the lines of each block are reductions of\n\
primitive isotropic vectors of the L_P (a level of type Gamma_0)";
    SingleBlock BlockDATA;
    BlockDATA.setListBoolValues_doc(ListBoolValues_doc);
    BlockDATA.setListStringValues_doc(ListStringValues_doc);
    BlockDATA.setListIntValues_doc(ListIntValues_doc);
    BlockDATA.setListListIntValues_doc(ListListIntValues_doc);
    ListBlock["DATA"] = BlockDATA;
  }
  // METHOD
  {
    std::map<std::string, std::string> ListStringValues_doc;
    ListStringValues_doc["automorphism_method"] = "Default: weyl_chamber\n\
The automorphism groups of the classes (see LatticeMethods.h)";
    ListStringValues_doc["isomorphism_method"] = "Default: weyl_chamber\n\
The isometry from a neighbor to its class, needed with a level structure.\n\
Over Z only: the Hermitian groups and isometries are those of the pairs\n\
(G, G Omega^T), by the graph methods";
    SingleBlock BlockMETHOD;
    BlockMETHOD.setListStringValues_doc(ListStringValues_doc);
    ListBlock["METHOD"] = BlockMETHOD;
  }
  // SYSTEM
  {
    std::map<std::string, std::string> ListStringValues_doc;
    ListStringValues_doc["OutFormat"] = "Default: GAP\n\
The format of the result: GAP, a record with the orbit sizes of the states\n\
and the sparse Hecke matrices, entries [row, column, value] (from 1)";
    ListStringValues_doc["OutFile"] = "Default: stdout\n\
The output file, or stdout / stderr";
    SingleBlock BlockSYSTEM;
    BlockSYSTEM.setListStringValues_doc(ListStringValues_doc);
    ListBlock["SYSTEM"] = BlockSYSTEM;
  }
  return FullNamelist(ListBlock);
}

// clang-format off
#endif  // SRC_GENERA_ALGEBRAICMODULARFORMS_H_
// clang-format on
