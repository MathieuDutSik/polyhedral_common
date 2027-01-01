// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_LATT_LATTICEMETHODS_H_
#define SRC_LATT_LATTICEMETHODS_H_

// clang-format off
#include "LatticeStabEquiCan.h"
#include "LatticeOrbitSplitCanonical.h"
#include "LatticeRootDecomposition.h"
#include "LatticePleskenSouvignier.h"
#include "LatticeAutomorphismVinberg.h"
#include "ClassicLLL.h"
#include "SignatureSymmetric.h"
#include "LatticeFamilyPermutation.h"
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_LATTICE_METHODS
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_LATTICE_METHODS
#endif

/*
  The methods for the three basic computations on a positive definite form:
  its canonical form, the isometry test of two forms, and the automorphism
  group. LATT_Canonicalize, LATT_Isomorphism, LATT_Automorphism and the genus
  enumeration choose among them by name, through ListLatticeStabCanIsomMethod,
  and call the dispatchers below, so that a method is described and checked
  in one place.

  Most methods do the three computations. weyl differs from vinberg only in
  its canonical form: for the isometry and the automorphism group the
  residual family of the decomposition is already the Weyl-reduced one, so
  they are the vinberg computations. iterated_shortest gives only the
  isometry and the automorphism group. The
  root-system methods (vinberg, weyl, weyl_chamber) need an integral form,
  whose roots are its vectors of norm 2, and for the isometry and the
  automorphism group a single form. The canonical forms of two different
  methods are not comparable with each other.

  heuristic is not a method of its own: it chooses one of the others for
  each input, from isometry invariants only (see ChooseHeuristicMethod), so
  that isometric lattices always get the same method and their canonical
  forms remain comparable.

  The dispatchers take a Gram matrix in any basis and LLL-reduce it once
  (the first form of the list for the isometry and the group); the methods
  behind them work on the reduced matrix and assume it is reduced. The
  results are given back in the basis of the input.
 */
enum class LatticeStabCanIsomMethod {
  Graph,
  PleskenSouvignier,
  Vinberg,
  Weyl,
  WeylChamber,
  Conjugacy,
  Heuristic,
  EichlerHeuristic
};

/*
  A method: its name, the algorithm and the vector family it stands for,
  what it computes, and a description for the usage and namelist texts.

  The algorithm and the family are separate choices. graph builds the graph
  of an invariant family of vectors weighted by the forms, and keeps the
  transformations that preserve Z^n (MatrixGroup.h), so that the family need
  only have full rank; plesken_souvignier searches the images of a basis in
  the family, and needs full rank too, with fewer rational leaves when it
  spans. Both take any kind of InvariantFamilyKind (graph:KIND,
  plesken_souvignier:KIND); the root-system methods (vinberg, weyl,
  weyl_chamber) build their own families. iterated_shortest is the name of
  graph:iterated_shortest.

  canonical_form: whether it gives a canonical form (the canonical form of
  plesken_souvignier, by orbit splitting, needs a family that spans).
  several_forms: whether it applies to a tuple of forms
  (A_1, ..., A_k), A_1 positive definite, whose isometries U A_i U^T = B_i
  and automorphisms are wanted together; the root-system methods read the
  first form only. A tuple whose forms are all multiples of the first is the
  problem of the first form alone, which every method solves.
 */
struct LatticeStabCanIsomMethodEntry {
  std::string name;
  LatticeStabCanIsomMethod method;
  std::optional<InvariantFamilyKind> family;
  bool canonical_form;
  bool several_forms;
  std::string description;
};

inline std::vector<LatticeStabCanIsomMethodEntry>
ListLatticeStabCanIsomMethod() {
  return {
      {"graph", LatticeStabCanIsomMethod::Graph, {}, true, true,
       "the graph of an invariant vector family, the characteristic one by "
       "default (graph:KIND chooses it, see InvariantFamilyKind)"},
      {"plesken_souvignier", LatticeStabCanIsomMethod::PleskenSouvignier, {},
       true, true,
       "the Plesken-Souvignier backtrack on an invariant vector family "
       "(plesken_souvignier:KIND chooses it, see InvariantFamilyKind); the "
       "canonical form by orbit splitting over its automorphism group, "
       "viable on large families (Leech), can decline on some inputs"},
      {"vinberg", LatticeStabCanIsomMethod::Vinberg, {}, true, false,
       "along the root decomposition, the automorphism group as W(R) rtimes "
       "Aut(L, rho); integral form"},
      {"weyl", LatticeStabCanIsomMethod::Weyl, {}, true, false,
       "as vinberg, with only the simple roots in the family; the isometry "
       "and the automorphism group are those of vinberg"},
      {"weyl_chamber", LatticeStabCanIsomMethod::WeylChamber, {}, true, false,
       "the characteristic vectors in the Weyl chamber and the simple roots, "
       "a family spanning the lattice; integral form"},
      {"iterated_shortest", LatticeStabCanIsomMethod::Graph,
       InvariantFamilyKind::IteratedShortest, true, true,
       "graph:iterated_shortest, the graph of the iterated shortest vectors "
       "up to full rank"},
      {"conjugacy", LatticeStabCanIsomMethod::Conjugacy, {}, false, true,
       "for a tuple (A, A P_1^T, ..., A P_k^T), the P_i automorphisms of A "
       "(the pairs of the genus enumeration): O(A) by the heuristic, acting "
       "on an invariant family (conjugacy:KIND, the iterated shortest "
       "vectors by default), and the centralizer of the P_i or the "
       "conjugation of one tuple to the other in it by the partition "
       "backtrack of permutalib; no canonical form"},
      {"heuristic", LatticeStabCanIsomMethod::Heuristic, {}, true, true,
       "chooses from isometry invariants (ChooseHeuristicMethod): for one "
       "integral form weyl_chamber if it has vectors of norm at most 2, "
       "otherwise plesken_souvignier if it has many minimal vectors (Leech) "
       "and graph if not; for a tuple of forms plesken_souvignier on the "
       "shells_zbasis family"},
      {"eichler_heuristic", LatticeStabCanIsomMethod::EichlerHeuristic, {},
       true, false,
       "the Eichler decomposition into indecomposable orthogonal summands, "
       "then heuristic on each summand (LatticeEichlerHeuristic.h); helps "
       "when the method heuristic chooses for the whole lattice fails on one "
       "summand (Leech + A1)"}};
}

inline LatticeStabCanIsomMethod
ParseLatticeStabCanIsomMethod(std::string const &name) {
  for (auto &entry : ListLatticeStabCanIsomMethod()) {
    if (entry.name == name) {
      return entry.method;
    }
  }
  std::cerr << "LATTICE_METHODS: unknown method " << name
            << ". The methods are";
  for (auto &entry : ListLatticeStabCanIsomMethod()) {
    std::cerr << " " << entry.name;
  }
  std::cerr << "\n";
  throw TerminalException{1};
}

inline std::string NameLatticeStabCanIsomMethod(LatticeStabCanIsomMethod method) {
  for (auto &entry : ListLatticeStabCanIsomMethod()) {
    if (entry.method == method) {
      return entry.name;
    }
  }
  std::cerr << "LATTICE_METHODS: a method without a name\n";
  throw TerminalException{1};
}

inline LatticeStabCanIsomMethodEntry const &
LatticeStabCanIsomMethodGetEntry(LatticeStabCanIsomMethod method) {
  static std::vector<LatticeStabCanIsomMethodEntry> const list =
      ListLatticeStabCanIsomMethod();
  for (auto &entry : list) {
    if (entry.method == method) {
      return entry;
    }
  }
  std::cerr << "LATTICE_METHODS: a method without an entry\n";
  throw TerminalException{1};
}

// Whether the method applies to a tuple of forms (see the entries).
inline bool LatticeMethodAppliesToMultipleForms(LatticeStabCanIsomMethod method) {
  return LatticeStabCanIsomMethodGetEntry(method).several_forms;
}

// Whether the method gives a canonical form.
inline bool LatticeMethodGivesCanonicalForm(LatticeStabCanIsomMethod method) {
  return LatticeStabCanIsomMethodGetEntry(method).canonical_form;
}

/*
  A method with, for plesken_souvignier, the invariant vector family it runs
  on; written NAME or plesken_souvignier:KIND. Without a family the
  graph takes the characteristic family, plesken_souvignier
  DefaultInvariantFamilyKind, and the heuristic its own choice. The
  conversion from a method is implicit so that a method is a choice.
 */
struct LatticeMethodChoice {
  LatticeStabCanIsomMethod method;
  std::optional<InvariantFamilyKind> family;
  LatticeMethodChoice(LatticeStabCanIsomMethod method_)
      : method(method_), family() {}
  LatticeMethodChoice(LatticeStabCanIsomMethod method_,
                      InvariantFamilyKind family_)
      : method(method_), family(family_) {}
  InvariantFamilyKind family_for(size_t n_forms) const {
    if (family) {
      return *family;
    }
    if (method == LatticeStabCanIsomMethod::Graph) {
      return InvariantFamilyKind::Characteristic;
    }
    if (method == LatticeStabCanIsomMethod::Conjugacy) {
      return InvariantFamilyKind::IteratedShortest;
    }
    return DefaultInvariantFamilyKind(n_forms);
  }
};

inline LatticeMethodChoice ParseLatticeMethodChoice(std::string const &name) {
  size_t pos = name.find(':');
  if (pos == std::string::npos) {
    for (auto &entry : ListLatticeStabCanIsomMethod()) {
      if (entry.name == name) {
        return entry.family ? LatticeMethodChoice(entry.method, *entry.family)
                            : LatticeMethodChoice(entry.method);
      }
    }
    // the error message of the parse
    return LatticeMethodChoice(ParseLatticeStabCanIsomMethod(name));
  }
  LatticeStabCanIsomMethod method =
      ParseLatticeStabCanIsomMethod(name.substr(0, pos));
  if (method != LatticeStabCanIsomMethod::PleskenSouvignier &&
      method != LatticeStabCanIsomMethod::Graph &&
      method != LatticeStabCanIsomMethod::Conjugacy) {
    std::cerr << "LATTICE_METHODS: only graph, plesken_souvignier and "
              << "conjugacy take a family, not " << name << "\n";
    throw TerminalException{1};
  }
  return LatticeMethodChoice(method,
                             ParseInvariantFamilyKind(name.substr(pos + 1)));
}

inline std::string NameLatticeMethodChoice(LatticeMethodChoice const &choice) {
  std::string name = NameLatticeStabCanIsomMethod(choice.method);
  if (choice.family) {
    name += ":" + NameInvariantFamilyKind(*choice.family);
  }
  return name;
}

// The names and descriptions, one per line, for the usage texts.
inline void PrintLatticeStabCanIsomMethods(std::ostream &os) {
  for (auto &entry : ListLatticeStabCanIsomMethod()) {
    os << "  " << entry.name << " : " << entry.description << "\n";
  }
}

// The same as one string, for a namelist documentation.
inline std::string DocLatticeStabCanIsomMethods() {
  std::string doc;
  for (auto &entry : ListLatticeStabCanIsomMethod()) {
    doc += "\n" + entry.name + ": " + entry.description;
  }
  return doc;
}

[[noreturn]] inline void
LatticeStabCanIsomMethodUnavailable(LatticeStabCanIsomMethod method,
                                    std::string const &task) {
  std::cerr << "LATTICE_METHODS: the method "
            << NameLatticeStabCanIsomMethod(method) << " does not compute "
            << task << "\n";
  throw TerminalException{1};
}

// The root-system methods: a single integral form.
template <typename T>
void CheckLatticeMethodApplies(std::vector<MyMatrix<T>> const &ListMat,
                               LatticeStabCanIsomMethod method) {
  if (ListMat.size() != 1 && !LatticeMethodAppliesToMultipleForms(method)) {
    std::cerr << "LATTICE_METHODS: the method "
              << NameLatticeStabCanIsomMethod(method)
              << " applies to a single form, not to a tuple of "
              << ListMat.size() << "\n";
    throw TerminalException{1};
  }
  bool root_system = method == LatticeStabCanIsomMethod::Vinberg ||
                     method == LatticeStabCanIsomMethod::Weyl ||
                     method == LatticeStabCanIsomMethod::WeylChamber;
  if (root_system && !IsIntegralMatrix(ListMat[0])) {
    std::cerr << "LATTICE_METHODS: the method "
              << NameLatticeStabCanIsomMethod(method)
              << " needs an integral form\n";
    throw TerminalException{1};
  }
}

/*
  The ratios c_i with A_i = c_i A_1 when every form of the tuple is a
  multiple of the first, the tuple being then the problem of A_1 alone:
  a basis change preserving or mapping A_1 does the same to the c_i A_1.
 */
template <typename T>
std::optional<std::vector<T>>
LatticeMethodsProportionalRatios(std::vector<MyMatrix<T>> const &ListMat) {
  MyMatrix<T> const &A = ListMat[0];
  int n = A.rows();
  int i0 = 0, j0 = 0;
  // A is positive definite, so its diagonal is nonzero
  std::vector<T> ratios{T(1)};
  for (size_t k = 1; k < ListMat.size(); k++) {
    T c = ListMat[k](i0, j0) / A(i0, j0);
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        if (ListMat[k](i, j) != c * A(i, j)) {
          return {};
        }
      }
    }
    ratios.push_back(c);
  }
  return ratios;
}

#ifdef SANITY_CHECK_LATTICE_METHODS
// The dispatchers below work on positive definite forms: the LLL reduction
// and the short vector enumerations of the methods do not terminate on an
// indefinite or negative definite form, so a wrong input hangs instead of
// failing.
template <typename T>
void CheckLatticeMethodPositiveDefinite(MyMatrix<T> const &GramMat,
                                        std::string const &context,
                                        std::ostream &os) {
  if (!IsSymmetricMatrix(GramMat) || !IsPositiveDefinite(GramMat, os)) {
    std::cerr << "LATTICE_METHODS: the input of " << context
              << " is not a symmetric positive definite matrix\n";
    throw TerminalException{1};
  }
}
#endif

/*
  The form M in the basis P, rows: P M P^T. An integral form is transformed
  over the ring Tint, which gives the same matrix without the gcd
  normalization of every product and sum over the field.
 */
template <typename T, typename Tint>
MyMatrix<T> LatticeMethodsChangeBasisForm(MyMatrix<T> const &M,
                                          MyMatrix<Tint> const &P) {
  if (IsIntegralMatrix(M)) {
    MyMatrix<Tint> M_int = UniversalMatrixConversion<Tint, T>(M);
    MyMatrix<Tint> R = P * M_int * P.transpose();
    return UniversalMatrixConversion<T, Tint>(R);
  }
  MyMatrix<T> P_T = UniversalMatrixConversion<T, Tint>(P);
  return P_T * M * P_T.transpose();
}

/*
  The forms of ListMat in the basis red.Pmat of the LLL reduction of the
  first, rows: Pmat M Pmat^T for each M. The first is the reduced form of
  the reduction itself, which in exact arithmetic is that product.
 */
template <typename T, typename Tint>
std::vector<MyMatrix<T>>
LatticeMethodsChangeBasis(std::vector<MyMatrix<T>> const &ListMat,
                          LLLreduction<T, Tint> const &red) {
  std::vector<MyMatrix<T>> ListMatRed;
  for (size_t i = 0; i < ListMat.size(); i++) {
    if (i == 0 && is_exact_arithmetic<T>::value) {
      ListMatRed.push_back(red.GramMatRed);
    } else {
      ListMatRed.push_back(LatticeMethodsChangeBasisForm(ListMat[i], red.Pmat));
    }
  }
  return ListMatRed;
}

// The family of the kind of the reduced Gram matrix GramRed, with whether
// it spans the lattice, for the graph methods.
template <typename T, typename Tint>
CanonicVectorFamily<Tint> LatticeMethodsFamily(MyMatrix<T> const &GramRed,
                                               InvariantFamilyKind kind,
                                               std::ostream &os) {
  return get_canonic_vector_family<Tint>(
      InvariantFamilyHalf<T, Tint>(GramRed, kind, os));
}

/*
  The method chosen by heuristic for the LLL-reduced forms ListMat. The
  choice depends only on isometry invariants of the forms (whether the
  lattice has vectors of norm at most 2, its number of minimal vectors, the
  number of forms), never on the basis, so isometric inputs get the same
  method; this is what keeps the canonical forms of heuristic comparable
  with each other. A tuple of proportional forms has been reduced to its
  first form by the caller.

  * A tuple of forms: plesken_souvignier on the shells_zbasis family, the
    canonical form by orbit splitting with the graph as fallback (the
    splitting declines for whole isometry classes). The smaller
    shells_fullrank family (the roots of a Niemeier lattice) does not span
    when the roots do not, and the search then meets many rational leaves:
    one centralizer of (E8^3, i) took minutes on it. The graph of the
    characteristic family of the tuple is slow when the common automorphism
    group is large (10^12 for W(A3) on E8+E8), and the Z-span closure of the
    other families has millions of vectors on some rank 24 lattices.
  * A non-integral form: graph for the canonical form, plesken_souvignier
    for the isometry and the group.
  * An integral lattice with vectors of norm at most 2 (roots): weyl_chamber,
    which removes the Weyl group. A diagonal entry at most 2 of the reduced
    Gram matrix shows it without any enumeration.
  * Otherwise the lattice has no roots, weyl_chamber would fall back on the
    graph of its characteristic family, and that graph is quadratic in the
    family: with more than heuristic_max_pairs pairs of minimal vectors
    (98280 for the Leech lattice) plesken_souvignier, which never builds it,
    and graph below.
 */
inline constexpr size_t heuristic_max_pairs = 5000;

template <typename T, typename Tint>
LatticeMethodChoice
ChooseHeuristicMethod(std::vector<MyMatrix<T>> const &ListMat, bool canonical,
                      std::ostream &os) {
  if (ListMat.size() != 1) {
    return LatticeMethodChoice(LatticeStabCanIsomMethod::PleskenSouvignier,
                               InvariantFamilyKind::ShellsZbasis);
  }
  if (!IsIntegralMatrix(ListMat[0])) {
    return canonical ? LatticeStabCanIsomMethod::Graph
                     : LatticeStabCanIsomMethod::PleskenSouvignier;
  }
  MyMatrix<T> const &G = ListMat[0];
  for (int i = 0; i < G.rows(); i++) {
    if (G(i, i) <= T(2)) {
      return LatticeStabCanIsomMethod::WeylChamber;
    }
  }
  Tshortest<T, Tint> rec = T_ShortestVectorHalf<T, Tint>(G, os);
  if (rec.min <= T(2)) {
    return LatticeStabCanIsomMethod::WeylChamber;
  }
  size_t n_pairs = static_cast<size_t>(rec.SHV.rows());
#ifdef DEBUG_LATTICE_METHODS
  os << "LATTICE_METHODS: heuristic, no roots, minimum " << rec.min << ", "
     << n_pairs << " pairs of minimal vectors\n";
#endif
  return n_pairs > heuristic_max_pairs
             ? LatticeStabCanIsomMethod::PleskenSouvignier
             : LatticeStabCanIsomMethod::Graph;
}

// The method eichler_heuristic, defined in LatticeEichlerHeuristic.h,
// which is included at the end of this file.
template <typename T, typename Tint, typename Tgroup>
MyMatrix<Tint> EichlerHeuristicCanonicalBasis(MyMatrix<T> const &G,
                                              std::ostream &os);
template <typename T, typename Tint, typename Tgroup>
IntAutomorphismGroup<Tint, Tgroup>
EichlerHeuristicAutomorphismGroup(MyMatrix<T> const &G, std::ostream &os);
template <typename T, typename Tint, typename Tgroup>
std::optional<MyMatrix<Tint>>
EichlerHeuristicIsometry(MyMatrix<T> const &G1, MyMatrix<T> const &G2,
                         std::ostream &os);

/*
  The canonical form of the tuple of forms ListMat by the method: a basis B,
  as rows, with the B A_i B^T canonical. The Reduced variant assumes ListMat
  LLL-reduced (its first form) and not proportional.
 */
template <typename T, typename Tint, typename Tgroup>
MyMatrix<Tint>
LatticeCanonicalBasisMultipleReduced(std::vector<MyMatrix<T>> const &ListMat,
                                     LatticeMethodChoice choice,
                                     std::ostream &os) {
  bool heuristic = choice.method == LatticeStabCanIsomMethod::Heuristic;
  if (heuristic) {
    choice = ChooseHeuristicMethod<T, Tint>(ListMat, true, os);
  }
  LatticeStabCanIsomMethod method = choice.method;
  if (!LatticeMethodGivesCanonicalForm(method)) {
    LatticeStabCanIsomMethodUnavailable(method, "a canonical form");
  }
  CheckLatticeMethodApplies(ListMat, method);
  switch (method) {
  case LatticeStabCanIsomMethod::Graph: {
    InvariantFamilyKind kind = choice.family_for(ListMat.size());
    if (kind == InvariantFamilyKind::DiagonalBound) {
      std::cerr << "LATTICE_METHODS: a canonical form needs an intrinsic "
                   "family, the diagonal_bound one depends on the basis\n";
      throw TerminalException{1};
    }
    if (kind == InvariantFamilyKind::Characteristic) {
      if (ListMat.size() == 1) {
        return ComputeCanonicalForm<T, Tint, Tgroup>(ListMat[0], os);
      }
      return ComputeCanonicalFormMultiple<T, Tint, Tgroup>(ListMat, os);
    }
    return ComputeCanonicalForm_family<T, Tint, Tgroup>(
        ListMat, LatticeMethodsFamily<T, Tint>(ListMat[0], kind, os), os);
  }
  case LatticeStabCanIsomMethod::PleskenSouvignier: {
    // The failure is a property of the isometry class, so the forms the
    // method does canonicalize remain comparable with each other.
    std::optional<MyMatrix<Tint>> opt =
        OrbitSplitCanonicalizeListMat<T, Tint, Tgroup>(
            ListMat, choice.family_for(ListMat.size()), os);
    if (!opt && heuristic) {
      // The same failure for every input of the isometry class, so the
      // fallback keeps the canonical forms of heuristic comparable.
      if (ListMat.size() == 1) {
        return ComputeCanonicalForm<T, Tint, Tgroup>(ListMat[0], os);
      }
      return ComputeCanonicalFormMultiple<T, Tint, Tgroup>(ListMat, os);
    }
    if (!opt) {
      std::cerr << "LATTICE_METHODS: the orbit splitting could not select a "
                   "canonical prefix, no canonical form for this input\n";
      throw TerminalException{1};
    }
    return *opt;
  }
  case LatticeStabCanIsomMethod::Vinberg:
    return ComputeCanonicalFormRootDecomposed<T, Tint, Tgroup>(ListMat[0], os);
  case LatticeStabCanIsomMethod::Weyl:
    return ComputeCanonicalFormWeylReduced<T, Tint, Tgroup>(ListMat[0], os);
  case LatticeStabCanIsomMethod::WeylChamber:
    return ComputeCanonicalFormWeylChamber<T, Tint, Tgroup>(ListMat[0], os);
  case LatticeStabCanIsomMethod::EichlerHeuristic:
    return EichlerHeuristicCanonicalBasis<T, Tint, Tgroup>(ListMat[0], os);
  case LatticeStabCanIsomMethod::Conjugacy:
  case LatticeStabCanIsomMethod::Heuristic:
    break;
  }
  LatticeStabCanIsomMethodUnavailable(method, "a canonical form");
}

template <typename T, typename Tint, typename Tgroup>
MyMatrix<Tint> LatticeCanonicalBasisReduced(MyMatrix<T> const &GramMat,
                                            LatticeMethodChoice choice,
                                            std::ostream &os) {
  std::vector<MyMatrix<T>> ListMat{GramMat};
  return LatticeCanonicalBasisMultipleReduced<T, Tint, Tgroup>(ListMat, choice,
                                                               os);
}

template <typename T, typename Tint, typename Tgroup>
MyMatrix<Tint>
LatticeCanonicalBasisMultiple(std::vector<MyMatrix<T>> const &ListMat,
                              LatticeMethodChoice choice, std::ostream &os) {
#ifdef SANITY_CHECK_LATTICE_METHODS
  CheckLatticeMethodPositiveDefinite(ListMat[0], "LatticeCanonicalBasis", os);
#endif
  LLLreduction<T, Tint> red = LLLreducedBasis<T, Tint>(ListMat[0], os);
  std::vector<MyMatrix<T>> ListMatRed =
      LatticeMethodsChangeBasis(ListMat, red);
  if (ListMat.size() > 1 && LatticeMethodsProportionalRatios(ListMat)) {
    ListMatRed = {ListMatRed[0]};
  }
  MyMatrix<Tint> B_red = LatticeCanonicalBasisMultipleReduced<T, Tint, Tgroup>(
      ListMatRed, choice, os);
  // B_red GramRed B_red^T is canonical and GramRed = Pmat GramMat Pmat^T.
  return B_red * red.Pmat;
}

template <typename T, typename Tint, typename Tgroup>
MyMatrix<Tint> LatticeCanonicalBasis(MyMatrix<T> const &GramMat,
                                     LatticeMethodChoice choice,
                                     std::ostream &os) {
  std::vector<MyMatrix<T>> ListMat{GramMat};
  return LatticeCanonicalBasisMultiple<T, Tint, Tgroup>(ListMat, choice, os);
}

/*
  The inverse of the unimodular matrix P, over the field T: Tint may be one
  of the try-types, which have no overlying field. The caller checks the
  overflow flag of Tint before, so that P is not a wrapped value.
 */
template <typename T, typename Tint>
MyMatrix<Tint> LatticeMethodsInverseUnimodular(MyMatrix<Tint> const &P) {
  MyMatrix<T> P_T = UniversalMatrixConversion<T, Tint>(P);
  return UniversalMatrixConversion<Tint, T>(Inverse(P_T));
}

/*
  The canonical form B GramMat B^T itself, with B the basis of
  LatticeCanonicalBasis. As B = B_red Pmat and Pmat GramMat Pmat^T is the
  reduced form, it is B_red GramRed B_red^T: the product of small matrices,
  while the entries of Pmat grow with those of GramMat.
 */
template <typename T, typename Tint, typename Tgroup>
MyMatrix<T> LatticeCanonicalGram_general(MyMatrix<T> const &GramMat,
                                         LatticeMethodChoice choice,
                                         std::ostream &os) {
  LLLreduction<T, Tint> red = LLLreducedBasis<T, Tint>(GramMat, os);
  std::vector<MyMatrix<T>> ListMat{GramMat};
  std::vector<MyMatrix<T>> ListMatRed = LatticeMethodsChangeBasis(ListMat, red);
  MyMatrix<Tint> B_red = LatticeCanonicalBasisMultipleReduced<T, Tint, Tgroup>(
      ListMatRed, choice, os);
  MyMatrix<T> GramCan = LatticeMethodsChangeBasisForm(ListMatRed[0], B_red);
#ifdef SANITY_CHECK_LATTICE_METHODS
  if (GramCan != LatticeMethodsChangeBasisForm(
                     GramMat, MyMatrix<Tint>(B_red * red.Pmat))) {
    std::cerr << "LATTICE_METHODS: the canonical Gram from the reduced form "
                 "differs\n";
    throw TerminalException{1};
  }
#endif
  return GramCan;
}

/*
  The canonical Gram matrix of the method weyl_chamber, the whole of it over
  the integer type Tint: the LLL reduction, the method and the final
  product. Nothing when the lattice has no roots: the method is then the
  graph of the characteristic family, which needs the linear algebra over
  the overlying field of Tint. The operations and the values are those of
  LatticeCanonicalGram_general, the reduction being decided over the field
  T.
 */
template <typename T, typename Tint>
std::optional<MyMatrix<T>>
LatticeCanonicalGramWeylChamber_kernel(MyMatrix<T> const &GramMat,
                                       std::ostream &os) {
  LLLreduction<T, Tint> red = LLLreducedBasis<T, Tint>(GramMat, os);
  std::vector<MyMatrix<T>> ListMat{GramMat};
  MyMatrix<T> GramRed = LatticeMethodsChangeBasis(ListMat, red)[0];
  std::optional<MyMatrix<Tint>> opt =
      ComputeCanonicalFormWeylChamber_kernel<T, Tint>(GramRed, os);
  if (!opt) {
    return {};
  }
  MyMatrix<T> GramCan = LatticeMethodsChangeBasisForm(GramRed, *opt);
  terminate_in_arithmetic_error<Tint>();
  return GramCan;
}

/*
  For the method weyl_chamber on an integral form, the canonical Gram matrix
  is first computed over TryInt64 (the int64_t with deferred overflow
  detection of basic_common_cpp), with the matrices converted only at the
  ends. On an overflow, or for a lattice without roots, it is computed by
  the general path over Tint.
 */
template <typename T, typename Tint, typename Tgroup>
MyMatrix<T> LatticeCanonicalGram(MyMatrix<T> const &GramMat,
                                 LatticeMethodChoice choice,
                                 std::ostream &os) {
#ifdef SANITY_CHECK_LATTICE_METHODS
  CheckLatticeMethodPositiveDefinite(GramMat, "LatticeCanonicalGram", os);
#endif
  if constexpr (use_try_int64<Tint>::value) {
    if (choice.method == LatticeStabCanIsomMethod::WeylChamber &&
        IsIntegralMatrix(GramMat)) {
      try {
        std::optional<MyMatrix<T>> opt =
            LatticeCanonicalGramWeylChamber_kernel<T, TryInt64>(GramMat, os);
        if (opt) {
#ifdef SANITY_CHECK_LATTICE_METHODS
          if (*opt != LatticeCanonicalGram_general<T, Tint, Tgroup>(
                          GramMat, choice, os)) {
            std::cerr << "LATTICE_METHODS: the canonical Gram over TryInt64 "
                         "differs\n";
            throw TerminalException{1};
          }
#endif
          return *opt;
        }
      } catch (TryIntException const &) {
#ifdef DEBUG_LATTICE_METHODS
        os << "LATTICE_METHODS: canonical Gram, overflow of TryInt64\n";
#endif
      }
    }
  }
  return LatticeCanonicalGram_general<T, Tint, Tgroup>(GramMat, choice, os);
}

template <typename T, typename Tint, typename Tgroup>
IntAutomorphismGroup<Tint, Tgroup>
LatticeAutomorphismGroupReduced(std::vector<MyMatrix<T>> const &ListMat,
                                LatticeMethodChoice choice, std::ostream &os);

/*
  The method conjugacy (see LatticeFamilyPermutation.h). The forms after
  the first are B_i = A P_i^T with P_i = (A^{-1} B_i)^T an automorphism of
  A, and an automorphism g of A preserves B_i if and only if it commutes
  with P_i: g B_i g^T = A (g P_i g^{-1})^T.
 */
template <typename T, typename Tint, typename Telt>
std::vector<Telt>
ConjugacyFormPermutations(std::vector<MyMatrix<T>> const &ListMat,
                          LatticeFamilyPermutation<Tint, Telt> const &rep) {
  MyMatrix<T> Ainv = Inverse(ListMat[0]);
  std::vector<Telt> res;
  for (size_t i = 1; i < ListMat.size(); i++) {
    MyMatrix<T> P = (Ainv * ListMat[i]).transpose();
    std::optional<Telt> opt;
    if (IsIntegralMatrix(P)) {
      opt = rep.permutation(UniversalMatrixConversion<Tint, T>(P));
    }
    if (!opt) {
      std::cerr << "LATTICE_METHODS: the method conjugacy needs the forms "
                   "A P^T, P an automorphism of the first form A, and form "
                << i << " is not one\n";
      throw TerminalException{1};
    }
    res.push_back(*opt);
  }
  return res;
}

/*
  The data of the first form A of the method conjugacy, kept in a bounded
  cache keyed by A: in the genus enumeration the second tuple of every
  isometry test is a known class, whose first form comes again and again.
  - the canonical basis B of A (B A B^T canonical, by the heuristic), from
    which the isometries of first forms are B_2^{-1} B_1;
  - O(A) by the heuristic, as matrices and as permutations of the family.
 */
template <typename T, typename Tint, typename Tgroup> struct ConjugacyFirstForm {
  using Telt = typename Tgroup::Telt;
  MyMatrix<Tint> canonical_basis;
  MyMatrix<T> canonical_form;
  std::optional<IntAutomorphismGroup<Tint, Tgroup>> aut;
  std::optional<LatticeFamilyPermutation<Tint, Telt>> rep;
  std::optional<Tgroup> G;
};

size_t const conjugacy_cache_max_size = 256;

template <typename T, typename Tint, typename Tgroup>
std::shared_ptr<ConjugacyFirstForm<T, Tint, Tgroup>>
ConjugacyFirstFormData(MyMatrix<T> const &A, bool with_group,
                       LatticeMethodChoice const &choice, std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  using Tidx = typename Telt::Tidx;
  using Tdata = ConjugacyFirstForm<T, Tint, Tgroup>;
  static std::mutex mtx;
  static std::unordered_map<MyMatrix<T>, std::shared_ptr<Tdata>> cache;
  std::shared_ptr<Tdata> data;
  {
    std::lock_guard<std::mutex> lock(mtx);
    auto iter = cache.find(A);
    if (iter != cache.end()) {
      data = iter->second;
    }
  }
  if (!data) {
    data = std::make_shared<Tdata>();
    std::vector<MyMatrix<T>> ListA{A};
    data->canonical_basis = LatticeCanonicalBasisMultipleReduced<T, Tint, Tgroup>(
        ListA, LatticeStabCanIsomMethod::Heuristic, os);
    MyMatrix<T> B = UniversalMatrixConversion<T, Tint>(data->canonical_basis);
    data->canonical_form = B * A * B.transpose();
  }
  if (with_group && !data->G) {
    std::vector<MyMatrix<T>> ListA{A};
    IntAutomorphismGroup<Tint, Tgroup> aut =
        LatticeAutomorphismGroupReduced<T, Tint, Tgroup>(
            ListA, LatticeStabCanIsomMethod::Heuristic, os);
    LatticeFamilyPermutation<Tint, Telt> rep(
        InvariantFamilyHalf<T, Tint>(A, choice.family_for(1), os));
    std::vector<Telt> gens;
    for (auto &g : aut.ListGen) {
      std::optional<Telt> opt = rep.permutation(g);
      if (!opt) {
        std::cerr << "LATTICE_METHODS: an automorphism does not preserve the "
                     "invariant family\n";
        throw TerminalException{1};
      }
      gens.push_back(*opt);
    }
    std::vector<Tidx> v_id(rep.degree());
    for (size_t i = 0; i < rep.degree(); i++) {
      v_id[i] = static_cast<Tidx>(i);
    }
    // the order is known, so that the chain is built by the randomized method
    data->G = Tgroup(gens, Telt(std::move(v_id)), aut.order);
    data->aut = std::move(aut);
    data->rep = std::move(rep);
#ifdef DEBUG_LATTICE_METHODS
    os << "LATTICE_METHODS: conjugacy, |O(A)|=" << data->G->size() << " on "
       << data->rep->degree() << " vectors\n";
#endif
  }
  {
    std::lock_guard<std::mutex> lock(mtx);
    if (cache.size() >= conjugacy_cache_max_size) {
      cache.clear();
    }
    cache[A] = data;
  }
  return data;
}

template <typename T, typename Tint, typename Tgroup>
IntAutomorphismGroup<Tint, Tgroup>
ConjugacyLatticeAutomorphismGroup(std::vector<MyMatrix<T>> const &ListMat,
                                  LatticeMethodChoice const &choice,
                                  std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  std::shared_ptr<ConjugacyFirstForm<T, Tint, Tgroup>> ff =
      ConjugacyFirstFormData<T, Tint, Tgroup>(ListMat[0], true, choice, os);
  if (ListMat.size() == 1) {
    return *ff->aut;
  }
  std::vector<Telt> e = ConjugacyFormPermutations(ListMat, *ff->rep);
  Tgroup C = (e.size() == 1)
                 ? ff->G->Centralizer_elt(e[0])
                 : ff->G->Centralizer_grp(Tgroup(e, ff->G->get_identity()));
  IntAutomorphismGroup<Tint, Tgroup> res;
  for (auto &p : C.GeneratorsOfGroup()) {
    res.ListGen.push_back(ff->rep->matrix(p));
  }
  res.order = C.size();
  return res;
}

/*
  h an isometry of the first forms, h A_1 h^T = A_2, carries the tuple 1 to
  (A_2, h B_i h^T) = (A_2, A_2 (h P_i h^{-1})^T); then y in O(A_2) with
  y (h P_i h^{-1}) y^{-1} = Q_i, Q_i those of the tuple 2, gives y h.
 */
template <typename T, typename Tint, typename Tgroup>
std::optional<MyMatrix<Tint>>
ConjugacyLatticeIsometry(std::vector<MyMatrix<T>> const &ListMat1,
                         std::vector<MyMatrix<T>> const &ListMat2,
                         LatticeMethodChoice const &choice, std::ostream &os) {
  using Telt = typename Tgroup::Telt;
  bool with_group = ListMat1.size() > 1;
  std::shared_ptr<ConjugacyFirstForm<T, Tint, Tgroup>> ff1 =
      ConjugacyFirstFormData<T, Tint, Tgroup>(ListMat1[0], false, choice, os);
  std::shared_ptr<ConjugacyFirstForm<T, Tint, Tgroup>> ff2 =
      ConjugacyFirstFormData<T, Tint, Tgroup>(ListMat2[0], with_group, choice,
                                              os);
  if (ff1->canonical_form != ff2->canonical_form) {
    return {};
  }
  // B_1 A_1 B_1^T = B_2 A_2 B_2^T
  MyMatrix<Tint> h = Inverse(ff2->canonical_basis) * ff1->canonical_basis;
  if (!with_group) {
    return h;
  }
  MyMatrix<T> h_T = UniversalMatrixConversion<T, Tint>(h);
  std::vector<MyMatrix<T>> ListTrans{ListMat2[0]};
  for (size_t i = 1; i < ListMat1.size(); i++) {
    ListTrans.push_back(h_T * ListMat1[i] * h_T.transpose());
  }
  std::vector<Telt> e2 = ConjugacyFormPermutations(ListMat2, *ff2->rep);
  std::vector<Telt> e1 = ConjugacyFormPermutations(ListTrans, *ff2->rep);
  // y^{-1} Q_i y = h P_i h^{-1}, that is y (h P_i h^{-1}) y^{-1} = Q_i
  std::optional<Telt> opt_y =
      ff2->G->RepresentativeAction_ConjugationTuple(e2, e1);
  if (!opt_y) {
    return {};
  }
  return ff2->rep->matrix(*opt_y) * h;
}

/*
  An isometry from the forms ListMat1 to ListMat2 by the method, if there is
  one: P with P A_i P^T = B_i. ListGenAut2, generators of the automorphism
  group of ListMat2 (possibly empty), prunes the Plesken-Souvignier search
  and is ignored otherwise.
 */
template <typename T, typename Tint, typename Tgroup>
std::optional<MyMatrix<Tint>>
LatticeIsometryReduced(std::vector<MyMatrix<T>> const &ListMat1,
                       std::vector<MyMatrix<T>> const &ListMat2,
                       std::vector<MyMatrix<Tint>> const &ListGenAut2,
                       LatticeMethodChoice choice, std::ostream &os) {
  // Lattices with different invariants are not isometric, and the method
  // chosen for the first one answers that correctly.
  if (choice.method == LatticeStabCanIsomMethod::Heuristic) {
    choice = ChooseHeuristicMethod<T, Tint>(ListMat1, false, os);
  }
  LatticeStabCanIsomMethod method = choice.method;
  CheckLatticeMethodApplies(ListMat1, method);
  CheckLatticeMethodApplies(ListMat2, method);
  switch (method) {
  case LatticeStabCanIsomMethod::Graph: {
    InvariantFamilyKind kind = choice.family_for(ListMat1.size());
    if (kind == InvariantFamilyKind::Characteristic) {
      return ArithmeticEquivalenceMultiple<T, Tint, Tgroup>(ListMat1, ListMat2,
                                                            os);
    }
    if (kind == InvariantFamilyKind::DiagonalBound) {
      std::cerr << "LATTICE_METHODS: the diagonal_bound family depends on the "
                   "basis, it cannot be used on two lattices\n";
      throw TerminalException{1};
    }
    return ArithmeticEquivalenceMultiple_family<T, Tint, Tgroup>(
        ListMat1, LatticeMethodsFamily<T, Tint>(ListMat1[0], kind, os),
        ListMat2, LatticeMethodsFamily<T, Tint>(ListMat2[0], kind, os), os);
  }
  case LatticeStabCanIsomMethod::PleskenSouvignier:
    return PleskenSouvignierLatticeIsometry<T, Tint>(
        ListMat1, ListMat2, ListGenAut2, choice.family_for(ListMat1.size()),
        os);
  case LatticeStabCanIsomMethod::Vinberg:
  case LatticeStabCanIsomMethod::Weyl:
    return ComputeIsometryVinberg<T, Tint, Tgroup>(ListMat1[0], ListMat2[0],
                                                   os);
  case LatticeStabCanIsomMethod::WeylChamber:
    return ComputeIsometryWeylChamber<T, Tint, Tgroup>(ListMat1[0],
                                                       ListMat2[0], os);
  case LatticeStabCanIsomMethod::Conjugacy:
    return ConjugacyLatticeIsometry<T, Tint, Tgroup>(ListMat1, ListMat2,
                                                     choice, os);
  case LatticeStabCanIsomMethod::EichlerHeuristic:
    return EichlerHeuristicIsometry<T, Tint, Tgroup>(ListMat1[0], ListMat2[0],
                                                     os);
  case LatticeStabCanIsomMethod::Heuristic:
    break;
  }
  std::cerr << "LATTICE_METHODS: unreachable isometry method\n";
  throw TerminalException{1};
}

template <typename T, typename Tint, typename Tgroup>
std::optional<MyMatrix<Tint>>
LatticeIsometry(std::vector<MyMatrix<T>> const &ListMat1,
                std::vector<MyMatrix<T>> const &ListMat2,
                std::vector<MyMatrix<Tint>> const &ListGenAut2,
                LatticeMethodChoice choice, std::ostream &os) {
  if (ListMat1.empty() || ListMat1.size() != ListMat2.size() ||
      ListMat1[0].rows() != ListMat2[0].rows()) {
    return {};
  }
  // The integrality of each form is preserved by the isometries, and the
  // method, chosen from the first tuple, may refuse a non-integral form of
  // the second (the root-system methods): a pair that differs in it is
  // answered here.
  for (size_t i = 0; i < ListMat1.size(); i++) {
    if (IsIntegralMatrix(ListMat1[i]) != IsIntegralMatrix(ListMat2[i])) {
      return {};
    }
  }
#ifdef SANITY_CHECK_LATTICE_METHODS
  CheckLatticeMethodPositiveDefinite(ListMat1[0], "LatticeIsometry", os);
  CheckLatticeMethodPositiveDefinite(ListMat2[0], "LatticeIsometry", os);
#endif
  LLLreduction<T, Tint> red1 = LLLreducedBasis<T, Tint>(ListMat1[0], os);
  LLLreduction<T, Tint> red2 = LLLreducedBasis<T, Tint>(ListMat2[0], os);
  MyMatrix<Tint> P2inv = Inverse(red2.Pmat);
  // g preserves the forms of ListMat2, so P2 g P2^{-1} preserves the reduced
  // ones.
  std::vector<MyMatrix<Tint>> ListGenAut2Red;
  for (auto &g : ListGenAut2) {
    ListGenAut2Red.push_back(red2.Pmat * g * P2inv);
  }
  std::vector<MyMatrix<T>> ListMatRed1 =
      LatticeMethodsChangeBasis(ListMat1, red1);
  std::vector<MyMatrix<T>> ListMatRed2 =
      LatticeMethodsChangeBasis(ListMat2, red2);
  if (ListMat1.size() > 1) {
    // proportional tuples: the same ratios, then the first forms alone
    std::optional<std::vector<T>> r1 = LatticeMethodsProportionalRatios(ListMat1);
    std::optional<std::vector<T>> r2 = LatticeMethodsProportionalRatios(ListMat2);
    if (r1.has_value() != r2.has_value()) {
      return {};
    }
    if (r1) {
      if (*r1 != *r2) {
        return {};
      }
      ListMatRed1 = {ListMatRed1[0]};
      ListMatRed2 = {ListMatRed2[0]};
    }
  }
  std::optional<MyMatrix<Tint>> opt = LatticeIsometryReduced<T, Tint, Tgroup>(
      ListMatRed1, ListMatRed2, ListGenAut2Red, choice, os);
  if (!opt) {
    return {};
  }
  // P_red (P1 M1 P1^T) P_red^T = P2 M2 P2^T, so P = P2^{-1} P_red P1.
  MyMatrix<Tint> P = P2inv * (*opt) * red1.Pmat;
#ifdef SANITY_CHECK_LATTICE_METHODS
  MyMatrix<T> P_T = UniversalMatrixConversion<T, Tint>(P);
  for (size_t i = 0; i < ListMat1.size(); i++) {
    if (P_T * ListMat1[i] * P_T.transpose() != ListMat2[i]) {
      std::cerr << "LATTICE_METHODS: the isometry of "
                << NameLatticeMethodChoice(choice)
                << " does not satisfy P A P^T = B\n";
      throw TerminalException{1};
    }
  }
#endif
  return P;
}

// The automorphism group of the forms ListMat by the method: generators g
// with g A g^T = A for every form, and the order.
template <typename T, typename Tint, typename Tgroup>
IntAutomorphismGroup<Tint, Tgroup>
LatticeAutomorphismGroupReduced(std::vector<MyMatrix<T>> const &ListMat,
                                LatticeMethodChoice choice,
                                std::ostream &os) {
  if (choice.method == LatticeStabCanIsomMethod::Heuristic) {
    choice = ChooseHeuristicMethod<T, Tint>(ListMat, false, os);
  }
  LatticeStabCanIsomMethod method = choice.method;
  CheckLatticeMethodApplies(ListMat, method);
  switch (method) {
  case LatticeStabCanIsomMethod::Graph: {
    InvariantFamilyKind kind = choice.family_for(ListMat.size());
    if (kind == InvariantFamilyKind::Characteristic) {
      return ArithmeticAutomorphismGroupMultiple<T, Tint, Tgroup>(ListMat, os);
    }
    CanonicVectorFamily<Tint> fam =
        LatticeMethodsFamily<T, Tint>(ListMat[0], kind, os);
    return GetIntAutomorphism_Family<T, Tint, Tgroup>(ListMat, fam,
                                                      fam.get_full(), os);
  }
  case LatticeStabCanIsomMethod::PleskenSouvignier: {
    PleskenSouvignierAutomResult<Tint, Tgroup> result =
        PleskenSouvignierLatticeAutomorphism<T, Tint, Tgroup>(
            ListMat, choice.family_for(ListMat.size()), os);
    return {std::move(result.ListGen), result.order};
  }
  case LatticeStabCanIsomMethod::Vinberg:
  case LatticeStabCanIsomMethod::Weyl: {
    VinbergAutom<Tint, Tgroup> vin =
        ComputeAutomorphismVinberg<T, Tint, Tgroup>(ListMat[0], os);
    return {std::move(vin.ListGen), vin.order};
  }
  case LatticeStabCanIsomMethod::WeylChamber: {
    VinbergAutom<Tint, Tgroup> vin =
        ComputeAutomorphismWeylChamber<T, Tint, Tgroup>(ListMat[0], os);
    return {std::move(vin.ListGen), vin.order};
  }
  case LatticeStabCanIsomMethod::Conjugacy:
    return ConjugacyLatticeAutomorphismGroup<T, Tint, Tgroup>(ListMat, choice,
                                                              os);
  case LatticeStabCanIsomMethod::EichlerHeuristic:
    return EichlerHeuristicAutomorphismGroup<T, Tint, Tgroup>(ListMat[0], os);
  case LatticeStabCanIsomMethod::Heuristic:
    break;
  }
  std::cerr << "LATTICE_METHODS: unreachable automorphism method\n";
  throw TerminalException{1};
}

/*
  The automorphism group of the method weyl_chamber, the whole of it over
  the integer type Tint: the LLL reduction, the method and the conjugation
  of the generators back to the basis of GramMat. Nothing when the lattice
  has no roots, as for LatticeCanonicalGramWeylChamber_kernel. The
  operations are those of the general path of LatticeAutomorphismGroup.
 */
template <typename T, typename Tint, typename Tgroup>
std::optional<IntAutomorphismGroup<Tint, Tgroup>>
LatticeAutomorphismGroupWeylChamber_kernel(MyMatrix<T> const &GramMat,
                                           std::ostream &os) {
  LLLreduction<T, Tint> red = LLLreducedBasis<T, Tint>(GramMat, os);
  std::vector<MyMatrix<T>> ListMat{GramMat};
  MyMatrix<T> GramRed = LatticeMethodsChangeBasis(ListMat, red)[0];
  std::optional<VinbergAutom<Tint, Tgroup>> opt =
      ComputeAutomorphismWeylChamber_kernel<T, Tint, Tgroup>(GramRed, os);
  if (!opt) {
    return {};
  }
  IntAutomorphismGroup<Tint, Tgroup> aut{std::move(opt->ListGen), opt->order};
  terminate_in_arithmetic_error<Tint>();
  MyMatrix<Tint> PmatInv = LatticeMethodsInverseUnimodular<T, Tint>(red.Pmat);
  for (auto &g : aut.ListGen) {
    g = PmatInv * g * red.Pmat;
  }
  terminate_in_arithmetic_error<Tint>();
  return aut;
}

template <typename T, typename Tint, typename Tgroup>
IntAutomorphismGroup<Tint, Tgroup>
LatticeAutomorphismGroup_general(std::vector<MyMatrix<T>> const &ListMat,
                                 LatticeMethodChoice choice, std::ostream &os) {
  LLLreduction<T, Tint> red = LLLreducedBasis<T, Tint>(ListMat[0], os);
  std::vector<MyMatrix<T>> ListMatRed =
      LatticeMethodsChangeBasis(ListMat, red);
  if (ListMat.size() > 1 && LatticeMethodsProportionalRatios(ListMat)) {
    ListMatRed = {ListMatRed[0]};
  }
  IntAutomorphismGroup<Tint, Tgroup> aut =
      LatticeAutomorphismGroupReduced<T, Tint, Tgroup>(ListMatRed, choice, os);
  // g_red preserves Pmat M Pmat^T, so Pmat^{-1} g_red Pmat preserves M.
  MyMatrix<Tint> PmatInv = LatticeMethodsInverseUnimodular<T, Tint>(red.Pmat);
  for (auto &g : aut.ListGen) {
    g = PmatInv * g * red.Pmat;
  }
  return aut;
}

/*
  For the method weyl_chamber on a single integral form, the group is first
  computed over TryInt64, with the generators converted only at the end. On
  an overflow, or for a lattice without roots, it is computed by the general
  path over Tint.
 */
template <typename T, typename Tint, typename Tgroup>
IntAutomorphismGroup<Tint, Tgroup>
LatticeAutomorphismGroup(std::vector<MyMatrix<T>> const &ListMat,
                         LatticeMethodChoice choice, std::ostream &os) {
#ifdef SANITY_CHECK_LATTICE_METHODS
  CheckLatticeMethodPositiveDefinite(ListMat[0], "LatticeAutomorphismGroup",
                                     os);
#endif
  std::optional<IntAutomorphismGroup<Tint, Tgroup>> opt;
  if constexpr (use_try_int64<Tint>::value) {
    if (choice.method == LatticeStabCanIsomMethod::WeylChamber &&
        ListMat.size() == 1 && IsIntegralMatrix(ListMat[0])) {
      try {
        std::optional<IntAutomorphismGroup<TryInt64, Tgroup>> opt_try =
            LatticeAutomorphismGroupWeylChamber_kernel<T, TryInt64, Tgroup>(
                ListMat[0], os);
        if (opt_try) {
          IntAutomorphismGroup<Tint, Tgroup> aut;
          aut.order = opt_try->order;
          for (auto &g : opt_try->ListGen) {
            aut.ListGen.push_back(UniversalMatrixConversion<Tint, TryInt64>(g));
          }
#ifdef SANITY_CHECK_LATTICE_METHODS
          // The generators are drawn at random by the group computations, so
          // two runs of the same path differ in them: only the orders are
          // compared, the generators being checked below on the forms.
          IntAutomorphismGroup<Tint, Tgroup> aut_gen =
              LatticeAutomorphismGroup_general<T, Tint, Tgroup>(ListMat,
                                                                choice, os);
          if (aut_gen.order != aut.order) {
            std::cerr << "LATTICE_METHODS: the automorphism group over "
                         "TryInt64 has another order\n";
            throw TerminalException{1};
          }
#endif
          opt = std::move(aut);
        }
      } catch (TryIntException const &) {
#ifdef DEBUG_LATTICE_METHODS
        os << "LATTICE_METHODS: automorphism group, overflow of TryInt64\n";
#endif
      }
    }
  }
  if (!opt) {
    opt = LatticeAutomorphismGroup_general<T, Tint, Tgroup>(ListMat, choice,
                                                            os);
  }
  IntAutomorphismGroup<Tint, Tgroup> &aut = *opt;
#ifdef SANITY_CHECK_LATTICE_METHODS
  for (auto &g : aut.ListGen) {
    MyMatrix<T> g_T = UniversalMatrixConversion<T, Tint>(g);
    for (auto &M : ListMat) {
      if (g_T * M * g_T.transpose() != M) {
        std::cerr << "LATTICE_METHODS: an automorphism of "
                  << NameLatticeMethodChoice(choice)
                  << " does not satisfy g A g^T = A\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  return std::move(aut);
}

// The definitions of the method eichler_heuristic, which use the dispatchers
// above on the summands.
#include "LatticeEichlerHeuristic.h"

// The overloads on an Eigen expression (see EvalMatrix in MatrixTypes.h).
template <EigenDenseExpression Derived, typename Tint>
MyMatrix<typename Derived::Scalar>
LatticeMethodsChangeBasisForm(Derived const &M,
                              MyMatrix<Tint> const &P) {
  return LatticeMethodsChangeBasisForm(EvalMatrix(M), P);
}

// clang-format off
#endif  // SRC_LATT_LATTICEMETHODS_H_
// clang-format on
