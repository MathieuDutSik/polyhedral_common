// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Group.h"
#include "Permutation.h"
#ifdef ENABLE_FLINT_SUPPORT
# include "NumberTheoryFlint.h"
#endif
#include "AlgebraicModularFormsHerm.h"
#include "MassOrderLattice.h"
#include "MPI_functionality.h"
#include "Arithmetic_dispatch_types.h"
#include "ScalarNumberField_parsing.h"
#include <boost/mpi.hpp>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

/*
  GENUS_MPI_AlgebraicModularForms: the Hecke matrices of the algebraic
  modular forms of trivial weight of a genus of positive definite even
  lattices over Z (AlgebraicModularFormsZ.h), of positive definite
  Hermitian lattices over a CM field (Ring = Hermitian,
  AlgebraicModularFormsHerm.h), or of positive definite quadratic lattices
  over a totally real field (Ring = Quadratic, the same code with the
  identity involution: odd Hecke primes, no level), with or without a level
  structure, from the list of its classes. The input is a namelist, with the
  arithmetic in its DATA block (gmp by default, flint without GMP). With a
  single process it is the serial computation.

  The work is independent per class and per row, so it is split by class:
  the node i mod n_proc computes the automorphism group and the level
  orbits of the class i, then its rows at every prime. Between the two
  phases the orders (for the mass) and the level orbits (for the columns)
  are shared with every node. Every node builds the decision tree of the
  classes, which is deterministic; rank 0 assembles the matrices, checks
  them and writes the result.
 */

namespace {

using Tidx = uint32_t;
using Telt = permutalib::SingleSidedPerm<Tidx>;
using TintGroup = mpz_class;
using Tgroup = permutalib::Group<Telt, TintGroup>;
// the Tmass of AmfResult, which depends only on TintGroup
using Tmass = typename overlying_field<TintGroup>::field_type;
// The bound on the vectors (up to sign) enumerated for the theta counts of
// the decision tree of the classes, on every class: that of
// GENUS_Enumerate (bv_max_vectors), the default of get_invariant_family.
constexpr size_t AMF_INVARIANT_MAX_VECTORS = 20000;

// The classes of a genus as written by GENUS_HermitianEnumerate (CPP).
template <typename T> struct HermClasses {
  NumberField<T> K;
  int m;
  std::vector<MyMatrix<T>> h;
  std::vector<MyMatrix<T>> l_basis;
};

template <typename T>
HermClasses<T> ReadHermClassesFile(std::string const &file) {
  std::ifstream is(file);
  if (!is.good()) {
    std::cerr << "AMFH: the file " << file << " cannot be read\n";
    throw TerminalException{1};
  }
  HermClasses<T> res;
  int deg;
  is >> deg;
  if (deg < 1) {
    std::cerr << "AMFH: the classes file " << file << " has no field\n";
    throw TerminalException{1};
  }
  std::vector<std::string> l_poly(deg + 1), l_conj(deg);
  for (auto &tok : l_poly) {
    is >> tok;
  }
  for (auto &tok : l_conj) {
    is >> tok;
  }
  res.K = ParseNumberField<T>(l_poly, l_conj, "the classes file " + file);
  is >> res.m;
  for (int k = 0; k < res.K.deg; k++) {
    res.h.push_back(ReadMatrix<T>(is));
  }
  size_t n_class;
  is >> n_class;
  for (size_t i = 0; i < n_class; i++) {
    res.l_basis.push_back(ReadMatrix<T>(is));
  }
  if (!is) {
    std::cerr << "AMFH: the file " << file << " ends too early\n";
    throw TerminalException{1};
  }
  return res;
}

// The data of phase 1, the same on every node after the exchange.
template <typename Tint> struct AmfPhase1 {
  std::vector<size_t> my_index;
  std::vector<TintGroup> ListAutOrder;
  std::vector<AmfLevelData> ListLevel;
  std::map<size_t, std::vector<MyMatrix<Tint>>> my_gen;
};

// The orders and level orbits of the classes of this node, shared.
template <typename Tint>
void AmfShare(boost::mpi::communicator &comm, size_t h,
              std::vector<TintGroup> const &my_order,
              std::vector<AmfLevelData> const &my_level,
              AmfPhase1<Tint> &ph) {
  std::vector<std::vector<size_t>> all_index;
  std::vector<std::vector<TintGroup>> all_order;
  std::vector<std::vector<AmfLevelData>> all_level;
  boost::mpi::all_gather(comm, ph.my_index, all_index);
  boost::mpi::all_gather(comm, my_order, all_order);
  boost::mpi::all_gather(comm, my_level, all_level);
  ph.ListAutOrder.resize(h);
  ph.ListLevel.resize(h);
  for (size_t r = 0; r < all_index.size(); r++) {
    for (size_t k = 0; k < all_index[r].size(); k++) {
      ph.ListAutOrder[all_index[r][k]] = all_order[r][k];
      ph.ListLevel[all_index[r][k]] = std::move(all_level[r][k]);
    }
  }
}

/*
  Phase 2, the end: the rows of every node gathered on rank 0, assembled,
  checked and written. res has the level, the orders, the masses and the
  operators (ListPrime, and ListPrimeName, ListAdjoint over a CM field).
 */
template <typename Tint>
void AmfAssembleAndWrite(boost::mpi::communicator &comm,
                         AmfResult<Tint, TintGroup> &res,
                         std::vector<AmfLevelData> const &ListLevel,
                         std::vector<int64_t> const &my_entries,
                         std::vector<Tint> const &my_values,
                         std::vector<int64_t> const &my_neighbor,
                         std::string const &OutFormat,
                         std::string const &OutFile,
                         std::optional<std::vector<std::array<size_t, 3>>> const
                             &local_merges = std::nullopt,
                         std::vector<std::vector<uint8_t>> const
                             &orbit_isotropic = {}) {
  std::vector<std::vector<int64_t>> all_entries, all_neighbor;
  std::vector<std::vector<Tint>> all_values;
  boost::mpi::gather(comm, my_entries, all_entries, 0);
  boost::mpi::gather(comm, my_values, all_values, 0);
  boost::mpi::gather(comm, my_neighbor, all_neighbor, 0);
  if (comm.rank() != 0) {
    return;
  }
  size_t n_op = res.ListPrime.size();
  for (auto const &lv : ListLevel) {
    res.offset.push_back(res.n_state);
    res.ListNumberOrbit.push_back(lv.orbit_size.size());
    res.ListOrbitSize.push_back(lv.orbit_size);
    res.n_state += lv.orbit_size.size();
  }
  res.ListHecke.resize(n_op);
  // the number of neighbors depends on the genus only
  std::vector<int64_t> n_nb(n_op, -1);
  for (auto const &vect : all_neighbor) {
    for (size_t k = 0; k < vect.size(); k += 3) {
      int64_t &ref = n_nb[vect[k]];
      if (ref != -1 && ref != vect[k + 2]) {
        std::cerr << "AMF: the classes do not have the same number of "
                     "neighbors for the operator " << vect[k] << "\n";
        throw TerminalException{1};
      }
      ref = vect[k + 2];
    }
  }
  for (size_t i_proc = 0; i_proc < all_entries.size(); i_proc++) {
    std::vector<int64_t> const &vect = all_entries[i_proc];
    std::vector<Tint> const &vals = all_values[i_proc];
    for (size_t k = 0; k < vect.size(); k += 5) {
      size_t row = res.offset[vect[k + 1]] + vect[k + 2];
      size_t col = res.offset[vect[k + 3]] + vect[k + 4];
      res.ListHecke[vect[k]][{row, col}] += vals[k / 5];
    }
  }
  // every state has all the neighbors of its class in its row
  for (size_t ip = 0; ip < n_op; ip++) {
    res.ListNeighbor.push_back(
        UniversalScalarConversion<size_t, int64_t>(n_nb[ip]));
    std::vector<Tint> row_sum(res.n_state, Tint(0));
    for (auto const &[key, val] : res.ListHecke[ip]) {
      row_sum[key.first] += val;
    }
    Tint n_nb_T = UniversalScalarConversion<Tint, int64_t>(n_nb[ip]);
    for (size_t s = 0; s < res.n_state; s++) {
      if (row_sum[s] != n_nb_T) {
        std::cerr << "AMF: the row of the state " << s << " for the operator "
                  << ip << " sums to " << row_sum[s] << " and not to the "
                  << n_nb[ip] << " neighbors\n";
        throw TerminalException{1};
      }
    }
  }
  AmfCheckResult(res);
  std::cerr << "GENUS_MPI_AlgebraicModularForms: " << res.n_state
            << " states\n";
  if (local_merges) {
    AmfStateBlocks(res, *local_merges, orbit_isotropic);
    size_t n_block =
        res.ListBlock.empty()
            ? 0
            : *std::max_element(res.ListBlock.begin(), res.ListBlock.end()) + 1;
    std::cerr << "GENUS_MPI_AlgebraicModularForms: " << n_block
              << " blocks\n";
  }
  auto f = [&](std::ostream &os_out) -> void {
    WriteAmfResult(os_out, res, OutFormat);
  };
  FILE_PrintStderrStdoutFile(OutFile, f);
}

// One row in the flat arrays of AmfAssembleAndWrite.
template <typename Tint>
void AmfAppendRow(size_t ip, size_t i, AmfRow<Tint> const &row,
                  std::vector<int64_t> &my_entries,
                  std::vector<Tint> &my_values,
                  std::vector<int64_t> &my_neighbor) {
  for (auto const &[key, val] : row.entries) {
    my_entries.insert(my_entries.end(),
                      {UniversalScalarConversion<int64_t, size_t>(ip),
                       UniversalScalarConversion<int64_t, size_t>(i),
                       UniversalScalarConversion<int64_t, size_t>(
                           std::get<0>(key)),
                       UniversalScalarConversion<int64_t, size_t>(
                           std::get<1>(key)),
                       UniversalScalarConversion<int64_t, size_t>(
                           std::get<2>(key))});
    my_values.push_back(val);
  }
  my_neighbor.insert(my_neighbor.end(),
                     {UniversalScalarConversion<int64_t, size_t>(ip),
                      UniversalScalarConversion<int64_t, size_t>(i),
                      UniversalScalarConversion<int64_t, size_t>(
                          row.n_neighbor)});
}

Tmass AmfMassOfOrders(std::vector<TintGroup> const &ListAutOrder) {
  Tmass mass(0);
  for (auto const &order : ListAutOrder) {
    mass += Tmass(1) / UniversalScalarConversion<Tmass, TintGroup>(order);
  }
  return mass;
}

// The primes of the namelist, as Tint.
template <typename Tint>
std::vector<Tint> ReadListPrime(SingleBlock const &BlockDATA) {
  std::vector<Tint> ListPrime;
  for (int p : BlockDATA.get_list_int("ListPrime")) {
    ListPrime.push_back(UniversalScalarConversion<Tint, int>(p));
  }
  return ListPrime;
}

/*
  The two phases, the same for both rings. f_class(i) gives the order, the
  generators and the level orbits of the class i (phase 1, on the node of
  i); the mass of the orders is checked against mass_formula (the list must
  be the whole genus, the decision tree recognizing its classes only);
  f_row(i, ip, gens) gives the row of the class i for the operator ip
  (phase 2). res has the level and the operators; f_blocks(ListLevel,
  local_merges, orbit_isotropic) gives the blocks of the states, on rank 0.
 */
template <typename Tint> struct AmfClassData {
  TintGroup order;
  std::vector<MyMatrix<Tint>> gens;
  AmfLevelData level;
};

template <typename Tint, typename Fclass, typename Frow, typename Fblocks>
void AmfRunPhases(boost::mpi::communicator &comm, size_t h, size_t n_op,
                  Fclass f_class, Tmass const &mass_formula, Frow f_row,
                  Fblocks f_blocks, AmfResult<Tint, TintGroup> &res,
                  std::string const &OutFormat, std::string const &OutFile) {
  int i_rank = comm.rank();
  int n_proc = comm.size();
  AmfPhase1<Tint> ph;
  std::vector<TintGroup> my_order;
  std::vector<AmfLevelData> my_level;
  size_t i_rank_s = UniversalScalarConversion<size_t, int>(i_rank);
  size_t n_proc_s = UniversalScalarConversion<size_t, int>(n_proc);
  for (size_t i = i_rank_s; i < h; i += n_proc_s) {
    AmfClassData<Tint> cd = f_class(i);
    ph.my_index.push_back(i);
    my_order.push_back(cd.order);
    my_level.push_back(std::move(cd.level));
    ph.my_gen[i] = std::move(cd.gens);
  }
  AmfShare(comm, h, my_order, my_level, ph);
  Tmass mass = AmfMassOfOrders(ph.ListAutOrder);
  if (mass != mass_formula) {
    std::cerr << "AMF: the classes have mass " << mass << " and the genus "
              << mass_formula << ": the list is not the whole genus\n";
    throw TerminalException{1};
  }
  if (i_rank == 0) {
    std::cerr << "GENUS_MPI_AlgebraicModularForms: mass " << mass
              << ", the list is the whole genus\n";
  }
  // (i_prime, i, o, j, o2) with the values apart, and (i_prime, i,
  // n_neighbor), flat
  std::vector<int64_t> my_entries;
  std::vector<Tint> my_values;
  std::vector<int64_t> my_neighbor;
  for (size_t i : ph.my_index) {
    for (size_t ip = 0; ip < n_op; ip++) {
      AmfRow<Tint> row = f_row(i, ip, ph.my_gen[i], ph.ListLevel);
      AmfAppendRow(ip, i, row, my_entries, my_values, my_neighbor);
    }
  }
  res.ListAutOrder = ph.ListAutOrder;
  res.mass = mass;
  res.mass_formula = mass_formula;
  std::optional<std::vector<std::array<size_t, 3>>> local_merges;
  std::vector<std::vector<uint8_t>> orbit_isotropic;
  if (i_rank == 0) {
    f_blocks(ph.ListLevel, local_merges, orbit_isotropic);
  }
  AmfAssembleAndWrite(comm, res, ph.ListLevel, my_entries, my_values,
                      my_neighbor, OutFormat, OutFile, local_merges,
                      orbit_isotropic);
}

// No blocks of states.
template <typename Tint>
void AmfNoBlocks(std::vector<AmfLevelData> const &,
                 std::optional<std::vector<std::array<size_t, 3>>> &,
                 std::vector<std::vector<uint8_t>> &) {}

template <typename T, typename Tint>
void RunAmfZ(boost::mpi::communicator &comm, FullNamelist const &eFull,
             std::ostream &os) {
  int i_rank = comm.rank();
  int n_proc = comm.size();
  SingleBlock const &BlockDATA = eFull.get_block("DATA");
  SingleBlock const &BlockMETHOD = eFull.get_block("METHOD");
  SingleBlock const &BlockSYSTEM = eFull.get_block("SYSTEM");
  std::string ClassesFile = BlockDATA.get_string("ClassesFile");
  std::vector<Tint> ListPrime = ReadListPrime<Tint>(BlockDATA);
  Tint level =
      UniversalScalarConversion<Tint, int>(BlockDATA.get_int("level"));
  size_t max_level_lines = UniversalScalarConversion<size_t, int>(
      BlockDATA.get_int("max_level_lines"));
  std::string OutFormat = BlockSYSTEM.get_string("OutFormat");
  std::string OutFile = BlockSYSTEM.get_string("OutFile");
  GenusMethods methods;
  methods.automorphism = ParseLatticeMethodChoice(
      BlockMETHOD.get_string("automorphism_method"));
  methods.isomorphism = ParseLatticeMethodChoice(
      BlockMETHOD.get_string("isomorphism_method"));
  // The classes and the checks of the input.
  std::vector<MyMatrix<Tint>> ListGram = ReadListMatrixFile<Tint>(ClassesFile);
  size_t h = ListGram.size();
  if (h == 0) {
    std::cerr << "AMFZ: no class in " << ClassesFile << "\n";
    throw TerminalException{1};
  }
  int n = ListGram[0].rows();
  for (auto const &G : ListGram) {
    if (G.rows() != n || G.cols() != n || !IsSymmetricMatrix(G)) {
      std::cerr << "AMFZ: the classes are not symmetric matrices of the "
                   "same size\n";
      throw TerminalException{1};
    }
    for (int a = 0; a < n; a++) {
      if (ResidueOfInteger(G(a, a), 2) != 0) {
        std::cerr << "AMFZ: the classes must be even lattices\n";
        throw TerminalException{1};
      }
    }
  }
  MyMatrix<T> G0_T = UniversalMatrixConversion<T, Tint>(ListGram[0]);
  Tint det = UniversalScalarConversion<Tint, T>(DeterminantMat(G0_T));
  if (level != 1 && (!IsPrime(level) || ResInt(det, level) == 0)) {
    std::cerr << "AMFZ: the level must be 1 or a prime not dividing the "
                 "determinant " << det << "\n";
    throw TerminalException{1};
  }
  for (Tint const &p : ListPrime) {
    if (!IsPrime(p) || ResInt(det, p) == 0 || p == level) {
      std::cerr << "AMFZ: the Hecke prime " << p << " must be a prime not "
                << "dividing the level and the determinant " << det << "\n";
      throw TerminalException{1};
    }
  }
  // the table of the level orbits has one entry per line modulo the level
  if (level != 1) {
    size_t n_line = NumberProjectiveLines(
        n, UniversalScalarConversion<T_small_prime, Tint>(level));
    if (n_line > max_level_lines) {
      std::cerr << "AMFZ: " << n_line << " lines modulo the level " << level
                << " in rank " << n << ", above max_level_lines="
                << max_level_lines << "\n";
      throw TerminalException{1};
    }
  }
  if (i_rank == 0) {
    std::cerr << "GENUS_MPI_AlgebraicModularForms: " << n_proc
              << " processes, " << h << " classes of rank " << n
              << ", level " << level << "\n";
  }
  // The mass: the tree recognizes the classes of the list only, so the
  // list must be the whole genus. Computed in mpq_class, the type of Tmass.
  Tmass mass_formula = GenusMass<mpq_class, mpz_class>(
      UniversalMatrixConversion<mpq_class, T>(G0_T));
  auto f_class = [&](size_t i) -> AmfClassData<Tint> {
    MyMatrix<T> G_T = UniversalMatrixConversion<T, Tint>(ListGram[i]);
    LatticeAutInfo<T, Tint, Tgroup> info =
        GetLatticeAutInfo<T, Tint, Tgroup>(G_T, methods, os);
    AmfLevelData lv =
        AmfZLevelOrbits<Tint>(ListGram[i], info.ListGenMat, level);
    return {info.order, std::move(info.ListGenMat), std::move(lv)};
  };
  InvariantFamily<Tint> family =
      get_invariant_family<Tint, Tgroup>(ListGram, os,
                                         AMF_INVARIANT_MAX_VECTORS);
  auto f_row = [&](size_t i, size_t ip, std::vector<MyMatrix<Tint>> const &gens,
                   std::vector<AmfLevelData> const &ListLevel) -> AmfRow<Tint> {
    return AmfZComputeRow<T, Tint, Tgroup>(i, ListPrime[ip], family, gens,
                                           ListLevel, level, methods, os);
  };
  AmfResult<Tint, TintGroup> res;
  res.level = level;
  res.ListPrime = ListPrime;
  AmfRunPhases<Tint>(comm, h, ListPrime.size(), f_class, mass_formula, f_row,
                     AmfNoBlocks<Tint>, res, OutFormat, OutFile);
}

template <typename T, typename Tint>
void RunAmfOrder(boost::mpi::communicator &comm, FullNamelist const &eFull,
                 bool quadratic, std::ostream &os) {
  int i_rank = comm.rank();
  int n_proc = comm.size();
  SingleBlock const &BlockDATA = eFull.get_block("DATA");
  SingleBlock const &BlockSYSTEM = eFull.get_block("SYSTEM");
  std::string ClassesFile = BlockDATA.get_string("ClassesFile");
  std::vector<Tint> ListPrime = ReadListPrime<Tint>(BlockDATA);
  std::string LevelIdeal = BlockDATA.get_string("LevelIdeal");
  bool level_blocks = BlockDATA.get_bool("LevelBlocks");
  size_t max_level_lines = UniversalScalarConversion<size_t, int>(
      BlockDATA.get_int("max_level_lines"));
  std::string OutFormat = BlockSYSTEM.get_string("OutFormat");
  std::string OutFile = BlockSYSTEM.get_string("OutFile");
  HermClasses<T> cls = ReadHermClassesFile<T>(ClassesFile);
  size_t h = cls.l_basis.size();
  if (h == 0) {
    std::cerr << "AMFH: no class in " << ClassesFile << "\n";
    throw TerminalException{1};
  }
  // every node builds the same order (the computation is deterministic)
  std::string field_error;
  std::optional<NumberFieldOrder<T, Tint>> opt_ord =
      NumberFieldOrderOfInput<T, Tint>(cls.K, os, field_error);
  if (!opt_ord) {
    std::cerr << "AMFH: " << field_error << "\n";
    throw TerminalException{1};
  }
  NumberFieldOrder<T, Tint> ord = *opt_ord;
  bool identity = ord.conj == IdentityMat<Tint>(ord.deg);
  if (identity && !quadratic) {
    std::cerr << "AMFH: the involution is the identity; a Hermitian "
                 "lattice needs a CM field with its complex conjugation "
                 "(Ring = Quadratic for a quadratic lattice)\n";
    throw TerminalException{1};
  }
  if (!identity && quadratic) {
    std::cerr << "AMFH: Ring = Quadratic needs the identity involution\n";
    throw TerminalException{1};
  }
  if (quadratic && LevelIdeal != "1") {
    std::cerr << "AMFH: a level of a quadratic lattice over K is not done\n";
    throw TerminalException{1};
  }
  std::optional<std::string> form_error =
      NumberFieldOrderRealifiedRingError(ord, cls.m, cls.h);
  if (form_error) {
    std::cerr << "AMFH: " << ClassesFile << ": " << *form_error << "\n";
    throw TerminalException{1};
  }
  RealifiedRing<T, Tint> ring = NumberFieldOrderRealifiedRing<T, Tint>(ord, cls.m, cls.h);
  OrderLattice<T, Tint> L0 = OrderLatticeOfBasis(ord, ring, cls.l_basis[0]);
  auto check_prime = [&](Tint const &p, std::string const &what) -> void {
    if (!IsPrime(p) || !OrderLatticeIsUnimodularAt(L0, p)) {
      std::cerr << "AMFH: the " << what << " " << p << " must be a prime "
                << "where the genus is unimodular\n";
      throw TerminalException{1};
    }
    if (quadratic && p == 2) {
      std::cerr << "AMFH: the dyadic neighbors of a quadratic lattice are "
                   "not done\n";
      throw TerminalException{1};
    }
  };
  // The level ideal N of E: the factors (ell,k) or (ell,k)^e, the k-th prime
  // above ell as PrimeIdealsAbove lists them (their names).
  std::optional<HermLevel<Tint>> N;
  // the level with the valuations of Tr(n), before HermLevelOfLattice
  std::optional<HermLevel<Tint>> N_trace;
  std::vector<Tint> level_ell;
  if (LevelIdeal != "1") {
    std::vector<PrimeIdeal<Tint>> l_fact;
    std::vector<int> l_exp;
    std::string error;
    std::optional<std::vector<IdealFactor<Tint>>> opt_fact =
        ParseIdealFactors<Tint>(LevelIdeal, error);
    if (!opt_fact) {
      std::cerr << "AMFH: LevelIdeal: " << error << "\n";
      throw TerminalException{1};
    }
    for (auto const &fac : *opt_fact) {
      Tint const &ell = fac.ell;
      size_t k = fac.k;
      int e = fac.v;
      std::ostringstream os_tok;
      os_tok << "(" << ell << "," << k << ")^" << e;
      std::string tok = os_tok.str();
      if (e < 1) {
        std::cerr << "AMFH: the exponent of " << tok << " must be positive\n";
        throw TerminalException{1};
      }
      check_prime(ell, "level prime");
      std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, fac.ell);
      if (i_rank == 0) {
        for (auto const &P : l_prime) {
          std::cerr << "GENUS_MPI_AlgebraicModularForms: above " << ell
                    << ", the prime " << P.name << " of norm " << P.q()
                    << "\n";
        }
      }
      if (k >= l_prime.size()) {
        std::cerr << "AMFH: there is no prime " << tok << " above " << ell
                  << "\n";
        throw TerminalException{1};
      }
      l_fact.push_back(l_prime[k]);
      l_exp.push_back(e);
      level_ell.push_back(ell);
    }
    // the ideal I of the level test is a local invariant, the same for
    // every class of the genus
    N_trace = HermGetLevel<T, Tint>(ord, l_fact, l_exp);
    N = HermLevelOfLattice(L0, *N_trace);
    // the cases of LevelBlocks, local invariants of the genus
    std::string blocks_error;
    if (level_blocks && !HermLevelBlocksDone(L0, *N, blocks_error)) {
      std::cerr << "AMFH: " << blocks_error << "\n";
      throw TerminalException{1};
    }
  }
  // The Hecke operators: every prime of E above the primes of ListPrime.
  std::vector<NeighborPrime<T, Tint>> l_np;
  std::vector<Tint> ListPrimeOp;
  std::vector<std::string> ListPrimeName;
  std::vector<size_t> ListAdjoint;
  for (Tint const &p : ListPrime) {
    check_prime(p, "Hecke prime");
    for (Tint const &ell : level_ell) {
      if (p == ell) {
        std::cerr << "AMFH: the Hecke prime " << p << " divides the level\n";
        throw TerminalException{1};
      }
    }
    std::vector<PrimeIdeal<Tint>> l_prime = PrimeIdealsAbove(ord, p);
    size_t first = l_np.size();
    for (size_t k = 0; k < l_prime.size(); k++) {
      l_np.push_back(GetNeighborPrime(ord, l_prime, k));
      ListPrimeOp.push_back(p);
      ListPrimeName.push_back(l_prime[k].name);
      ListAdjoint.push_back(first + l_prime[k].conj_index);
    }
  }
  if (i_rank == 0) {
    std::cerr << "GENUS_MPI_AlgebraicModularForms: " << n_proc
              << " processes, " << h << (quadratic ? " quadratic" : " Hermitian")
              << " classes of rank "
              << cls.m << " over a field of degree " << cls.K.deg << ", "
              << l_np.size() << " Hecke operators, level "
              << (N ? N->name : std::string("1")) << "\n";
  }
  // The line spaces of the level, for every class (needed for the columns).
  std::vector<OrderLattice<T, Tint>> l_lat;
  std::vector<HermLevelSpace> level_ls;
  for (auto const &A : cls.l_basis) {
    l_lat.push_back(OrderLatticeOfBasis(ord, ring, A));
    if (N) {
#ifdef SANITY_CHECK_ALGEBRAIC_MODULAR_FORMS_HERM
      if (HermLevelOfLattice(l_lat.back(), *N_trace).l_tau != N->l_tau) {
        std::cerr << "AMFH: the ideal of the level test differs between "
                     "two classes of the genus\n";
        throw TerminalException{1};
      }
#endif
      level_ls.push_back(HermGetLevelSpace(l_lat.back(), *N));
      if (level_ls.back().n_line() > max_level_lines) {
        std::cerr << "AMFH: " << level_ls.back().n_line()
                  << " lines modulo the level, above max_level_lines\n";
        throw TerminalException{1};
      }
    }
  }
  // The mass of the genus (MassOrderLattice.h).
  OrderLatticeMass<T> om = MassOfOrderLattice<T, Tint>(
      L0, std::nullopt, QuadLValueMethod::Mpfr, os);
  if (!om.mass) {
    std::cerr << "AMFH: the mass of the genus is not computed\n";
    throw TerminalException{1};
  }
  Tmass mass_formula = UniversalScalarConversion<Tmass, T>(*om.mass);
  auto f_class = [&](size_t i) -> AmfClassData<Tint> {
    IntAutomorphismGroup<Tint, Tgroup> aut =
        ArithmeticAutomorphismGroupMultiple<T, Tint, Tgroup>(
            OrderPairOfBasis(ring, cls.l_basis[i]), os);
    AmfLevelData lv{{0}, {1}};
    if (N) {
      lv = HermAmfLevelOrbits(l_lat[i], level_ls[i], *N, aut.ListGen);
      if (lv.orbit_size.empty()) {
        std::cerr << "AMFH: the class " << i << " has no level line modulo "
                  << N->name << "\n";
        throw TerminalException{1};
      }
    }
    return {aut.order, aut.ListGen, std::move(lv)};
  };
  // The classes are separated by the pairs (G, G Omega^T).
  std::vector<MyMatrix<Tint>> ListGram, ListSecond;
  for (auto const &A : cls.l_basis) {
    std::pair<MyMatrix<Tint>, MyMatrix<Tint>> GS = OrderPairOfBasisInt(ring, A);
    ListGram.push_back(GS.first);
    ListSecond.push_back(GS.second);
  }
  InvariantFamily<Tint> family =
      get_invariant_family<Tint, Tgroup>(ListGram, os,
                                         AMF_INVARIANT_MAX_VECTORS, ListSecond);
  auto f_row = [&](size_t i, size_t ip, std::vector<MyMatrix<Tint>> const &gens,
                   std::vector<AmfLevelData> const &ListLevel) -> AmfRow<Tint> {
    return OrderLatticeAmfComputeRow<T, Tint, Tgroup>(
        ord, ring, cls.l_basis, i, l_np[ip], family, gens, N, level_ls,
        ListLevel, os);
  };
  // LevelBlocks: the symmetries of the L_P join the level orbits of each
  // class (HermLevelLocalMerges), the Hecke operators the classes
  // and the type Gamma_0 of the orbits (HermLevelOrbitIsotropic)
  auto f_blocks = [&](std::vector<AmfLevelData> const &ListLevel,
                      std::optional<std::vector<std::array<size_t, 3>>> &local_merges,
                      std::vector<std::vector<uint8_t>> &orbit_isotropic) -> void {
    if (!level_blocks || !N) {
      return;
    }
    local_merges = std::vector<std::array<size_t, 3>>{};
    for (size_t j = 0; j < h; j++) {
      std::optional<std::vector<uint8_t>> opt_isotropic;
      if (HermLevelLocalMerges(l_lat[j], j, level_ls[j], *N, ListLevel[j],
                               max_level_lines, *local_merges)) {
        opt_isotropic = HermLevelOrbitIsotropic(l_lat[j], level_ls[j], *N,
                                          ListLevel[j], max_level_lines);
      }
      if (!opt_isotropic) {
        std::cerr << "AMFH: LevelBlocks, a transversal of the class " << j
                  << " modulo a power of a level prime has more than "
                     "max_level_lines vectors\n";
        throw TerminalException{1};
      }
      orbit_isotropic.push_back(std::move(*opt_isotropic));
    }
  };
  AmfResult<Tint, TintGroup> res;
  // the norm of the level ideal, and its factors
  res.level = N ? N->norm : Tint(1);
  res.level_name = N ? N->name : std::string("1");
  res.ListPrime = ListPrimeOp;
  res.ListPrimeName = ListPrimeName;
  res.ListAdjoint = ListAdjoint;
  AmfRunPhases<Tint>(comm, h, l_np.size(), f_class, mass_formula, f_row,
                     f_blocks, res, OutFormat, OutFile);
}

} // namespace

int main(int argc, char *argv[]) {
  boost::mpi::environment env(argc, argv);
  boost::mpi::communicator comm;
  maybe_install_gmp_pool();
  HumanTime time;
  int i_rank = comm.rank();
  // Only rank 0 reports; the other ranks write nothing.
  std::ostream null_stream(nullptr);
  std::ostream &os = (i_rank == 0) ? std::cerr : null_stream;
  try {
    FullNamelist eFull = NAMELIST_GetStandard_AMF();
    if (argc != 2) {
      if (i_rank == 0) {
        std::cerr << "This program is used as\n";
        std::cerr << "mpirun -np [N] GENUS_MPI_AlgebraicModularForms "
                     "[file.nml]\n";
        std::cerr << "with file.nml a namelist file\n";
        eFull.NAMELIST_WriteNamelistFile(std::cerr, true);
      }
      return -1;
    }
    NAMELIST_ReadNamelistFile(argv[1], eFull);
    std::string Ring = eFull.get_block("DATA").get_string("Ring");
    if (Ring != "Z" && Ring != "Hermitian" && Ring != "Quadratic") {
      std::cerr << "GENUS_MPI_AlgebraicModularForms: Ring is Z, Hermitian "
                   "or Quadratic, not " << Ring << "\n";
      throw TerminalException{1};
    }
    std::string OutFormat = eFull.get_block("SYSTEM").get_string("OutFormat");
    if (OutFormat != "GAP") {
      std::cerr << "GENUS_MPI_AlgebraicModularForms: OutFormat is GAP, not "
                << OutFormat << "\n";
      throw TerminalException{1};
    }
    if (eFull.get_block("DATA").get_int("max_level_lines") < 1) {
      std::cerr << "GENUS_MPI_AlgebraicModularForms: max_level_lines must be "
                   "positive\n";
      throw TerminalException{1};
    }
    std::string arith = GetNamelistStringEntry(eFull, "DATA", "arithmetic");
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          if (Ring == "Z") {
            RunAmfZ<T, Tint>(comm, eFull, os);
          } else {
            RunAmfOrder<T, Tint>(comm, eFull, Ring == "Quadratic", os);
          }
        });
    dispatch.run(arith);
    if (i_rank == 0) {
      std::cerr << "Normal termination of GENUS_MPI_AlgebraicModularForms\n";
    }
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_MPI_AlgebraicModularForms on rank " << i_rank
              << "\n";
    comm.abort(e.eVal);
  }
  if (i_rank == 0) {
    runtime(time);
  }
}
