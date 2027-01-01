/// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_POLY_POLY_FUNDAMENTAL_H_
#define SRC_POLY_POLY_FUNDAMENTAL_H_

// clang-format off
#include "Boost_bitset.h"
#include "COMB_Stor.h"
#include "MAT_Matrix.h"
#include "NumberTheoryGeneric.h"
#include "MAT_Matrix_SubsetSolver.h"
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>
#include <algorithm>
// clang-format on

#ifdef DEBUG
#define DEBUG_POLY_FUNDAMENTAL
#endif

#ifdef DISABLE_DEBUG_POLY_FUNDAMENTAL
#undef DEBUG_POLY_FUNDAMENTAL
#endif

#ifdef SANITY_CHECK
#define SANITY_CHECK_POLY_FUNDAMENTAL
#endif

template <typename T>
MyMatrix<T> SelectRow(MyMatrix<T> const &TheMat, Face const &eList) {
  int nbRowRed = eList.count();
  int nbCol = TheMat.cols();
  MyMatrix<T> TheProv(nbRowRed, nbCol);
  boost::dynamic_bitset<>::size_type jRow = eList.find_first();
  for (int iRow = 0; iRow < nbRowRed; iRow++) {
    TheProv.row(iRow) = TheMat.row(jRow);
    jRow = eList.find_next(jRow);
  }
  return TheProv;
}

template <typename T>
MyMatrix<T> SelectRowDropColumnFace(MyMatrix<T> const &TheMat,
                                    Face const &eList, int const &idx_drop) {
  int nbCol = TheMat.cols();
  int nbRowRed = eList.count();
  int nbColRed = nbCol - 1;
  MyMatrix<T> RetMat(nbRowRed, nbColRed);
  boost::dynamic_bitset<>::size_type jRow = eList.find_first();
  for (int iRow = 0; iRow < nbRowRed; iRow++) {
    int pos = 0;
    for (int iCol = 0; iCol < nbCol; iCol++) {
      if (iCol != idx_drop) {
        RetMat(iRow, pos) = TheMat(jRow, iCol);
        pos++;
      }
    }
    jRow = eList.find_next(jRow);
  }
  return RetMat;
}

template <typename T, typename Tidx>
MyMatrix<T> SelectRowDropColumnVector(MyMatrix<T> const &TheMat,
                                      std::vector<Tidx> const &eList,
                                      int const &idx_drop) {
  int nbCol = TheMat.cols();
  int nbRowRed = eList.size();
  int nbColRed = nbCol - 1;
  MyMatrix<T> RetMat(nbRowRed, nbColRed);
  for (int iRowRed = 0; iRowRed < nbRowRed; iRowRed++) {
    int iRow = eList[iRowRed];
    int pos = 0;
    for (int iCol = 0; iCol < nbCol; iCol++) {
      if (iCol != idx_drop) {
        RetMat(iRowRed, pos) = TheMat(iRow, iCol);
        pos++;
      }
    }
  }
  return RetMat;
}

template <typename T>
bool TestFacetInequality(MyMatrix<T> const &EXT, Face const &eList) {
  static_assert(is_ring_field<T>::value,
                "Requires T to be a field in CheckFacetInequalityKernel");
  int siz = eList.size();
  int nb = eList.count();
  int nbRow = EXT.rows();
  int nbCol = EXT.cols();
  if (nbRow != siz) {
    std::cerr << "nbRow=" << nbRow << " siz=" << siz
              << " which is inconsistent\n";
    throw TerminalException{1};
  }
  boost::dynamic_bitset<>::size_type aRow = eList.find_first();
  auto f = [&](MyMatrix<T> &M, size_t eRank,
               [[maybe_unused]] size_t iRow) -> void {
    M.row(eRank) = EXT.row(aRow);
    aRow = eList.find_next(aRow);
  };
  MyMatrix<T> NSP = NullspaceTrMat_Kernel<T, decltype(f)>(nb, nbCol, f);
  if (NSP.rows() != 1) {
    return false;
  }
  int nbPlus = 0;
  int nbMinus = 0;
  MyVector<T> eVect(nbCol);
  for (int iCol = 0; iCol < nbCol; iCol++)
    eVect(iCol) = NSP(0, iCol);
  for (int iRow = 0; iRow < nbRow; iRow++) {
    T eScal(0);
    for (int iCol = 0; iCol < nbCol; iCol++)
      AddMul(eScal, eVect(iCol), EXT(iRow, iCol));
    if (eScal == 0) {
      if (eList[iRow] != 1) {
        return false;
      }
    } else {
      if (eList[iRow] != 0) {
        return false;
      }
      if (eScal > 0) {
        nbPlus++;
      }
      if (eScal < 0) {
        nbMinus++;
      }
    }
  }
  if (nbMinus > 0 && nbPlus > 0) {
    return false;
  }
  return true;
}

template <typename T>
void CheckFacetInequalityKernel(MyMatrix<T> const &EXT, Face const &eList,
                                std::string const &context) {
  static_assert(is_ring_field<T>::value,
                "Requires T to be a field in CheckFacetInequalityKernel");
  int siz = eList.size();
  int nb = eList.count();
  int nbRow = EXT.rows();
  int nbCol = EXT.cols();
  int rnk = RankMat(EXT);
  if (rnk != nbCol) {
    std::cerr << "EXT should be of full rank\n";
    std::cerr << "rnk=" << rnk << " nbCol=" << nbCol << "\n";
    std::cerr << "context=" << context << "\n";
    throw TerminalException{1};
  }
  if (nbRow != siz) {
    std::cerr << "nbRow=" << nbRow << " siz=" << siz
              << " which is inconsistent\n";
    std::cerr << "context=" << context << "\n";
    throw TerminalException{1};
  }
  boost::dynamic_bitset<>::size_type aRow = eList.find_first();
  auto f = [&](MyMatrix<T> &M, size_t eRank,
               [[maybe_unused]] size_t iRow) -> void {
    M.row(eRank) = EXT.row(aRow);
    aRow = eList.find_next(aRow);
  };
  MyMatrix<T> NSP = NullspaceTrMat_Kernel<T, decltype(f)>(nb, nbCol, f);
  if (NSP.rows() != 1) {
    std::cerr << "Error in rank in Facetness\n";
    std::cerr << "|EXT|=" << nbRow << " / " << nbCol << "\n";
    std::cerr << "|eList|=" << eList.size() << " / " << eList.count() << "\n";
    std::cerr << "|NSP|=" << NSP.rows() << " when it should be 1\n";
    std::cerr << "context=" << context << "\n";
    throw TerminalException{1};
  }
  int nbPlus = 0;
  int nbMinus = 0;
  int nbError = 0;
  MyVector<T> eVect(nbCol);
  for (int iCol = 0; iCol < nbCol; iCol++)
    eVect(iCol) = NSP(0, iCol);
  for (int iRow = 0; iRow < nbRow; iRow++) {
    T eScal(0);
    for (int iCol = 0; iCol < nbCol; iCol++)
      AddMul(eScal, eVect(iCol), EXT(iRow, iCol));
    if (eScal == 0) {
      if (eList[iRow] != 1) {
        std::cerr << "The vertex iRow has a zero scalar product but does not "
                     "belong to eList\n";
        nbError++;
      }
    } else {
      if (eList[iRow] != 0) {
        std::cerr << "The vertex iRow has a non-zero scalar product but does "
                     "belong to eList\n";
        nbError++;
      }
      if (eScal > 0)
        nbPlus++;
      if (eScal < 0)
        nbMinus++;
    }
  }
  if (nbMinus > 0 && nbPlus > 0) {
    std::cerr << "Some plus and minus signs, illegal\n";
    nbError++;
  }
  if (nbError > 0) {
    std::cerr << "nbMinus=" << nbMinus << " nbPlus=" << nbPlus << "\n";
    std::cerr << "EXT(rows/cols)=" << EXT.rows() << " / " << EXT.cols() << "\n";
    std::cerr << "Rank(EXT)=" << RankMat(EXT) << "\n";
    std::cerr << "nbError=" << nbError << "\n";
    std::cerr << "context=" << context << "\n";
    throw TerminalException{1};
  }
}

template <typename T>
  requires(is_ring_field<T>::value)
inline void CheckFacetInequality(MyMatrix<T> const &EXT, Face const &eList,
                                 std::string const &context) {
  CheckFacetInequalityKernel(EXT, eList, context);
}

template <typename T>
  requires(!is_ring_field<T>::value)
inline void CheckFacetInequality(MyMatrix<T> const &EXT, Face const &eList,
                                 std::string const &context) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> EXT_field = UniversalMatrixConversion<Tfield, T>(EXT);
  CheckFacetInequalityKernel(EXT_field, eList, context);
}

template <typename T>
MyVector<T> FindFacetInequality(MyMatrix<T> const &TheEXT, Face const &OneInc) {
  SubsetRankOneSolver<T> solver(TheEXT);
  return solver.GetPositiveKernelVector(OneInc);
}

// The dimension of the null space of the rows of TheEXT selected by OneInc,
// that is nbCol minus their rank: 1 when OneInc is the incidence of a facet.
template <typename T>
int GetFacetRank(MyMatrix<T> const &TheEXT, Face const &OneInc) {
  size_t nb = OneInc.count();
  size_t nbCol = TheEXT.cols();
  boost::dynamic_bitset<>::size_type aRow = OneInc.find_first();
  auto f = [&](MyMatrix<T> &M, size_t eRank,
               [[maybe_unused]] size_t iRow) -> void {
    M.row(eRank) = TheEXT.row(aRow);
    aRow = OneInc.find_next(aRow);
  };
  MyMatrix<T> NSP = NullspaceTrMat_Kernel<T, decltype(f)>(nb, nbCol, f);
  return NSP.rows();
}

template <typename T>
MyMatrix<T> GetEXT_face(MyMatrix<T> const &EXT, int const &idx_drop,
                        std::vector<int> const &l_idx) {
  int nbCol = EXT.cols();
  int e_incd = l_idx.size();
  MyMatrix<T> EXT_face(e_incd, nbCol - 1);
  for (int i_row = 0; i_row < e_incd; i_row++) {
    int j_row = l_idx[i_row];
    int pos = 0;
    for (int iCol = 0; iCol < nbCol; iCol++) {
      if (iCol != idx_drop) {
        EXT_face(i_row, pos) = EXT(j_row, iCol);
        pos++;
      }
    }
  }
  return EXT_face;
}

std::pair<std::vector<int>, std::vector<int>>
Dynamic_bitset_to_vectorints(Face const &eList) {
  int len = eList.size();
  std::vector<int> V0;
  std::vector<int> V1;
  for (int i = 0; i < len; i++) {
    if (eList[i]) {
      V1.push_back(i);
    } else {
      V0.push_back(i);
    }
  }
  return {std::move(V0), std::move(V1)};
}

/*
  The column dropped to express a facet in coordinates: any column where the
  facet inequality V is non-zero gives a valid projection, and the last one is
  taken. On the rows of the facet, V is the only linear relation between the
  columns, so the columns kept are then the first independent ones, those of
  ColumnReduction: a face gets the coordinates of its own rows in the input,
  whatever the sequence of facets that led to it. The work of the incremental
  dual descriptions depends on the coordinates (normaliz inserts the rows in
  lexicographic order), so with the first non-zero column, which was taken
  before, the same face of the local cone of E6 (857 rays) took 4 h 29 in the
  recursion against 75 s from ColumnReduction of its rows.
 */
template <typename T> int get_idx_drop(MyVector<T> const &V) {
  int idx_drop = V.size() - 1;
  while (true) {
    if (V(idx_drop) != 0)
      break;
    idx_drop--;
  }
  return idx_drop;
}

size_t get_pos_outside(Face const &f) {
  size_t pos_outside = 0;
  while (true) {
    if (f[pos_outside] == 0)
      break;
    pos_outside++;
  }
  return pos_outside;
}

Face get_fret(std::pair<std::vector<int>, std::vector<int>> const &PairIncs,
              int const &nbRow, Face const &sInc, Face const &f_select) {
  Face fret(nbRow);
  for (size_t pos_row = 0; pos_row < PairIncs.first.size(); pos_row++) {
    int iRow = PairIncs.first[pos_row];
    fret[iRow] = f_select[pos_row];
  }
  boost::dynamic_bitset<>::size_type jRow = sInc.find_first();
  while (jRow != boost::dynamic_bitset<>::npos) {
    int aRow = PairIncs.second[jRow];
    fret[aRow] = 1;
    jRow = sInc.find_next(jRow);
  }
  return fret;
}

template <typename T>
  requires(!has_reduction_subset_solver<T>::value)
inline MyMatrix<typename SubsetRankOneSolver<T>::Tint>
Get_EXT_int(MyMatrix<T> const &EXT) {
  return EXT;
}

template <typename T>
  requires(has_reduction_subset_solver<T>::value)
inline MyMatrix<typename SubsetRankOneSolver<T>::Tint>
Get_EXT_int(MyMatrix<T> const &EXT) {
  return UniqueRescaleRowsRing(EXT);
}

// This is the FlippingFramework for a given facet F of a polytope.
//
// After the constructor is built, then we provide a function for
// given a facet G of F, find the facet F' such that G = F \cap F'.
//
// The computation requires a number of finding of the kernel of
// matrices which are of rank 1. Thus we use the NullspaceTrMatTarget_Kernel
// function.
//
// There are two fuctions:
// 1) FlipFace for flipping only a face.
// 2) FlipFaceIneq for flipping the face and the inequality if it is already
// known. Normally, the inequality is produce by the various techniques
// used. But the problem is to store them.
template <typename T> struct FlippingFramework_Field {
private:
  MyMatrix<T> EXT_red;
  Face OneInc;
  int e_incd0;
  int e_incd1;
  int nbRow;
  int nbCol;
  std::pair<std::vector<int>, std::vector<int>> PairIncs;
  std::vector<T> ListInvScal;
  Face f_select;
  std::ostream &os;
#ifdef SANITY_CHECK_POLY_FUNDAMENTAL
  MyMatrix<T> EXT_debug;
#endif

public:
  MyMatrix<T> EXT_face;
  FlippingFramework_Field(MyMatrix<T> const &EXT, Face const &_OneInc,
                          std::ostream &_os)
      : OneInc(_OneInc), e_incd0(OneInc.size() - OneInc.count()),
        e_incd1(OneInc.count()), nbRow(EXT.rows()), nbCol(EXT.cols()),
        PairIncs(Dynamic_bitset_to_vectorints(OneInc)), ListInvScal(e_incd0),
        f_select(e_incd0), os(_os) {
#ifdef SANITY_CHECK_POLY_FUNDAMENTAL
    EXT_debug = EXT;
#endif
    MyVector<T> FacetIneq = FindFacetInequality(EXT, OneInc);
    //
    // Idx dropping for the projection
    //
    int idx_drop = get_idx_drop(FacetIneq);
    EXT_red = DropColumn(EXT, idx_drop);
    //
    // Inverse scalar products
    //
    for (int pos_row = 0; pos_row < e_incd0; pos_row++) {
      int iRow = PairIncs.first[pos_row];
      T eSum(0);
      for (int iCol = 0; iCol < nbCol; iCol++)
        AddMul(eSum, FacetIneq(iCol), EXT(iRow, iCol));
      ListInvScal[pos_row] = -1 / eSum;
    }
    //
    // Now the EXT face that is used by other procedure
    //
    EXT_face = GetEXT_face(EXT, idx_drop, PairIncs.second);
  }
  Face InternalFlipFaceIneq(Face const &sInc, MyVector<T> const &out) {
    // We need to compute a vertex in the facet, but not the ridge
    size_t pos_outside = get_pos_outside(sInc);
    int outRow = PairIncs.second[pos_outside];
    T eSum(0);
    for (int iCol = 0; iCol < nbCol - 1; iCol++)
      AddMul(eSum, EXT_red(outRow, iCol), out(iCol));
    int eSign = 1;
    if (eSum < 0)
      eSign = -1;
    // The sought inequality is expressed as F0 + beta FacetIneq
    // So for all vectors v in EXT we have F0(v) + beta FacetIneq(v) >= 0
    // beta >= -F0(v) ListInvScal(v) = beta(v)
    // beta >= max beta(v)
    T beta_max(0);
    bool isAssigned = false;
    for (int k = 0; k < e_incd0; k++)
      f_select[k] = 0;
    for (int pos_row = 0; pos_row < e_incd0; pos_row++) {
      int iRow = PairIncs.first[pos_row];
      T eSum(0);
      for (int iCol = 0; iCol < nbCol - 1; iCol++)
        AddMul(eSum, EXT_red(iRow, iCol), out(iCol));
      T beta = eSum * ListInvScal[pos_row];
      auto f_comp = [&]() -> bool {
        if (eSign == 1)
          return beta > beta_max;
        return beta < beta_max;
      };
      if (!isAssigned || f_comp()) {
        for (int k = 0; k < pos_row; k++)
          f_select[k] = 0;
        beta_max = beta;
        f_select[pos_row] = 1;
      } else {
        if (beta_max == beta) {
          f_select[pos_row] = 1;
        }
      }
      isAssigned = true;
    }
    Face fret = get_fret(PairIncs, nbRow, sInc, f_select);
#ifdef DEBUG_POLY_FUNDAMENTAL
    os << "FLIP: FlippingFramework_Field<T> before check\n";
#endif
#ifdef SANITY_CHECK_POLY_FUNDAMENTAL
    CheckFacetInequality(EXT_debug, fret, "InternalFlipFaceIneq 1");
#endif
    return fret;
  }
  Face FlipFace(Face const &sInc) {
#ifdef SANITY_CHECK_POLY_FUNDAMENTAL
    if (OneInc.count() != sInc.size()) {
      std::cerr << "FLIP: |sInc|=" << sInc.size() << " but the facet has "
                << OneInc.count() << " vertices\n";
      throw TerminalException{1};
    }
#endif
    size_t nb = sInc.count();
    boost::dynamic_bitset<>::size_type jRow = sInc.find_first();
    auto f = [&](MyMatrix<T> &M, size_t eRank,
                 [[maybe_unused]] size_t iRow) -> void {
      int aRow = PairIncs.second[jRow];
      M.row(eRank) = EXT_red.row(aRow);
      jRow = sInc.find_next(jRow);
    };
    MyMatrix<T> NSP =
        NullspaceTrMatTarget_Kernel<T, decltype(f)>(nb, nbCol - 1, 1, f);
    return InternalFlipFaceIneq(sInc, GetMatrixRow(NSP, 0));
  }
  Face FlipFaceIneq(std::pair<Face, MyVector<T>> const &pair) {
    return InternalFlipFaceIneq(pair.first, pair.second);
  }
};

// The flipping framework operating on its own integer reduction of the
// input: all the arithmetic (the scalar products and the division-free
// minimum-ratio comparisons) is over Tint, and the kernel vectors come
// from the dispatched SubsetRankOneSolver -- the Fp accelerated one for
// the rational types, the exact ring one for the euclidean rings. The
// fields without an integer reduction (the quadratic and algebraic
// fields) use FlippingFramework_Field instead.
template <typename T> struct FlippingFramework_Accelerate {
private:
  using Tint = typename SubsetRankOneSolver<T>::Tint;
  // The facet inequality from the reduced matrix: the kernel is taken
  // on the facet rows only (the tables of the one shot solver then
  // cover just those rows) and the sign is fixed on the full matrix.
  static MyVector<Tint> get_facet_ineq(MyMatrix<Tint> const &EXT_int,
                                       Face const &OneInc) {
    MyMatrix<Tint> EXT_sel = SelectRow(EXT_int, OneInc);
    subsetsolver_type<T> solver_sel(EXT_sel);
    Face f_full(EXT_sel.rows());
    for (int i = 0; i < EXT_sel.rows(); i++)
      f_full[i] = 1;
    MyVector<Tint> V = solver_sel.GetKernelVector(f_full);
    SubsetRankOneSolver_SignFix(EXT_int, OneInc, V);
    return V;
  }
  Face OneInc;
  int e_incd0;
  int e_incd1;
  int nbRow;
  int nbCol;
  std::vector<Tint> ListScal;
  Face f_select;
  std::pair<std::vector<int>, std::vector<int>> PairIncs;
  MyMatrix<Tint> EXT_int;
  MyVector<Tint> FacetIneq;
  int idx_drop;
  MyMatrix<Tint> EXT_red;
  MyMatrix<Tint> EXT_red_sub;
  subsetsolver_type<T> solver;
#ifdef SANITY_CHECK_POLY_FUNDAMENTAL
  MyMatrix<T> EXT_debug;
#endif

public:
  MyMatrix<T> EXT_face;
  std::ostream &os;
  FlippingFramework_Accelerate(MyMatrix<T> const &EXT, Face const &_OneInc,
                               std::ostream &_os)
      : OneInc(_OneInc), e_incd0(OneInc.size() - OneInc.count()),
        e_incd1(OneInc.count()), nbRow(EXT.rows()), nbCol(EXT.cols()),
        ListScal(e_incd0), f_select(e_incd0),
        PairIncs(Dynamic_bitset_to_vectorints(OneInc)),
        EXT_int(Get_EXT_int(EXT)),
        FacetIneq(get_facet_ineq(EXT_int, OneInc)),
        idx_drop(get_idx_drop(FacetIneq)),
        EXT_red(DropColumn(EXT_int, idx_drop)),
        EXT_red_sub(SelectRow(EXT_red, PairIncs.second)),
        solver(subsetsolver_type<T>(EXT_red_sub)),
        EXT_face(GetEXT_face(EXT, idx_drop, PairIncs.second)), os(_os) {
#ifdef SANITY_CHECK_POLY_FUNDAMENTAL
    EXT_debug = EXT;
#endif
    //
    // Scalar products
    //
    for (int pos_row = 0; pos_row < e_incd0; pos_row++) {
      int iRow = PairIncs.first[pos_row];
      Tint eSum = 0;
      for (int iCol = 0; iCol < nbCol; iCol++)
        AddMul(eSum, FacetIneq(iCol), EXT_int(iRow, iCol));
      ListScal[pos_row] = eSum;
    }
  }
  Face InternalFlipFaceIneq(Face const &sInc, MyVector<Tint> const &V) {
    // We need to compute a vertex in the facet, but not the ridge
    size_t pos_outside = get_pos_outside(sInc);
    Tint eSum = 0;
    for (int iCol = 0; iCol < nbCol - 1; iCol++)
      AddMul(eSum, EXT_red_sub(pos_outside, iCol), V(iCol));
    int eSign = 1;
    if (eSum < 0)
      eSign = -1;
    Tint beta_max_num = 0; // Those values are arbitrary and put
    Tint beta_max_den = 1; // only to avoid compiler warnings.
    bool isAssigned = false;
    Tint delta;
    for (int k = 0; k < e_incd0; k++)
      f_select[k] = 0;
    for (int pos_row = 0; pos_row < e_incd0; pos_row++) {
      int iRow = PairIncs.first[pos_row];
      Tint eSum = 0;
      Tint const &eScal = ListScal[pos_row];
      for (int iCol = 0; iCol < nbCol - 1; iCol++)
        AddMul(eSum, EXT_red(iRow, iCol), V(iCol));
      delta = beta_max_num * eScal - eSum * beta_max_den;
      auto f_comp = [&]() -> bool {
        if (eSign == 1)
          return delta > 0;
        return delta < 0;
      };
      if (!isAssigned || f_comp()) {
        for (int k = 0; k < pos_row; k++)
          f_select[k] = 0;
        beta_max_num = eSum;
        beta_max_den = eScal;
        f_select[pos_row] = 1;
      } else {
        if (delta == 0) {
          f_select[pos_row] = 1;
        }
      }
      isAssigned = true;
    }
    Face fret = get_fret(PairIncs, nbRow, sInc, f_select);
#ifdef DEBUG_POLY_FUNDAMENTAL
    os << "FLIP: |PairIncs|=" << PairIncs.first.size() << " / "
       << PairIncs.second.size() << "\n";
    os << "FLIP: OneInc=" << OneInc.size() << " / " << OneInc.count() << "\n";
    os << "FLIP: f_select=" << f_select.size() << " / " << f_select.count()
       << "\n";
    os << "FLIP: sInc=" << sInc.size() << " / " << sInc.count()
       << " eSign=" << eSign << "\n";
    os << "FLIP: beta_max_num=" << beta_max_num
       << " / beta_max_den=" << beta_max_den << "\n";
    os << "FLIP: FlippingFramework_Accelerate<mpq_class> before check\n";
#endif
#ifdef SANITY_CHECK_POLY_FUNDAMENTAL
    CheckFacetInequality(EXT_debug, fret, "InternalFlipFaceIneq 2");
#endif
    return fret;
  }
  Face FlipFace(Face const &sInc) {
#ifdef SANITY_CHECK_POLY_FUNDAMENTAL
    if (OneInc.count() != sInc.size()) {
      std::cerr << "FLIP: |sInc|=" << sInc.size() << " but the facet has "
                << OneInc.count() << " vertices\n";
      throw TerminalException{1};
    }
#endif
    MyVector<Tint> Vkernel = solver.GetKernelVector(sInc);
    return InternalFlipFaceIneq(sInc, Vkernel);
  }
  Face FlipFaceIneq(std::pair<Face, MyVector<T>> const &pair) {
    MyVector<Tint> V = NonUniqueRescaleVecRing(pair.second);
    return InternalFlipFaceIneq(pair.first, V);
  }
};

template <typename T>
using flipping_type = std::conditional_t<
    is_ring_field<T>::value && !has_reduction_subset_solver<T>::value,
    FlippingFramework_Field<T>, FlippingFramework_Accelerate<T>>;

template <typename T> class FlippingFramework {
public:
  flipping_type<T> flipping;
  MyMatrix<T> const &EXT_face;
  FlippingFramework(MyMatrix<T> const &EXT, Face const &OneInc,
                    std::ostream &os)
      : flipping(EXT, OneInc, os), EXT_face(flipping.EXT_face) {}
  Face FlipFace(Face const &sInc) { return flipping.FlipFace(sInc); }
  Face FlipFaceIneq(std::pair<Face, MyVector<T>> const &pair) {
    return flipping.FlipFaceIneq(pair);
  }
};

template <typename T>
Face ComputeFlipping(MyMatrix<T> const &EXT, Face const &OneInc,
                     Face const &sInc, std::ostream &os) {
  MyMatrix<T> TheEXT = ColumnReduction(EXT);
  FlippingFramework<T> TheFram(TheEXT, OneInc, os);
  return TheFram.FlipFace(sInc);
}

template <typename T> struct SimplifiedFlippingFramework {
  MyMatrix<T> TheEXT;
  FlippingFramework<T> TheFram;
  SimplifiedFlippingFramework(MyMatrix<T> const &EXT, Face const &OneInc,
                              std::ostream &os)
      : TheEXT(ColumnReduction(EXT)), TheFram(TheEXT, OneInc, os) {}
  Face FlipFace(Face const &sInc) { return TheFram.FlipFace(sInc); }
};

MyMatrix<int> VectfaceAsMatrix(vectface const &vf) {
  size_t n_ent = vf.size();
  size_t n = vf.get_n();
  MyMatrix<int> M(n_ent, n);
  for (size_t i_ent = 0; i_ent < n_ent; i_ent++) {
    Face f = vf[i_ent];
    for (size_t i = 0; i < n; i++)
      M(i_ent, i) = f[i];
  }
  return M;
}

// A zero first coordinate in front of every row: the homogeneous coordinates
// of directions, or the rows of a cone as the input of an affine LP, whose
// first column is the constant coefficient.
template <typename T> MyMatrix<T> AddFirstZeroColumn(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  MyMatrix<T> Mret(nbRow, nbCol + 1);
  for (int jRow = 0; jRow < nbRow; jRow++) {
    Mret(jRow, 0) = 0;
    for (int iCol = 0; iCol < nbCol; iCol++)
      Mret(jRow, iCol + 1) = M(jRow, iCol);
  }
  return Mret;
}

template <typename T> MyVector<T> AddFirstZeroCoordinate(MyVector<T> const &V) {
  int n = V.size();
  MyVector<T> Vret(n + 1);
  Vret(0) = 0;
  for (int i = 0; i < n; i++)
    Vret(i + 1) = V(i);
  return Vret;
}

// The incidence {r : V . EXT(r,.) == 0} of the linear form V over the rows.
template <typename T>
Face facet_incidence(MyMatrix<T> const &EXT, MyVector<T> const &V) {
  int nbRow = EXT.rows();
  MyVector<T> prod = EXT * V;
  Face f(nbRow);
  for (int iRow = 0; iRow < nbRow; iRow++)
    if (prod(iRow) == 0)
      f[iRow] = 1;
  return f;
}

template<typename T>
MyVector<T> random_interior_pt(MyMatrix<T> const& M,
                               int const& N,
                               [[maybe_unused]] std::ostream &os) {
  int sum_val = 0;
  int n_row = M.rows();
  int n_col = M.cols();
  MyVector<T> V = ZeroVector<T>(n_col);
  for (int i_row=0; i_row<n_row; i_row++) {
    int val = random_int(1, N);
    sum_val += val;
#ifdef DEBUG_POLY_FUNDAMENTAL
    os << "POLY: random_interior_pt i_row=" << i_row << " val=" << val << " N=" << N << "\n";
#endif
    for (int i_col=0; i_col<n_col; i_col++) {
      V(i_col) += val * M(i_row, i_col);
    }
  }
  for (int i_col=0; i_col<n_col; i_col++) {
    V(i_col) /= sum_val;
  }
#ifdef DEBUG_POLY_FUNDAMENTAL
  os << "POLY: random_interior_pt V=" << StringVectorGAP(V) << "\n";
  os << "POLY: random_interior_pt M=\n";
  WriteMatrix(os, M);
#endif
  return V;
}


/*
  Same as NullspaceMatSingleVector except that
  NullspaceMatSingleVector_SignCan(V) = NullspaceMatSingleVector_SignCan(-V)
  for all vector.
 */
template <typename T>
MyMatrix<T> NullspaceMatSingleVector_SignCan(MyVector<T> const &V) {
  int n = V.size();
  for (int i = 0; i < n; i++) {
    T val = V(i);
    if (val != 0) {
      int sign = T_sign(val);
#ifdef DEBUG_POLY_FUNDAMENTAL
      std::cerr << "POLY: NullspaceMatSingleVector_SignCan, i=" << i << " sign=" << sign << " val=" << val << "\n";
#endif
      MyMatrix<T> NSP = ZeroMatrix<T>(n - 1, n);
      int pos = 0;
      for (int j = 0; j < n; j++) {
        if (i != j) {
          NSP(pos, i) = - sign * V(j);
          NSP(pos, j) = sign * val;
          pos++;
        }
      }
      return NSP;
    }
  }
  std::cerr << "Failed to find a non-zero index\n";
  throw TerminalException{1};
}

template<typename T>
MyMatrix<T> NullspaceMatSingleVectorExt(MyVector<T> const &V) {
  MyMatrix<T> NSP = NullspaceMatSingleVector_SignCan(V);
  int n_row = NSP.rows();
  int n_col = NSP.cols();
  for (int i_row=0; i_row<n_row; i_row++) {
    T val1 = NSP(i_row, 0);
    if (val1 != 0) {
      for (int i_col=0; i_col<n_col; i_col++) {
        NSP(i_row, i_col) = NSP(i_row, i_col) / val1;
      }
      if (i_row != 0) {
        for (int i_col=0; i_col<n_col; i_col++) {
          T val2 = NSP(0, i_col);
          NSP(0, i_col) = NSP(i_row, i_col);
          NSP(i_row, i_col) = val2;
        }
      }
      for (int j_row=1; j_row<n_row; j_row++) {
        T val3 = NSP(j_row, 0);
        if (val3 != 0) {
          for (int i_col=0; i_col<n_col; i_col++) {
            NSP(j_row, i_col) = NSP(j_row, i_col) - val3 * NSP(0, i_col);
          }
        }
      }
      return NSP;
    }
  }
  return NSP;
}

template <typename T>
bool no_duplicated_scalar_multiple(MyMatrix<T> const& M) {
  std::unordered_set<MyVector<T>> set;
  int n_row = M.rows();
  for (int i_row=0; i_row<n_row; i_row++) {
    MyVector<T> V1 = GetMatrixRow(M, i_row);
    MyVector<T> V2 = ScalarCanonicalizationVector(V1);
    set.insert(V2);
  }
  int n_ent = set.size();
  return n_ent == n_row;
}

// The overloads on an Eigen expression (see EvalMatrix in MatrixTypes.h).
template <EigenDenseExpression Derived>
MyMatrix<typename Derived::Scalar>
AddFirstZeroColumn(Derived const &M) {
  return AddFirstZeroColumn(EvalMatrix(M));
}
template <EigenDenseExpression Derived>
MyVector<typename Derived::Scalar>
AddFirstZeroCoordinate(Derived const &V) {
  return AddFirstZeroCoordinate(EvalVector(V));
}

// clang-format off
#endif  // SRC_POLY_POLY_FUNDAMENTAL_H_
// clang-format on
