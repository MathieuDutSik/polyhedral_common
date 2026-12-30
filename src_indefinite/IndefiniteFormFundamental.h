// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_INDEFINITE_MODELS_FUNDAMENTALS_H_
#define SRC_INDEFINITE_MODELS_FUNDAMENTALS_H_

template <typename T> struct AttackScheme {
  int h;
  MyMatrix<T> mat;
  int sign;
};

template <typename T>
AttackScheme<T> INDEF_FORM_GetAttackScheme(MyMatrix<T> const &Qmat,
                                           std::ostream &os) {
  DiagSymMatSymbolic DiagInfo = DiagonalizeSymmetricMatrixSymbolic(Qmat, os);
  int nbPlus = DiagInfo.nbPlus;
  int nbMinus = DiagInfo.nbMinus;
  if (nbMinus < nbPlus) {
    MyMatrix<T> RetMat = -Qmat;
    return {nbMinus, RetMat, -1};
  } else {
    return {nbPlus, Qmat, 1};
  }
}

template <typename T> bool INDEF_FORM_IsEven(MyMatrix<T> const &Qmat) {
  if (!IsIntegralMatrix(Qmat)) {
    return false;
  }
  T two(2);
  for (int u = 0; u < Qmat.rows(); u++) {
    T res = ResInt(Qmat(u, u), two);
    if (res != 0) {
      return false;
    }
  }
  return true;
}

template <typename T> struct INDEF_InvariantQ {
  int n;
  T eDet;
  int nbPlus;
  int nbMinus;
  int nbZero;
  bool IsEven;
};

// The hashing (RustHash.h): the fields.
template <typename T, RustHasher H>
void rust_hash(INDEF_InvariantQ<T> const &x, H &h) {
  rust_hash(x.n, h);
  rust_hash(x.eDet, h);
  rust_hash(x.nbPlus, h);
  rust_hash(x.nbMinus, h);
  rust_hash(x.nbZero, h);
  rust_hash(x.IsEven, h);
}

template <typename T>
size_t INDEF_FORM_Invariant(MyMatrix<T> const &Qmat, std::ostream &os) {
  int n = Qmat.rows();
  MyMatrix<T> NSP = SublatticeBasisReduction(NullspaceIntMat(Qmat), os);
  MyMatrix<T> TheCompl = SubspaceCompletionInt(NSP, n);
  MyMatrix<T> GramRed = TheCompl * Qmat * TheCompl.transpose();
  T eDet = DeterminantMat(GramRed);
  DiagSymMatSymbolic DiagInfo = DiagonalizeSymmetricMatrixSymbolic(Qmat, os);
  int nbPlus = DiagInfo.nbPlus;
  int nbMinus = DiagInfo.nbMinus;
  int nbZero = DiagInfo.nbZero;
  bool IsEven = INDEF_FORM_IsEven(Qmat);
  INDEF_InvariantQ<T> eInv{n, eDet, nbPlus, nbMinus, nbZero, IsEven};
  return std::hash<INDEF_InvariantQ<T>>()(eInv);
}

template <typename T> struct INDEF_InvariantQV {
  int eRank;
  T eNorm;
  T index;
  T divisor;
  size_t GramInv;
};

// The hashing (RustHash.h): the fields.
template <typename T, RustHasher H>
void rust_hash(INDEF_InvariantQV<T> const &x, H &h) {
  rust_hash(x.eRank, h);
  rust_hash(x.eNorm, h);
  rust_hash(x.index, h);
  rust_hash(x.divisor, h);
  rust_hash(x.GramInv, h);
}

template <typename T, typename Tint>
size_t INDEF_FORM_InvariantVector(MyMatrix<T> const &Qmat,
                                  MyVector<Tint> const &v, std::ostream &os) {
  int eRank = RankMat(Qmat);
  T eNorm = EvaluationQuadForm<T, Tint>(Qmat, v);
  MyVector<T> v_T = UniversalVectorConversion<T, Tint>(v);
  MyVector<T> eProd = Qmat * v_T;
  T divisor = RemoveFractionVectorPlusCoeff(v_T).TheMult;
  T index = RemoveFractionVectorPlusCoeff(eProd).TheMult;
  MyMatrix<T> NSP = NullspaceIntVect(eProd);
  MyMatrix<T> GramRed = NSP * Qmat * NSP.transpose();
  size_t typeInv = INDEF_FORM_Invariant(GramRed, os);
  //
  INDEF_InvariantQV<T> eInv{eRank, eNorm, index, divisor, typeInv};
  return std::hash<INDEF_InvariantQV<T>>()(eInv);
}

struct InvariantIsotropic {
  int k;
  size_t eInv1;
  size_t eInv2;
};

// The hashing (RustHash.h): the fields.
template <RustHasher H> void rust_hash(InvariantIsotropic const &x, H &h) {
  rust_hash(x.k, h);
  rust_hash(x.eInv1, h);
  rust_hash(x.eInv2, h);
}

template <typename T, typename Tint>
size_t INDEF_FORM_Invariant_IsotropicKplane_Raw(MyMatrix<T> const &Qmat,
                                                MyMatrix<Tint> const &ePlane,
                                                std::ostream &os) {
  int k = ePlane.rows();
  MyMatrix<T> ePlane_T = UniversalMatrixConversion<T, Tint>(ePlane);
  MyMatrix<T> eProd = ePlane_T * Qmat;
  MyMatrix<T> NSP_T = NullspaceIntTrMat(eProd);
  MyMatrix<Tint> NSP = UniversalMatrixConversion<Tint, T>(NSP_T);
  int dimNSP = NSP.rows();
  MyMatrix<T> ePlaneB(k, dimNSP);
  for (int u = 0; u < k; u++) {
    MyVector<Tint> eV = GetMatrixRow(ePlane, u);
    std::optional<MyVector<Tint>> opt = SolutionIntMat(NSP, eV);
    if (opt) {
      MyVector<Tint> const &fV = *opt;
      MyVector<T> fV_T = UniversalVectorConversion<T, Tint>(fV);
      AssignMatrixRow(ePlaneB, u, fV_T);
    } else {
      std::cerr
          << "eV should belong to the space by the virtue of being isotropic\n";
      throw TerminalException{1};
    }
  }
  MyMatrix<T> ComplBasisInNSP = SubspaceCompletionInt(ePlaneB, dimNSP);
  MyMatrix<T> NSP_sub = ComplBasisInNSP * NSP_T;
  MyMatrix<T> QmatRed = NSP_sub * Qmat * NSP_sub.transpose();
  size_t eInv1 = INDEF_FORM_Invariant(Qmat, os);
  size_t eInv2 = INDEF_FORM_Invariant(QmatRed, os);
  InvariantIsotropic eInv{k, eInv1, eInv2};
  return std::hash<InvariantIsotropic>()(eInv);
}

template <typename T> MyMatrix<T> ExpandMatrix(MyMatrix<T> const &M) {
  int n = M.rows();
  MyMatrix<T> TheBigMat = IdentityMat<T>(n + 1);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      TheBigMat(i, j) = M(i, j);
    }
  }
  return TheBigMat;
}

// clang-format off
#endif  // SRC_INDEFINITE_MODELS_COMBINEDALGORITHMS_H_
// clang-format on
