// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSQUATERNIONIC_H_
#define SRC_GENERA_MASSQUATERNIONIC_H_

// clang-format off
#include "MatrixCommutant.h"
#include "RingDescription.h"
#include "ArithmeticFunctions.h"
#include "ScalarAbelianField.h"
#include "PrimeSets.h"
#include "MatrixUtilities.h"
#include "SignatureSymmetric.h"
#include "ResidueArithmeticLegacy.h"
#include "MassLocalImage.h"
#include "MassAbelianQuadratic.h"
#include "SiegelSpecialValues.h"
#include "ClassicLLL.h"
#include "MAT_Matrix.h"
#include "MAT_MatrixInt.h"
#include "factorizations.h"
#include "MAT_MatrixModPrime.h"
#include "Timings.h"
#include <algorithm>
#include <optional>
#include <set>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUATERNIONIC_MASS
#endif

#ifdef DEBUG
# define DEBUG_QUATERNIONIC_MASS
#endif

#ifdef TIMINGS
# define TIMINGS_QUATERNIONIC_MASS
#endif

/*
  The mass of a component V_rho of a finite group G whose End_G(V_rho) is
  M_r(D), D a totally definite quaternion algebra over a totally real field
  K of degree c (Albert type III: the adjoint involution is of symplectic
  type, and the centralizer C_rho = U is an inner form of Sp_{2r} over K,
  simply connected).

  The method compares volumes. For two lattices X and S in D-Hermitian
  spaces of the same rank (all positive definite ones are isometric up to
  a K-similitude, which does not change U),

      mass(X) / mass(S) = prod_p vol(U(S_p)) / vol(U(X_p)),

  for one Haar measure carried over by the similitude. For a lattice Z
  with Lie lattice u(Z) = {Y in u : Y Z subset Z}, u the skew-adjoint
  D-linear endomorphisms, the Cayley transform Y -> (1 + Y)(1 - Y)^{-1}
  is a bijection of p^c u(Z) onto the congruence subgroup Gamma_Z(p^c) of
  U(Z_p) (c >= 1, p odd) and of p^{c-1} u(Z) onto Gamma_Z(p^c) (c >= 2,
  p = 2), with Jacobian of valuation 0 and dim u respectively, so that in
  both cases

      vol(U(Z_p)) = |U(Z_p) mod p^c| p^{-c dim u} |disc u(Z)|_p^{1/2},

  the volume of u(Z) being measured by the trace form tr(Y Y') on the
  natural representation, which the similitude preserves. |U(Z_p) mod
  p^c| is the order of the image found by LocalOrthogonalImageGenerators
  with the commutant of D, certified generators and exact order; it is
  also computed modulo p^{c+1} under
  SANITY_CHECK_QUATERNIONIC_MASS_EXTENSIVE, and the ratio p^{dim u} (the
  Cayley transform) is checked.

  S is the principal lattice O^r, O a maximal order of D, with the form
  Tr_{K/Q}(lambda trd(sum x_i y_i^*)), lambda totally positive in K chosen
  to make S unimodular at as many primes as possible. Its mass is Prasad's
  formula (Hashimoto-Ibukiyama over Q):

      mass(S) = prod_{i=1}^r 2^{-c} |zeta_K(1 - 2i)|
                prod_{P | d(D)} prod_{i=1}^r (N P^i + (-1)^i).

  The image searches also impose, modulo p, the integral forms B(w x, y)
  for w in D (a Z-basis of their integral points: w runs over the trace
  dual of the order), which fix the Hermitian form h modulo p O where the
  form b = Tr trd h alone fixes it modulo a larger ideal (at 2 for the
  Hurwitz order, h is then only known modulo the prime above 2).

  The product of the volume ratios runs over the p dividing det X, det S
  and [O : O_X], O_X the multiplier ring of X; elsewhere X_p and S_p are
  unimodular over the maximal order, hence similar.

  X is L_rho when G spans D (V_rho free of rank r over D); when G spans
  M_s(D), s > 1, X = L cap e V_rho for a primitive self-adjoint idempotent
  e of the span of G, D acting by the e g e (FiniteGroupComponents), and
  the multiplicity factors [U(X_p) : Stab(L_p)] enter as in the split
  case. Nothing is returned beyond the bounds of the searches.

  References:
  - J. Voight, Quaternion Algebras, GTM 288, Springer, 2021. (Definition
    14.5.7: totally definite; Theorem 15.5.5: the maximal orders, discrd O =
    disc B; Lemma 11.1.2: the Hurwitz order; Theorem 26.5.4: Eichler's mass
    formula)
  - W. T. Gan, J. P. Hanke and J.-K. Yu, On an exact mass formula of Shimura,
    Duke Math. J. 107 (2001), 103-133. (masses as volumes of stabilizers)
  - G. Prasad, Volumes of S-arithmetic quotients of semi-simple groups, Publ.
    Math. IHÉS 69 (1989), 91-117. (the mass formula)
  - K. Hashimoto and T. Ibukiyama, On class numbers of positive definite binary
    quaternion hermitian forms, J. Fac. Sci. Univ. Tokyo Sect. IA Math. 27
    (1980), 549-601. (the mass over Q)
 */

struct QuaternionicMassBounds {
  // the F_p-space searched for an overorder at p
  size_t max_overorder = size_t(1) << 24;
  MultiplicityFactorBounds image;
};

// Tr_{K/Q}(trd(x y)) for x, y in D acting on F of dimension 4 c r
template <typename T>
T QuatTrTrd(MyMatrix<T> const &X, MyMatrix<T> const &Y, int r) {
  return TraceOfProduct(X, Y) / T(2 * r);
}

// The Gram matrix of Tr_{K/Q} trd on the elements of O.
template <typename T>
MyMatrix<T> QuatTrTrdGram(std::vector<MyMatrix<T>> const &O, int r) {
  return TraceGramMatrix(O, T(2 * r));
}

template <typename T>
T QuatOrderDisc(std::vector<MyMatrix<T>> const &O, int r) {
  return T_abs(DeterminantMat(QuatTrTrdGram(O, r)));
}

/*
  The integral forms B(w x, y) = x^T C_w^T B y for the w of W (matrices on
  the columns): a Z-basis of the integral points of their span.
 */
template <typename T>
std::vector<MyMatrix<T>> QuatIntegralForms(MyMatrix<T> const &B,
                                           std::vector<MyMatrix<T>> const &W) {
  std::vector<MyMatrix<T>> L;
  for (auto const &w : W) {
    L.push_back(MyMatrix<T>(w.transpose() * B));
  }
  return MatrixSpanIntegralPoints(L, B.rows());
}

/*
  A maximal order containing the order O (Z-basis, matrices on F). At
  each p dividing |disc O| / d_K^4: if O_p is not maximal there is an
  order O' containing O with x in O' \ O, p x in O, and such an x lies in
  O^# (the dual for Tr trd); the x of (O^# cap p^{-1} O) / O are tried, O'
  being the ring they generate with O when it is an order (its
  discriminant stays a multiple of d_K^4).
 */
template <typename T, typename Tint>
std::optional<std::vector<MyMatrix<T>>>
QuatMaximalOrder(std::vector<MyMatrix<T>> O, int r, T const &dK,
                 QuaternionicMassBounds const &bounds,
                 [[maybe_unused]] std::ostream &os) {
  int k = O[0].rows();
  int d = UniversalScalarConversion<int, size_t>(O.size());
  T dK4 = dK * dK * dK * dK;
#ifdef TIMINGS_QUATERNIONIC_MASS
  MicrosecondTime time;
#endif
  /*
    The ring generated by M, or nullopt when it is not an order of rank d
    with a discriminant multiple of d_K^4. Each step that changes the
    lattice divides the discriminant, a positive multiple of d_K^4, by the
    square of an index > 1, so the loop ends.
   */
  auto ring_closure = [&](std::vector<MyMatrix<T>> M)
      -> std::optional<std::vector<MyMatrix<T>>> {
    T disc_M = QuatOrderDisc(M, r);
    while (true) {
      std::vector<MyMatrix<T>> prods = M;
      for (auto const &X1 : M) {
        for (auto const &X2 : M) {
          prods.push_back(X1 * X2);
        }
      }
      std::vector<MyMatrix<T>> next = MatrixLatticeZBasis(prods, k);
      if (UniversalScalarConversion<int, size_t>(next.size()) != d) {
        return {};
      }
      T disc = QuatOrderDisc(next, r);
      T q = disc / dK4;
      if (!IsInteger(q) || q < T(1)) {
        return {};
      }
      if (disc == disc_M) {
        return next;
      }
      M = next;
      disc_M = disc;
    }
  };
  while (true) {
    // Tr trd(w_i w_j), symmetric
    MyMatrix<T> GramO = QuatTrTrdGram(O, r);
    T discO = T_abs(DeterminantMat(GramO));
    T q = discO / dK4;
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
    if (!IsInteger(q)) {
      std::cerr << "QUAT_MASS: the discriminant of the order is not a "
                   "multiple of d_K^4\n";
      throw TerminalException{1};
    }
#endif
    std::vector<Tint> primes =
        PrimeDivisors(UniversalScalarConversion<Tint, T>(q));
    bool enlarged = false;
    // the coordinates of an element of D in the basis of O
    MyMatrix<T> Ob = FlattenMatrices(O);
    auto coordsO = [&](MyMatrix<T> const &Y) -> MyVector<T> {
      std::optional<MyVector<T>> sol = MatrixCoordinates(Ob, Y);
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
      if (!sol) {
        std::cerr << "QUAT_MASS: an element is not in the span of the order\n";
        throw TerminalException{1};
      }
#endif
      return *sol;
    };
    /*
      First the left and right orders of the two-sided ideal I = O cap p
      O^# (in coordinates the v with G v = 0 mod p, plus p Z^d, G the Gram
      matrix of Tr trd): orders containing O, found by linear algebra (the
      c with M_b c integral for the elements b of a basis of I is R^{-1}
      Z^d, R a Z-basis of the rows of the M_b). When neither is larger
      than O at p, the elements of (O^# cap p^{-1} O) / O are tried.
     */
#ifdef TIMINGS_QUATERNIONIC_MASS
    os << "|QUAT_MASS: maximal order, loop start|=" << time << "\n";
#endif
    for (Tint const &p : primes) {
      T_small_prime p_u = UniversalScalarConversion<T_small_prime, Tint>(p);
      RowSpaceModP rsI = ComputeRowSpaceModP(ModMatrixOfMatrix(GramO, p_u), p_u);
      // the kernel vectors, one per free column in increasing order
      ModMatrix kerI = FreeKernelBasisModP(rsI, d, p_u);
      std::vector<bool> pivI(d, false);
      for (size_t pv : rsI.pivots) {
        pivI[pv] = true;
      }
      std::vector<MyVector<T>> Igen;
      int i_kerI = 0;
      for (int f = 0; f < d; f++) {
        if (!pivI[f]) {
          MyVector<T> v(d);
          for (int a = 0; a < d; a++) {
            v(a) = UniversalScalarConversion<T, T_residue>(kerI(i_kerI, a));
          }
          i_kerI++;
          Igen.push_back(v);
        }
        MyVector<T> w = ZeroVector<T>(d);
        w(f) = UniversalScalarConversion<T, Tint>(p);
        Igen.push_back(w);
      }
      MyMatrix<T> IB = GetZbasis(MatrixFromVectorFamily(Igen));
      if (IB.rows() == d && T_abs(DeterminantMat(IB)) > T(1)) {
        MyMatrix<T> IBinv = Inverse(IB);
        std::vector<MyMatrix<T>> Ielts = CombinationsOfBasis(IB, O);
        for (int side = 0; side < 2 && !enlarged; side++) {
          // the rows of the M_b: the I-coordinates of w_a b (left) or b w_a
          MyMatrix<T> Rows(d * d, d);
          for (int ib = 0; ib < d; ib++) {
            for (int a = 0; a < d; a++) {
              MyMatrix<T> Y = (side == 0) ? MyMatrix<T>(O[a] * Ielts[ib])
                                          : MyMatrix<T>(Ielts[ib] * O[a]);
              MyVector<T> cI = IBinv.transpose() * coordsO(Y);
              for (int t = 0; t < d; t++) {
                Rows(ib * d + t, a) = cI(t);
              }
            }
          }
          MyMatrix<T> R = GetZbasis(Rows);
          if (R.rows() != d) {
            continue;
          }
          MyMatrix<T> Rinv = Inverse(R);
          if (T_abs(DeterminantMat(Rinv)) <= T(1)) {
            continue;
          }
          std::vector<MyMatrix<T>> On =
              CombinationsOfBasis(MyMatrix<T>(Rinv.transpose()), O);
#ifdef DEBUG_QUATERNIONIC_MASS
          os << "QUAT_MASS: the " << (side == 0 ? "left" : "right")
             << " order of O cap p O^# at p=" << p << " has index "
             << T_abs(DeterminantMat(Rinv)) << " over O\n";
#endif
          std::optional<std::vector<MyMatrix<T>>> opt =
              ring_closure(MatrixLatticeZBasis(On, k));
#ifdef DEBUG_QUATERNIONIC_MASS
          os << "QUAT_MASS: its ring closure " << (opt ? "is an order" : "fails")
             << "\n";
#endif
          if (opt && QuatOrderDisc(*opt, r) < discO) {
#ifdef DEBUG_QUATERNIONIC_MASS
            os << "QUAT_MASS: the " << (side == 0 ? "left" : "right")
               << " order of O cap p O^# at p=" << p << " enlarges O\n";
#endif
            O = *opt;
            enlarged = true;
          }
        }
      }
      if (enlarged) {
        break;
      }
    }
    if (enlarged) {
      continue;
    }
#ifdef TIMINGS_QUATERNIONIC_MASS
    os << "|QUAT_MASS: maximal order, idealizers|=" << time << "\n";
#endif
    // the integral center of O, the same at every p
    std::vector<MyMatrix<T>> Zs = IntegralCenterOfSpan<T, Tint>(O);
    int cc = UniversalScalarConversion<int, size_t>(Zs.size());
    // whether O contains O_K: its integral center has discriminant d_K
    // (needed by the filter y^2 = 0 mod p O, x^2 = trd(x) x - nrd(x), and
    // by the restriction to the y with a y in p O below)
    bool has_OK = (4 * r * cc == k) &&
                  (T_abs(DeterminantMat(TraceGramMatrix(Zs, UniversalScalarConversion<T, int>(k / cc)))) == dK);
    for (Tint const &p : primes) {
      // the x = sum a_i w_i / p in O^#: sum_i a_i Tr trd(w_i w_j) = 0 mod p
      T_small_prime p_u = UniversalScalarConversion<T_small_prime, Tint>(p);
      PrimeField const F_p_u{p_u};
      ModMatrix Gm = ModMatrixOfMatrix(GramO, p_u);
      /*
        With O_K in O: an overorder O' at p has an x outside O with a x in
        O, a the product of the primes of K over p (O'/O is an O_K-module
        killed by a power of p), so y = p x satisfies a y in p O. a / p O_K
        is the nilradical of O_K / p O_K, the kernel of the F_p-linear map
        z -> z^{p^m}, p^m >= [K:Q]. The space of the y then has dimension
        4 sum_P f_P over F_p instead of 4 [K:Q].
       */
      if (has_OK) {
        MyMatrix<T> Zb = FlattenMatrices(Zs);
        auto coordsZ = [&](MyMatrix<T> const &Y) -> MyVector<T> {
          std::optional<MyVector<T>> sol = MatrixCoordinates(Zb, Y);
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
          if (!sol) {
            std::cerr << "QUAT_MASS: a power of a central element is not "
                         "central\n";
            throw TerminalException{1};
          }
#endif
          return *sol;
        };
        Tint pm = p;
        while (pm < cc) {
          pm *= p;
        }
        // the product in O_K / p O_K, on the coordinates
        T p_T = UniversalScalarConversion<T, Tint>(p);
        auto element = [&](MyVector<T> const &cz) -> MyMatrix<T> {
          MyMatrix<T> Z = ZeroMatrix<T>(k, k);
          for (int t = 0; t < cc; t++) {
            Z += cz(t) * Zs[t];
          }
          return Z;
        };
        auto product = [&](MyVector<T> const &x,
                           MyVector<T> const &y) -> MyVector<T> {
          MyVector<T> cz = coordsZ(MyMatrix<T>(element(x) * element(y)));
          for (int t = 0; t < cc; t++) {
            cz(t) = ResInt(cz(t), p_T);
          }
          return cz;
        };
        // the Frobenius z -> z^{p^m} on O_K / p O_K, columns
        MyMatrix<T> FrT(cc, cc);
        for (int t = 0; t < cc; t++) {
          MyVector<T> base = ZeroVector<T>(cc);
          base(t) = 1;
          MyVector<T> cz = coordsZ(IdentityMat<T>(k));
          for (Tint e2 = pm; e2 > 0; e2 = QuoInt(e2, Tint(2))) {
            if (ResInt(e2, Tint(2)) == 1) {
              cz = product(cz, base);
            }
            base = product(base, base);
          }
          for (int u = 0; u < cc; u++) {
            FrT(u, t) = cz(u);
          }
        }
        RowSpaceModP rf =
            ComputeRowSpaceModP(ModMatrixOfMatrix(FrT, p_u), p_u);
        ModMatrix kerF = FreeKernelBasisModP(rf, cc, p_u);
        for (int i_f = 0; i_f < kerF.rows(); i_f++) {
          MyMatrix<T> nz = ZeroMatrix<T>(k, k);
          for (int t = 0; t < cc; t++) {
            if (kerF(i_f, t) != 0) {
              nz += UniversalScalarConversion<T, T_residue>(kerF(i_f, t)) *
                    Zs[t];
            }
          }
          // the coordinates of nz y in O, 0 modulo p
          std::vector<MyVector<T>> cols_n;
          for (int i = 0; i < d; i++) {
            cols_n.push_back(coordsO(MyMatrix<T>(nz * O[i])));
          }
          for (int t = 0; t < d; t++) {
            ModVector row(d);
            for (int i = 0; i < d; i++) {
              row[i] = ResModOf(GetNumerator_z(cols_n[i](t)), p_u);
            }
            AppendModRow(Gm, row);
          }
        }
      }
      ModMatrix ker = FreeKernelBasisModP(ComputeRowSpaceModP(Gm, p_u), d, p_u);
      size_t n_ker = UniversalScalarConversion<size_t, Eigen::Index>(ker.rows());
#ifdef TIMINGS_QUATERNIONIC_MASS
      os << "|QUAT_MASS: maximal order, kernel at p=" << p << "|=" << time
         << "\n";
#endif
      size_t n_el = 1;
      for (size_t i = 0; i < n_ker; i++) {
        n_el = SaturatedSizeProduct(n_el, p_u);
        if (n_el > bounds.max_overorder) {
#ifdef DEBUG_QUATERNIONIC_MASS
          os << "QUAT_MASS: the overorder search at p=" << p
             << " is beyond the bounds\n";
#endif
          return {};
        }
      }
      if (n_ker == 0) {
        continue;
      }
      // p <= max_overorder, so p^2 fits in a residue; the products of the
      // residues modulo p^2 go through ResMul
      T_residue p2 = ResiduePrimePower(p_u, 2);
      ResidueRing const R_p2{p2};
      // x = y / p, y = sum a_i w_i: two cheap necessary conditions in
      // integers, Tr trd(y^2) = 0 mod p^2 (x^2 is integral) and y^2 = 0
      // mod p O (p^2 x^2 is in p O'), from Tr trd(w_i w_j) and the
      // structure constants of O modulo p
      std::vector<std::vector<T_residue>> Tij(d, std::vector<T_residue>(d));
      std::vector<std::vector<ModVector>> Sij(d, std::vector<ModVector>(d));
      std::vector<std::vector<ModVector>> C2(d, std::vector<ModVector>(d));
      for (int i = 0; i < d; i++) {
        for (int j = 0; j < d; j++) {
          Tij[i][j] = ResModOfRational<T, Tint>(GramO(i, j), p2);
          MyVector<T> cij = coordsO(MyMatrix<T>(O[i] * O[j]));
          Sij[i][j].resize(d);
          C2[i][j].resize(d);
          for (int t = 0; t < d; t++) {
            Sij[i][j][t] = ResModOfRational<T, Tint>(cij(t), p_u);
            C2[i][j][t] = ResModOfRational<T, Tint>(cij(t), p2);
          }
        }
      }
      // and x^2 in O' subset O^#: Tr trd(y^2 w_k) = 0 mod p^2 for every k,
      // from the Tr trd(w_i w_j w_k)
      std::vector<std::vector<ModVector>> T3(d, std::vector<ModVector>(d));
      for (int i = 0; i < d; i++) {
        for (int j = 0; j < d; j++) {
          MyMatrix<T> Wij = O[i] * O[j];
          T3[i][j].resize(d);
          for (int kk = 0; kk < d; kk++) {
            T3[i][j][kk] = ResModOfRational<T, Tint>(QuatTrTrd(Wij, O[kk], r), p2);
          }
        }
      }
#ifdef TIMINGS_QUATERNIONIC_MASS
      os << "|QUAT_MASS: maximal order, filters at p=" << p << "|=" << time
         << "\n";
#endif
      // a(i) a(j) Q(i, j) summed, modulo m
      auto quad_form = [&](ModVector const &a, auto const &Q,
                           T_residue m) -> T_residue {
        ResidueRing const R_m{m};
        T_residue v = 0;
        for (int i = 0; i < d; i++) {
          if (a[i] != 0) {
            for (int j = 0; j < d; j++) {
              v = EAdd(v, EMul(EMul(a[i], a[j], R_m), Q(i, j), R_m), R_m);
            }
          }
        }
        return v;
      };
      ModVector coef(n_ker, 0), a(d);
#ifdef DEBUG_QUATERNIONIC_MASS
      size_t n_q2 = 0, n_t3 = 0, n_pair = 0, n_sq = 0, n_closure = 0;
#endif
      for (size_t s = 1; s < n_el && !enlarged; s++) {
        size_t tt = s;
        for (size_t i = 0; i < n_ker; i++) {
          coef[i] = tt % p_u;
          tt /= p_u;
        }
        // x and lambda x (lambda prime to p) generate the same order at p:
        // one coefficient vector per line, the last nonzero one being 1
        {
          size_t i_last = n_ker;
          for (size_t i = n_ker; i-- > 0;) {
            if (coef[i] != 0) {
              i_last = i;
              break;
            }
          }
          if (i_last == n_ker || coef[i_last] != 1) {
            continue;
          }
        }
        for (int i = 0; i < d; i++) {
          T_residue ai = 0;
          for (size_t j = 0; j < n_ker; j++) {
            ai = EAdd(ai, EMul(coef[j], ker(UniversalScalarConversion<int, size_t>(j), i), F_p_u),F_p_u);
          }
          a[i] = ai;
        }
        if (quad_form(a, [&](int i, int j) { return Tij[i][j]; }, p2) != 0) {
          continue;
        }
#ifdef DEBUG_QUATERNIONIC_MASS
        n_q2++;
#endif
        bool t3_zero = true;
        for (int kk = 0; kk < d && t3_zero; kk++) {
          if (quad_form(a, [&](int i, int j) { return T3[i][j][kk]; }, p2) !=
              0) {
            t3_zero = false;
          }
        }
        if (!t3_zero) {
          continue;
        }
#ifdef DEBUG_QUATERNIONIC_MASS
        n_t3++;
#endif
        // x w_k in O', so Tr trd((x w_k)(x w_l)) is an integer: with v_k the
        // coordinates of y w_k, v_k^T T v_l = 0 mod p^2 for all k, l
        {
          std::vector<ModVector> vk(d, ModVector(d, 0));
          for (int kk = 0; kk < d; kk++) {
            for (int i = 0; i < d; i++) {
              if (a[i] != 0) {
                for (int t2 = 0; t2 < d; t2++) {
                  vk[kk][t2] = EAdd(vk[kk][t2], EMul(a[i], C2[i][kk][t2], R_p2), R_p2);
                }
              }
            }
          }
          bool pair_zero = true;
          for (int k1 = 0; k1 < d && pair_zero; k1++) {
            ModVector Tv(d, 0);
            for (int u = 0; u < d; u++) {
              for (int v = 0; v < d; v++) {
                Tv[u] = EAdd(Tv[u], EMul(Tij[u][v], vk[k1][v], R_p2), R_p2);
              }
            }
            for (int k2 = 0; k2 < d && pair_zero; k2++) {
              T_residue w = 0;
              for (int u = 0; u < d; u++) {
                w = EAdd(w, EMul(vk[k2][u], Tv[u], R_p2), R_p2);
              }
              if (w != 0) {
                pair_zero = false;
              }
            }
          }
          if (!pair_zero) {
            continue;
          }
        }
#ifdef DEBUG_QUATERNIONIC_MASS
        n_pair++;
#endif
        bool sq_zero = true;
        for (int t = 0; t < d && sq_zero && has_OK; t++) {
          if (quad_form(a, [&](int i, int j) { return Sij[i][j][t]; }, p_u) !=
              0) {
            sq_zero = false;
          }
        }
        if (!sq_zero) {
          continue;
        }
#ifdef DEBUG_QUATERNIONIC_MASS
        n_sq++;
        n_closure++;
#endif
        MyMatrix<T> x = ZeroMatrix<T>(k, k);
        for (int i = 0; i < d; i++) {
          if (a[i] != 0) {
            x += UniversalScalarConversion<T, T_residue>(a[i]) * O[i];
          }
        }
        x /= UniversalScalarConversion<T, Tint>(p);
        std::vector<MyMatrix<T>> M = O;
        M.push_back(x);
        std::optional<std::vector<MyMatrix<T>>> opt =
            ring_closure(MatrixLatticeZBasis(M, k));
        if (opt) {
          O = *opt;
          enlarged = true;
        }
      }
#ifdef DEBUG_QUATERNIONIC_MASS
      os << "QUAT_MASS: overorder candidates at p=" << p << ": " << n_el
         << " (space of dimension " << n_ker << "), passing Tr y^2 "
         << n_q2 << ", Tr y^2 w " << n_t3 << ", (y w)(y w') " << n_pair
         << ", y^2 " << n_sq << ", closures " << n_closure << "\n";
#endif
      if (enlarged) {
        break;
      }
    }
    if (!enlarged) {
      return O;
    }
  }
}

// The orders of the image of U(Z_p) modulo p^c and modulo p^{c+1} (the
// latter computed under SANITY_CHECK_QUATERNIONIC_MASS_EXTENSIVE only, 0
// otherwise), with generators of the image modulo p^c.
template <typename Tint> struct QuatImageOrders {
  Tint mod_pc;
  Tint mod_pc1;
  std::vector<ModRowsI64> image_gens;
};

/*
  |U(Z_p) mod p^c| and mod p^{c+1}, for the lattice of Gram matrix B with
  the action of D by the integral matrices gens (columns), and the
  integral commutant Lam of gens.
 */
template <typename T, typename Tint>
std::optional<QuatImageOrders<Tint>>
QuatLocalImageOrdersGenerators(MyMatrix<T> const &B,
                               std::vector<MyMatrix<T>> const &gens,
                               std::vector<MyMatrix<T>> const &Lam,
                               std::vector<MyMatrix<T>> const &Forms,
                               Tint const &p_T, int c, MultiplicityFactorBounds const &bounds,
                               [[maybe_unused]] std::ostream &os) {
  int m = B.rows();
  int e = 0;
  MyMatrix<T> Binv = Inverse(B);
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < m; j++) {
      if (Binv(i, j) != T(0)) {
        e = std::max(e, -rational_prime_valuation(Binv(i, j), p_T));
      }
    }
  }
  int Wn = MultiplicityNewtonPrecision(p_T);
  Tint pW = MyPow<Tint>(p_T, Wn);
  T pe = MyPow<T>(UniversalScalarConversion<T, Tint>(p_T), e);
  // the residues modulo p^W in [0, p^W): the searches only use the
  // matrices modulo p^W, and their entries may not fit in 64 bits
  T_residue pW_r = UniversalScalarConversion<T_small_prime, Tint>(pW);
  ModRowsI64 A_mod = ResidueRowsOfRational<T, Tint>(B, pW_r, false);
  ModRowsI64 Be =
      ResidueRowsOfRational<T, Tint>(MyMatrix<T>(Binv * pe), pW_r, false);
  auto to_mod = [&](MyMatrix<T> const &Y) -> ModRowsI64 {
    return ResidueRowsOfRational<T, Tint>(Y, pW_r, false);
  };
  std::vector<ModRowsI64> Om, LamM, FormsM;
  for (auto const &N : Forms) {
    FormsM.push_back(to_mod(N));
  }
  for (auto const &g : gens) {
    Om.push_back(to_mod(g));
  }
  for (auto const &Y : Lam) {
    LamM.push_back(to_mod(Y));
  }
  std::vector<Tint> res;
  std::vector<ModRowsI64> image_gens;
  // the image at c + 1 too, to check that it is stable: expensive
#ifdef SANITY_CHECK_QUATERNIONIC_MASS_EXTENSIVE
  int c_top = c + 1;
#else
  int c_top = c;
#endif
  std::vector<MyMatrix<Tint>> LamInt =
      UniversalStdVectorMatrixConversion<Tint, T>(Lam);
  std::vector<ModRowsI64> Lie = ResidueMatrices(
      IntegralLieLatticeColumns<T, Tint>(B, LamInt), pW_r);
  for (int cc = c; cc <= c_top; cc++) {
    LocalImageOrder ord;
    std::optional<std::vector<ModRowsI64>> opt = LocalOrthogonalImageGenerators(
        A_mod, Be, Om, LamM, FormsM, Lie, p_T, cc, e, bounds, ord);
#ifdef DEBUG_QUATERNIONIC_MASS
    os << "QUAT_MASS: p=" << p_T << " c=" << cc << " e=" << e << " image "
       << (opt ? "found" : "not found") << ", order "
       << (opt ? LocalImageOrderValue<Tint>(ord, p_T) : Tint(0)) << "\n";
#endif
    if (!opt) {
      return {};
    }
    if (cc == c) {
      image_gens = std::move(*opt);
    }
    res.push_back(LocalImageOrderValue<Tint>(ord, p_T));
  }
  // without the sanity check the order modulo p^{c+1} is the theorem's
  return QuatImageOrders<Tint>{res[0], res.size() > 1 ? res[1] : Tint(0),
                               std::move(image_gens)};
}

// The orders alone.
template <typename T, typename Tint>
std::optional<QuatImageOrders<Tint>>
QuatLocalImageOrders(MyMatrix<T> const &B, std::vector<MyMatrix<T>> const &gens,
                     std::vector<MyMatrix<T>> const &Lam,
                     std::vector<MyMatrix<T>> const &Forms, Tint const &p,
                     int c,
                     MultiplicityFactorBounds const &bounds, std::ostream &os) {
  return QuatLocalImageOrdersGenerators<T, Tint>(B, gens, Lam, Forms, p, c,
                                                 bounds, os);
}

/*
  The shape of End_G, given in the columns convention (the Gram matrix B,
  a Q-basis End of End_G and one of its center): with a self-adjoint
  center of degree c and dim End_G = 4 c r^2, r >= 1, the c, the r and the
  dimension of the skew-adjoint part of End_G; nullopt otherwise.
 */
struct QuaternionEndShape {
  int c;
  int r;
  int skew;
};

template <typename T>
std::optional<QuaternionEndShape>
QuaternionEndomorphismShape(MyMatrix<T> const &B,
                            std::vector<MyMatrix<T>> const &End,
                            std::vector<MyMatrix<T>> const &Center) {
  int c = UniversalScalarConversion<int, size_t>(Center.size());
  int e = UniversalScalarConversion<int, size_t>(End.size());
  if (c == 0 || e % (4 * c) != 0) {
    return {};
  }
  int r = IntegerSquareRoot<int>(e / (4 * c));
  if (r < 1 || 4 * c * r * r != e) {
    return {};
  }
  MyMatrix<T> Binv = Inverse(B);
  auto adj = [&](MyMatrix<T> const &Y) -> MyMatrix<T> {
    return Binv * Y.transpose() * B;
  };
  for (auto const &Z : Center) {
    if (adj(Z) != Z) {
      return {};
    }
  }
  std::vector<MyMatrix<T>> Sym;
  for (auto const &Y : End) {
    Sym.push_back(Y + adj(Y));
  }
  return QuaternionEndShape{c, r, e - RankMat(FlattenMatrices(Sym))};
}

/*
  The type of the component, given in the columns convention: r >= 1 when
  End_G = M_r(D) with a symplectic-type adjoint involution over a real
  center (Albert type III: a skew-adjoint part of dimension c r (2 r + 1),
  c r (2 r - 1) for the orthogonal type), 0 otherwise.
 */
template <typename T>
int QuaternionicRank(MyMatrix<T> const &B, std::vector<MyMatrix<T>> const &End,
                     std::vector<MyMatrix<T>> const &Center) {
  std::optional<QuaternionEndShape> sh =
      QuaternionEndomorphismShape(B, End, Center);
  if (!sh || sh->skew != sh->c * sh->r * (2 * sh->r + 1)) {
    return 0;
  }
  return sh->r;
}

/*
  vol(U(S_p)) / vol(U(X_p)) for vol(U(Z_p)) = |U(Z_p) mod p^c| p^{-c dim u}
  |disc u(Z)|_p^{1/2}: (nS / nX) p^{(v_p(disc u(X)) - v_p(disc u(S))) / 2},
  nX and nS the orders of the images modulo p^c.
 */
template <typename T, typename Tint>
T QuatVolumeRatio(Tint const &nX, Tint const &nS, T const &discX,
                  T const &discS, Tint const &p) {
  int vX = rational_prime_valuation(discX, p);
  int vS = rational_prime_valuation(discS, p);
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
  if ((vX - vS) % 2 != 0) {
    std::cerr << "QUAT_MASS: the Lie discriminants differ by an odd power of "
              << p << "\n";
    throw TerminalException{1};
  }
#endif
  T ratio = UniversalScalarConversion<T, Tint>(nS) /
            UniversalScalarConversion<T, Tint>(nX);
  return ratio * MyPowSigned<T>(UniversalScalarConversion<T, Tint>(p),
                                (vX - vS) / 2);
}

/*
  The mass of the quaternionic component, columns convention: B the Gram
  matrix of X, Dspan matrices spanning D acting on X over Q (the group
  elements when G spans D, X = L_rho; the e g e restricted to X = L cap e
  V_rho otherwise), FK the center K (when c > 1) and d_K. The multiplier
  ring O_X of X in D, the center and the D-linear maps all come from
  Dspan.
 */
template <typename T, typename Tint>
std::optional<T> QuaternionicComponentMass(
    MyMatrix<T> const &B, std::vector<MyMatrix<T>> const &Dspan,
    std::optional<AbelianField> const &FK, T const &dK, int r,
    QuaternionicMassBounds const &bounds, std::ostream &os) {
  int k = B.rows();
#ifdef TIMINGS_QUATERNIONIC_MASS
  MicrosecondTime time;
#endif
  // the multiplier ring of X in D
  std::vector<MyMatrix<T>> O0 = MatrixSpanIntegralPoints(Dspan, k);
  std::vector<MyMatrix<T>> const &gens = O0;
  // the center of D: the elements of the span of O0 commuting with O0
  std::vector<MyMatrix<T>> Center = CenterOfSpan(O0);
  int c = UniversalScalarConversion<int, size_t>(Center.size());
  int dimD = 4 * c;
  [[maybe_unused]] int dim_u = c * r * (2 * r + 1);
  MyMatrix<T> Binv = Inverse(B);
  auto adj = [&](MyMatrix<T> const &Y) -> MyMatrix<T> {
    return Binv * Y.transpose() * B;
  };
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
  if (UniversalScalarConversion<int, size_t>(O0.size()) != dimD || k != dimD * r) {
    std::cerr << "QUAT_MASS: the span has dimension " << O0.size()
              << " for a center of degree " << c << " and rank " << k
              << ", not that of D\n";
    throw TerminalException{1};
  }
  // the adjoint is the canonical involution: x + x^* is central
  for (auto const &w : O0) {
    MyMatrix<T> t = w + adj(w);
    for (auto const &g : gens) {
      if (t * g != g * t) {
        std::cerr << "QUAT_MASS: the adjoint is not the canonical involution\n";
        throw TerminalException{1};
      }
    }
  }
#endif
  T dK4 = dK * dK * dK * dK;
#ifdef TIMINGS_QUATERNIONIC_MASS
  os << "|QUAT_MASS: before the maximal order|=" << time << "\n";
#endif
  std::optional<std::vector<MyMatrix<T>>> opt_O =
      QuatMaximalOrder<T, Tint>(O0, r, dK, bounds, os);
  if (!opt_O) {
    return {};
  }
  // a Z-basis of O starting with 1, so that the first vector of each
  // copy of O in S = O^r generates a free module modulo p (with a basis
  // from the Hermite form it may be a zero divisor modulo p, which leaves
  // few columns forced in the image search)
  std::vector<MyMatrix<T>> O;
  {
    int dO = UniversalScalarConversion<int, size_t>(opt_O->size());
    MyMatrix<T> Id = IdentityMat<T>(k);
    std::optional<MyVector<T>> c1 = MatrixCoordinates(FlattenMatrices(*opt_O), Id);
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
    if (!c1) {
      std::cerr << "QUAT_MASS: 1 is not in the span of the order\n";
      throw TerminalException{1};
    }
    if (!IsIntegralVector(*c1)) {
      std::cerr << "QUAT_MASS: 1 is not in the order\n";
      throw TerminalException{1};
    }
#endif
    MyVector<Tint> c1i(dO);
    for (int a = 0; a < dO; a++) {
      c1i(a) = UniversalScalarConversion<Tint, T>((*c1)(a));
    }
    MyMatrix<Tint> comp = ComplementToBasis(c1i);
    O.push_back(Id);
    for (auto &w : CombinationsOfBasis(comp, *opt_O)) {
      O.push_back(std::move(w));
    }
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
    if (QuatOrderDisc(O, r) != QuatOrderDisc(*opt_O, r)) {
      std::cerr << "QUAT_MASS: the new basis of O is not a basis\n";
      throw TerminalException{1};
    }
#endif
  }
#ifdef TIMINGS_QUATERNIONIC_MASS
  os << "|QUAT_MASS: maximal order|=" << time << "\n";
#endif
  T discO0 = QuatOrderDisc(O0, r);
  T discO = QuatOrderDisc(O, r);
  // the ramified primes: |disc O| / d_K^4 = N(d(D))^2
  T qmax = discO / dK4;
  std::vector<Tint> ram = PrimeDivisors(UniversalScalarConversion<Tint, T>(qmax));
  // the standard mass
  T mass_S(1);
  {
    std::vector<T> Bern = BernoulliNumbers<T>(2 * r);
    T two_c = MyPow<T>(T(2), c);
    for (int i = 1; i <= r; i++) {
      T z = FK ? DedekindZetaAbelian<T>(*FK, 2 * i)
               : T(-Bern[2 * i] / T(2 * i));
      mass_S *= T_abs(z);
      mass_S /= two_c;
    }
  }
  [[maybe_unused]] int n_ram_places = c;
  for (Tint const &p : ram) {
    int v = rational_prime_valuation(qmax, p);
    PrimeDecompositionData dp{1, 1, 1};
    if (FK) {
      dp = AbelianFieldPrimeDecomposition(*FK, p);
    }
    int f = dp.f;
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
    if (v % (2 * f) != 0 || v / (2 * f) > dp.g) {
      std::cerr << "QUAT_MASS: v_p(N(d(D))^2)=" << v << " at p=" << p
                << " does not fit f=" << f << " g=" << dp.g << "\n";
      throw TerminalException{1};
    }
#endif
    int g_ram = v / (2 * f);
    n_ram_places += g_ram;
    T q = MyPow<T>(UniversalScalarConversion<T, Tint>(p), f);
    for (int s = 0; s < g_ram; s++) {
      T qi(1);
      for (int i = 1; i <= r; i++) {
        qi *= q;
        mass_S *= qi + ((i % 2 == 0) ? T(1) : T(-1));
      }
    }
  }
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
  if (n_ram_places % 2 != 0) {
    std::cerr << "QUAT_MASS: an odd number of ramified places\n";
    throw TerminalException{1};
  }
#endif
  // S = O^r: the left multiplications by the elements of D and the Gram
  // matrices Tr trd(lambda w_a w_b^*), lambda in K
  int d = dimD;
  MyMatrix<T> Obasis = FlattenMatrices(O);
  int kS = d * r;
  // the left multiplication by w on S, of matrix diag(L_w, ..., L_w), L_w
  // the coordinates of the w O[a] in the basis O
  auto left_mult_S = [&](MyMatrix<T> const &w) -> MyMatrix<T> {
    MyMatrix<T> Lw = ZeroMatrix<T>(kS, kS);
    for (int a = 0; a < d; a++) {
      std::optional<MyVector<T>> sv =
          MatrixCoordinates(Obasis, MyMatrix<T>(w * O[a]));
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
      if (!sv) {
        std::cerr << "QUAT_MASS: an element is not in the span of the order\n";
        throw TerminalException{1};
      }
#endif
      for (int b = 0; b < d; b++) {
        for (int i = 0; i < r; i++) {
          Lw(i * d + b, i * d + a) = (*sv)(b);
        }
      }
    }
    return Lw;
  };
  std::vector<MyMatrix<T>> gensS;
  for (auto const &g : gens) {
    gensS.push_back(left_mult_S(g));
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
    if (!IsIntegralMatrix(gensS.back())) {
      std::cerr << "QUAT_MASS: a generator is not in the maximal order\n";
      throw TerminalException{1};
    }
#endif
  }
#ifdef TIMINGS_QUATERNIONIC_MASS
  os << "|QUAT_MASS: generators on S|=" << time << "\n";
#endif
  auto gram_S = [&](MyMatrix<T> const &lambda) -> MyMatrix<T> {
    MyMatrix<T> G = ZeroMatrix<T>(kS, kS);
    for (int a = 0; a < d; a++) {
      for (int b = 0; b < d; b++) {
        T v = QuatTrTrd(MyMatrix<T>(lambda * O[a]), adj(O[b]), r);
        for (int i = 0; i < r; i++) {
          G(i * d + a, i * d + b) = v;
        }
      }
    }
    return G;
  };
  // the lambda with an integral Gram matrix: a lattice, by the integral
  // points of the span of the Gram matrices of a basis of K
  std::vector<MyMatrix<T>> GramCenter;
  for (auto const &Z : Center) {
    GramCenter.push_back(gram_S(Z));
  }
  std::vector<MyMatrix<T>> GramInt = MatrixSpanIntegralPoints(GramCenter, kS);
  MyMatrix<T> Gflat = FlattenMatrices(GramCenter);
  std::vector<MyMatrix<T>> LambdaBasis;
  for (auto const &Gi : GramInt) {
    std::optional<MyVector<T>> mu = MatrixCoordinates(Gflat, Gi);
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
    if (!mu) {
      std::cerr << "QUAT_MASS: no lambda for an integral Gram matrix\n";
      throw TerminalException{1};
    }
#endif
    MyMatrix<T> lam = ZeroMatrix<T>(k, k);
    for (int t = 0; t < c; t++) {
      lam += (*mu)(t) * Center[t];
    }
    LambdaBasis.push_back(lam);
  }
  // LLL-reduced for the trace form tr(lambda lambda'), positive definite
  // on the totally real K, so that the small combinations include
  // totally positive elements
  {
    MyMatrix<T> Gl = TraceGramMatrix(LambdaBasis);
    LLLreduction<T, Tint> red = LLLreducedBasis<T, Tint>(Gl, os);
    LambdaBasis = CombinationsOfBasis(red.Pmat, LambdaBasis);
  }
  T detX = DeterminantMat(B);
  std::set<Tint> primesX = PrimesOfRational<T, Tint>(detX);
  std::optional<MyMatrix<T>> best_G;
  size_t best_extra = 0;
  T best_det(0);
  {
    /*
      lambda = 1 (always admissible: O is an order) and the combinations
      with coefficients in [-bound, bound] of the reduced basis; gram_S is
      linear in lambda, so the Gram matrices are the same combinations of
      those of the reduced basis. The bound is a heuristic for the choice
      of lambda only (any totally positive lambda gives the same mass).
     */
    int nb = UniversalScalarConversion<int, size_t>(LambdaBasis.size());
    int const bound = 3;
    std::vector<MyMatrix<T>> GramLB;
    for (auto const &lam : LambdaBasis) {
      GramLB.push_back(gram_S(lam));
    }
    std::vector<MyMatrix<T>> cands{IdentityMat<T>(k)};
    std::vector<MyMatrix<T>> cand_gram{gram_S(IdentityMat<T>(k))};
    std::vector<int> cf(nb, -bound);
    while (true) {
      MyMatrix<T> lam = ZeroMatrix<T>(k, k);
      MyMatrix<T> G = ZeroMatrix<T>(kS, kS);
      for (int t = 0; t < nb; t++) {
        lam += UniversalScalarConversion<T, int>(cf[t]) * LambdaBasis[t];
        G += UniversalScalarConversion<T, int>(cf[t]) * GramLB[t];
      }
      cands.push_back(lam);
      cand_gram.push_back(G);
      int t = 0;
      while (t < nb && cf[t] == bound) {
        cf[t] = -bound;
        t++;
      }
      if (t == nb) {
        break;
      }
      cf[t]++;
    }
    for (size_t ic = 0; ic < cands.size(); ic++) {
      MyMatrix<T> const &lam = cands[ic];
      MyMatrix<T> const &G = cand_gram[ic];
      if (!IsZeroMatrix(lam) && IsPositiveDefinite_V1(G)) {
        T det = DeterminantMat(G);
        size_t extra = 0;
        for (Tint const &q : PrimesOfRational<T, Tint>(det)) {
          if (primesX.count(q) == 0) {
            extra++;
          }
        }
        if (!best_G || extra < best_extra ||
            (extra == best_extra && det < best_det)) {
          best_G = G;
          best_extra = extra;
          best_det = det;
        }
      }
    }
  }
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
  if (!best_G) {
    std::cerr << "QUAT_MASS: no totally positive lambda found\n";
    throw TerminalException{1};
  }
#endif
#ifdef TIMINGS_QUATERNIONIC_MASS
  os << "|QUAT_MASS: lambda chosen|=" << time << "\n";
#endif
  MyMatrix<T> const &BS = *best_G;
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
  // the adjoint of the left multiplication by w on S is that by w^*
  for (size_t ig = 0; ig < gens.size(); ig++) {
    MyMatrix<T> Lbar = left_mult_S(adj(gens[ig]));
    if (MyMatrix<T>(gensS[ig].transpose() * BS) != MyMatrix<T>(BS * Lbar)) {
      std::cerr << "QUAT_MASS: the adjoint on S is not the canonical "
                   "involution\n";
      throw TerminalException{1};
    }
  }
#endif
  // the Lie lattices and their discriminants
  std::vector<MyMatrix<T>> uX = IntegralCommutant<T, Tint>(gens, B.rows(), B);
  std::vector<MyMatrix<T>> uS = IntegralCommutant<T, Tint>(gensS, BS.rows(), BS);
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
  if (UniversalScalarConversion<int, size_t>(uX.size()) != dim_u ||
      UniversalScalarConversion<int, size_t>(uS.size()) != dim_u) {
    std::cerr << "QUAT_MASS: the Lie lattices have ranks " << uX.size()
              << " and " << uS.size() << ", not " << dim_u << "\n";
    throw TerminalException{1};
  }
#endif
#ifdef TIMINGS_QUATERNIONIC_MASS
  os << "|QUAT_MASS: Lie lattices|=" << time << "\n";
#endif
  T discX = TraceGramDeterminant(uX);
  T discS = TraceGramDeterminant(uS);
  std::vector<MyMatrix<T>> LamX = IntegralCommutant<T, Tint>(gens, B.rows());
  std::vector<MyMatrix<T>> LamS = IntegralCommutant<T, Tint>(gensS, BS.rows());
  // the image searches commute with a Z-basis of the multiplier ring of X
  // and of O on S: modulo p the generators of G may span less (Q8 spans
  // the Lipschitz order, of index 2 in the Hurwitz order)
  std::vector<MyMatrix<T>> OmS;
  for (auto const &w : O) {
    OmS.push_back(left_mult_S(w));
  }
  // the integral forms B(w x, y), w in D
  std::vector<MyMatrix<T>> FormsX = QuatIntegralForms(B, O0);
  std::vector<MyMatrix<T>> FormsS = QuatIntegralForms(BS, OmS);
  // [O : O_X]^2, whose primes are those where O_X is not maximal
  T index_O = discO0 / discO;
  // the primes where X and S may differ
  std::set<Tint> P = primesX;
  for (Tint const &q : PrimesOfRational<T, Tint>(DeterminantMat(BS))) {
    P.insert(q);
  }
  for (Tint const &q : PrimesOfRational<T, Tint>(index_O)) {
    P.insert(q);
  }
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
  for (Tint const &q : PrimesOfRational<T, Tint>(discX / discS)) {
    if (P.count(q) == 0) {
      std::cerr << "QUAT_MASS: the Lie lattices differ at p=" << q
                << " outside the bad primes\n";
      throw TerminalException{1};
    }
  }
#endif
#ifdef DEBUG_QUATERNIONIC_MASS
  os << "QUAT_MASS: c=" << c << " r=" << r << " |disc O0|=" << discO0
     << " |disc O|=" << discO << " mass(S)=" << mass_S << " det X=" << detX
     << " det S=" << DeterminantMat(BS) << " disc u(X)=" << discX
     << " disc u(S)=" << discS << "\n";
#endif
  T mass = mass_S;
  for (Tint const &p : P) {
    /*
      r = 1 and O_X maximal at p: X_p = O_p x (left ideals of a local
      maximal order are principal), h(a x, b x) = a h(x, x) b^* with h(x,
      x) central, and the right multiplication by x^{-1} is a D-linear
      similitude of X_p onto S_p, so U(X_p) and U(S_p) are conjugate and
      the ratio is 1, without the image search (whose first column would
      run over the orbit, of size about p^{dim u}). The Lie lattices then
      have the same discriminant at p, which is checked.
     */
    if (r == 1 && rational_prime_valuation(index_O, p) == 0) {
#ifdef SANITY_CHECK_QUATERNIONIC_MASS
      if (rational_prime_valuation(discX, p) != rational_prime_valuation(discS, p)) {
        std::cerr << "QUAT_MASS: rank one over the maximal order at p=" << p
                  << " but the Lie lattices differ there\n";
        throw TerminalException{1};
      }
#endif
#ifdef DEBUG_QUATERNIONIC_MASS
      os << "QUAT_MASS: p=" << p << " rank one over the maximal order, ratio 1\n";
#endif
      continue;
    }
    int cc = (p == 2) ? 2 : 1;
    std::optional<QuatImageOrders<Tint>> nX =
        QuatLocalImageOrders<T, Tint>(B, O0, LamX, FormsX, p, cc, bounds.image,
                                      os);
    if (!nX) {
      return {};
    }
    std::optional<QuatImageOrders<Tint>> nS =
        QuatLocalImageOrders<T, Tint>(BS, OmS, LamS, FormsS, p, cc,
                                      bounds.image, os);
    if (!nS) {
      return {};
    }
#ifdef SANITY_CHECK_QUATERNIONIC_MASS_EXTENSIVE
    std::cerr << "QUAT_MASS: SANITY_CHECK_QUATERNIONIC_MASS_EXTENSIVE\n";
    Tint pdim = MyPow<Tint>(p, dim_u);
    if (nX->mod_pc1 != nX->mod_pc * pdim || nS->mod_pc1 != nS->mod_pc * pdim) {
      std::cerr << "QUAT_MASS: the images at p=" << p << " do not grow by p^"
                << dim_u << " from p^" << cc << " to p^" << cc + 1 << "\n";
      throw TerminalException{1};
    }
    std::cerr << "QUAT_MASS: SANITY_CHECK_QUATERNIONIC_MASS_EXTENSIVE, done\n";
#endif
    T ratio = QuatVolumeRatio<T, Tint>(nX->mod_pc, nS->mod_pc, discX, discS, p);
#ifdef DEBUG_QUATERNIONIC_MASS
    os << "QUAT_MASS: p=" << p << " |U(X_p) mod p^c|=" << nX->mod_pc
       << " |U(S_p) mod p^c|=" << nS->mod_pc << " ratio=" << ratio << "\n";
#endif
    mass *= ratio;
  }
  return mass;
}

// clang-format off
#endif  // SRC_GENERA_MASSQUATERNIONIC_H_
// clang-format on
