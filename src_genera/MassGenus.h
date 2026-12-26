// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSGENUS_H_
#define SRC_GENERA_MASSGENUS_H_

// clang-format off
#include "LocalDensityOverlattice.h"
#include "SiegelSpecialValues.h"
#include <array>
#include <vector>
// clang-format on

/*
  The mass sum_{L in G} 1 / |Aut L| of the genus G of a positive definite
  even lattice, by the formula of Conway and Sloane (Low-dimensional
  lattices IV: the mass formula, Proc. R. Soc. Lond. A 419 (1988) 259-286):

      mass(G) = std(G) * prod_{p | 2 det} m_p(G) / std_p(G),

  std(G) the standard mass (gamma, zeta and L values), m_p the p-mass read
  off the p-adic symbol (diagonal factors M(species), cross terms, and at
  p = 2 the type factor), std_p the standard p-mass. The code follows the
  sage.quadratic_forms.genera.genus implementation (Genus_Symbol_p_adic_ring
  .mass, ._standard_mass, ._species_list and GenusSymbol_global_ring
  ._standard_mass); the Gram matrix is the bilinear form, as Sage's
  Genus(M).

  References:
  - J. H. Conway and N. J. A. Sloane, Low-dimensional lattices. IV. The mass
    formula, Proc. Roy. Soc. London Ser. A 419 (1988), 259-286. (the mass
    formula)
  - The Sage Developers, SageMath, the Sage Mathematics Software System,
    https://www.sagemath.org. (the local symbols, the standard mass)
 */

// 2 prod_{k = 1}^{s - 1} (1 - p^{-2k}), the common part of M_p and std_p.
template <typename T> T TwiceEvenEulerProduct(T const &p_T, int s) {
  T res(2);
  T pk(1);
  for (int k = 1; k < s; k++) {
    pk *= p_T * p_T;
    res *= T(1) - T(1) / pk;
  }
  return res;
}

// The diagonal factor M_p(species) of Conway-Sloane, Table 2.
template <typename T, typename Tint>
T DiagonalFactorMp(int species, Tint const &p) {
  if (species == 0) {
    return T(1);
  }
  int n = (species > 0) ? species : -species;
  int s = (n + 1) / 2;
  T p_T = UniversalScalarConversion<T, Tint>(p);
  T mp = TwiceEvenEulerProduct<T>(p_T, s);
  if (n % 2 == 0) {
    T ps = MyPow<T>(p_T, s);
    T sign = (species > 0) ? T(1) : T(-1);
    mp *= T(1) - sign / ps;
  }
  return T(1) / mp;
}

// Sage's local symbol at an odd p: (scale exponent, rank, Legendre symbol
// of the determinant of the component of the Gram matrix itself).
template <typename T, typename Tint>
std::vector<LocalJordanBlock> OddSymbolOfGram(MyMatrix<T> const &Gram,
                                                Tint const &p) {
  std::vector<LocalJordanBlock> sym = OddLocalSymbol<T, Tint>(Gram, p);
  int leg2 = kronecker_symbol<Tint>(Tint(2), p);
  for (auto &c : sym) {
    if (c.rank % 2 == 1) {
      c.det *= leg2;
    }
  }
  return sym;
}

template <typename Tint>
std::vector<int> SpeciesListOdd(std::vector<LocalJordanBlock> const &sym,
                                       Tint const &p) {
  int leg_m1 = (ResInt(p, Tint(4)) == 1) ? 1 : -1;
  std::vector<int> res;
  for (auto const &c : sym) {
    int n = c.rank;
    int expected = (n % 4 == 2) ? leg_m1 : 1;
    if (n % 2 == 0 && c.det != expected) {
      res.push_back(-n);
    } else {
      res.push_back(n);
    }
  }
  return res;
}

// The species at p = 2 (Conway-Sloane, Table 1): a component is bound when
// a neighboring scale carries an odd component, and the octane value is
// the oddity, plus 4 when the determinant is 3 or 5 mod 8.
inline std::vector<int>
SpeciesListTwo(std::vector<TwoAdicComponent> const &sym) {
  std::vector<TwoAdicComponent> dense;
  dense.push_back({-2, 0, 1, 0, 0});
  dense.push_back({-1, 0, 1, 0, 0});
  size_t pos = 0;
  int s_max = sym.back().scale;
  for (int k = 0; k <= s_max; k++) {
    if (pos < sym.size() && sym[pos].scale == k) {
      dense.push_back(sym[pos]);
      pos++;
    } else {
      dense.push_back({k, 0, 1, 0, 0});
    }
  }
  dense.push_back({s_max + 1, 0, 1, 0, 0});
  dense.push_back({s_max + 2, 0, 1, 0, 0});
  std::vector<int> res;
  for (size_t k = 1; k + 1 < dense.size(); k++) {
    bool free = dense[k - 1].type != 1 && dense[k + 1].type != 1;
    int n = dense[k].rank;
    int o = dense[k].oddity;
    int d = UniversalScalarConversion<int, T_residue>(ResModSigned(dense[k].sign, 8));
    if (d == 3 || d == 5) {
      o = (o + 4) % 8;
    }
    int t = (dense[k].type == 0 || n % 2 == 1) ? n / 2 : n / 2 - 1;
    if (free && (o == 0 || o == 1 || o == 7)) {
      res.push_back(2 * t);
    } else if (free && (o == 3 || o == 4 || o == 5)) {
      res.push_back(-2 * t);
    } else {
      res.push_back(2 * t + 1);
    }
  }
  return res;
}

// The p-mass m_p, as q * sqrt(r): the cross terms may be half-integral
// powers of p.
template <typename T, typename Tint>
PiRadical<T> PMass(std::vector<int> const &species,
                   std::vector<std::array<int, 2>> const &scale_rank,
                   Tint const &p) {
  T val(1);
  for (int s : species) {
    val *= DiagonalFactorMp<T, Tint>(s, p);
  }
  int ct2 = 0;
  for (size_t j = 0; j < scale_rank.size(); j++) {
    for (size_t i = 0; i < j; i++) {
      ct2 += (scale_rank[j][0] - scale_rank[i][0]) * scale_rank[i][1] *
             scale_rank[j][1];
    }
  }
  return PiRadicalRational<T>(val) *
         RationalHalfPower<T>(UniversalScalarConversion<T, Tint>(p), ct2);
}

// The standard p-mass std_p of a lattice of rank n and determinant det.
template <typename T, typename Tint>
T StandardPMass(int n, Tint const &det, Tint const &p) {
  int s = (n + 1) / 2;
  T p_T = UniversalScalarConversion<T, Tint>(p);
  T std_inv = TwiceEvenEulerProduct<T>(p_T, s);
  if (n % 2 == 0) {
    Tint D = SignedPower(s, det);
    // the Kronecker symbol (4 D / p): 0 at p = 2 and at p | D
    int eps = (p == 2) ? 0 : kronecker_symbol<Tint>(D, p);
    T ps = MyPow<T>(p_T, s);
    std_inv *= T(1) - UniversalScalarConversion<T, int>(eps) / ps;
  }
  return T(1) / std_inv;
}

template <typename T, typename Tint> T GenusMass(MyMatrix<T> const &Gram) {
  int n = Gram.rows();
  if (n == 1) {
    return T(1) / T(2);
  }
  Tint det = DeterminantTint<T, Tint>(Gram);
  int s = (n + 1) / 2;
  std::vector<Tint> primes = BadPrimes<Tint>(Tint(1), det);
  // the standard mass
  PiRadical<T> std_mass = {T(2), UniversalScalarConversion<T, int>(-n * (n + 1)) / T(4), T(1)};
  for (int j = 1; j <= n; j++) {
    std_mass = std_mass * GammaHalfInteger<T>(j);
  }
  for (int k = 1; k < s; k++) {
    std_mass = std_mass * ZetaEvenValue<T>(2 * k);
  }
  if (n % 2 == 0) {
    // the conductor of the L-function, whose value is a sum of |d| terms
    Tint d = FundamentalDiscriminant(SignedPower(s, det));
    std_mass = std_mass * LQuadraticValue<T, Tint>(s, d);
    // the Euler factors at the primes of the local symbols
    for (Tint const &p : primes) {
      T ps = MyPow<T>(UniversalScalarConversion<T, Tint>(p), s);
      T fac = T(1) - UniversalScalarConversion<T, int>(kronecker_symbol<Tint>(d, p)) / ps;
      std_mass = std_mass * PiRadicalRational<T>(fac);
    }
  }
  PiRadical<T> mass = std_mass;
  for (Tint const &p : primes) {
    PiRadical<T> m_p = PiRadicalRational<T>(T(1));
    if (p == 2) {
      std::vector<TwoAdicComponent> sym = TwoAdicSymbolRaw<T, Tint>(Gram);
      std::vector<std::array<int, 2>> scale_rank;
      int n_II = 0, n_I_I = 0;
      for (size_t k = 0; k < sym.size(); k++) {
        scale_rank.push_back({sym[k].scale, sym[k].rank});
        if (sym[k].type == 0) {
          n_II += sym[k].rank;
        }
        if (k + 1 < sym.size() && sym[k].type == 1 && sym[k + 1].type == 1 &&
            sym[k].scale + 1 == sym[k + 1].scale) {
          n_I_I++;
        }
      }
      m_p = PMass<T, Tint>(SpeciesListTwo(sym), scale_rank, p);
      T type_factor = MyPowSigned<T>(T(2), n_I_I - n_II);
      m_p = m_p * PiRadicalRational<T>(type_factor);
    } else {
      std::vector<LocalJordanBlock> sym = OddSymbolOfGram<T, Tint>(Gram, p);
      std::vector<std::array<int, 2>> scale_rank;
      for (auto const &c : sym) {
        scale_rank.push_back({c.scale, c.rank});
      }
      m_p = PMass<T, Tint>(SpeciesListOdd(sym, p), scale_rank, p);
    }
    mass = mass * m_p *
           PiRadicalRational<T>(T(1) / StandardPMass<T, Tint>(n, det, p));
  }
  return PiRadicalToRational(mass);
}

// clang-format off
#endif  // SRC_GENERA_MASSGENUS_H_
// clang-format on
