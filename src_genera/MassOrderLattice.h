// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSORDERLATTICE_H_
#define SRC_GENERA_MASSORDERLATTICE_H_

// clang-format off
#include "OrderLattice.h"
#include "MassGenus.h"
#include "MassAbelianHermitian.h"
#include "MassTotallyRealQuadratic.h"
#include "HermitianGenusMass.h"
#include <functional>
#include <optional>
#include <string>
#include <vector>
// clang-format on

/*
  The mass of the genus of a lattice over an order with involution
  (OrderLattice.h), one entry point for the three kinds of lattices; each is
  the standard mass (the special values of zeta and L-functions) times the
  local factors:
  - over the order Z: the Conway-Sloane formula (GenusMass, MassGenus.h);
  - a quadratic lattice over a totally real field K (the identity
    involution): over K given as an abelian field, the local factors and
    the L-values of the abelian characters (QuadraticMassAbelianLattice,
    MassAbelianQuadratic.h); over any K, the exact zeta values of K and the
    L-value of chi_{E/K}, E = K(sqrt disc) (QuadraticMassTotallyRealLattice,
    MassTotallyRealQuadratic.h);
  - a Hermitian lattice over a CM field E: over E given as an abelian
    field, HermitianMassAbelianLattice (MassAbelianHermitian.h); over any E,
    the exact zeta values of K_0 and the numerical L-values of chi_{E/K_0}
    made exact (HermMassAnyField, HermitianGenusMass.h).
  The formulas are tried in this order: the abelian one when the field is
  given as abelian (exact for a Hermitian lattice), the general one, and
  over Z the Conway-Sloane one; the first that gives a mass is used. Under
  SANITY_CHECK_ORDER_LATTICE_MASS_EXTENSIVE every formula that applies is
  computed and they must agree. The abelian and the general formulas differ in
  their special values and share the local factors; over Z the
  Conway-Sloane formula is independent of both, and it detects the dyadic
  factor of odd rank that was wrong in both quadratic paths (I_5 over Z,
  LocalFactorDyadic).

  The mass is nothing when no formula applies: a local factor that is not
  computed (QuadraticLocalFactorsField gives none).
 */

template <typename T> struct OrderLatticeMass {
  std::optional<T> mass;
  // the formula that gave the mass
  std::string origin;
};

template <typename T, typename Tint>
OrderLatticeMass<T>
MassOfOrderLattice(OrderLattice<T, Tint> const &L,
                   std::optional<AbelianField> const &abelian,
                   QuadLValueMethod method, std::ostream &os) {
  NumberFieldOrder<T, Tint> const &ord = L.ord.get();
  int d = ord.deg;
  MyMatrix<T> G = UniversalMatrixConversion<T, Tint>(L.G);
  std::vector<MyMatrix<T>> Omega;
  for (auto const &O : L.Omega) {
    Omega.push_back(UniversalMatrixConversion<T, Tint>(O));
  }
  bool quadratic = ord.conj == IdentityMat<Tint>(d);
  // the formulas that apply, in the order of use
  struct MassFormula {
    std::string origin;
    std::function<std::optional<T>()> f;
  };
  std::vector<MassFormula> formulas;
  if (abelian) {
    if (quadratic) {
      formulas.push_back({"abelian field", [&]() -> std::optional<T> {
        return QuadraticMassAbelianLattice(G, Omega, *abelian, method, os);
      }});
    } else {
      formulas.push_back({"exact, abelian field", [&]() -> std::optional<T> {
        return HermitianMassAbelianLattice<T>(G, Omega, *abelian);
      }});
    }
  }
  if (quadratic) {
    formulas.push_back({"totally real field", [&]() -> std::optional<T> {
      ElemE<T> disc = OrderLatticeDiscriminant(L, Tint(2));
      return QuadraticMassTotallyRealLattice(G, Omega, ord, disc, os);
    }});
    if (d == 1) {
      formulas.push_back({"Conway-Sloane", [&]() -> std::optional<T> {
        return GenusMass<T, Tint>(G);
      }});
    }
  } else {
    formulas.push_back(
        {"standard mass from numerical L-values", [&]() -> std::optional<T> {
          return HermMassAnyField<T, Tint>(L, os);
        }});
  }
  OrderLatticeMass<T> res;
  for (auto const &[origin, f] : formulas) {
    std::optional<T> mass = f();
    if (mass) {
      res.mass = mass;
      res.origin = origin;
      break;
    }
  }
#ifdef SANITY_CHECK_ORDER_LATTICE_MASS_EXTENSIVE
  std::cerr << "ORDMASS: SANITY_CHECK_ORDER_LATTICE_MASS_EXTENSIVE, comparing "
               "the mass formulas\n";
  for (auto const &[origin, f] : formulas) {
    if (origin == res.origin) {
      continue;
    }
    std::optional<T> mass = f();
    if (mass && *mass != *res.mass) {
      std::cerr << "ORDMASS: the mass " << *res.mass << " (" << res.origin
                << ") differs from " << *mass << " (" << origin << ")\n";
      throw TerminalException{1};
    }
  }
  std::cerr << "ORDMASS: SANITY_CHECK_ORDER_LATTICE_MASS_EXTENSIVE, done\n";
#endif
  return res;
}

// clang-format off
#endif  // SRC_GENERA_MASSORDERLATTICE_H_
// clang-format on
