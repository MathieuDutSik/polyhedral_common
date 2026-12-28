# The cases of TestQuadraticEnumeration.g of the kinds enum, mass and
# zsymbol (see there); the names are those of tiers/quadratic_enumeration.txt.
#
# enum and mass: the tag (the form of quade_tag.form, B = sum_k theta^k
# B_k), the minimal polynomial of theta, K as the real subfield of
# Q(zeta_n) fixed by <H, -1> (n and the generators of H; n = 0 for K not
# given as abelian, the mass from the zeta values of K), the class number
# and the mass, and for enum the lines of the METHOD block (the default is
# the iterate strategy in the order of creation).
# - Q(sqrt 5), theta = (1 + sqrt 5) / 2; Q(sqrt 2) and Q(sqrt 3), theta =
#   sqrt 2, sqrt 3; the cubic fields Q(zeta_7)^+ and Q(zeta_9)^+, theta =
#   zeta + zeta^{-1};
# - the other methods of the engine of the Z-lattices (GenusEnumeration.h):
#   the Hecke bookkeeping with the deficit order, the random walk, the
#   mixed order, which must give the same classes;
# - lattices that are not unimodular at an odd prime (checked by the
#   SANITY build: every class has the local symbols of the first one
#   there), the mass of MassAbelianQuadratic.h, which the enumeration
#   closes: <1> + <3>, <1> + <11>, <1> + <9> and <1> + <1> + <3> over
#   Z[theta], and diag(3, 54) over Z;
# - over the non-Galois cubic fields of discriminants 229 (theta^3 - 4
#   theta + 1) and 148 (theta^3 - theta^2 - 3 theta + 1), the identity of
#   rank 3 and 4 (a square discriminant), the mass from the zeta values of
#   K, and the binary <1> + <1> and <1> + <3>, the mass with the L-value of
#   K(sqrt disc) / K, a CM field of degree 6 that is not Galois;
# - mass: the masses from the zeta values of K and from the characters of
#   the abelian field agree (quadm_s5m3, quadm_z7pm3 and quadm_z16pm3 of
#   the isometry masses, as Hecke.jl gives them; the identity of rank 4
#   over Q(sqrt 5) and Q(zeta_7)^+ and of rank 5 over Q(sqrt 2)); an even
#   rank m = 2 mod 4 with K not given as abelian, L(1 - r, chi_{E/K}) from
#   the maximal order of the CM field E = K(sqrt disc) (E not abelian for
#   s13nabm2 and z15pnabm2, dyadic factors for s2dy3bm6 and z16pdy17m2); a
#   rank m = 0 mod 4 with a discriminant that is not a square, L(1 - r,
#   chi_{E/K}) = zeta_E(1 - r) / zeta_K(1 - r), E = K(sqrt disc) totally
#   real, both by Siegel's formula (DedekindZetaTotallyRealExact); the
#   identity over Z, of known masses, one class of order 2^n n! for n <= 8,
#   and I_9 + E_8 + I_1 for n = 9 (17 / 2786918400), n >= 5 testing the
#   dyadic factor of an odd rank (LocalFactorDyadic, exponent (r + 1) e).
# The masses of the lattices quadm_tag agree with those of Hecke.jl (an
# independent code, not a reference); the enumeration, independent of the
# mass formula, must be complete, the sum of the 1/|O(L)| reaching the mass.
#
# zsymbol: the genus symbol of a lattice over the order Z
# (GENUS_HermitianGenusOfLattice, the Gram matrix given as the form): the
# Conway-Sloane symbol, 2-adic blocks (scale, rank, sign, norm, oddity), the
# odd local symbols checked against those of the general code under
# SANITY_CHECK. A3 is 1^{-2}_{II} 4^{-1}_3, I3 is 1^{+3}_3.
return [
  rec(name:="quadenum_case s5m2 -1, -1, 1 5 1 3 1", kind:="enum", tag:="s5m2", poly:="-1, -1, 1", n:="5", H:="1", n_class:="3", mass:="1", method:=""),
  rec(name:="quadenum_case s5abm2 -1, -1, 1 5 1 1 1/4", kind:="enum", tag:="s5abm2", poly:="-1, -1, 1", n:="5", H:="1", n_class:="1", mass:="1/4", method:=""),
  rec(name:="quadenum_case s5abm4 -1, -1, 1 5 1 34 205/32", kind:="enum", tag:="s5abm4", poly:="-1, -1, 1", n:="5", H:="1", n_class:="34", mass:="205/32", method:=""),
  rec(name:="quadenum_case s2m2 -2, 0, 1 8 7 23 45/4", kind:="enum", tag:="s2m2", poly:="-2, 0, 1", n:="8", H:="7", n_class:="23", mass:="45/4", method:=""),
  rec(name:="quadenum_case s3m2 -3, 0, 1 12 11 73 36", kind:="enum", tag:="s3m2", poly:="-3, 0, 1", n:="12", H:="11", n_class:="73", mass:="36", method:=""),
  rec(name:="quadenum_case s5abm4 -1, -1, 1 5 1 34 205/32  order = \"deficit\"", kind:="enum", tag:="s5abm4", poly:="-1, -1, 1", n:="5", H:="1", n_class:="34", mass:="205/32", method:=" order = \"deficit\""),
  rec(name:="quadenum_case s3m2 -3, 0, 1 12 11 73 36  strategy = \"random_walk\"", kind:="enum", tag:="s3m2", poly:="-3, 0, 1", n:="12", H:="11", n_class:="73", mass:="36", method:=" strategy = \"random_walk\""),
  rec(name:="quadenum_case s5m2 -1, -1, 1 5 1 3 1  strategy = \"random_walk\"", kind:="enum", tag:="s5m2", poly:="-1, -1, 1", n:="5", H:="1", n_class:="3", mass:="1", method:=" strategy = \"random_walk\""),
  rec(name:="quadenum_case s3m2 -3, 0, 1 12 11 73 36  strategy = \"random_walk\"  order = \"mixed\"  seed = 7", kind:="enum", tag:="s3m2", poly:="-3, 0, 1", n:="12", H:="11", n_class:="73", mass:="36", method:=" strategy = \"random_walk\"\n order = \"mixed\"\n seed = 7"),
  rec(name:="quadenum_case z7pm2 -1, -2, 1, 1 7 1 4 7/4", kind:="enum", tag:="z7pm2", poly:="-1, -2, 1, 1", n:="7", H:="1", n_class:="4", mass:="7/4", method:=""),
  rec(name:="quadenum_case z9pm2 1, -3, 0, 1 9 1 11 21/4", kind:="enum", tag:="z9pm2", poly:="1, -3, 0, 1", n:="9", H:="1", n_class:="11", mass:="21/4", method:=""),
  rec(name:="quadenum_case s5d13 -1, -1, 1 5 1 1 1/4", kind:="enum", tag:="s5d13", poly:="-1, -1, 1", n:="5", H:="1", n_class:="1", mass:="1/4", method:=""),
  rec(name:="quadenum_case s5d111 -1, -1, 1 5 1 2 3/4", kind:="enum", tag:="s5d111", poly:="-1, -1, 1", n:="5", H:="1", n_class:="2", mass:="3/4", method:=""),
  rec(name:="quadenum_case s5d19 -1, -1, 1 5 1 2 1/2", kind:="enum", tag:="s5d19", poly:="-1, -1, 1", n:="5", H:="1", n_class:="2", mass:="1/2", method:=""),
  rec(name:="quadenum_case s5d113 -1, -1, 1 5 1 2 5/48", kind:="enum", tag:="s5d113", poly:="-1, -1, 1", n:="5", H:="1", n_class:="2", mass:="5/48", method:=""),
  rec(name:="quadenum_case z354 -1, 1 5 2 1 1/4", kind:="enum", tag:="z354", poly:="-1, 1", n:="5", H:="2", n_class:="1", mass:="1/4", method:=""),
  rec(name:="quadenum_case d3I3 1, -4, 0, 1 0 1 2 5/48", kind:="enum", tag:="d3I3", poly:="1, -4, 0, 1", n:="0", H:="1", n_class:="2", mass:="5/48", method:=""),
  rec(name:="quadenum_case d3I4 1, -4, 0, 1 0 1 9 25/64", kind:="enum", tag:="d3I4", poly:="1, -4, 0, 1", n:="0", H:="1", n_class:="9", mass:="25/64", method:=""),
  rec(name:="quadenum_case d3I3 1, -3, -1, 1 0 1 1 1/48", kind:="enum", tag:="d3I3", poly:="1, -3, -1, 1", n:="0", H:="1", n_class:="1", mass:="1/48", method:=""),
  rec(name:="quadenum_case d3I4 1, -3, -1, 1 0 1 3 1/48", kind:="enum", tag:="d3I4", poly:="1, -3, -1, 1", n:="0", H:="1", n_class:="3", mass:="1/48", method:=""),
  rec(name:="quadenum_case d3I2 1, -4, 0, 1 0 1 1 1/8", kind:="enum", tag:="d3I2", poly:="1, -4, 0, 1", n:="0", H:="1", n_class:="1", mass:="1/8", method:=""),
  rec(name:="quadenum_case d3I2 1, -3, -1, 1 0 1 1 1/8", kind:="enum", tag:="d3I2", poly:="1, -3, -1, 1", n:="0", H:="1", n_class:="1", mass:="1/8", method:=""),
  rec(name:="quadenum_case d3d13 1, -4, 0, 1 0 1 4 3/2", kind:="enum", tag:="d3d13", poly:="1, -4, 0, 1", n:="0", H:="1", n_class:="4", mass:="3/2", method:=""),
  rec(name:="quadenum_case d3d13 1, -3, -1, 1 0 1 2 1/2", kind:="enum", tag:="d3d13", poly:="1, -3, -1, 1", n:="0", H:="1", n_class:="2", mass:="1/2", method:=""),
  rec(name:="quadmass_case s5m3 -1, -1, 1 0 1 15925/4", kind:="mass", tag:="s5m3", poly:="-1, -1, 1", n:="0", H:="1", mass:="15925/4"),
  rec(name:="quadmass_case z7pm3 -1, -2, 1, 1 0 1 245245/12", kind:="mass", tag:="z7pm3", poly:="-1, -2, 1, 1", n:="0", H:="1", mass:="245245/12"),
  rec(name:="quadmass_case z16pm3 2, 0, -4, 0, 1 0 1 5197365/16", kind:="mass", tag:="z16pm3", poly:="2, 0, -4, 0, 1", n:="0", H:="1", mass:="5197365/16"),
  rec(name:="quadmass_case d2I4 -1, -1, 1 5 1 1/384", kind:="mass", tag:="d2I4", poly:="-1, -1, 1", n:="5", H:="1", mass:="1/384"),
  rec(name:="quadmass_case d2I4 -1, -1, 1 0 1 1/384", kind:="mass", tag:="d2I4", poly:="-1, -1, 1", n:="0", H:="1", mass:="1/384"),
  rec(name:="quadmass_case d3I4 -1, -2, 1, 1 7 1 1/128", kind:="mass", tag:="d3I4", poly:="-1, -2, 1, 1", n:="7", H:="1", mass:="1/128"),
  rec(name:="quadmass_case d3I4 -1, -2, 1, 1 0 1 1/128", kind:="mass", tag:="d3I4", poly:="-1, -2, 1, 1", n:="0", H:="1", mass:="1/128"),
  rec(name:="quadmass_case d2I5 -2, 0, 1 8 7 11/23040", kind:="mass", tag:="d2I5", poly:="-2, 0, 1", n:="8", H:="7", mass:="11/23040"),
  rec(name:="quadmass_case d2I5 -2, 0, 1 0 1 11/23040", kind:="mass", tag:="d2I5", poly:="-2, 0, 1", n:="0", H:="1", mass:="11/23040"),
  rec(name:="quadmass_case s13nabm2 -3, -1, 1 0 1 99/4", kind:="mass", tag:="s13nabm2", poly:="-3, -1, 1", n:="0", H:="1", mass:="99/4"),
  rec(name:="quadmass_case z15pnabm2 1, 4, -4, -1, 1 0 1 1/2", kind:="mass", tag:="z15pnabm2", poly:="1, 4, -4, -1, 1", n:="0", H:="1", mass:="1/2"),
  rec(name:="quadmass_case s2dy3bm6 -2, 0, 1 0 1 253/768", kind:="mass", tag:="s2dy3bm6", poly:="-2, 0, 1", n:="0", H:="1", mass:="253/768"),
  rec(name:="quadmass_case z16pdy17m2 2, 0, -4, 0, 1 0 1 1", kind:="mass", tag:="z16pdy17m2", poly:="2, 0, -4, 0, 1", n:="0", H:="1", mass:="1"),
  rec(name:="quadmass_case s2m2 -2, 0, 1 0 1 45/4", kind:="mass", tag:="s2m2", poly:="-2, 0, 1", n:="0", H:="1", mass:="45/4"),
  rec(name:="quadmass_case z7pm2 -1, -2, 1, 1 0 1 7/4", kind:="mass", tag:="z7pm2", poly:="-1, -2, 1, 1", n:="0", H:="1", mass:="7/4"),
  rec(name:="quadmass_case s5d1113 -1, -1, 1 5 1 1/40", kind:="mass", tag:="s5d1113", poly:="-1, -1, 1", n:="5", H:="1", mass:="1/40"),
  rec(name:="quadenum_case s5d1113 -1, -1, 1 0 1 3 1/40", kind:="enum", tag:="s5d1113", poly:="-1, -1, 1", n:="0", H:="1", n_class:="3", mass:="1/40", method:=""),
  rec(name:="quadmass_case s5d1112 -1, -1, 1 5 1 7/480", kind:="mass", tag:="s5d1112", poly:="-1, -1, 1", n:="5", H:="1", mass:="7/480"),
  rec(name:="quadenum_case s5d1112 -1, -1, 1 0 1 2 7/480", kind:="enum", tag:="s5d1112", poly:="-1, -1, 1", n:="0", H:="1", n_class:="2", mass:="7/480", method:=""),
  rec(name:="quadenum_case d1d1112 -1, 1 0 1 1 1/96", kind:="enum", tag:="d1d1112", poly:="-1, 1", n:="0", H:="1", n_class:="1", mass:="1/96", method:=""),
  rec(name:="quadenum_case d3d1112 1, -3, -1, 1 0 1 9 27/32", kind:="enum", tag:="d3d1112", poly:="1, -3, -1, 1", n:="0", H:="1", n_class:="9", mass:="27/32", method:=""),
  rec(name:="quadenum_case d3d1113 1, -3, -1, 1 0 1 17 253/96", kind:="enum", tag:="d3d1113", poly:="1, -3, -1, 1", n:="0", H:="1", n_class:="17", mass:="253/96", method:=""),
  rec(name:="quadenum_case d3d1112 1, -4, 0, 1 0 1 58 661/48", kind:="enum", tag:="d3d1112", poly:="1, -4, 0, 1", n:="0", H:="1", n_class:="58", mass:="661/48", method:=""),
  rec(name:="quadenum_case d3d1113 1, -4, 0, 1 0 1 136 499/12", kind:="enum", tag:="d3d1113", poly:="1, -4, 0, 1", n:="0", H:="1", n_class:="136", mass:="499/12", method:=""),
  rec(name:="quadmass_case d1I5 -1, 1 0 1 1/3840", kind:="mass", tag:="d1I5", poly:="-1, 1", n:="0", H:="1", mass:="1/3840"),
  rec(name:="quadmass_case d1I7 -1, 1 0 1 1/645120", kind:="mass", tag:="d1I7", poly:="-1, 1", n:="0", H:="1", mass:="1/645120"),
  rec(name:="quadmass_case d1I9 -1, 1 0 1 17/2786918400", kind:="mass", tag:="d1I9", poly:="-1, 1", n:="0", H:="1", mass:="17/2786918400"),
  rec(name:="quadenum_case d1I9 -1, 1 0 1 2 17/2786918400", kind:="enum", tag:="d1I9", poly:="-1, 1", n:="0", H:="1", n_class:="2", mass:="17/2786918400", method:=""),
  rec(name:="zsymbol_case 2 1 1 1 2 1 1 1 2 m=3; 2: (0,2,-,1,o0)(2,1,-,2,o3)", kind:="zsymbol", gram:="2 1 1 1 2 1 1 1 2", symbol:="m=3; 2: (0,2,-,1,o0)(2,1,-,2,o3)"),
  rec(name:="zsymbol_case 1 0 0 0 1 0 0 0 1 m=3; 2: (0,3,+,0,o3)", kind:="zsymbol", gram:="1 0 0 0 1 0 0 0 1", symbol:="m=3; 2: (0,3,+,0,o3)"),
  rec(name:="zsymbol_case 2 0 0 0 6 0 0 0 30 m=3; 2: (1,3,-,1,o3); 3: (0,1,-)(1,2,-); 5: (0,2,-)(1,1,+)", kind:="zsymbol", gram:="2 0 0 0 6 0 0 0 30", symbol:="m=3; 2: (1,3,-,1,o3); 3: (0,1,-)(1,2,-); 5: (0,2,-)(1,1,+)")
];
