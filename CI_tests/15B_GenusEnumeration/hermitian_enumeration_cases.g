# The cases of TestHermitianEnumeration.g: genera of positive definite
# Hermitian lattices over CM fields, by their genus symbols, with the class
# numbers and the orders of the unitary groups of Hecke.jl
# (genus_representatives, automorphism_group_order, mass). The field is
# abelian (conductor, generators of H; the mass computed by the program) or
# given by a polynomial (the mass given). They cover split, inert and
# ramified primes, the dyadic ramified primes (Q(i), Q(sqrt -2), Q(zeta_8)),
# fields of degree 2, 4 and 6, genera of up to 25 classes, two primes of K_0
# above 11 in Q(zeta_5), and Q(sqrt -7) given by two different polynomials;
# then three CM fields that are not abelian (two quartics, and a sextic over
# the totally real cubic of discriminant 229, which is not Galois), where the
# program computes the mass from numerical L-values (the class numbers and
# masses being those of Hecke.jl).
# Then the unimodular genera of Schiemann's tables (A. Schiemann,
# Classification of Hermitian forms with the neighbour method, J. Symbolic
# Comput. 26 (1998), Tables 1 and 2) over Q(sqrt D) for a spread of D and
# ranks: the class numbers of the genera of an entry sum to his h_n (odd and
# even genera, the spaces I and I + <d> together), the masses are those of
# Hecke.jl, computed by the program. Q(sqrt -19) in rank 5 needs the
# hyperplanes given by the form in the seed (HermitianGenusSeed.h).
# Then genera of Kirschmer's classification of the definite Hermitian
# lattices of class number 1 and 2 (res_herm.m of
# www.math.rwth-aachen.de/~kirschme/forms/, 2016), over K = Q, of ranks 2 to
# 4, genera of free lattices and of lattices that are not free: the class
# number is Kirschmer's, the symbols are those of his lattices
# (GENUS_HermitianGenusOfLattice with generators) and the masses are
# computed by the program. The three rank 4 genera over Q(sqrt -15) need the
# primes of the enumeration by increasing norm (the split prime of norm 17
# before the inert one of norm 49).
# Last, a genus with the scales -1 and 1 at the ramified prime of Q(sqrt -3),
# of unit volume but not unimodular there (no neighbors at that prime), and
# the same genus with the form multiplied by 3. The genus at a split prime
# above 2^32 checks the types of the primes and of the residues.
return [
  rec(name:="Q(sqrt-3) 1,3,6", quick:=true, field:=rec(conductor:=3, gens:=[1]), symbol:="m=3; 2: (0,2,+)(1,1,-); 3: (0,1,+)(2,2,-)", mass:=1/72, auts:=[108, 216]),
  rec(name:="Q(sqrt-7) 1,14", field:=rec(conductor:=7, gens:=[2]), symbol:="m=2; 2: (0,1,+)(1,1,+); 7: (0,1,+)(2,1,+)", mass:=3/2, auts:=[2, 4, 4, 4, 4]),
  rec(name:="Q(sqrt-11) 2,5,1", field:=rec(conductor:=11, gens:=[3]), symbol:="m=3; 2: (0,2,+)(1,1,-); 5: (0,2,+)(1,1,+); 11: (0,3,-)", mass:=93/16, auts:=[2, 2, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 8, 8, 8, 8, 8, 12, 16, 24]),
  rec(name:="Q(zeta5) 1,2", quick:=true, field:=rec(conductor:=5, gens:=[1]), symbol:="m=2; 2: (0,1,+)(1,1,-); 5: (0,2,-)", mass:=1/100, auts:=[100]),
  rec(name:="Q(zeta5) 1,11", field:=rec(conductor:=5, gens:=[1]), symbol:="m=2; 2: (0,2,+); 5: (0,2,+); (11,[-17,0,26,26]): (0,1,+)(1,1,+); (11,[-7,0,6,6]): (0,1,+)(1,1,+)", mass:=18/25, auts:=[10, 10, 10, 10, 10, 10, 20, 20, 100, 100]),
  rec(name:="Q(zeta7) 1,3", field:=rec(conductor:=7, gens:=[1]), symbol:="m=2; 2: (0,2,+); 3: (0,1,+)(1,1,-); 7: (0,2,-)", mass:=13/147, auts:=[14, 84, 196]),
  rec(name:="Q(sqrt-3) split prime above 2^32", field:=rec(conductor:=3, gens:=[1]), symbol:="m=2; 4294967311: (1,2,+)", mass:=1/72, auts:=[72]),
  # an inert prime of 10^6: the isotropic lines that the seed needs are a
  # fraction 1/ell of the lines; the genus is that of O_E^2 rescaled by ell
  # (1,2) or ell^2 (2,2), so its mass and its classes are those of O_E^2
  rec(name:="Q(sqrt-3) inert prime 1000037, scale 1", field:=rec(conductor:=3, gens:=[1]), symbol:="m=2; 1000037: (1,2,+)", mass:=1/72, auts:=[72]),
  rec(name:="Q(sqrt-3) inert prime 1000037, scale 2", field:=rec(conductor:=3, gens:=[1]), symbol:="m=2; 1000037: (2,2,+)", mass:=1/72, auts:=[72]),
  rec(name:="Q(i) 1,2,3", quick:=true, field:=rec(conductor:=4, gens:=[1]), symbol:="m=3; 2: (0,2,-,0)(2,1,+,1); 3: (0,2,+)(1,1,-)", mass:=7/128, auts:=[32, 64, 128]),
  rec(name:="Q(i) 1,1,1,2", field:=rec(conductor:=4, gens:=[1]), symbol:="m=4; 2: (0,3,+,0)(2,1,+,1)", mass:=1/768, auts:=[1536, 1536]),
  rec(name:="Q(sqrt-2) 1,3", field:=rec(conductor:=8, gens:=[3]), symbol:="m=2; 3: (0,1,+)(1,1,+); 2: (0,2,+,0)", mass:=1/2, auts:=[4, 4]),
  rec(name:="Q(zeta8) 1,3", field:=rec(conductor:=8, gens:=[1]), symbol:="m=2; 3: (0,1,+)(1,1,+); 2: (0,2,+,0)", mass:=5/64, auts:=[16, 64]),
  rec(name:="Q(sqrt-2) 1,1,1 by x^2+2", field:=rec(poly:=[2, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+,0)", mass:=1/32, auts:=[48, 96]),
  rec(name:="Q(sqrt-7) 1,14 by x^2-x+2", field:=rec(poly:=[2, -1, 1], conj:=[1, -1]), symbol:="m=2; 2: (0,1,+)(1,1,+); 7: (0,1,+)(2,1,+)", mass:=3/2, auts:=[2, 4, 4, 4, 4]),
  rec(name:="theta^4+6theta^2+7 over Q(sqrt2), mass computed", quick:=true, field:=rec(poly:=[7, 0, 6, 0, 1], conj:=[0, -1, 0, 0]), symbol:="m=2; 3: (0,1,+)(1,1,+); 2: (0,2,-,0); (7,[28,0,16,0]): (0,2,-)", mass:=10, n_class:=24, compute_mass:=true),
  rec(name:="theta^4+6theta^2+6 over Q(sqrt3), mass computed", field:=rec(poly:=[6, 0, 6, 0, 1], conj:=[0, -1, 0, 0]), symbol:="m=2; 2: (0,1,+,0)(4,1,-,2); 3: (0,2,-)", mass:=8, n_class:=20, compute_mass:=true),
  rec(name:="sextic over the cubic of discriminant 229, mass computed", field:=rec(poly:=[26, -14, 19, 2, -5, 0, 1], conj:=[782/1253, -909/1253, -132/1253, 320/1253, -18/1253, -96/1253]), symbol:="m=2; (2,[-15697/1253,4702/1253,-5301/1253,1460/1253,701/1253,-438/1253]): (0,2,+,0); (2,[-16950/1253,4702/1253,-5301/1253,1460/1253,701/1253,-438/1253]): (0,2,+,0)", mass:=15/16, n_class:=7, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -3) rank 6, m=6; 2: (0,6,+); 3: (0,6,+)", field:=rec(poly:=[3, 0, 1], conj:=[0, -1]), symbol:="m=6; 2: (0,6,+); 3: (0,6,+)", mass:=13/235146240, n_class:=2, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -4) rank 4, m=4; 2: (0,4,+,0)", quick:=true, field:=rec(poly:=[4, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+,0)", mass:=1/6144, n_class:=1, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -4) rank 4, m=4; 2: (0,4,+,1)", field:=rec(poly:=[4, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+,1)", mass:=1/46080, n_class:=1, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -4) rank 5, m=5; 2: (0,5,+,0)", field:=rec(poly:=[4, 0, 1], conj:=[0, -1]), symbol:="m=5; 2: (0,5,+,0)", mass:=1/73728, n_class:=2, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -8) rank 4, m=4; 2: (0,4,+,0)", field:=rec(poly:=[8, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+,0)", mass:=1/128, n_class:=3, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -8) rank 4, m=4; 2: (0,4,+,1)", field:=rec(poly:=[8, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+,1)", mass:=1/1536, n_class:=2, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -8) rank 5, m=5; 2: (0,5,+,0)", field:=rec(poly:=[8, 0, 1], conj:=[0, -1]), symbol:="m=5; 2: (0,5,+,0)", mass:=19/5120, n_class:=7, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -11) rank 4, m=4; 2: (0,4,+); 11: (0,4,+)", field:=rec(poly:=[11, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+); 11: (0,4,+)", mass:=61/1920, n_class:=6, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -15) rank 3, m=3; 2: (0,3,+); 3: (0,3,+); 5: (0,3,+)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 3: (0,3,+); 5: (0,3,+)", mass:=1/6, n_class:=5, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -15) rank 3, m=3; 2: (0,3,+); 3: (0,3,-); 5: (0,3,-)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 3: (0,3,-); 5: (0,3,-)", mass:=1/6, n_class:=5, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -19) rank 4, m=4; 2: (0,4,+); 19: (0,4,+)", field:=rec(poly:=[19, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+); 19: (0,4,+)", mass:=1991/5760, n_class:=12, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -20) rank 4, m=4; 2: (0,4,+,0); 5: (0,4,+)", field:=rec(poly:=[20, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+,0); 5: (0,4,+)", mass:=65/128, n_class:=18, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -20) rank 4, m=4; 2: (0,4,+,1); 5: (0,4,+)", field:=rec(poly:=[20, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+,1); 5: (0,4,+)", mass:=13/192, n_class:=13, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -20) rank 4, m=4; 2: (0,4,-,0); 5: (0,4,-)", field:=rec(poly:=[20, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,-,0); 5: (0,4,-)", mass:=15/32, n_class:=21, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -23) rank 3, m=3; 2: (0,3,+); 23: (0,3,+)", field:=rec(poly:=[23, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 23: (0,3,+)", mass:=3/2, n_class:=30, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -24) rank 4, m=4; 2: (0,4,+,0); 3: (0,4,+)", field:=rec(poly:=[24, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+,0); 3: (0,4,+)", mass:=115/96, n_class:=28, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -24) rank 4, m=4; 2: (0,4,+,1); 3: (0,4,+)", field:=rec(poly:=[24, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+,1); 3: (0,4,+)", mass:=115/1152, n_class:=9, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -24) rank 4, m=4; 2: (0,4,-,0); 3: (0,4,-)", field:=rec(poly:=[24, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,-,0); 3: (0,4,-)", mass:=23/24, n_class:=25, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -24) rank 4, m=4; 2: (0,4,-,1); 3: (0,4,-)", field:=rec(poly:=[24, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,-,1); 3: (0,4,-)", mass:=23/480, n_class:=7, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -35) rank 3, m=3; 2: (0,3,+); 5: (0,3,+); 7: (0,3,+)", field:=rec(poly:=[35, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 5: (0,3,+); 7: (0,3,+)", mass:=9/8, n_class:=10, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -35) rank 3, m=3; 2: (0,3,+); 5: (0,3,-); 7: (0,3,-)", field:=rec(poly:=[35, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 5: (0,3,-); 7: (0,3,-)", mass:=9/8, n_class:=10, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -40) rank 2, m=2; 2: (0,2,+,0); 5: (0,2,+)", field:=rec(poly:=[40, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,+,0); 5: (0,2,+)", mass:=3/4, n_class:=3, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -40) rank 2, m=2; 2: (0,2,+,1); 5: (0,2,+)", field:=rec(poly:=[40, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,+,1); 5: (0,2,+)", mass:=1/8, n_class:=1, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -40) rank 2, m=2; 2: (0,2,-,0); 5: (0,2,-)", field:=rec(poly:=[40, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,-,0); 5: (0,2,-)", mass:=1/2, n_class:=2, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -40) rank 2, m=2; 2: (0,2,-,1); 5: (0,2,-)", field:=rec(poly:=[40, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,-,1); 5: (0,2,-)", mass:=1/4, n_class:=1, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -43) rank 3, m=3; 2: (0,3,+); 43: (0,3,+)", field:=rec(poly:=[43, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 43: (0,3,+)", mass:=83/48, n_class:=8, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -56) rank 3, m=3; 2: (0,3,+,0); 7: (0,3,+)", field:=rec(poly:=[56, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+,0); 7: (0,3,+)", mass:=33/4, n_class:=62, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -56) rank 3, m=3; 2: (0,3,-,0); 7: (0,3,-)", field:=rec(poly:=[56, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,-,0); 7: (0,3,-)", mass:=33/4, n_class:=62, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -67) rank 3, m=3; 2: (0,3,+); 67: (0,3,+)", field:=rec(poly:=[67, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 67: (0,3,+)", mass:=251/48, n_class:=17, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -163) rank 2, m=2; 2: (0,2,+); 163: (0,2,+)", field:=rec(poly:=[163, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,+); 163: (0,2,+)", mass:=27/8, n_class:=8, compute_mass:=true),
  rec(name:="Schiemann Q(sqrt -19) rank 5, m=5; 2: (0,5,+); 19: (0,5,+)", field:=rec(poly:=[19, 0, 1], conj:=[0, -1]), symbol:="m=5; 2: (0,5,+); 19: (0,5,+)", mass:=2959/2304, n_class:=32, compute_mass:=true),
  rec(name:="Kirschmer Result4CN2_4_3 (rank 4, h = 2, not free)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,3,+)(1,1,+); 3: (1,4,+); 5: (1,4,+)", mass:=1/24, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result4CN2_4_4 (rank 4, h = 2)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,1,+)(2,3,+); 3: (1,4,+); 5: (1,4,+)", mass:=1/3, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result4CN2_4_5 (rank 4, h = 2)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,3,+)(2,1,+); 3: (1,4,+); 5: (1,4,+)", mass:=1/3, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result2CN1_14_2 (rank 2, h = 1)", field:=rec(poly:=[67, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,+); 5: (0,1,+)(1,1,-); 67: (1,2,-)", mass:=1/6, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result2CN1_5_4 (rank 2, h = 1)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,+); 3: (0,1,+)(2,1,+); 5: (1,2,+)", mass:=1/6, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result2CN1_3_3 (rank 2, h = 1)", field:=rec(poly:=[2, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,-,1); 5: (0,1,+)(1,1,-)", mass:=1/4, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result2CN1_31_1 (rank 2, h = 1, not free)", field:=rec(poly:=[78, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (1,2,+,1); 3: (0,2,+); 13: (1,2,+)", mass:=1/4, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result2CN1_16_5 (rank 2, h = 1, not free)", field:=rec(poly:=[22, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (1,2,+,1); 3: (0,1,+)(1,1,-); 11: (1,2,-)", mass:=1/4, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result2CN1_30_3 (rank 2, h = 1, not free)", field:=rec(poly:=[70, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,-,1); 5: (0,1,+)(2,1,+); 7: (1,2,-)", mass:=1/2, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result2CN2_27_6 (rank 2, h = 2)", field:=rec(poly:=[37, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,-,0); 7: (0,1,+)(1,1,-); 37: (1,2,+)", mass:=3/4, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result2CN2_0_4 (rank 2, h = 2)", field:=rec(poly:=[3, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,1,+)(4,1,+); 3: (0,2,+)", mass:=1/9, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result2CN2_13_2 (rank 2, h = 2)", field:=rec(poly:=[51, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,1,+)(1,1,-); 3: (1,2,-); 17: (1,2,+)", mass:=1/12, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result2CN2_88_7 (rank 2, h = 2, not free)", field:=rec(poly:=[282, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (1,2,-,1); 3: (0,1,-)(2,1,-); 47: (1,2,-)", mass:=1, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result2CN2_78_11 (rank 2, h = 2, not free)", field:=rec(poly:=[795, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (0,2,+); 3: (0,2,+); 5: (0,1,+)(2,1,+); 53: (1,2,+)", mass:=1, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result2CN2_8_8 (rank 2, h = 2, not free)", field:=rec(poly:=[6, 0, 1], conj:=[0, -1]), symbol:="m=2; 2: (1,2,+,2); 3: (0,1,+)(2,1,+); 5: (0,1,+)(1,1,+)", mass:=1, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result3CN1_0_3 (rank 3, h = 1)", field:=rec(poly:=[2, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (1,2,-,2)(4,1,-,2)", mass:=1/32, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result3CN1_2_13 (rank 3, h = 1)", field:=rec(poly:=[3, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 3: (0,1,-)(3,2,-)", mass:=1/144, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result3CN1_1_4 (rank 3, h = 1)", field:=rec(poly:=[1, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,1,-,0)(2,2,-,1)", mass:=1/128, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result3CN1_3_7 (rank 3, h = 1, not free)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 3: (1,2,-)(2,1,+); 5: (1,2,+)(2,1,-)", mass:=1/6, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result3CN1_3_3 (rank 3, h = 1, not free)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 3: (0,1,-)(1,2,-); 5: (1,2,+)(2,1,+)", mass:=1/6, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result3CN1_3_1 (rank 3, h = 1, not free)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 3: (0,1,+)(1,2,-); 5: (0,1,-)(1,2,+)", mass:=1/6, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result3CN2_2_20 (rank 3, h = 2)", field:=rec(poly:=[3, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,1,+)(1,2,+); 3: (0,1,+)(2,2,+)", mass:=1/144, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result3CN2_2_9 (rank 3, h = 2)", field:=rec(poly:=[3, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 3: (0,1,+)(2,1,-)(4,1,-)", mass:=1/72, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result3CN2_1_13 (rank 3, h = 2)", field:=rec(poly:=[1, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,1,-,0)(7,2,-,4)", mass:=1/8, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result3CN2_4_7 (rank 3, h = 2, not free)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,+); 3: (1,2,-)(2,1,+); 5: (0,3,-)", mass:=1/6, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result3CN2_3_9 (rank 3, h = 2, not free)", field:=rec(poly:=[5, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,3,-,0); 5: (1,2,+)(2,1,-)", mass:=5/16, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result3CN2_3_11 (rank 3, h = 2, not free)", field:=rec(poly:=[5, 0, 1], conj:=[0, -1]), symbol:="m=3; 2: (0,1,+,0)(2,2,-,2); 5: (1,2,+)(2,1,-)", mass:=5/16, n_class:=2, compute_mass:=true),
  rec(name:="Kirschmer Result4CN1_1_12 (rank 4, h = 1)", field:=rec(poly:=[1, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (1,2,-,1)(3,2,-,2)", mass:=1/1024, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result4CN1_2_15 (rank 4, h = 1)", field:=rec(poly:=[3, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,3,+)(2,1,+); 3: (1,4,+)", mass:=1/3888, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result4CN1_2_7 (rank 4, h = 1)", field:=rec(poly:=[3, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+); 3: (0,3,-)(2,1,-)", mass:=1/2592, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result4CN1_3_0 (rank 4, h = 1, not free)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+); 3: (0,2,-)(1,2,-); 5: (1,4,+)", mass:=1/18, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result4CN1_3_1 (rank 4, h = 1, not free)", field:=rec(poly:=[15, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+); 3: (1,2,-)(2,2,-); 5: (1,4,+)", mass:=1/18, n_class:=1, compute_mass:=true),
  rec(name:="Kirschmer Result4CN2_5_1 (rank 4, h = 2)", field:=rec(poly:=[7, 0, 1], conj:=[0, -1]), symbol:="m=4; 2: (0,4,+); 3: (0,2,+)(1,2,+); 7: (1,4,+)", mass:=1/72, n_class:=2, compute_mass:=true),
  rec(name:="Q(sqrt-3) scales -1 and 1", field:=rec(conductor:=3, gens:=[1]), symbol:="m=4; 2: (0,4,+); 3: (-1,2,-)(1,2,-); 5: (0,2,+)(1,2,+)", mass:=91/288, auts:=[12, 18, 36, 36, 54, 54, 54, 54, 72, 72, 108, 162, 324, 1728, 1728]),
  rec(name:="Q(sqrt-3) scales 1 and 3", field:=rec(conductor:=3, gens:=[1]), symbol:="m=4; 2: (0,4,+); 3: (1,2,-)(3,2,-); 5: (0,2,+)(1,2,+)", mass:=91/288, auts:=[12, 18, 36, 36, 54, 54, 54, 54, 72, 72, 108, 162, 324, 1728, 1728])
];
