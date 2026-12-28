# The cases of TestIsometryMass.g (see there); the names are those of
# tiers/isometry_mass.txt. A case runs the program prog on the namelist of
# the key=value strings kvs (get_mass_program_output) and checks its output
# by its kind.
return [
# The maximal orders (MaximalOrders.h) of the orders Z[x] / (f) of
# maximal_order_tests.txt: the discriminant of the field.
  rec(name:="maximal_order -5,0,1", kind:="maximal_order", poly:="-5,0,1", disc:="5"),
  rec(name:="maximal_order 3,0,1", kind:="maximal_order", poly:="3,0,1", disc:="3"),
  rec(name:="maximal_order 16,0,1", kind:="maximal_order", poly:="16,0,1", disc:="4"),
  rec(name:="maximal_order -2,0,0,1", kind:="maximal_order", poly:="-2,0,0,1", disc:="108"),
  rec(name:="maximal_order 8,-2,1,1", kind:="maximal_order", poly:="8,-2,1,1", disc:="503"),
  rec(name:="maximal_order 1,0,0,1,0,0,1", kind:="maximal_order", poly:="1,0,0,1,0,0,1", disc:="19683"),
  rec(name:="maximal_order 1,0,-10,0,1", kind:="maximal_order", poly:="1,0,-10,0,1", disc:="2304"),
  rec(name:="maximal_order 16,8,4,2,1", kind:="maximal_order", poly:="16,8,4,2,1", disc:="125"),
# The maximal orders (MaximalOrders.h) of the orders Z[x] / (f): the
# discriminant of the field
  rec(name:="mass_case A1A1 swap 1/4", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A1A1.txt", "GeneratorsFile=isom_swap.txt"], field:="mass", value:="1/4", proved:=true),
  rec(name:="mass_case E8 minusI 1/696729600", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8.txt", "GeneratorsFile=isom_minusI.txt"], field:="mass", value:="1/696729600", proved:=true),
  rec(name:="mass_case E8 refl 1/5806080", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8.txt", "GeneratorsFile=isom_refl.txt"], field:="mass", value:="1/5806080", proved:=true),
  rec(name:="mass_case E8 E8_inv2 1/184320", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8.txt", "GeneratorsFile=isom_E8_inv2.txt"], field:="mass", value:="1/184320", proved:=true),
  rec(name:="mass_case E8 E8_inv3 1/18432", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8.txt", "GeneratorsFile=isom_E8_inv3.txt"], field:="mass", value:="1/18432", proved:=true),
# E8+E8 with the exchange of the factors: the glue is the graph of an
# anti-isometry between two copies of the discriminant form of E8(2), the
# plus type quadratic space of dimension 8 over F_2, so the glue factor is
# |O+_8(2)| = 348364800, beyond the listing and computed by the graph
# automorphism groups; the mass is 1/(2 |W(E8)|), that of the single pair.
  rec(name:="mass_case E8E8_16 swap16 1/1393459200", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8_16.txt", "GeneratorsFile=isom_swap16.txt"], field:="mass", value:="1/1393459200", proved:=true),
  rec(name:="check_case A2A2 A2A2_inv2", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_A2A2.txt", "GeneratorsFile=isom_A2A2_inv2.txt"], ratio_one:=true),
  rec(name:="check_case D4 D4_inv1", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_D4.txt", "GeneratorsFile=isom_D4_inv1.txt"], ratio_one:=true),
  rec(name:="check_case D4 D4_inv2", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_D4.txt", "GeneratorsFile=isom_D4_inv2.txt"], ratio_one:=true),
  rec(name:="check_case D5 D5_inv2", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_D5.txt", "GeneratorsFile=isom_D5_inv2.txt"], ratio_one:=true),
  rec(name:="check_case A2 A2_w01", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_A2.txt", "GeneratorsFile=isom_A2_w01.txt"], ratio_one:=true),
  rec(name:="check_case D4 D4_w01", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_D4.txt", "GeneratorsFile=isom_D4_w01.txt"], ratio_one:=true),
  rec(name:="check_case D4 D4_w012", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_D4.txt", "GeneratorsFile=isom_D4_w012.txt"], ratio_one:=true),
  rec(name:="check_case D4 D4_w0123", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_D4.txt", "GeneratorsFile=isom_D4_w0123.txt"], ratio_one:=true),
  rec(name:="check_case E6 E6_w01", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_E6.txt", "GeneratorsFile=isom_E6_w01.txt"], ratio_one:=true),
# The same check on glued
# Hermitian components of rank two, where the image of the local unitary
# group is taken to be all the equivariant isometries of the discriminant
# form (Question 6 of the paper): an element of order 4 of D5 (Z[i] in
# rank 2, glued to the fixed line) and one of order 6 of E6 (Z[zeta_3] in
# rank 2 glued to Z[zeta_6] in rank 1).
  rec(name:="check_case D5 D5_g5", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_D5.txt", "GeneratorsFile=isom_D5_g5.txt"], ratio_one:=true),
  rec(name:="check_case E6 E6_g24", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "GramFile=isom_E6.txt", "GeneratorsFile=isom_E6_g24.txt"], ratio_one:=true),
# Question 6 decided: the image of the local centralizer on the
# discriminant modules of the glued Hermitian components is computed, by
# lifting the solutions of g A g^T = A in the commutant (or by -1 and sigma
# when they already generate all the equivariant isometries), and found
# to be all of them. Here for D5_g5 and E6_g24, and for the isometry of
# order 19 of the determinant-30 genus (rank 19, glue Z/19).
  rec(name:="image_case D5 D5_g5 1/64", kind:="image", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_D5.txt", "GeneratorsFile=isom_D5_g5.txt"], value:="1/64"),
  rec(name:="image_case E6 E6_g24 1/144", kind:="image", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E6.txt", "GeneratorsFile=isom_E6_g24.txt"], value:="1/144"),
  rec(name:="image_case det30_L557 det30_g19 1/38", kind:="image", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_det30_L557.txt", "GeneratorsFile=isom_det30_g19.txt"], value:="1/38"),
# The masses of the Hermitian lattices of rank one over Q(zeta_d), h^- / w,
# and standard masses, checked against Hecke.jl: a prime (relative class
# number 695 for 47), a power of 2 (the dyadic prime), composite d (no
# ramified prime) and rank two.
  rec(name:="herm_case 47 1 mass 695/94", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=cyclotomic", "n=47", "rank=1"], field:="mass", value:="695/94"),
  rec(name:="herm_case 19 1 mass 1/38", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=cyclotomic", "n=19", "rank=1"], field:="mass", value:="1/38"),
  rec(name:="herm_case 16 1 mass 1/16", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=cyclotomic", "n=16", "rank=1"], field:="mass", value:="1/16"),
  rec(name:="herm_case 12 1 mass 1/12", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=cyclotomic", "n=12", "rank=1"], field:="mass", value:="1/12"),
  rec(name:="herm_case 39 1 mass 1/39", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=cyclotomic", "n=39", "rank=1"], field:="mass", value:="1/39"),
  rec(name:="herm_case 3 2 standard_mass 1/72", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=cyclotomic", "n=3", "rank=2"], field:="standard_mass", value:="1/72"),
  rec(name:="herm_case 16 2 standard_mass 5/768", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=cyclotomic", "n=16", "rank=2"], field:="standard_mass", value:="5/768"),
# Hermitian lattices of higher rank, as trace lattices with the action of
# zeta_d (from Hecke.jl's trace_lattice_with_isometry), with the masses of
# Hecke.jl: Q(zeta_12) in rank 3, Q(zeta_15) in rank 2 with a prime near
# 9.3 10^10 in the determinant, and the ramified prime of Q(zeta_7) and
# Q(zeta_9) in rank 2.
  rec(name:="herm_lattice_case cases7 12 52486783453/384", kind:="component", prog:="GENUS_IsometryMass", kvs:=["GramFile=herm_cases7_gram.txt", "GeneratorsFile=herm_cases7_isom.txt"], d:=12, value:="52486783453/384"),
  rec(name:="herm_lattice_case cases12 15 1244881/900", kind:="component", prog:="GENUS_IsometryMass", kvs:=["GramFile=herm_cases12_gram.txt", "GeneratorsFile=herm_cases12_isom.txt"], d:=15, value:="1244881/900"),
  rec(name:="herm_lattice_case ram11 7 691590/49", kind:="component", prog:="GENUS_IsometryMass", kvs:=["GramFile=herm_ram11_gram.txt", "GeneratorsFile=herm_ram11_isom.txt"], d:=7, value:="691590/49"),
  rec(name:="herm_lattice_case ram15 9 1200500/81", kind:="component", prog:="GENUS_IsometryMass", kvs:=["GramFile=herm_ram15_gram.txt", "GeneratorsFile=herm_ram15_isom.txt"], d:=9, value:="1200500/81"),
# the dyadic ramified prime: of Q(zeta_8) for a lattice maximal there, of
# Q(i) in rank 3 and of Q(zeta_16) for lattices that are not (the chain
# method with Kirschmer's local isometry test)
  rec(name:="herm_lattice_case dy21 8 1741/96", kind:="component", prog:="GENUS_IsometryMass", kvs:=["GramFile=herm_dy21_gram.txt", "GeneratorsFile=herm_dy21_isom.txt"], d:=8, value:="1741/96"),
  rec(name:="herm_lattice_case dy10 4 1333/16", kind:="component", prog:="GENUS_IsometryMass", kvs:=["GramFile=herm_dy10_gram.txt", "GeneratorsFile=herm_dy10_isom.txt"], d:=4, value:="1333/16"),
  rec(name:="herm_lattice_case dy37 16 28824005/32", kind:="component", prog:="GENUS_IsometryMass", kvs:=["GramFile=herm_dy37_gram.txt", "GeneratorsFile=herm_dy37_isom.txt"], d:=16, value:="28824005/32"),
# Hermitian lattices over abelian CM fields that are not cyclotomic,
# given by the trace Gram matrix and the actions of a Z-basis of O_E, the
# field as the subfield of Q(zeta_n) fixed by H, with the masses of
# Hecke.jl: Q(sqrt -7), Q(sqrt -15) (odd ramified primes), Q(sqrt -2) and
# Q(sqrt -6) (the dyadic ramified prime, with relative different exponent
# 3), Q(i, sqrt 5) (dyadic, residue field F_4), and Q(sqrt 5, sqrt -7),
# where 2 is a common index divisor.
  rec(name:="hab_case q7r3 7 1,2,4 4802/3", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_q7r3_gram.txt", "OmegaFile=hab_q7r3_omega.txt", "n=7", "H=1,2,4"], field:="mass", value:="4802/3"),
  rec(name:="hab_case q15r3 15 1,2,4,8 426720", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_q15r3_gram.txt", "OmegaFile=hab_q15r3_omega.txt", "n=15", "H=1,2,4,8"], field:="mass", value:="426720"),
  rec(name:="hab_case s5m7r2 35 1,4,9,11,16,29 25", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_s5m7r2_gram.txt", "OmegaFile=hab_s5m7r2_omega.txt", "n=35", "H=1,4,9,11,16,29"], field:="mass", value:="25"),
  rec(name:="hab_case s5m7r3 35 1,4,9,11,16,29 257985", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_s5m7r3_gram.txt", "OmegaFile=hab_s5m7r3_omega.txt", "n=35", "H=1,4,9,11,16,29"], field:="mass", value:="257985"),
  rec(name:="hab_case q2r3 8 1,3 564375/32", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_q2r3_gram.txt", "OmegaFile=hab_q2r3_omega.txt", "n=8", "H=1,3"], field:="mass", value:="564375/32"),
  rec(name:="hab_case q6r2 24 1,5,7,11 16", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_q6r2_gram.txt", "OmegaFile=hab_q6r2_omega.txt", "n=24", "H=1,5,7,11"], field:="mass", value:="16"),
  rec(name:="hab_case i5r2 20 1,9 300", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_i5r2_gram.txt", "OmegaFile=hab_i5r2_omega.txt", "n=20", "H=1,9"], field:="mass", value:="300"),
# ramified primes of K that are not alone over q: 11, 3 and 19 split in
# K and ramify in E, and 2 splits in Q(sqrt 17) and ramifies in E
  rec(name:="hab_case s5m11 55 4 5/12", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_s5m11_gram.txt", "OmegaFile=hab_s5m11_omega.txt", "n=55", "H=4"], field:="mass", value:="5/12"),
  rec(name:="hab_case s13m3 39 4 5/9", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_s13m3_gram.txt", "OmegaFile=hab_s13m3_omega.txt", "n=39", "H=4"], field:="mass", value:="5/9"),
  rec(name:="hab_case s17m1 68 9 3/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_s17m1_gram.txt", "OmegaFile=hab_s17m1_omega.txt", "n=68", "H=9"], field:="mass", value:="3/4"),
  rec(name:="hab_case s17m2 136 9,19 1950", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_s17m2_gram.txt", "OmegaFile=hab_s17m2_omega.txt", "n=136", "H=9,19"], field:="mass", value:="1950"),
  rec(name:="hab_case s5m19 95 4 500", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_s5m19_gram.txt", "OmegaFile=hab_s5m19_omega.txt", "n=95", "H=4"], field:="mass", value:="500"),
# the cyclic quartic CM field of conductor 13 (13 totally ramified, so
# that a form with a denominator at the prime over 13 still has an integral
# trace form): O_E^m with the form lambda I, lambda = 1 and lambda =
# (13 + sqrt 13) / 26 (a Jordan block of scale -2), masses of Hecke.jl
  rec(name:="hab_case c13one2 13 1,3,9 7/24", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_c13one2_gram.txt", "OmegaFile=hab_c13one2_omega.txt", "n=13", "H=1,3,9"], field:="mass", value:="7/24"),
  rec(name:="hab_case c13neg2 13 1,3,9 7/24", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_c13neg2_gram.txt", "OmegaFile=hab_c13neg2_omega.txt", "n=13", "H=1,3,9"], field:="mass", value:="7/24"),
  rec(name:="hab_case c13neg3 13 1,3,9 111/208", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_c13neg3_gram.txt", "OmegaFile=hab_c13neg3_omega.txt", "n=13", "H=1,3,9"], field:="mass", value:="111/208"),
# E = K(i), K the cyclic cubic field of conductor 31: 2 splits in K and
# its three primes ramify in E, and 2 is a common index divisor of O_E (a
# generator for each prime over 2), masses of Hecke.jl
  rec(name:="hab_case c31i_one1 124 89 1/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_c31i_one1_gram.txt", "OmegaFile=hab_c31i_one1_omega.txt", "n=124", "H=89"], field:="mass", value:="1/4"),
  rec(name:="hab_case c31i_one2 124 89 63/8", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_cm", "output=mass", "GramFile=hab_c31i_one2_gram.txt", "OmegaFile=hab_c31i_one2_omega.txt", "n=124", "H=89"], field:="mass", value:="63/8"),
# The local masses (the products of the local factors) of quadratic
# lattices over totally real abelian fields, as given by Hecke.jl
# (local_mass): odd primes ramified or split, the dyadic primes unramified
# (Cho) and ramified (maximal, modular, chain) over 2.
  rec(name:="quad_case s5m2 5 1 9/2", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s5m2_gram.txt", "OmegaFile=quad_s5m2_omega.txt", "n=5", "H=1"], field:="local_mass", value:="9/2"),
  rec(name:="quad_case z7pm4 7 1 1183", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_z7pm4_gram.txt", "OmegaFile=quad_z7pm4_omega.txt", "n=7", "H=1"], field:="local_mass", value:="1183"),
  rec(name:="quad_case z15pm4 15 1 19113046875/2", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_z15pm4_gram.txt", "OmegaFile=quad_z15pm4_omega.txt", "n=15", "H=1"], field:="local_mass", value:="19113046875/2"),
  rec(name:="quad_case z9pm3 9 1 567", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_z9pm3_gram.txt", "OmegaFile=quad_z9pm3_omega.txt", "n=9", "H=1"], field:="local_mass", value:="567"),
  rec(name:="quad_case s2m4 8 7 8760960", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s2m4_gram.txt", "OmegaFile=quad_s2m4_omega.txt", "n=8", "H=7"], field:="local_mass", value:="8760960"),
  rec(name:="quad_case s3m4 12 11 6417840", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s3m4_gram.txt", "OmegaFile=quad_s3m4_omega.txt", "n=12", "H=11"], field:="local_mass", value:="6417840"),
  rec(name:="quad_case s2s5m4 40 9,31 74880000000", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s2s5m4_gram.txt", "OmegaFile=quad_s2s5m4_omega.txt", "n=40", "H=9,31"], field:="local_mass", value:="74880000000"),
  rec(name:="quad_case z16pm4 16 1 5164032", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_z16pm4_gram.txt", "OmegaFile=quad_z16pm4_omega.txt", "n=16", "H=1"], field:="local_mass", value:="5164032"),
  rec(name:="quad_case z24pm4 24 1 503884800", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_z24pm4_gram.txt", "OmegaFile=quad_z24pm4_omega.txt", "n=24", "H=1"], field:="local_mass", value:="503884800"),
  rec(name:="quad_case z32pm3 32 1 9375024", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_z32pm3_gram.txt", "OmegaFile=quad_z32pm3_omega.txt", "n=32", "H=1"], field:="local_mass", value:="9375024"),
  rec(name:="quad_case s6m2 24 5,19 1/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s6m2_gram.txt", "OmegaFile=quad_s6m2_omega.txt", "n=24", "H=5,19"], field:="local_mass", value:="1/4"),
  rec(name:="quad_case s7m3 28 3,9 155370096", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s7m3_gram.txt", "OmegaFile=quad_s7m3_omega.txt", "n=28", "H=3,9"], field:="local_mass", value:="155370096"),
  rec(name:="quad_case s6m2b 24 5,19 1/8", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s6m2b_gram.txt", "OmegaFile=quad_s6m2b_omega.txt", "n=24", "H=5,19"], field:="local_mass", value:="1/8"),
# 2 splits completely in Q(sqrt 17, sqrt 41) and Q(sqrt 17, sqrt 33): a
# common index divisor, the idempotents refined from several elements
  rec(name:="quad_case s17s41m2 697 2,21 1", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s17s41m2_gram.txt", "OmegaFile=quad_s17s41m2_omega.txt", "n=697", "H=2,21"], field:="local_mass", value:="1"),
  rec(name:="quad_case s17s41m3 697 2,21 27720225/16", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s17s41m3_gram.txt", "OmegaFile=quad_s17s41m3_omega.txt", "n=697", "H=2,21"], field:="local_mass", value:="27720225/16"),
  rec(name:="quad_case s17s33m2 561 2,25 1/16", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s17s33m2_gram.txt", "OmegaFile=quad_s17s33m2_omega.txt", "n=561", "H=2,25"], field:="local_mass", value:="1/16"),
  rec(name:="quad_case s17s33m3 561 2,25 3645/16", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quad_s17s33m3_gram.txt", "OmegaFile=quad_s17s33m3_omega.txt", "n=561", "H=2,25"], field:="local_mass", value:="3645/16"),
# The masses of quadratic lattices over totally real abelian fields, as
# given by Hecke.jl (mass), with E = K(sqrt D) for the even ranks.
  rec(name:="quadmass_case s5m2 5 1 1", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s5m2_gram.txt", "OmegaFile=quadm_s5m2_omega.txt", "n=5", "H=1"], field:="mass", value:="1"),
  rec(name:="quadmass_case s2m2 8 7 45/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s2m2_gram.txt", "OmegaFile=quadm_s2m2_omega.txt", "n=8", "H=7"], field:="mass", value:="45/4"),
  rec(name:="quadmass_case s3m2 12 11 36", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s3m2_gram.txt", "OmegaFile=quadm_s3m2_omega.txt", "n=12", "H=11"], field:="mass", value:="36"),
  rec(name:="quadmass_case z7pm2 7 1 7/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z7pm2_gram.txt", "OmegaFile=quadm_z7pm2_omega.txt", "n=7", "H=1"], field:="mass", value:="7/4"),
  rec(name:="quadmass_case z9pm2 9 1 21/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z9pm2_gram.txt", "OmegaFile=quadm_z9pm2_omega.txt", "n=9", "H=1"], field:="mass", value:="21/4"),
  rec(name:="quadmass_case z15pm2 15 1 75/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z15pm2_gram.txt", "OmegaFile=quadm_z15pm2_omega.txt", "n=15", "H=1"], field:="mass", value:="75/4"),
  rec(name:="quadmass_case z16pm2 16 1 1/8", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z16pm2_gram.txt", "OmegaFile=quadm_z16pm2_omega.txt", "n=16", "H=1"], field:="mass", value:="1/8"),
  rec(name:="quadmass_case s5m3 5 1 15925/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s5m3_gram.txt", "OmegaFile=quadm_s5m3_omega.txt", "n=5", "H=1"], field:="mass", value:="15925/4"),
  rec(name:="quadmass_case z7pm3 7 1 245245/12", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z7pm3_gram.txt", "OmegaFile=quadm_z7pm3_omega.txt", "n=7", "H=1"], field:="mass", value:="245245/12"),
  rec(name:="quadmass_case z16pm3 16 1 5197365/16", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z16pm3_gram.txt", "OmegaFile=quadm_z16pm3_omega.txt", "n=16", "H=1"], field:="mass", value:="5197365/16"),
# E = K(sqrt d) abelian but not K(sqrt D): Q(zeta_5) and Q(zeta_20)^+ over
# Q(sqrt 5), Q(zeta_16)^+ and the cyclic quartic CM field of Q(zeta_16)
# over Q(sqrt 2), found from the automorphisms of K and the split primes
  rec(name:="quadmass_case s5abm2 5 1 1/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s5abm2_gram.txt", "OmegaFile=quadm_s5abm2_omega.txt", "n=5", "H=1"], field:="mass", value:="1/4"),
  rec(name:="quadmass_case s5abm4 5 1 205/32", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s5abm4_gram.txt", "OmegaFile=quadm_s5abm4_omega.txt", "n=5", "H=1"], field:="mass", value:="205/32"),
  rec(name:="quadmass_case s2abm2 8 7 1/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s2abm2_gram.txt", "OmegaFile=quadm_s2abm2_omega.txt", "n=8", "H=7"], field:="mass", value:="1/4"),
  rec(name:="quadmass_case s2abm4 8 7 205/192", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s2abm4_gram.txt", "OmegaFile=quadm_s2abm4_omega.txt", "n=8", "H=7"], field:="mass", value:="205/192"),
# Over Q (the real subfield of Q(zeta_5) fixed by <2, -1>): diag(3, 54) and
# diag(5, 250), two Jordan blocks of odd scale at 3 and at 5, whose unit
# parts enter the discriminant class of the space. The masses are those of
# the class counts, sum 1/|O(L)| over the binary forms of the genus up to
# GL_2(Z): {diag(1, 18)} and {diag(1, 50), [[6, 2], [2, 9]]}, scaled.
  rec(name:="quadmass_case q3x54 5 2 1/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_q3x54_gram.txt", "OmegaFile=quadm_q3x54_omega.txt", "n=5", "H=2"], field:="mass", value:="1/4"),
  rec(name:="quadmass_case q5x250 5 2 3/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_q5x250_gram.txt", "OmegaFile=quadm_q5x250_omega.txt", "n=5", "H=2"], field:="mass", value:="3/4"),
# E not abelian: L(1 - r, chi_{E/K}) numerically (MassQuadraticHeckeL.h), the
# mass made exact by the Minkowski multiple, as Hecke.jl does
  rec(name:="quadmass_case s13nabm2 13 4 99/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s13nabm2_gram.txt", "OmegaFile=quadm_s13nabm2_omega.txt", "n=13", "H=4"], field:="mass", value:="99/4"),
  rec(name:="quadmass_case z15pnabm2 15 1 1/2", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z15pnabm2_gram.txt", "OmegaFile=quadm_z15pnabm2_omega.txt", "n=15", "H=1"], field:="mass", value:="1/2"),
# A common index divisor with primes of residue degree 2: 2 in
# Q(sqrt 5, sqrt 17) and Q(sqrt 13, sqrt 17), each prime of K over 2 with
# its own generator
  rec(name:="quadmass_case s5s17m3 85 1,4,9,16,19,21,26,36,49,59,64,66,69,76,81,84 3375/2", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s5s17m3_gram.txt", "OmegaFile=quadm_s5s17m3_omega.txt", "n=85", "H=1,4,9,16,19,21,26,36,49,59,64,66,69,76,81,84"], field:="mass", value:="3375/2"),
  rec(name:="quadmass_case s13s17m2 221 1,4,9,16,25,30,35,36,38,42,43,49,53,55,64,66,69,77,81,87,94,100,101,103,118,120,121,127,134,140,144,152,155,157,166,168,172,178,179,183,185,186,191,196,205,212,217,220 5", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s13s17m2_gram.txt", "OmegaFile=quadm_s13s17m2_omega.txt", "n=221", "H=1,4,9,16,25,30,35,36,38,42,43,49,53,55,64,66,69,77,81,87,94,100,101,103,118,120,121,127,134,140,144,152,155,157,166,168,172,178,179,183,185,186,191,196,205,212,217,220"], field:="mass", value:="5"),
# A common index divisor ramified in K: 2 in Q(sqrt 3) K_31, K_31 the cubic
# field of conductor 31, three primes over 2 with e = 2 and f = 1
  rec(name:="quadmass_case s3c31m2 372 1,23,35,47,61,85,95,97,109,157,215,263,275,277,287,311,325,337,349,371 3", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s3c31m2_gram.txt", "OmegaFile=quadm_s3c31m2_omega.txt", "n=372", "H=1,23,35,47,61,85,95,97,109,157,215,263,275,277,287,311,325,337,349,371"], field:="mass", value:="3"),
# Binary lattices unimodular at a ramified dyadic prime, case a < b = e <=
# c/2 of Kirschmer's Thm 4.4.6 (Hecke.jl tests b == 2 && c == 2e, which is
# wrong unless e = 2, q = 2). The masses are the sums of 1/#O over the
# classes of the genus listed by Hecke.jl from the ideal classes of
# K(sqrt -det) without using the mass (Hecke.jl's mass gives 1/2, 1/12 and
# 1/2): <1,7> over Q(sqrt 2, sqrt 5) (e = 2, q = 4, c infinite), <1,3> and
# <1,7> over Q(zeta_16)^+ (e = 4, c = 8 and c infinite)
  rec(name:="quadmass_case s2s5dy17m2 40 9,31 3/2", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s2s5dy17m2_gram.txt", "OmegaFile=quadm_s2s5dy17m2_omega.txt", "n=40", "H=9,31"], field:="mass", value:="3/2"),
  rec(name:="quadmass_case z16pdy13m2 16 1 1/2", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z16pdy13m2_gram.txt", "OmegaFile=quadm_z16pdy13m2_omega.txt", "n=16", "H=1"], field:="mass", value:="1/2"),
  rec(name:="quadmass_case z16pdy17m2 16 1 1", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z16pdy17m2_gram.txt", "OmegaFile=quadm_z16pdy17m2_omega.txt", "n=16", "H=1"], field:="mass", value:="1"),
# Even rank 2r >= 4, unimodular at a ramified dyadic prime with a + b odd, b <
# e and c = 2e, where the table of Kirschmer's Thm 4.4.10 (and Hecke.jl) is
# wrong. Over Q(sqrt 2), [2 + s, 1; 1, 4 - 2 s] + <1,1,1,1>, s = sqrt 2, type
# (IIIb), e - b = 1: the 22 classes found by the neighbors in Hecke.jl without
# using the mass have the sum of 1/#O 253/768 (the table gives 253/2304).
# Over Q(zeta_16)^+, e - b = 2, types (IIIa) and (IIIb): the factor 240 at 2
# of the chain of overlattices (the table gives 600 and 96, so the masses
# 58975/8 and 2359/2)
  rec(name:="quadmass_case s2dy3bm6 8 7 253/768", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s2dy3bm6_gram.txt", "OmegaFile=quadm_s2dy3bm6_omega.txt", "n=8", "H=7"], field:="mass", value:="253/768"),
  rec(name:="quadmass_case z16pdy3am4 16 1 11795/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z16pdy3am4_gram.txt", "OmegaFile=quadm_z16pdy3am4_omega.txt", "n=16", "H=1"], field:="mass", value:="11795/4"),
  rec(name:="quadmass_case z16pdy3bm4 16 1 11795/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z16pdy3bm4_gram.txt", "OmegaFile=quadm_z16pdy3bm4_omega.txt", "n=16", "H=1"], field:="mass", value:="11795/4"),
# The same with b = e and a + e < c < 2e, the other row of that table that is
# wrong (the proof is in MassAbelianQuadraticLocal.h). Over Q(zeta_16)^+, e =
# 4, a = 1, c = 7, s = zeta + 1/zeta, [2 + s, 1; 1, 2 s^2] + [2, 1; 1, k]: k = 4
# of type (IIIa) and k = 2 of type (IIIb), of factors 6 and 2 at 2 (the table
# gives 8 for both, so the masses 11125/3 and 365/8)
  rec(name:="quadmass_case z16pdybem4a 16 1 11125/4", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z16pdybem4a_gram.txt", "OmegaFile=quadm_z16pdybem4a_omega.txt", "n=16", "H=1"], field:="mass", value:="11125/4"),
  rec(name:="quadmass_case z16pdybem4b 16 1 365/32", kind:="field", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z16pdybem4b_gram.txt", "OmegaFile=quadm_z16pdybem4b_omega.txt", "n=16", "H=1"], field:="mass", value:="365/32"),
# The same with the other methods for the L-values: lvalue=double (every
# term in double precision) and lvalue=arb (the integer certified by Arb),
# the latter skipped when the programs are built without flint
# (make ENABLE_FLINT_SUPPORT=1)
  rec(name:="quadmass_method_case double s13nabm2 13 4 99/4", kind:="lvalue", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s13nabm2_gram.txt", "OmegaFile=quadm_s13nabm2_omega.txt", "n=13", "H=4", "lvalue=double"], field:="mass", value:="99/4"),
  rec(name:="quadmass_method_case double z15pnabm2 15 1 1/2", kind:="lvalue", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z15pnabm2_gram.txt", "OmegaFile=quadm_z15pnabm2_omega.txt", "n=15", "H=1", "lvalue=double"], field:="mass", value:="1/2"),
  rec(name:="quadmass_method_case arb s13nabm2 13 4 99/4", kind:="lvalue", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_s13nabm2_gram.txt", "OmegaFile=quadm_s13nabm2_omega.txt", "n=13", "H=4", "lvalue=arb"], field:="mass", value:="99/4"),
  rec(name:="quadmass_method_case arb z15pnabm2 15 1 1/2", kind:="lvalue", prog:="GENUS_ComponentMass", kvs:=["field=abelian_real", "output=local_factors", "GramFile=quadm_z15pnabm2_gram.txt", "OmegaFile=quadm_z15pnabm2_omega.txt", "n=15", "H=1", "lvalue=arb"], field:="mass", value:="1/2"),
# Finite abelian groups (several commuting generators), the components being
# the Galois orbits of characters: on E8+E8, <-1, r> has the mass of the
# root reflection r alone; two orthogonal reflections (in one summand or in
# both, the same genus of pairs), an element of order 3 times a commuting
# reflection, and two orthogonal reflections of the genus of determinant
# 25. The masses are those closed by GENUS_EnumerateIsometry from one seed.
  rec(name:="group_mass_case E8E8_16 mIrefl 691/1156946589646848000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8_16.txt", "GeneratorsFile=isom_E8E8_16_mIrefl.txt"], field:="mass", value:="691/1156946589646848000"),
  rec(name:="group_mass_case E8E8_16 klein1 42151/385648863215616000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8_16.txt", "GeneratorsFile=isom_E8E8_16_klein1.txt"], field:="mass", value:="42151/385648863215616000"),
  rec(name:="group_mass_case E8E8_16 klein2 42151/385648863215616000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8_16.txt", "GeneratorsFile=isom_E8E8_16_klein2.txt"], field:="mass", value:="42151/385648863215616000"),
  rec(name:="group_mass_case E8E8_16 c6 691/397303087104000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8_16.txt", "GeneratorsFile=isom_E8E8_16_c6.txt"], field:="mass", value:="691/397303087104000"),
  rec(name:="group_mass_case d25 klein 155/9216", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_d25.txt", "GeneratorsFile=isom_d25_klein.txt"], field:="mass", value:="155/9216"),
# Non-abelian groups: W(A2) = S3 and W(A3) = S4 generated by root
# reflections of E8+E8. The reflection representations have End_G = Q and
# multiplicity one, so their masses are 1/2 and exact; both masses are
# closed by GENUS_EnumerateIsometry from one seed (2 and 3 classes).
  rec(name:="group_mass_case E8E8_16 S3 691/20659760529408000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8_16.txt", "GeneratorsFile=isom_E8E8_16_S3.txt"], field:="mass", value:="691/20659760529408000"),
  rec(name:="group_mass_case E8E8_16 S4 691/765176315904000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8_16.txt", "GeneratorsFile=isom_E8E8_16_S4.txt"], field:="mass", value:="691/765176315904000"),
# In higher multiplicity the local factors [O(X_p) : Stab(L_p)] at the p
# dividing |G| enter: W(A2) acting diagonally on the A2^3 of E6 (the
# multiplicity lattice gives 1/24, the factor is 2) and on two orthogonal
# A2 of E8+E8 (glue factor 8); both masses are closed by the enumeration.
  rec(name:="group_mass_case E6diag A2diag 1/12", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E6diag.txt", "GeneratorsFile=isom_E6diag_A2diag.txt"], field:="mass", value:="1/12"),
# the same W(A2) on E6 + E6 and E6^3 (multiplicities 6 and 9): the image
# of O(X_3) (of order about 10^15 and 10^35) by generators, complete by
# construction (stabilizer chain modulo 3 and layers); masses closed by
# GENUS_EnumerateIsometry (2 and 9 classes of pairs)
  rec(name:="group_mass_case E6x2 A2diag 7/1152", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E6x2.txt", "GeneratorsFile=isom_E6x2_A2diag.txt"], field:="mass", value:="7/1152"),
  rec(name:="group_mass_case E6x3 A2diag 697/124416", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E6x3.txt", "GeneratorsFile=isom_E6x3_A2diag.txt"], field:="mass", value:="697/124416"),
# The Frobenius group F21 = C7 : C3 on seven coordinates: its faithful
# rational representation has End_G = Q(sqrt -7), a CM field that is not
# cyclotomic, so the multiplicity lattice is Hermitian over Q(sqrt -7) (of
# rank one on A6 and A8, of rank two on A6 + A6, local factor 1 at 7).
  rec(name:="group_mass_case A6 F21 1/2", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A6.txt", "GeneratorsFile=isom_A6_F21.txt"], field:="mass", value:="1/2"),
  rec(name:="group_mass_case A8 F21 1/2", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A8.txt", "GeneratorsFile=isom_A8_F21.txt"], field:="mass", value:="1/2"),
  rec(name:="group_mass_case A6A6 F21 1/8", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A6A6.txt", "GeneratorsFile=isom_A6A6_F21.txt"], field:="mass", value:="1/8"),
# F21 diagonal on A6^3 and A6^4: multiplicities 3 and 4 over Q(sqrt -7),
# the image of the unitary group at the ramified prime 7 (orders about
# 8 10^7 and 6 10^13) by the stabilizer chain modulo pi; closed by
# enumeration (2 and 3 classes of pairs)
  rec(name:="group_mass_case A6x3 F21 1/42", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A6x3.txt", "GeneratorsFile=isom_A6x3_F21.txt"], field:="mass", value:="1/42"),
  rec(name:="group_mass_case A6x4 F21 5/1008", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A6x4.txt", "GeneratorsFile=isom_A6x4_F21.txt"], field:="mass", value:="5/1008"),
# A split prime of a CM center with a nontrivial factor: C4 x S5 on
# E8 (x) Z[i] = E8 + E8 (i acting by J, S5 = W(A4) diagonally on the
# A4 + A4 of E8, glued at 5): center Q(i), multiplicity 2, 5 split in
# Q(i); the pi-adic search refuses the split prime and the K-linear chain
# over Z_5 gives the image (480 elements), orbit 6. Closed by enumeration
# (2 classes). About 2.5 minutes, in FiniteGroupComponents.
  rec(name:="group_mass_case E8i C4S5 3/16", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8i.txt", "GeneratorsFile=isom_E8i_C4S5.txt"], field:="mass", value:="3/16"),
# An inert prime of a CM center with a nontrivial factor: C3 x S5 on
# E8 (x) A2 = E8 (x) Z[zeta_3]: center Q(zeta_3), 5 inert, the image at 5
# of order 720 = |U_2(F_5)|, orbit 6. Closed by enumeration (1 class).
  rec(name:="group_mass_case E8w C3S5 1/12", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8w.txt", "GeneratorsFile=isom_E8w_C3S5.txt"], field:="mass", value:="1/12"),
# Quaternionic components (End_G = M_r(D), D a definite quaternion
# algebra): the mass by comparison with the principal lattice O^r and the
# local volumes at the bad primes. Q8 by left multiplication on the
# Hurwitz order D4 and on D4^2 (Hashimoto-Ibukiyama, principal genus), on
# E8 as a Hurwitz lattice (the non-principal genus, (2^2 - 1)/5760), on
# the Lipschitz order 2Z^4 (a non-maximal multiplier ring); 2I on the
# icosian E8 (center Q(sqrt 5), 2^-2 zeta_K(-1)). Each genus is one class,
# which GENUS_EnumerateIsometry confirms.
  rec(name:="group_mass_case qD4x1 Q8 1/24", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4x1.txt", "GeneratorsFile=isom_qD4x1_Q8.txt"], field:="mass", value:="1/24"),
  rec(name:="group_mass_case qD4x2 Q8 1/1152", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4x2.txt", "GeneratorsFile=isom_qD4x2_Q8.txt"], field:="mass", value:="1/1152"),
  rec(name:="group_mass_case qE8h Q8 1/1920", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qE8h.txt", "GeneratorsFile=isom_qE8h_Q8.txt"], field:="mass", value:="1/1920"),
  rec(name:="group_mass_case qZ4 Q8 1/8", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qZ4.txt", "GeneratorsFile=isom_qZ4_Q8.txt"], field:="mass", value:="1/8"),
  rec(name:="group_mass_case qE8ico 2I 1/120", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qE8ico.txt", "GeneratorsFile=isom_qE8ico_2I.txt"], field:="mass", value:="1/120"),
# Two genera with several classes: Q8 on D4^4 (Hashimoto-Ibukiyama, 2
# classes) and 2I on {(x, y) in I^2 : x = y (1 + i) mod 2 I}, I the
# icosians (center Q(sqrt 5), local ratio 272 at 2, 3 classes); and Q8 on
# E8 + D4 and D4^3 (one class each).
  rec(name:="group_mass_case qD4x4 Q8 17/39813120", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4x4.txt", "GeneratorsFile=isom_qD4x4_Q8.txt"], field:="mass", value:="17/39813120"),
  rec(name:="group_mass_case qIcoLam 2I 17/1800", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qIcoLam.txt", "GeneratorsFile=isom_qIcoLam_2I.txt"], field:="mass", value:="17/1800"),
  rec(name:="group_mass_case qE8hD4 Q8 1/46080", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qE8hD4.txt", "GeneratorsFile=isom_qE8hD4_Q8.txt"], field:="mass", value:="1/46080"),
  rec(name:="group_mass_case qD4x3 Q8 1/82944", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4x3.txt", "GeneratorsFile=isom_qD4x3_Q8.txt"], field:="mass", value:="1/82944"),
  rec(name:="group_mass_case qZ4x2 Q8 1/128", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qZ4x2.txt", "GeneratorsFile=isom_qZ4x2_Q8.txt"], field:="mass", value:="1/128"),
# G spanning M_2(D): Q8 x S3 on D4 (x) A2 (the Weyl action), its square,
# on {(x, y) in (D4 (x) W)^2 : x = y mod D4 (x) A2}, W the weight lattice
# of A2 scaled by 3 (3 classes), and on D4 (x) A2 + D4 (x) W (2 classes):
# X = L cap e V for a primitive idempotent e, its mass times the local
# factors [U(X_p) : Stab(L_p)] (all 1 here).
  rec(name:="group_mass_case qD4A2 QS 1/24", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4A2.txt", "GeneratorsFile=isom_qD4A2_QS.txt"], field:="mass", value:="1/24"),
  rec(name:="group_mass_case qD4A2x2 QS 1/1152", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4A2x2.txt", "GeneratorsFile=isom_qD4A2x2_QS.txt"], field:="mass", value:="1/1152"),
  rec(name:="group_mass_case qD4W2glue QS 5/64", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4W2glue.txt", "GeneratorsFile=isom_qD4W2glue_QS.txt"], field:="mass", value:="5/64"),
  rec(name:="group_mass_case qD4A2W2 QS 5/576", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4A2W2.txt", "GeneratorsFile=isom_qD4A2W2_QS.txt"], field:="mass", value:="5/576"),
# a nontrivial factor: D4 (x) A2 + I (x) W, I = H (1 + i + j) + 3 H a left
# ideal of index 9 of the Hurwitz order, the orbit of L/N of length 4 at 3
  rec(name:="group_mass_case qD4Ideal QS 1/6", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4Ideal.txt", "GeneratorsFile=isom_qD4Ideal_QS.txt"], field:="mass", value:="1/6"),
# Centers other than Q(sqrt 5): the dicyclic groups Dic_n on Z[z] + Z[z] j,
# z a primitive 2n-th root of 1, center Q(z + 1/z): Q(sqrt 2), Q(sqrt 5),
# Q(sqrt 3) and the cubic Q(zeta_9)^+ and Q(zeta_7)^+ (D ramified at the
# prime over 3, resp. 7; rank one over the maximal order there, ratio 1)
  rec(name:="group_mass_case qDic4 Dic 1/16", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qDic4.txt", "GeneratorsFile=isom_qDic4_Dic.txt"], field:="mass", value:="1/16"),
  rec(name:="group_mass_case qDic5 Dic 1/20", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qDic5.txt", "GeneratorsFile=isom_qDic5_Dic.txt"], field:="mass", value:="1/20"),
  rec(name:="group_mass_case qDic6 Dic 1/24", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qDic6.txt", "GeneratorsFile=isom_qDic6_Dic.txt"], field:="mass", value:="1/24"),
  rec(name:="group_mass_case qDic9 Dic 1/36", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qDic9.txt", "GeneratorsFile=isom_qDic9_Dic.txt"], field:="mass", value:="1/36"),
  rec(name:="group_mass_case qDic7 Dic 1/28", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qDic7.txt", "GeneratorsFile=isom_qDic7_Dic.txt"], field:="mass", value:="1/28"),
# Pairs (L, G) from the benchmark over DefLatDB, each a bug it found: the
# order of the primes of the enumeration (C3, a class missed at the primes
# inert in Q(zeta_3)), 64-bit overflows in the glue (C4, C2 with 33
# classes), the multiplier ring of X in K larger than the order of the
# class sums (a group of order 24), multiplicity one without a line F (a
# group of order 144).
  rec(name:="group_mass_case bg0007c3 G 1/72", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg0007c3.txt", "GeneratorsFile=isom_bg0007c3_G.txt"], field:="mass", value:="1/72"),
  rec(name:="group_mass_case bg1235c4 G 1/16", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg1235c4.txt", "GeneratorsFile=isom_bg1235c4_G.txt"], field:="mass", value:="1/16"),
  rec(name:="group_mass_case bg0555c2 G 403/768", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg0555c2.txt", "GeneratorsFile=isom_bg0555c2_G.txt"], field:="mass", value:="403/768"),
  rec(name:="group_mass_case bg2129p242 G 1/6", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg2129p242.txt", "GeneratorsFile=isom_bg2129p242_G.txt"], field:="mass", value:="1/6"),
  rec(name:="group_mass_case bg2141p1441 G 1/24", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg2141p1441.txt", "GeneratorsFile=isom_bg2141p1441_G.txt"], field:="mass", value:="1/24"),
# A center K of degree 2 whose order on X is not O_K (the mass by
# comparison with O_K X), and a search of the equivariant isometries
# stopped by its node budget (C8).
  rec(name:="group_mass_case bg0502p192 G 1/16", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg0502p192.txt", "GeneratorsFile=isom_bg0502p192_G.txt"], field:="mass", value:="1/16"),
  rec(name:="group_mass_case bg0578p72 G 1/6", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg0578p72.txt", "GeneratorsFile=isom_bg0578p72_G.txt"], field:="mass", value:="1/6"),
# groups of order 576 whose submodule F was searched over all the pairs of
# elements (minutes); the second one has a CM component of multiplicity
# one whose F is no eigenspace, found as End_G x
  rec(name:="group_mass_case bg1577p576 G 1/8", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg1577p576.txt", "GeneratorsFile=isom_bg1577p576_G.txt"], field:="mass", value:="1/8"),
  rec(name:="group_mass_case bg0806p576 G 1/64", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg0806p576.txt", "GeneratorsFile=isom_bg0806p576_G.txt"], field:="mass", value:="1/64"),
  rec(name:="group_mass_case bg0840c8 G 1/256", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_bg0840c8.txt", "GeneratorsFile=isom_bg0840c8_G.txt"], field:="mass", value:="1/256"),
# F55 = C11 : C5 diagonal on A10 + A10: center Q(sqrt -11), multiplicity 2,
# the factor at the ramified prime 11 by the pi-adic chain (an image of
# order about 3 10^4, orbit 1); the module N^#/N at 11 is beyond the old
# encoding bound. At 5 (split) the factor is always 1 for F55: rho is
# induced from C11, so Z_5[G] e_rho is maximal and L_5 = N_5. Closed by
# enumeration (2 classes).
  rec(name:="group_mass_case A10x2 F55 5/24", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A10x2.txt", "GeneratorsFile=isom_A10x2_F55.txt"], field:="mass", value:="5/24"),
  rec(name:="group_mass_case E8E8_16 S3diag2 143/1203948748800", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8_16.txt", "GeneratorsFile=isom_E8E8_16_S3diag2.txt"], field:="mass", value:="143/1203948748800"),
# The dihedral group D5 = <(12345), (25)(34)> in W(A4): End_G has the
# totally real center Q(sqrt 5), so the multiplicity lattice is quadratic
# over Q(sqrt 5). Diagonally on A4 + A4 (rank two, mass 1/8), and on two
# A4, one in each E8 of E8+E8 (glued at 5 to the fixed lattice, mass
# 13/921600, closed by GENUS_EnumerateIsometry with 2 classes).
  rec(name:="group_mass_case A4A4 D5 1/8", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A4A4.txt", "GeneratorsFile=isom_A4A4_D5.txt"], field:="mass", value:="1/8"),
  rec(name:="group_mass_case E8E8D5 D5 13/921600", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8D5.txt", "GeneratorsFile=isom_E8E8D5_D5.txt"], field:="mass", value:="13/921600"),
# Rank three over O_K, where the local factor at the ramified prime 5 is
# found by the pi-adic search over O_K (the solutions modulo 5 of the
# trace form are about 10^4 times too many): D5 diagonally on A4^3 (factor
# 1, the image of order 30000), and on the three A4 of E8 + A4 (factor 2,
# so the mass 1/8 is that of the seed, with a centralizer of order 8)
  rec(name:="group_mass_case A4A4A4 D5 1/48", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A4A4A4.txt", "GeneratorsFile=isom_A4A4A4_D5.txt"], field:="mass", value:="1/48"),
  rec(name:="group_mass_case E8A4 D5 1/8", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8A4.txt", "GeneratorsFile=isom_E8A4_D5.txt"], field:="mass", value:="1/8"),
# The binary icosahedral group 2I acting diagonally on I^k, I the icosians
# as the lattice E8 (Ico^k): the quaternionic Hermitian lattice I^2 alone
# in its genus, its mass 1/(2 120^2), I^3 (two classes); and 2I x C3, 2I
# on the icosians and w on a second E8 (one class).
  rec(name:="group_mass_case Ico2 2I 1/28800", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_Ico2.txt", "GeneratorsFile=isom_Ico2_2I.txt"], field:="mass", value:="1/28800"),
  rec(name:="group_mass_case Ico3 2I 67/72576000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_Ico3.txt", "GeneratorsFile=isom_Ico3_2I.txt"], field:="mass", value:="67/72576000"),
# C5 by the Coxeter element on A4^k: Hermitian lattices over Q(zeta_5)
# whose form has a denominator at the prime over 5 (a Jordan block of
# negative scale there); the masses are those of Hecke.jl, and the even
# ranks were wrong before the unit of such a block was normalized.
  rec(name:="group_mass_case A4x2 C5 1/200", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A4x2.txt", "GeneratorsFile=isom_A4x2_C5.txt"], field:="mass", value:="1/200"),
  rec(name:="group_mass_case A4x3 C5 1/6000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A4x3.txt", "GeneratorsFile=isom_A4x3_C5.txt"], field:="mass", value:="1/6000"),
  rec(name:="group_mass_case A4x4 C5 13/720000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A4x4.txt", "GeneratorsFile=isom_A4x4_C5.txt"], field:="mass", value:="13/720000"),
# Albert type II: SmallGroup(48, 15) = (C3 x D8) : C2 on the component of
# its rational character of degree 4 with indicator +1 and Schur index 2
# (End_G = M_2(D), D the quaternion algebra over Q ramified at 2 and 3,
# indefinite) in Z[G] with the standard form: the mass of such a component
# was first reported unsupported; it is now computed (rank two, below).
# Albert type II of rank one over D: the same character on a lattice of
# rank 8 (L = A2^4 with two G-structures, E = Q(sqrt(-6)) and Q(sqrt(-3))
# for the skew-adjoint mu of End_G = D) and on G-sublattices of index p^4
# (p = 5 split in E, 13 inert, 2 ramified in D): the masses closed by
# GENUS_EnumerateIsometry, with no further class at six more primes, the
# two masses on A2^4 being also those of the Hom count over its genus.
  rec(name:="G48_15_loop A2x4w6 1/2", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_A2x4w6.txt", "GeneratorsFile=isom_G48_15_A2x4w6_G.txt"], field:="mass", value:="1/2"),
  rec(name:="G48_15_loop A2x4w3 1/6", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_A2x4w3.txt", "GeneratorsFile=isom_G48_15_A2x4w3_G.txt"], field:="mass", value:="1/6"),
  rec(name:="G48_15_loop A2x4s5 1", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_A2x4s5.txt", "GeneratorsFile=isom_G48_15_A2x4s5_G.txt"], field:="mass", value:="1"),
  rec(name:="G48_15_loop A2x4s5b 1/2", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_A2x4s5b.txt", "GeneratorsFile=isom_G48_15_A2x4s5b_G.txt"], field:="mass", value:="1/2"),
  rec(name:="G48_15_loop A2x4s13 7/2", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_A2x4s13.txt", "GeneratorsFile=isom_G48_15_A2x4s13_G.txt"], field:="mass", value:="7/2"),
  rec(name:="G48_15_loop A2x4s2 1/2", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_A2x4s2.txt", "GeneratorsFile=isom_G48_15_A2x4s2_G.txt"], field:="mass", value:="1/2"),
# Rank one over the centre K = Q(sqrt 5): SmallGroup(80, 15) by chi_16 +
# chi_17 (Schur index 2 over K) on a minimal left ideal of Z[G], and on a
# G-sublattice of index 3^8 (3 inert in K, index 5 of the stabilizer in
# the torus of E = K(mu), abelian of conductor 80): closed by
# GENUS_EnumerateIsometry (1 and 5 classes).
  rec(name:="G80_loop G80_15 G80_15_G 1/2", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G80_15.txt", "GeneratorsFile=isom_G80_15_G.txt"], field:="mass", value:="1/2"),
  rec(name:="G80_loop G80_15_s3 G80_15_s3_G 5/2", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G80_15_s3.txt", "GeneratorsFile=isom_G80_15_s3_G.txt"], field:="mass", value:="5/2"),
# A complex character of Schur index 2: SmallGroup(48, 1) by chi_19 (End_G
# a quaternion division algebra over a quartic CM center), U(D, tau) an
# inner form of U_2 over K^+, by the Tamagawa number, on a G-sublattice of
# index 2 of a minimal left ideal of Z[G] (mass 1/16), and on the ideal
# itself (mass 1/48). Each genus is one class, closed by
# GENUS_EnumerateIsometry, nothing more at six primes.
  rec(name:="G48_1_loop G48_1_s2 G48_1_s2_G 1/16", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_1_s2.txt", "GeneratorsFile=isom_G48_1_s2_G.txt"], field:="mass", value:="1/16"),
  rec(name:="G48_1_loop G48_1 G48_1_G 1/48", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_1.txt", "GeneratorsFile=isom_G48_1_G.txt"], field:="mass", value:="1/48"),
# Rank two over D, by the Tamagawa number of the inner form of SO_4: the
# component of Z[G] (rank 16, discriminant field Q x Q), the sums of two
# of the lattices of rank 8 above (Q(sqrt 2) for E = Q(sqrt(-3)) and
# Q(sqrt(-6))), and one with the index-5^4 lattice (local factor at 5).
# Closed by GENUS_EnumerateIsometry (34 classes for the last), with no
# further class at six more primes for those closed by their seed.
  rec(name:="G48_15_rank2_loop G 1/48", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15.txt", "GeneratorsFile=isom_G48_15_G.txt"], field:="mass", value:="1/48"),
  rec(name:="G48_15_rank2_loop R2w3w6_G 1/12", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_R2w3w6.txt", "GeneratorsFile=isom_G48_15_R2w3w6_G.txt"], field:="mass", value:="1/12"),
  rec(name:="G48_15_rank2_loop R2w6w6_G 1/4", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_R2w6w6.txt", "GeneratorsFile=isom_G48_15_R2w6w6_G.txt"], field:="mass", value:="1/4"),
  rec(name:="G48_15_rank2_loop R2w3w3_G 1/72", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_R2w3w3.txt", "GeneratorsFile=isom_G48_15_R2w3w3_G.txt"], field:="mass", value:="1/72"),
  rec(name:="G48_15_rank2_loop R2w6s5_G 15", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_G48_15_R2w6s5.txt", "GeneratorsFile=isom_G48_15_R2w6s5_G.txt"], field:="mass", value:="15"),
  rec(name:="group_mass_case IcoE8w G 1/18662400", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_IcoE8w.txt", "GeneratorsFile=isom_IcoE8w_G.txt"], field:="mass", value:="1/18662400"),
# The brute-force check for the groups <g, tau>, tau in C_{O(L)}(g); the
# ratios are integers but not 1, as (g, tau) and (g, g tau) generate the
# same group.
  rec(name:="group_check_case D4 D4_inv1", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "check_kind=centralizer", "GramFile=isom_D4.txt", "GeneratorsFile=isom_D4_inv1.txt"], ratio_one:=false),
  rec(name:="group_check_case D4 D4_w01", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "check_kind=centralizer", "GramFile=isom_D4.txt", "GeneratorsFile=isom_D4_w01.txt"], ratio_one:=false),
  rec(name:="group_check_case D5 D5_inv2", kind:="check", prog:="GENUS_IsometryMass", kvs:=["mode=check", "check_kind=centralizer", "GramFile=isom_D5.txt", "GeneratorsFile=isom_D5_inv2.txt"], ratio_one:=false),
# Masses from the literature (Hermitian ranks 4 to 15): the unimodular
# Hermitian Z[w]-lattices of ranks 14 and 15 (Abdukhalikov-Scharlau, M_14 and
# M_15); the even unimodular lattices with a structure over Z[w] or Z[i] of
# ranks 8, 16, 24 (Hentschel-Krieg-Nebe, Theorem 2); index 4 sublattices of
# the sqrt(-3)-modular ones at the inert prime 2 (Dummigan-Schoennenbeck,
# the sum of 1/|Aut| over their 25 classes)
  rec(name:="mass_case lit_A2x14 lit_w_A2x14 689532652191539/53623657120923648000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_lit_A2x14.txt", "GeneratorsFile=isom_lit_w_A2x14.txt"], field:="mass", value:="689532652191539/53623657120923648000", proved:=true),
  rec(name:="mass_case lit_A2x15 lit_w_A2x15 4366489808207046403/965225828176625664000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_lit_A2x15.txt", "GeneratorsFile=isom_lit_w_A2x15.txt"], field:="mass", value:="4366489808207046403/965225828176625664000", proved:=true),
  rec(name:="mass_case lit_E8x1 lit_w_E8x1 1/155520", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_lit_E8x1.txt", "GeneratorsFile=isom_lit_w_E8x1.txt"], field:="mass", value:="1/155520", proved:=true),
  rec(name:="mass_case lit_E8x2 lit_w_E8x2 1/48372940800", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_lit_E8x2.txt", "GeneratorsFile=isom_lit_w_E8x2.txt"], field:="mass", value:="1/48372940800", proved:=true),
  rec(name:="mass_case lit_E8x3 lit_w_E8x3 1032508093/67774344416722944000", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_lit_E8x3.txt", "GeneratorsFile=isom_lit_w_E8x3.txt"], field:="mass", value:="1032508093/67774344416722944000", proved:=true),
  rec(name:="mass_case lit_E8x1 lit_i_E8x1 1/46080", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_lit_E8x1.txt", "GeneratorsFile=isom_lit_i_E8x1.txt"], field:="mass", value:="1/46080", proved:=true),
  rec(name:="mass_case lit_E8x2 lit_i_E8x2 61/35672555520", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_lit_E8x2.txt", "GeneratorsFile=isom_lit_i_E8x2.txt"], field:="mass", value:="61/35672555520", proved:=true),
  rec(name:="mass_case lit_E8x3 lit_i_E8x3 589874455867/1974522179663953920", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_lit_E8x3.txt", "GeneratorsFile=isom_lit_i_E8x3.txt"], field:="mass", value:="589874455867/1974522179663953920", proved:=true),
  rec(name:="mass_case lit_Ls lit_w_Ls 705203027519/49651534371225600", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_lit_Ls.txt", "GeneratorsFile=isom_lit_w_Ls.txt"], field:="mass", value:="705203027519/49651534371225600", proved:=true),
# A lattice over any number field with involution (field = order, the
# description file cm_tag.txt, MassOfOrderLattice): the masses must be
# those of the other formulas, which the SANITY build computes too and
# compares (Conway-Sloane over Z, the abelian characters with n > 0):
# <1, 1, 1, 2> over Z (1/96), <1, 1, 1, 3> over Q(sqrt 5) with its local
# factors (1/40), <1, 1, 1, 2> over the cubic field of discriminant 229,
# not abelian (661/48, closed by RunQuadraticEnumeration.sh), and the
# Hermitian I_2 over Z[i], one class with |Aut| = 32.
  rec(name:="order_mass_case d1d1112 mass return rec(mass:=1/96, origin:=\"totally real field\");", kind:="text", prog:="GENUS_ComponentMass", kvs:=["field=order", "output=mass", "LatticeFile=cm_d1d1112.txt"], value:="return rec(mass:=1/96, origin:=\"totally real field\");"),
  rec(name:="order_mass_case d1d1112 local_factors return rec(mass:=1/96, origin:=\"totally real field\", local_mass:=1/2, factors:=[[2, 1/2]]);", kind:="text", prog:="GENUS_ComponentMass", kvs:=["field=order", "output=local_factors", "LatticeFile=cm_d1d1112.txt"], value:="return rec(mass:=1/96, origin:=\"totally real field\", local_mass:=1/2, factors:=[[2, 1/2]]);"),
  rec(name:="order_mass_case s5d1113 local_factors return rec(mass:=1/40, origin:=\"abelian field\", local_mass:=1/4, factors:=[[2, 1/2], [3, 1/2], [5, 1]]); n=5 H=1", kind:="text", prog:="GENUS_ComponentMass", kvs:=["field=order", "output=local_factors", "LatticeFile=cm_s5d1113.txt", "n=5", "H=1"], value:="return rec(mass:=1/40, origin:=\"abelian field\", local_mass:=1/4, factors:=[[2, 1/2], [3, 1/2], [5, 1]]);"),
  rec(name:="order_mass_case s5d1113 mass return rec(mass:=1/40, origin:=\"totally real field\");", kind:="text", prog:="GENUS_ComponentMass", kvs:=["field=order", "output=mass", "LatticeFile=cm_s5d1113.txt"], value:="return rec(mass:=1/40, origin:=\"totally real field\");"),
  rec(name:="order_mass_case d3d1112 local_factors return rec(mass:=661/48, origin:=\"totally real field\", local_mass:=1/4, factors:=[[2, 1/4], [229, 1]]);", kind:="text", prog:="GENUS_ComponentMass", kvs:=["field=order", "output=local_factors", "LatticeFile=cm_d3d1112.txt"], value:="return rec(mass:=661/48, origin:=\"totally real field\", local_mass:=1/4, factors:=[[2, 1/4], [229, 1]]);"),
  rec(name:="order_mass_case gI2 mass return rec(mass:=1/32, origin:=\"exact, abelian field\"); n=4 H=1", kind:="text", prog:="GENUS_ComponentMass", kvs:=["field=order", "output=mass", "LatticeFile=cm_gI2.txt", "n=4", "H=1"], value:="return rec(mass:=1/32, origin:=\"exact, abelian field\");"),
  rec(name:="order_mass_case gI2 mass return rec(mass:=1/32, origin:=\"standard mass from numerical L-values\");", kind:="text", prog:="GENUS_ComponentMass", kvs:=["field=order", "output=mass", "LatticeFile=cm_gI2.txt"], value:="return rec(mass:=1/32, origin:=\"standard mass from numerical L-values\");"),
# The fallbacks of the image of O(X_p) (local_image, MassLocalImage.h),
# forced on small cases that the default method computes from the
# generators: the image listed (LocalOrthogonalImage, LocalStabilizerImage),
# the listing of the pi-adic image (LocalImagePiAdic), or the bounds of the
# multiplicity factor first (LocalReflections, ModuleSubgroupOrbitSize).
# The same mass, or, beyond the bounds of the listing ("open"),
# local_correction_open with the mass without the local factors. The cases
# are the calls that add the most lines to the coverage of the default ones.
  rec(name:="image_method_case bounds E8E8_16 S3diag2 143/1203948748800", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E8E8_16.txt", "GeneratorsFile=isom_E8E8_16_S3diag2.txt", "local_image=bounds"], field:="mass", value:="143/1203948748800"),
  rec(name:="image_method_case bounds E6diag A2diag 1/12", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E6diag.txt", "GeneratorsFile=isom_E6diag_A2diag.txt", "local_image=bounds"], field:="mass", value:="1/12"),
  rec(name:="image_method_case listing E6diag A2diag 1/12", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_E6diag.txt", "GeneratorsFile=isom_E6diag_A2diag.txt", "local_image=listing"], field:="mass", value:="1/12"),
  rec(name:="image_method_case listing qD4Ideal QS 1/6", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_qD4Ideal.txt", "GeneratorsFile=isom_qD4Ideal_QS.txt", "local_image=listing"], field:="mass", value:="1/6"),
  rec(name:="image_method_case listing A10x2 F55 5/24", kind:="field", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A10x2.txt", "GeneratorsFile=isom_A10x2_F55.txt", "local_image=listing"], field:="mass", value:="5/24"),
  rec(name:="image_method_case listing A6x3 F21 1/42 open", kind:="open", prog:="GENUS_IsometryMass", kvs:=["GramFile=isom_A6x3.txt", "GeneratorsFile=isom_A6x3_F21.txt", "local_image=listing"], value:="1/42")
];
