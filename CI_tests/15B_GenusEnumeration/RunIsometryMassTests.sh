#!/bin/bash
# The mass of the genus of a lattice with an isometry (GENUS_IsometryMass).
#
# First, masses known by hand: A1+A1 with the swap (1/4), E8 with -1
# (1/|W(E8)|) and with a root reflection (1/(2 |W(E7)|)), and E8 with
# products of two and three orthogonal reflections, whose glue factors are
# 2 and 6 (the centralizers W(A1^2) x W(D6) extended by the swap, and so
# on).
#
# Then the check mode, independent of the glue computation: on a lattice
# whose genus has one class, the elements of O(L) of the characteristic
# polynomial of g are grouped by the mass of their pair, and for each group
# the count divided by |O(L)| times the mass must be an integer, the number
# of genera of pairs in it. The involutions of A2+A2, D4 and D5 give glue
# factors 2, 3 and 6; the elements of order 3, 4 and 6 of A2, D4 and E6
# have Hermitian components of rank one over Z[zeta_3] or Z[i], of mass
# 1/6 or 1/4, glued to orthogonal ones.
set -e
. ./MassPrograms.sh
. ./Tiers.sh
ci_tier_begin isometry_mass
MAXORD=../../src_genera/GENUS_MaximalOrder

# The maximal orders (MaximalOrders.h) of the orders Z[x] / (f): the
# discriminant of the field
while read -r f disc; do
    [ -z "$f" ] && continue
    ci_skip maximal_order "$f" && continue
    out=$($MAXORD $f 2>/dev/null)
    if [ "${out##* }" != "$disc" ]; then
        echo "ERROR: the maximal order of Z[x] / ($f) gave '$out', expected $disc" >&2
        exit 1
    fi
done < <(grep -v '^#' maximal_order_tests.txt)
echo "--- the maximal orders of $(grep -vc '^#' maximal_order_tests.txt) orders have the discriminants of their fields ---"

mass_case() {
    ci_skip mass_case "$@" && return 0
    lat=$1
    isom=$2
    expected=$3
    echo "--- mass of ($lat, $isom), expecting $expected ---"
    out=$(isometry_mass GramFile=isom_${lat}.txt GeneratorsFile=isom_${isom}.txt 2>/dev/null)
    mass=$(echo "$out" | sed -n 's/^  mass:=\(.*\));$/\1/p')
    echo "mass = $mass"
    if [ "$mass" != "$expected" ]; then
        echo "ERROR: ($lat, $isom) gave the mass $mass, expected $expected" >&2
        exit 1
    fi
    # a proved mass: no flag raised, no partial mass
    if echo "$out" | grep -q -E ':=true|mass_without_local_factors'; then
        echo "ERROR: ($lat, $isom) has a flag raised or a partial mass" >&2
        exit 1
    fi
}

check_case() {
    ci_skip check_case "$@" && return 0
    lat=$1
    isom=$2
    echo "--- check of ($lat, $isom) ---"
    out=$(isometry_mass mode=check GramFile=isom_${lat}.txt \
              GeneratorsFile=isom_${isom}.txt 2>/dev/null)
    echo "$out"
    if ! echo "$out" | grep -q "^check: every ratio is an integer$"; then
        echo "ERROR: the check of ($lat, $isom) failed" >&2
        exit 1
    fi
    if echo "$out" | grep "^count=" | grep -v -q " ratio=1 "; then
        echo "ERROR: the check of ($lat, $isom) has a ratio other than 1" >&2
        exit 1
    fi
}

mass_case A1A1 swap 1/4
mass_case E8 minusI 1/696729600
mass_case E8 refl 1/5806080
mass_case E8 E8_inv2 1/184320
mass_case E8 E8_inv3 1/18432
# E8+E8 with the exchange of the factors: the glue is the graph of an
# anti-isometry between two copies of the discriminant form of E8(2), the
# plus type quadratic space of dimension 8 over F_2, so the glue factor is
# |O+_8(2)| = 348364800, beyond the listing and computed by the graph
# automorphism groups; the mass is 1/(2 |W(E8)|), that of the single pair.
mass_case E8E8_16 swap16 1/1393459200

check_case A2A2 A2A2_inv2
check_case D4 D4_inv1
check_case D4 D4_inv2
check_case D5 D5_inv2
check_case A2 A2_w01
check_case D4 D4_w01
check_case D4 D4_w012
check_case D4 D4_w0123
check_case E6 E6_w01

# The same check on glued
# Hermitian components of rank two, where the image of the local unitary
# group is taken to be all the equivariant isometries of the discriminant
# form (Question 6 of the paper): an element of order 4 of D5 (Z[i] in
# rank 2, glued to the fixed line) and one of order 6 of E6 (Z[zeta_3] in
# rank 2 glued to Z[zeta_6] in rank 1).
check_case D5 D5_g5
check_case E6 E6_g24

# Question 6 decided: the image of the local centralizer on the
# discriminant modules of the glued Hermitian components is computed, by
# lifting the solutions of g A g^T = A in the commutant (or by -1 and sigma
# when they already generate all the equivariant isometries), and found
# to be all of them. Here for D5_g5 and E6_g24, and for the isometry of
# order 19 of the determinant-30 genus (rank 19, glue Z/19).
image_case() {
    ci_skip image_case "$@" && return 0
    lat=$1
    isom=$2
    expected=$3
    echo "--- image of the local group for ($lat, $isom), expecting mass $expected ---"
    out=$(isometry_mass GramFile=isom_${lat}.txt GeneratorsFile=isom_${isom}.txt 2>/dev/null)
    mass=$(echo "$out" | sed -n 's/^  mass:=\(.*\));$/\1/p')
    assumed=$(echo "$out" | sed -n 's/^  image_assumed:=\(.*\),$/\1/p')
    echo "mass = $mass, image_assumed = $assumed"
    if [ "$mass" != "$expected" ] || [ "$assumed" != "false" ]; then
        echo "ERROR: ($lat, $isom) gave mass $mass, image_assumed $assumed" >&2
        exit 1
    fi
}
image_case D5 D5_g5 1/64
image_case E6 E6_g24 1/144
image_case det30_L557 det30_g19 1/38

# The masses of the Hermitian lattices of rank one over Q(zeta_d), h^- / w,
# and standard masses, checked against Hecke.jl: a prime (relative class
# number 695 for 47), a power of 2 (the dyadic prime), composite d (no
# ramified prime) and rank two.
herm_case() {
    ci_skip herm_case "$@" && return 0
    d=$1
    m=$2
    key=$3
    expected=$4
    out=$(component_mass field=cyclotomic n=$d rank=$m 2>/dev/null)
    val=$(echo "$out" | sed -n "s/.*${key}:=\([0-9/]*\).*/\1/p")
    echo "--- hermitian d=$d m=$m $key=$val (expecting $expected) ---"
    if [ "$val" != "$expected" ]; then
        echo "ERROR: hermitian d=$d m=$m gave $key=$val" >&2
        exit 1
    fi
}
# Hermitian lattices of higher rank, as trace lattices with the action of
# zeta_d (from Hecke.jl's trace_lattice_with_isometry), with the masses of
# Hecke.jl: Q(zeta_12) in rank 3, Q(zeta_15) in rank 2 with a prime near
# 9.3 10^10 in the determinant, and the ramified prime of Q(zeta_7) and
# Q(zeta_9) in rank 2.
herm_lattice_case() {
    ci_skip herm_lattice_case "$@" && return 0
    name=$1
    d=$2
    expected=$3
    out=$(isometry_mass GramFile=herm_${name}_gram.txt GeneratorsFile=herm_${name}_isom.txt \
              2>/dev/null)
    val=$(echo "$out" | grep "rec(d:=$d," | sed -n 's/.*mass:=\([0-9/]*\).*/\1/p')
    echo "--- Hermitian lattice $name over Q(zeta_$d): mass=$val (expecting $expected) ---"
    if [ "$val" != "$expected" ]; then
        echo "ERROR: the Hermitian lattice $name gave the mass $val" >&2
        exit 1
    fi
}
herm_lattice_case cases7 12 52486783453/384
herm_lattice_case cases12 15 1244881/900
herm_lattice_case ram11 7 691590/49
herm_lattice_case ram15 9 1200500/81
# the dyadic ramified prime: of Q(zeta_8) for a lattice maximal there, of
# Q(i) in rank 3 and of Q(zeta_16) for lattices that are not (the chain
# method with Kirschmer's local isometry test)
herm_lattice_case dy21 8 1741/96
herm_lattice_case dy10 4 1333/16
herm_lattice_case dy37 16 28824005/32
# Hermitian lattices over abelian CM fields that are not cyclotomic,
# given by the trace Gram matrix and the actions of a Z-basis of O_E, the
# field as the subfield of Q(zeta_n) fixed by H, with the masses of
# Hecke.jl: Q(sqrt -7), Q(sqrt -15) (odd ramified primes), Q(sqrt -2) and
# Q(sqrt -6) (the dyadic ramified prime, with relative different exponent
# 3), Q(i, sqrt 5) (dyadic, residue field F_4), and Q(sqrt 5, sqrt -7),
# where 2 is a common index divisor.
hab_case() {
    ci_skip hab_case "$@" && return 0
    tag=$1
    n=$2
    H=$3
    expected=$4
    out=$(component_mass field=abelian_cm output=mass GramFile=hab_${tag}_gram.txt \
              OmegaFile=hab_${tag}_omega.txt n=$n H=$H \
              2>/dev/null)
    val=$(echo "$out" | sed -n 's/return rec(mass:=\(.*\));/\1/p')
    echo "--- Hermitian lattice $tag over the subfield of Q(zeta_$n): mass=$val (expecting $expected) ---"
    if [ "$val" != "$expected" ]; then
        echo "ERROR: the Hermitian lattice $tag gave the mass $val" >&2
        exit 1
    fi
}
hab_case q7r3 7 1,2,4 4802/3
hab_case q15r3 15 1,2,4,8 426720
hab_case s5m7r2 35 1,4,9,11,16,29 25
hab_case s5m7r3 35 1,4,9,11,16,29 257985
hab_case q2r3 8 1,3 564375/32
hab_case q6r2 24 1,5,7,11 16
hab_case i5r2 20 1,9 300
# ramified primes of K that are not alone over q: 11, 3 and 19 split in
# K and ramify in E, and 2 splits in Q(sqrt 17) and ramifies in E
hab_case s5m11 55 4 5/12
hab_case s13m3 39 4 5/9
hab_case s17m1 68 9 3/4
hab_case s17m2 136 9,19 1950
hab_case s5m19 95 4 500
# the cyclic quartic CM field of conductor 13 (13 totally ramified, so
# that a form with a denominator at the prime over 13 still has an integral
# trace form): O_E^m with the form lambda I, lambda = 1 and lambda =
# (13 + sqrt 13) / 26 (a Jordan block of scale -2), masses of Hecke.jl
hab_case c13one2 13 1,3,9 7/24
hab_case c13neg2 13 1,3,9 7/24
hab_case c13neg3 13 1,3,9 111/208
# E = K(i), K the cyclic cubic field of conductor 31: 2 splits in K and
# its three primes ramify in E, and 2 is a common index divisor of O_E (a
# generator for each prime over 2), masses of Hecke.jl
hab_case c31i_one1 124 89 1/4
hab_case c31i_one2 124 89 63/8
# The local masses (the products of the local factors) of quadratic
# lattices over totally real abelian fields, as given by Hecke.jl
# (local_mass): odd primes ramified or split, the dyadic primes unramified
# (Cho) and ramified (maximal, modular, chain) over 2.
quad_case() {
    ci_skip quad_case "$@" && return 0
    tag=$1
    n=$2
    H=$3
    expected=$4
    out=$(component_mass field=abelian_real output=local_factors \
              GramFile=quad_${tag}_gram.txt OmegaFile=quad_${tag}_omega.txt n=$n H=$H \
              2>/dev/null)
    val=$(echo "$out" | sed -n 's/.*local_mass:=\([^,]*\),.*/\1/p')
    echo "--- quadratic lattice $tag over a real subfield of Q(zeta_$n): local mass=$val (expecting $expected) ---"
    if [ "$val" != "$expected" ]; then
        echo "ERROR: the quadratic lattice $tag gave the local mass $val" >&2
        exit 1
    fi
}
quad_case s5m2 5 1 9/2
quad_case z7pm4 7 1 1183
quad_case z15pm4 15 1 19113046875/2
quad_case z9pm3 9 1 567
quad_case s2m4 8 7 8760960
quad_case s3m4 12 11 6417840
quad_case s2s5m4 40 9,31 74880000000
quad_case z16pm4 16 1 5164032
quad_case z24pm4 24 1 503884800
quad_case z32pm3 32 1 9375024
quad_case s6m2 24 5,19 1/4
quad_case s7m3 28 3,9 155370096
quad_case s6m2b 24 5,19 1/8
# 2 splits completely in Q(sqrt 17, sqrt 41) and Q(sqrt 17, sqrt 33): a
# common index divisor, the idempotents refined from several elements
quad_case s17s41m2 697 2,21 1
quad_case s17s41m3 697 2,21 27720225/16
quad_case s17s33m2 561 2,25 1/16
quad_case s17s33m3 561 2,25 3645/16
# The masses of quadratic lattices over totally real abelian fields, as
# given by Hecke.jl (mass), with E = K(sqrt D) for the even ranks.
quadmass_case() {
    ci_skip quadmass_case "$@" && return 0
    tag=$1
    n=$2
    H=$3
    expected=$4
    out=$(component_mass field=abelian_real output=local_factors \
              GramFile=quadm_${tag}_gram.txt OmegaFile=quadm_${tag}_omega.txt n=$n H=$H \
              2>/dev/null)
    val=$(echo "$out" | sed -n 's/return rec(mass:=\([^,]*\),.*/\1/p')
    echo "--- quadratic lattice $tag over a real subfield of Q(zeta_$n): mass=$val (expecting $expected) ---"
    if [ "$val" != "$expected" ]; then
        echo "ERROR: the quadratic lattice $tag gave the mass $val" >&2
        exit 1
    fi
}
quadmass_case s5m2 5 1 1
quadmass_case s2m2 8 7 45/4
quadmass_case s3m2 12 11 36
quadmass_case z7pm2 7 1 7/4
quadmass_case z9pm2 9 1 21/4
quadmass_case z15pm2 15 1 75/4
quadmass_case z16pm2 16 1 1/8
quadmass_case s5m3 5 1 15925/4
quadmass_case z7pm3 7 1 245245/12
quadmass_case z16pm3 16 1 5197365/16
# E = K(sqrt d) abelian but not K(sqrt D): Q(zeta_5) and Q(zeta_20)^+ over
# Q(sqrt 5), Q(zeta_16)^+ and the cyclic quartic CM field of Q(zeta_16)
# over Q(sqrt 2), found from the automorphisms of K and the split primes
quadmass_case s5abm2 5 1 1/4
quadmass_case s5abm4 5 1 205/32
quadmass_case s2abm2 8 7 1/4
quadmass_case s2abm4 8 7 205/192
# Over Q (the real subfield of Q(zeta_5) fixed by <2, -1>): diag(3, 54) and
# diag(5, 250), two Jordan blocks of odd scale at 3 and at 5, whose unit
# parts enter the discriminant class of the space. The masses are those of
# the class counts, sum 1/|O(L)| over the binary forms of the genus up to
# GL_2(Z): {diag(1, 18)} and {diag(1, 50), [[6, 2], [2, 9]]}, scaled.
quadmass_case q3x54 5 2 1/4
quadmass_case q5x250 5 2 3/4
# E not abelian: L(1 - r, chi_{E/K}) numerically (MassQuadraticHeckeL.h), the
# mass made exact by the Minkowski multiple, as Hecke.jl does
quadmass_case s13nabm2 13 4 99/4
quadmass_case z15pnabm2 15 1 1/2
# A common index divisor with primes of residue degree 2: 2 in
# Q(sqrt 5, sqrt 17) and Q(sqrt 13, sqrt 17), each prime of K over 2 with
# its own generator
quadmass_case s5s17m3 85 1,4,9,16,19,21,26,36,49,59,64,66,69,76,81,84 3375/2
quadmass_case s13s17m2 221 1,4,9,16,25,30,35,36,38,42,43,49,53,55,64,66,69,77,81,87,94,100,101,103,118,120,121,127,134,140,144,152,155,157,166,168,172,178,179,183,185,186,191,196,205,212,217,220 5
# A common index divisor ramified in K: 2 in Q(sqrt 3) K_31, K_31 the cubic
# field of conductor 31, three primes over 2 with e = 2 and f = 1
quadmass_case s3c31m2 372 1,23,35,47,61,85,95,97,109,157,215,263,275,277,287,311,325,337,349,371 3
# Binary lattices unimodular at a ramified dyadic prime, case a < b = e <=
# c/2 of Kirschmer's Thm 4.4.6 (Hecke.jl tests b == 2 && c == 2e, which is
# wrong unless e = 2, q = 2). The masses are the sums of 1/#O over the
# classes of the genus listed by Hecke.jl from the ideal classes of
# K(sqrt -det) without using the mass (Hecke.jl's mass gives 1/2, 1/12 and
# 1/2): <1,7> over Q(sqrt 2, sqrt 5) (e = 2, q = 4, c infinite), <1,3> and
# <1,7> over Q(zeta_16)^+ (e = 4, c = 8 and c infinite)
quadmass_case s2s5dy17m2 40 9,31 3/2
quadmass_case z16pdy13m2 16 1 1/2
quadmass_case z16pdy17m2 16 1 1
# Even rank 2r >= 4, unimodular at a ramified dyadic prime with a + b odd, b <
# e and c = 2e, where the table of Kirschmer's Thm 4.4.10 (and Hecke.jl) is
# wrong. Over Q(sqrt 2), [2 + s, 1; 1, 4 - 2 s] + <1,1,1,1>, s = sqrt 2, type
# (IIIb), e - b = 1: the 22 classes found by the neighbors in Hecke.jl without
# using the mass have the sum of 1/#O 253/768 (the table gives 253/2304).
# Over Q(zeta_16)^+, e - b = 2, types (IIIa) and (IIIb): the factor 240 at 2
# of the chain of overlattices (the table gives 600 and 96, so the masses
# 58975/8 and 2359/2)
quadmass_case s2dy3bm6 8 7 253/768
quadmass_case z16pdy3am4 16 1 11795/4
quadmass_case z16pdy3bm4 16 1 11795/4
# The same with b = e and a + e < c < 2e, the other row of that table that is
# wrong (the proof is in MassAbelianQuadraticLocal.h). Over Q(zeta_16)^+, e =
# 4, a = 1, c = 7, s = zeta + 1/zeta, [2 + s, 1; 1, 2 s^2] + [2, 1; 1, k]: k = 4
# of type (IIIa) and k = 2 of type (IIIb), of factors 6 and 2 at 2 (the table
# gives 8 for both, so the masses 11125/3 and 365/8)
quadmass_case z16pdybem4a 16 1 11125/4
quadmass_case z16pdybem4b 16 1 365/32
# The same with the other methods for the L-values: lvalue=double (every
# term in double precision) and lvalue=arb (the integer certified by Arb),
# the latter skipped when the programs are built without flint
# (make ENABLE_FLINT_SUPPORT=1)
quadmass_method_case() {
    ci_skip quadmass_method_case "$@" && return 0
    method=$1
    tag=$2
    n=$3
    H=$4
    expected=$5
    # without flint, lvalue=arb stops with an error, hence the || true; the
    # stderr is kept apart: "return rec(mass:=" is printed before the mass is
    # computed, and a message of the computation would come in between
    err=$(mktemp)
    out=$(component_mass field=abelian_real output=local_factors \
              GramFile=quadm_${tag}_gram.txt OmegaFile=quadm_${tag}_omega.txt n=$n H=$H \
              lvalue=$method 2>"$err" || true)
    no_flint=$(grep -c "built without flint" "$err" || true)
    rm -f "$err"
    if [ "$no_flint" != 0 ]; then
        echo "--- quadratic lattice $tag with $method: skipped, no flint ---"
        return
    fi
    val=$(echo "$out" | sed -n 's/return rec(mass:=\([^,]*\),.*/\1/p')
    echo "--- quadratic lattice $tag with $method: mass=$val (expecting $expected) ---"
    if [ "$val" != "$expected" ]; then
        echo "ERROR: the quadratic lattice $tag gave with $method the mass $val" >&2
        exit 1
    fi
}
quadmass_method_case double s13nabm2 13 4 99/4
quadmass_method_case double z15pnabm2 15 1 1/2
quadmass_method_case arb s13nabm2 13 4 99/4
quadmass_method_case arb z15pnabm2 15 1 1/2
herm_case 47 1 mass 695/94
herm_case 19 1 mass 1/38
herm_case 16 1 mass 1/16
herm_case 12 1 mass 1/12
herm_case 39 1 mass 1/39
herm_case 3 2 standard_mass 1/72
herm_case 16 2 standard_mass 5/768

# Finite abelian groups (several commuting generators), the components being
# the Galois orbits of characters: on E8+E8, <-1, r> has the mass of the
# root reflection r alone; two orthogonal reflections (in one summand or in
# both, the same genus of pairs), an element of order 3 times a commuting
# reflection, and two orthogonal reflections of the genus of determinant
# 25. The masses are those closed by GENUS_EnumerateIsometry from one seed.
group_mass_case() {
    ci_skip group_mass_case "$@" && return 0
    lat=$1
    gens=$2
    expected=$3
    echo "--- mass of ($lat, <$gens>), expecting $expected ---"
    out=$(isometry_mass GramFile=isom_${lat}.txt GeneratorsFile=isom_${lat}_${gens}.txt 2>/dev/null)
    mass=$(echo "$out" | sed -n 's/^  mass:=\(.*\));$/\1/p')
    echo "mass = $mass"
    if [ "$mass" != "$expected" ]; then
        echo "ERROR: ($lat, <$gens>) gave the mass $mass, expected $expected" >&2
        exit 1
    fi
}
group_mass_case E8E8_16 mIrefl 691/1156946589646848000
group_mass_case E8E8_16 klein1 42151/385648863215616000
group_mass_case E8E8_16 klein2 42151/385648863215616000
group_mass_case E8E8_16 c6 691/397303087104000
group_mass_case d25 klein 155/9216
# Non-abelian groups: W(A2) = S3 and W(A3) = S4 generated by root
# reflections of E8+E8. The reflection representations have End_G = Q and
# multiplicity one, so their masses are 1/2 and exact; both masses are
# closed by GENUS_EnumerateIsometry from one seed (2 and 3 classes).
group_mass_case E8E8_16 S3 691/20659760529408000
group_mass_case E8E8_16 S4 691/765176315904000
# In higher multiplicity the local factors [O(X_p) : Stab(L_p)] at the p
# dividing |G| enter: W(A2) acting diagonally on the A2^3 of E6 (the
# multiplicity lattice gives 1/24, the factor is 2) and on two orthogonal
# A2 of E8+E8 (glue factor 8); both masses are closed by the enumeration.
group_mass_case E6diag A2diag 1/12
# the same W(A2) on E6 + E6 and E6^3 (multiplicities 6 and 9): the image
# of O(X_3) (of order about 10^15 and 10^35) by generators, complete by
# construction (stabilizer chain modulo 3 and layers); masses closed by
# GENUS_EnumerateIsometry (2 and 9 classes of pairs)
group_mass_case E6x2 A2diag 7/1152
group_mass_case E6x3 A2diag 697/124416
# The Frobenius group F21 = C7 : C3 on seven coordinates: its faithful
# rational representation has End_G = Q(sqrt -7), a CM field that is not
# cyclotomic, so the multiplicity lattice is Hermitian over Q(sqrt -7) (of
# rank one on A6 and A8, of rank two on A6 + A6, local factor 1 at 7).
group_mass_case A6 F21 1/2
group_mass_case A8 F21 1/2
group_mass_case A6A6 F21 1/8
# F21 diagonal on A6^3 and A6^4: multiplicities 3 and 4 over Q(sqrt -7),
# the image of the unitary group at the ramified prime 7 (orders about
# 8 10^7 and 6 10^13) by the stabilizer chain modulo pi; closed by
# enumeration (2 and 3 classes of pairs)
group_mass_case A6x3 F21 1/42
group_mass_case A6x4 F21 5/1008
# A split prime of a CM center with a nontrivial factor: C4 x S5 on
# E8 (x) Z[i] = E8 + E8 (i acting by J, S5 = W(A4) diagonally on the
# A4 + A4 of E8, glued at 5): center Q(i), multiplicity 2, 5 split in
# Q(i); the pi-adic search refuses the split prime and the K-linear chain
# over Z_5 gives the image (480 elements), orbit 6. Closed by enumeration
# (2 classes). About 2.5 minutes, in FiniteGroupComponents.
group_mass_case E8i C4S5 3/16
# An inert prime of a CM center with a nontrivial factor: C3 x S5 on
# E8 (x) A2 = E8 (x) Z[zeta_3]: center Q(zeta_3), 5 inert, the image at 5
# of order 720 = |U_2(F_5)|, orbit 6. Closed by enumeration (1 class).
group_mass_case E8w C3S5 1/12
# Quaternionic components (End_G = M_r(D), D a definite quaternion
# algebra): the mass by comparison with the principal lattice O^r and the
# local volumes at the bad primes. Q8 by left multiplication on the
# Hurwitz order D4 and on D4^2 (Hashimoto-Ibukiyama, principal genus), on
# E8 as a Hurwitz lattice (the non-principal genus, (2^2 - 1)/5760), on
# the Lipschitz order 2Z^4 (a non-maximal multiplier ring); 2I on the
# icosian E8 (center Q(sqrt 5), 2^-2 zeta_K(-1)). Each genus is one class,
# which GENUS_EnumerateIsometry confirms.
group_mass_case qD4x1 Q8 1/24
group_mass_case qD4x2 Q8 1/1152
group_mass_case qE8h Q8 1/1920
group_mass_case qZ4 Q8 1/8
group_mass_case qE8ico 2I 1/120
# Two genera with several classes: Q8 on D4^4 (Hashimoto-Ibukiyama, 2
# classes) and 2I on {(x, y) in I^2 : x = y (1 + i) mod 2 I}, I the
# icosians (center Q(sqrt 5), local ratio 272 at 2, 3 classes); and Q8 on
# E8 + D4 and D4^3 (one class each).
group_mass_case qD4x4 Q8 17/39813120
group_mass_case qIcoLam 2I 17/1800
group_mass_case qE8hD4 Q8 1/46080
group_mass_case qD4x3 Q8 1/82944
group_mass_case qZ4x2 Q8 1/128
# G spanning M_2(D): Q8 x S3 on D4 (x) A2 (the Weyl action), its square,
# on {(x, y) in (D4 (x) W)^2 : x = y mod D4 (x) A2}, W the weight lattice
# of A2 scaled by 3 (3 classes), and on D4 (x) A2 + D4 (x) W (2 classes):
# X = L cap e V for a primitive idempotent e, its mass times the local
# factors [U(X_p) : Stab(L_p)] (all 1 here).
group_mass_case qD4A2 QS 1/24
group_mass_case qD4A2x2 QS 1/1152
group_mass_case qD4W2glue QS 5/64
group_mass_case qD4A2W2 QS 5/576
# a nontrivial factor: D4 (x) A2 + I (x) W, I = H (1 + i + j) + 3 H a left
# ideal of index 9 of the Hurwitz order, the orbit of L/N of length 4 at 3
group_mass_case qD4Ideal QS 1/6
# Centers other than Q(sqrt 5): the dicyclic groups Dic_n on Z[z] + Z[z] j,
# z a primitive 2n-th root of 1, center Q(z + 1/z): Q(sqrt 2), Q(sqrt 5),
# Q(sqrt 3) and the cubic Q(zeta_9)^+ and Q(zeta_7)^+ (D ramified at the
# prime over 3, resp. 7; rank one over the maximal order there, ratio 1)
group_mass_case qDic4 Dic 1/16
group_mass_case qDic5 Dic 1/20
group_mass_case qDic6 Dic 1/24
group_mass_case qDic9 Dic 1/36
group_mass_case qDic7 Dic 1/28
# Pairs (L, G) from the benchmark over DefLatDB, each a bug it found: the
# order of the primes of the enumeration (C3, a class missed at the primes
# inert in Q(zeta_3)), 64-bit overflows in the glue (C4, C2 with 33
# classes), the multiplier ring of X in K larger than the order of the
# class sums (a group of order 24), multiplicity one without a line F (a
# group of order 144).
group_mass_case bg0007c3 G 1/72
group_mass_case bg1235c4 G 1/16
group_mass_case bg0555c2 G 403/768
group_mass_case bg2129p242 G 1/6
group_mass_case bg2141p1441 G 1/24
# A center K of degree 2 whose order on X is not O_K (the mass by
# comparison with O_K X), and a search of the equivariant isometries
# stopped by its node budget (C8).
group_mass_case bg0502p192 G 1/16
group_mass_case bg0578p72 G 1/6
# groups of order 576 whose submodule F was searched over all the pairs of
# elements (minutes); the second one has a CM component of multiplicity
# one whose F is no eigenspace, found as End_G x
group_mass_case bg1577p576 G 1/8
group_mass_case bg0806p576 G 1/64
group_mass_case bg0840c8 G 1/256
# F55 = C11 : C5 diagonal on A10 + A10: center Q(sqrt -11), multiplicity 2,
# the factor at the ramified prime 11 by the pi-adic chain (an image of
# order about 3 10^4, orbit 1); the module N^#/N at 11 is beyond the old
# encoding bound. At 5 (split) the factor is always 1 for F55: rho is
# induced from C11, so Z_5[G] e_rho is maximal and L_5 = N_5. Closed by
# enumeration (2 classes).
group_mass_case A10x2 F55 5/24
group_mass_case E8E8_16 S3diag2 143/1203948748800
# The dihedral group D5 = <(12345), (25)(34)> in W(A4): End_G has the
# totally real center Q(sqrt 5), so the multiplicity lattice is quadratic
# over Q(sqrt 5). Diagonally on A4 + A4 (rank two, mass 1/8), and on two
# A4, one in each E8 of E8+E8 (glued at 5 to the fixed lattice, mass
# 13/921600, closed by GENUS_EnumerateIsometry with 2 classes).
group_mass_case A4A4 D5 1/8
group_mass_case E8E8D5 D5 13/921600
# Rank three over O_K, where the local factor at the ramified prime 5 is
# found by the pi-adic search over O_K (the solutions modulo 5 of the
# trace form are about 10^4 times too many): D5 diagonally on A4^3 (factor
# 1, the image of order 30000), and on the three A4 of E8 + A4 (factor 2,
# so the mass 1/8 is that of the seed, with a centralizer of order 8)
group_mass_case A4A4A4 D5 1/48
group_mass_case E8A4 D5 1/8
# The binary icosahedral group 2I acting diagonally on I^k, I the icosians
# as the lattice E8 (Ico^k): the quaternionic Hermitian lattice I^2 alone
# in its genus, its mass 1/(2 120^2), I^3 (two classes); and 2I x C3, 2I
# on the icosians and w on a second E8 (one class).
group_mass_case Ico2 2I 1/28800
group_mass_case Ico3 2I 67/72576000
# C5 by the Coxeter element on A4^k: Hermitian lattices over Q(zeta_5)
# whose form has a denominator at the prime over 5 (a Jordan block of
# negative scale there); the masses are those of Hecke.jl, and the even
# ranks were wrong before the unit of such a block was normalized.
group_mass_case A4x2 C5 1/200
group_mass_case A4x3 C5 1/6000
group_mass_case A4x4 C5 13/720000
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
for c in "A2x4w6 1/2" "A2x4w3 1/6" "A2x4s5 1" "A2x4s5b 1/2" "A2x4s13 7/2" \
         "A2x4s2 1/2"; do
    set -- $c
    ci_skip G48_15_loop "$@" && continue
    echo "--- mass of (G48_15 on $1), expecting $2 ---"
    out=$(isometry_mass GramFile=isom_G48_15_$1.txt GeneratorsFile=isom_G48_15_$1_G.txt 2>/dev/null)
    mass=$(echo "$out" | sed -n 's/^  mass:=\(.*\));$/\1/p')
    echo "mass = $mass"
    if [ "$mass" != "$2" ]; then
        echo "ERROR: (G48_15 on $1) gave the mass $mass, expected $2" >&2
        exit 1
    fi
done
# Rank one over the centre K = Q(sqrt 5): SmallGroup(80, 15) by chi_16 +
# chi_17 (Schur index 2 over K) on a minimal left ideal of Z[G], and on a
# G-sublattice of index 3^8 (3 inert in K, index 5 of the stabilizer in
# the torus of E = K(mu), abelian of conductor 80): closed by
# GENUS_EnumerateIsometry (1 and 5 classes).
for c in "G80_15 G80_15_G 1/2" "G80_15_s3 G80_15_s3_G 5/2"; do
    set -- $c
    ci_skip G80_loop "$@" && continue
    echo "--- mass of ($1, <G>) over Q(sqrt 5), expecting $3 ---"
    out=$(isometry_mass GramFile=isom_$1.txt GeneratorsFile=isom_$2.txt 2>/dev/null)
    mass=$(echo "$out" | sed -n 's/^  mass:=\(.*\));$/\1/p')
    echo "mass = $mass"
    if [ "$mass" != "$3" ]; then
        echo "ERROR: ($1, <G>) gave the mass $mass, expected $3" >&2
        exit 1
    fi
done
# A complex character of Schur index 2: SmallGroup(48, 1) by chi_19 (End_G
# a quaternion division algebra over a quartic CM center), U(D, tau) an
# inner form of U_2 over K^+, by the Tamagawa number, on a G-sublattice of
# index 2 of a minimal left ideal of Z[G] (mass 1/16), and on the ideal
# itself (mass 1/48). Each genus is one class, closed by
# GENUS_EnumerateIsometry, nothing more at six primes.
for c in "G48_1_s2 G48_1_s2_G 1/16" "G48_1 G48_1_G 1/48"; do
    set -- $c
    ci_skip G48_1_loop "$@" && continue
    echo "--- mass of ($1, <G>), Schur index 2 over a CM center, expecting $3 ---"
    out=$(isometry_mass GramFile=isom_$1.txt GeneratorsFile=isom_$2.txt 2>/dev/null)
    mass=$(echo "$out" | sed -n 's/^  mass:=\(.*\));$/\1/p')
    echo "mass = $mass"
    if [ "$mass" != "$3" ]; then
        echo "ERROR: ($1, <G>) gave the mass $mass, expected $3" >&2
        exit 1
    fi
done
# Rank two over D, by the Tamagawa number of the inner form of SO_4: the
# component of Z[G] (rank 16, discriminant field Q x Q), the sums of two
# of the lattices of rank 8 above (Q(sqrt 2) for E = Q(sqrt(-3)) and
# Q(sqrt(-6))), and one with the index-5^4 lattice (local factor at 5).
# Closed by GENUS_EnumerateIsometry (34 classes for the last), with no
# further class at six more primes for those closed by their seed.
for c in "G 1/48" "R2w3w6_G 1/12" "R2w6w6_G 1/4" "R2w3w3_G 1/72" \
         "R2w6s5_G 15"; do
    set -- $c
    ci_skip G48_15_rank2_loop "$@" && continue
    lat=isom_G48_15.txt
    if [ "$1" != "G" ]; then
        lat=isom_G48_15_${1%_G}.txt
    fi
    echo "--- mass of (G48_15 rank two, $1), expecting $2 ---"
    out=$(isometry_mass GramFile=$lat GeneratorsFile=isom_G48_15_$1.txt 2>/dev/null)
    mass=$(echo "$out" | sed -n 's/^  mass:=\(.*\));$/\1/p')
    echo "mass = $mass"
    if [ "$mass" != "$2" ]; then
        echo "ERROR: (G48_15 rank two, $1) gave the mass $mass, expected $2" >&2
        exit 1
    fi
done
group_mass_case IcoE8w G 1/18662400

# The brute-force check for the groups <g, tau>, tau in C_{O(L)}(g); the
# ratios are integers but not 1, as (g, tau) and (g, g tau) generate the
# same group.
group_check_case() {
    ci_skip group_check_case "$@" && return 0
    lat=$1
    isom=$2
    echo "--- group check of ($lat, $isom) ---"
    out=$(isometry_mass mode=check check_kind=centralizer GramFile=isom_${lat}.txt GeneratorsFile=isom_${isom}.txt 2>/dev/null)
    echo "$out"
    if ! echo "$out" | grep -q "^check: every ratio is an integer$"; then
        echo "ERROR: the group check of ($lat, $isom) failed" >&2
        exit 1
    fi
}
group_check_case D4 D4_inv1
group_check_case D4 D4_w01
group_check_case D5 D5_inv2

# Masses from the literature (Hermitian ranks 4 to 15): the unimodular
# Hermitian Z[w]-lattices of ranks 14 and 15 (Abdukhalikov-Scharlau, M_14 and
# M_15); the even unimodular lattices with a structure over Z[w] or Z[i] of
# ranks 8, 16, 24 (Hentschel-Krieg-Nebe, Theorem 2); index 4 sublattices of
# the sqrt(-3)-modular ones at the inert prime 2 (Dummigan-Schoennenbeck,
# the sum of 1/|Aut| over their 25 classes)
mass_case lit_A2x14 lit_w_A2x14 689532652191539/53623657120923648000
mass_case lit_A2x15 lit_w_A2x15 4366489808207046403/965225828176625664000
mass_case lit_E8x1 lit_w_E8x1 1/155520
mass_case lit_E8x2 lit_w_E8x2 1/48372940800
mass_case lit_E8x3 lit_w_E8x3 1032508093/67774344416722944000
mass_case lit_E8x1 lit_i_E8x1 1/46080
mass_case lit_E8x2 lit_i_E8x2 61/35672555520
mass_case lit_E8x3 lit_i_E8x3 589874455867/1974522179663953920
mass_case lit_Ls lit_w_Ls 705203027519/49651534371225600

# A lattice over any number field with involution (field = order, the
# description file cm_tag.txt, MassOfOrderLattice): the masses must be
# those of the other formulas, which the SANITY build computes too and
# compares (Conway-Sloane over Z, the abelian characters with n > 0):
# <1, 1, 1, 2> over Z (1/96), <1, 1, 1, 3> over Q(sqrt 5) with its local
# factors (1/40), <1, 1, 1, 2> over the cubic field of discriminant 229,
# not abelian (661/48, closed by RunQuadraticEnumeration.sh), and the
# Hermitian I_2 over Z[i], one class with |Aut| = 32.
order_mass_case() {
    ci_skip order_mass_case "$@" && return 0
    tag=$1
    output=$2
    expected=$3
    shift 3
    out=$(component_mass field=order output=$output LatticeFile=cm_${tag}.txt "$@" \
              2>/dev/null)
    echo "--- the lattice $tag ($output $*): $out ---"
    if [ "$out" != "$expected" ]; then
        echo "ERROR: the lattice $tag gave $out, expected $expected" >&2
        exit 1
    fi
}
order_mass_case d1d1112 mass 'return rec(mass:=1/96, origin:="totally real field");'
order_mass_case d1d1112 local_factors 'return rec(mass:=1/96, origin:="totally real field", local_mass:=1/2, factors:=[[2, 1/2]]);'
order_mass_case s5d1113 local_factors 'return rec(mass:=1/40, origin:="abelian field", local_mass:=1/4, factors:=[[2, 1/2], [3, 1/2], [5, 1]]);' n=5 H=1
order_mass_case s5d1113 mass 'return rec(mass:=1/40, origin:="totally real field");'
order_mass_case d3d1112 local_factors 'return rec(mass:=661/48, origin:="totally real field", local_mass:=1/4, factors:=[[2, 1/4], [229, 1]]);'
order_mass_case gI2 mass 'return rec(mass:=1/32, origin:="exact, abelian field");' n=4 H=1
order_mass_case gI2 mass 'return rec(mass:=1/32, origin:="standard mass from numerical L-values");'

echo "All isometry mass tests passed"
# The fallbacks of the image of O(X_p) (local_image, MassLocalImage.h),
# forced on small cases that the default method computes from the
# generators: the image listed (LocalOrthogonalImage, LocalStabilizerImage),
# the listing of the pi-adic image (LocalImagePiAdic), or the bounds of the
# multiplicity factor first (LocalReflections, ModuleSubgroupOrbitSize).
# The same mass, or, beyond the bounds of the listing ("open"),
# local_correction_open with the mass without the local factors. The cases
# are the calls that add the most lines to the coverage of the default ones.
image_method_case() {
    ci_skip image_method_case "$@" && return 0
    method=$1
    lat=$2
    gens=$3
    expected=$4
    kind=${5:-proved}
    echo "--- mass of ($lat, <$gens>) with local_image=$method, expecting $expected ($kind) ---"
    out=$(isometry_mass GramFile=isom_${lat}.txt GeneratorsFile=isom_${lat}_${gens}.txt \
              local_image=$method 2>/dev/null)
    if [ "$kind" = open ]; then
        mass=$(echo "$out" | sed -n 's/^  mass_without_local_factors:=\(.*\));$/\1/p')
        echo "$out" | grep -q "local_correction_open:=true" \
            || { echo "ERROR: ($lat, <$gens>) with $method is not open" >&2; exit 1; }
    else
        mass=$(echo "$out" | sed -n 's/^  mass:=\(.*\));$/\1/p')
    fi
    echo "mass = $mass"
    if [ "$mass" != "$expected" ]; then
        echo "ERROR: ($lat, <$gens>) with local_image=$method gave the mass $mass, expected $expected" >&2
        exit 1
    fi
}
image_method_case bounds E8E8_16 S3diag2 143/1203948748800
image_method_case bounds E6diag A2diag 1/12
image_method_case listing E6diag A2diag 1/12
image_method_case listing qD4Ideal QS 1/6
image_method_case listing A10x2 F55 5/24
image_method_case listing A6x3 F21 1/42 open

ci_tier_end
touch CI_CONCLUSION
