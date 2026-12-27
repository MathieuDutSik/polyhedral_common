#!/bin/bash
# Quadratic lattices over the ring of integers of a totally real abelian
# field K = Q(theta) by GENUS_QuadraticEnumerate. A case: the tag (the form
# of quade_tag.form, B = sum_k theta^k B_k), the minimal polynomial of
# theta, K as the real subfield of Q(zeta_n) fixed by <H, -1> (n and the
# generators of H), the expected class number and mass, and optionally
# the method (lines of the METHOD block; the default is the iterate
# strategy in the order of creation). These are the
# lattices quadm_tag of RunIsometryMassTests.sh, whose masses agree with
# those of Hecke.jl (an independent code, not a reference); the
# enumeration, independent of the mass formula, must be complete, the sum
# of the 1/|O(L)| reaching the mass.
set -e
. ./Tiers.sh
ci_tier_begin quadratic_enumeration
TMPD=$(mktemp -d)
trap 'rm -rf "$TMPD"' EXIT
quadenum_case() {
    ci_skip quadenum_case "$@" && return 0
    tag=$1
    poly=$2
    n=$3
    H=$4
    n_class=$5
    mass=$6
    method=${7:-}
    printf '&DATA\n FieldPolynomial = %s\n FormFile = "quade_%s.form"\n AbelianConductor = %s\n AbelianGenerators = %s\n/\n\n&METHOD\n max_prime = 100\n%s\n/\n\n&SYSTEM\n OutFile = "stdout"\n/\n' \
        "$poly" "$tag" "$n" "$H" "$method" > $TMPD/quade.nml
    out=$(../../src_genera/GENUS_QuadraticEnumerate $TMPD/quade.nml 2>&1)
    line=$(echo "$out" | grep "^GENUS_QuadraticEnumerate: [0-9]* classes")
    echo "$tag: $line"
    if [ "$line" != "GENUS_QuadraticEnumerate: $n_class classes, mass $mass of $mass, complete" ]; then
        echo "ERROR: the quadratic lattice $tag, expected $n_class classes" \
             "of mass $mass" >&2
        echo "$out" | tail -20 >&2
        exit 1
    fi
}
# The mass alone, for a genus too large to enumerate: the neighbors at the
# primes up to 2 only (none, 2 being dyadic), the mass printed before.
# With n = 0 the field is not given as abelian and the mass comes from the
# zeta values of K (MassTotallyRealQuadratic.h).
quadmass_case() {
    ci_skip quadmass_case "$@" && return 0
    tag=$1
    poly=$2
    n=$3
    H=$4
    mass=$5
    printf '&DATA\n FieldPolynomial = %s\n FormFile = "quade_%s.form"\n AbelianConductor = %s\n AbelianGenerators = %s\n/\n\n&METHOD\n max_prime = 2\n/\n\n&SYSTEM\n OutFile = "/dev/null"\n/\n' \
        "$poly" "$tag" "$n" "$H" > $TMPD/quadm.nml
    out=$(../../src_genera/GENUS_QuadraticEnumerate $TMPD/quadm.nml 2>&1)
    line=$(echo "$out" | grep "^GENUS_QuadraticEnumerate: mass ")
    echo "$tag ($n): $line"
    case "$line" in
        "GENUS_QuadraticEnumerate: mass $mass ("*) ;;
        *)
            echo "ERROR: the quadratic lattice $tag ($n), expected the mass $mass" >&2
            echo "$out" | tail -20 >&2
            exit 1
            ;;
    esac
}
# Q(sqrt 5), theta = (1 + sqrt 5) / 2
quadenum_case s5m2 "-1, -1, 1" 5 1 3 1
quadenum_case s5abm2 "-1, -1, 1" 5 1 1 1/4
quadenum_case s5abm4 "-1, -1, 1" 5 1 34 205/32
# Q(sqrt 2) and Q(sqrt 3), theta = sqrt 2, sqrt 3
quadenum_case s2m2 "-2, 0, 1" 8 7 23 45/4
quadenum_case s3m2 "-3, 0, 1" 12 11 73 36
# The other methods of the engine of the Z-lattices (GenusEnumeration.h):
# the Hecke bookkeeping with the deficit order, the random walk, the
# mixed order, which must give the same classes.
quadenum_case s5abm4 "-1, -1, 1" 5 1 34 205/32 ' order = "deficit"'
quadenum_case s3m2 "-3, 0, 1" 12 11 73 36 ' strategy = "random_walk"'
quadenum_case s5m2 "-1, -1, 1" 5 1 3 1 ' strategy = "random_walk"'
quadenum_case s3m2 "-3, 0, 1" 12 11 73 36 ' strategy = "random_walk"
 order = "mixed"
 seed = 7'
# the cubic fields Q(zeta_7)^+ and Q(zeta_9)^+, theta = zeta + zeta^{-1}
quadenum_case z7pm2 "-1, -2, 1, 1" 7 1 4 7/4
quadenum_case z9pm2 "1, -3, 0, 1" 9 1 11 21/4
# Lattices that are not unimodular at an odd prime (checked by the SANITY
# build: every class has the local symbols of the first one there), the
# mass of MassAbelianQuadratic.h, which the enumeration closes:
# <1> + <3>, <1> + <11>, <1> + <9> and <1> + <1> + <3> over Z[theta], and
# diag(3, 54) over Z (q3x54 of RunIsometryMassTests.sh)
quadenum_case s5d13 "-1, -1, 1" 5 1 1 1/4
quadenum_case s5d111 "-1, -1, 1" 5 1 2 3/4
quadenum_case s5d19 "-1, -1, 1" 5 1 2 1/2
quadenum_case s5d113 "-1, -1, 1" 5 1 2 5/48
quadenum_case z354 "-1, 1" 5 2 1 1/4
# Over the non-Galois cubic fields of discriminants 229 (theta^3 - 4 theta
# + 1) and 148 (theta^3 - theta^2 - 3 theta + 1), the identity of rank 3
# and 4 (a square discriminant), the mass from the zeta values of K
quadenum_case d3I3 "1, -4, 0, 1" 0 1 2 5/48
quadenum_case d3I4 "1, -4, 0, 1" 0 1 9 25/64
quadenum_case d3I3 "1, -3, -1, 1" 0 1 1 1/48
quadenum_case d3I4 "1, -3, -1, 1" 0 1 3 1/48
# and the binary <1> + <1> and <1> + <3>, the mass with the L-value of
# K(sqrt disc) / K, a CM field of degree 6 that is not Galois
quadenum_case d3I2 "1, -4, 0, 1" 0 1 1 1/8
quadenum_case d3I2 "1, -3, -1, 1" 0 1 1 1/8
quadenum_case d3d13 "1, -4, 0, 1" 0 1 4 3/2
quadenum_case d3d13 "1, -3, -1, 1" 0 1 2 1/2
# The masses from the zeta values of K and from the characters of the
# abelian field agree: the lattices quadm_s5m3, quadm_z7pm3 and quadm_z16pm3
# of RunIsometryMassTests.sh (as Hecke.jl gives them), the identity of rank 4 over
# Q(sqrt 5) and Q(zeta_7)^+ and of rank 5 over Q(sqrt 2)
quadmass_case s5m3 "-1, -1, 1" 0 1 15925/4
quadmass_case z7pm3 "-1, -2, 1, 1" 0 1 245245/12
quadmass_case z16pm3 "2, 0, -4, 0, 1" 0 1 5197365/16
quadmass_case d2I4 "-1, -1, 1" 5 1 1/384
quadmass_case d2I4 "-1, -1, 1" 0 1 1/384
quadmass_case d3I4 "-1, -2, 1, 1" 7 1 1/128
quadmass_case d3I4 "-1, -2, 1, 1" 0 1 1/128
quadmass_case d2I5 "-2, 0, 1" 8 7 11/23040
quadmass_case d2I5 "-2, 0, 1" 0 1 11/23040
# An even rank m = 2 mod 4 with K not given as abelian: L(1 - r,
# chi_{E/K}) from the maximal order of the CM field E = K(sqrt disc),
# for the lattices quadm_* of RunIsometryMassTests.sh (as Hecke.jl gives
# them), E not
# abelian for s13nabm2 and z15pnabm2, dyadic factors for s2dy3bm6 (rank 6)
# and z16pdy17m2
quadmass_case s13nabm2 "-3, -1, 1" 0 1 99/4
quadmass_case z15pnabm2 "1, 4, -4, -1, 1" 0 1 1/2
quadmass_case s2dy3bm6 "-2, 0, 1" 0 1 253/768
quadmass_case z16pdy17m2 "2, 0, -4, 0, 1" 0 1 1
quadmass_case s2m2 "-2, 0, 1" 0 1 45/4
quadmass_case z7pm2 "-1, -2, 1, 1" 0 1 7/4
# A rank m = 0 mod 4 with a discriminant that is not a square:
# L(1 - r, chi_{E/K}) = zeta_E(1 - r) / zeta_K(1 - r), E = K(sqrt disc)
# totally real, both by Siegel's formula (DedekindZetaTotallyRealExact),
# the lattices <1, 1, 1, 3> and <1, 1, 1, 2>: over Q(sqrt 5) the same
# mass as from the abelian characters, over Z that of Conway-Sloane (the
# SANITY build compares them), over the cubic fields of discriminants 229
# and 148 the mass is closed by the enumeration
quadmass_case s5d1113 "-1, -1, 1" 5 1 1/40
quadenum_case s5d1113 "-1, -1, 1" 0 1 3 1/40
quadmass_case s5d1112 "-1, -1, 1" 5 1 7/480
quadenum_case s5d1112 "-1, -1, 1" 0 1 2 7/480
quadenum_case d1d1112 "-1, 1" 0 1 1 1/96
quadenum_case d3d1112 "1, -3, -1, 1" 0 1 9 27/32
quadenum_case d3d1113 "1, -3, -1, 1" 0 1 17 253/96
quadenum_case d3d1112 "1, -4, 0, 1" 0 1 58 661/48
quadenum_case d3d1113 "1, -4, 0, 1" 0 1 136 499/12
# The identity over Z, of known masses: one class of order 2^n n! for
# n <= 8, and I_9 + E_8 + I_1 for n = 9 (17 / 2786918400); n >= 5 tests
# the dyadic factor of an odd rank (LocalFactorDyadic, exponent (r + 1) e)
quadmass_case d1I5 "-1, 1" 0 1 1/3840
quadmass_case d1I7 "-1, 1" 0 1 1/645120
quadmass_case d1I9 "-1, 1" 0 1 17/2786918400
quadenum_case d1I9 "-1, 1" 0 1 2 17/2786918400
# The genus symbol of a lattice over the order Z (GENUS_HermitianGenusOfLattice,
# the Gram matrix given as the form): the Conway-Sloane symbol, 2-adic
# blocks (scale, rank, sign, norm, oddity), the odd local symbols checked
# against those of the general code under SANITY_CHECK. A3 is
# 1^{-2}_{II} 4^{-1}_3, I3 is 1^{+3}_3.
zsymbol_case() {
    ci_skip zsymbol_case "$@" && return 0
    gram=$1
    expected=$2
    printf 'ring NumberField 1 0 1 conj 0\ndimension 3\nform 3 3 %s\n' "$gram" \
        > $TMPD/zsym.txt
    out=$(../../src_genera/GENUS_HermitianGenusOfLattice $TMPD/zsym.txt 2>/dev/null)
    echo "[$gram]: $out"
    if [ "$out" != "$expected" ]; then
        echo "ERROR: the symbol of [$gram] is $out, expected $expected" >&2
        exit 1
    fi
}
zsymbol_case "2 1 1 1 2 1 1 1 2" "m=3; 2: (0,2,-,1,o0)(2,1,-,2,o3)"
zsymbol_case "1 0 0 0 1 0 0 0 1" "m=3; 2: (0,3,+,0,o3)"
zsymbol_case "2 0 0 0 6 0 0 0 30" "m=3; 2: (1,3,-,1,o3); 3: (0,1,-)(1,2,-); 5: (0,2,-)(1,1,+)"
# The genera of lists of quadratic lattices over totally real fields and
# over Z (GENUS_GenusSymbols same_genus, the dyadic symbols compared by
# O'Meara 93:28): the case CASE of same_genus_cases.txt, the partition
# expected on its line "expect CASE", and over Z the partition by the
# Conway-Sloane symbols equal to it.
# the lattices of the case $1 of same_genus_cases.txt in $TMPD/sg_*.txt
write_sg_files() {
    name=$1
    rm -f $TMPD/sg_*.txt
    awk -v name="$name" -v dir="$TMPD" '
        $1 == name {
            n = split($2, c, ","); d = n - 1; m = $3
            conj = "0"
            if (d > 1) { conj = "0 1"; for (i = 3; i <= d; i++) conj = conj " 0" }
            line = "ring NumberField " d
            for (i = 1; i <= n; i++) line = line " " c[i]
            line = line " conj " conj "\ndimension " m "\nform"
            p = 4
            for (k = 0; k < d; k++) {
                line = line " " m " " m
                for (i = 0; i < m * m; i++) { line = line " " $p; p++ }
            }
            k_lat++
            printf "%s\n", line > sprintf("%s/sg_%03d.txt", dir, k_lat)
        }' same_genus_cases.txt
}
samegenus_case() {
    ci_skip samegenus_case "$@" && return 0
    name=$1
    write_sg_files "$name"
    expected=$(awk -v name="$name" '$1 == "expect" && $2 == name {
        $1 = ""; $2 = ""; sub(/^ +/, ""); print }' same_genus_cases.txt)
    out=$(../../src_genera/GENUS_GenusSymbols same_genus $TMPD/sg_*.txt 2>/dev/null)
    got=$(echo "$out" | awk '$1 == "genus" { $1 = ""; sub(/^ +/, ""); print }')
    got_cs=$(echo "$out" | awk '$1 == "genus_conway_sloane" { $1 = ""; sub(/^ +/, ""); print }')
    echo "$name: $got"
    if [ -z "$expected" ] || [ "$got" != "$expected" ]; then
        echo "ERROR: the genera of $name are \"$got\", expected \"$expected\"" >&2
        exit 1
    fi
    if [ -n "$got_cs" ] && [ "$got_cs" != "$got" ]; then
        echo "ERROR: the genera of $name by the Conway-Sloane symbols are" \
             "\"$got_cs\", by the general code \"$got\"" >&2
        exit 1
    fi

}
for name in $(awk '$1 == "expect" { print $2 }' same_genus_cases.txt); do
    samegenus_case "$name"
done

# The local genera at 2 (GENUS_GenusSymbols local_genera with lattice
# files): the local symbols of the lattices of a case of
# same_genus_cases.txt are in the lists.
localgen_files_case() {
    ci_skip localgen_files_case "$@" && return 0
    name=$1
    write_sg_files "$name"
    # the local symbols at the primes over 2 of the lattices are in the lists
    # of local_genera (determinant valuation dv, scales up to dv), and some
    # of them are of these valuations (dv up to 2: over a cubic field the
    # lattice files take most of the time, and dv = 4 a minute more)
    read -r poly m < <(awk -v name="$name" '$1 == name { print $2, $3; exit }' same_genus_cases.txt)
    n_lat=0
    for dv in 0 1 2; do
        status=0
        out=$(../../src_genera/GENUS_GenusSymbols local_genera "$poly" 2 "$m" $dv $dv \
                  $TMPD/sg_*.txt 2>/dev/null) || status=$?
        if [ $status != 0 ] || echo "$out" | grep -q "not listed"; then
            echo "ERROR: local_genera of $name at 2, dv=$dv: status $status" \
                 "$(echo "$out" | grep "not listed")" >&2
            exit 1
        fi
        n_lat=$((n_lat + $(echo "$out" | awk '$3 == "lattices," { s += $2 } END { print s + 0 }')))
    done
    echo "$name: $n_lat local symbols at 2 in the lists of local_genera"
    if [ $n_lat = 0 ]; then
        echo "ERROR: no lattice of $name of determinant valuation at most 2 at 2" >&2
        exit 1
    fi
}
for name in $(awk '$1 == "expect" { print $2 }' same_genus_cases.txt); do
    localgen_files_case "$name"
done
# The numbers of local genera at the primes over p (GENUS_GenusSymbols
# local_genera): the lines of local_genera_counts.txt.
localgen_case() {
    ci_skip localgen_case "$@" && return 0
    name=$1
    poly=$2
    p=$3
    m=$4
    dv=$5
    shift 5
    expected="$*"
    got=$(../../src_genera/GENUS_GenusSymbols local_genera "$poly" "$p" "$m" "$dv" "$dv" 2>/dev/null \
          | awk '$3 == "local" { print $2 }' | sort -n | tr '\n' ' ' | sed 's/ $//')
    echo "$name p=$p m=$m dv=$dv: $got"
    if [ "$got" != "$expected" ]; then
        echo "ERROR: the local genera of $name at $p, rank $m, dv $dv: \"$got\"," \
             "expected \"$expected\"" >&2
        exit 1
    fi
}
while read -r name poly p m dv counts; do
    case "$name" in \#*|"") continue ;; esac
    localgen_case "$name" "$poly" "$p" "$m" "$dv" $counts
done < local_genera_counts.txt
# The numbers of genera of quadratic lattices (GENUS_GenusSymbols genera):
# the lines of global_genera_counts.txt.
genera_case() {
    ci_skip genera_case "$@" && return 0
    name=$1
    poly=$2
    m=$3
    det=$4
    sig=$5
    expected=$6
    mode=${7:-}
    # genera_reps also builds a lattice of each genus and checks its symbol;
    # with mode "count" the genera are counted only
    if [ "$mode" = count ]; then
        out=$(../../src_genera/GENUS_GenusSymbols genera "$poly" "$m" "$det" "$sig" 2>/dev/null)
    else
        out=$(../../src_genera/GENUS_GenusSymbols genera_reps "$poly" "$m" "$det" "$sig" 2>/dev/null)
    fi
    rc=$?
    got=$(echo "$out" | awk '$2 == "genera" { print $1 }')
    if [ "$mode" = count ]; then
        checked=$got
    else
        checked=$(echo "$out" | awk '$2 == "representatives" && $3 == "checked" { print $1 }')
    fi
    echo "$name m=$m det=$det sig=$sig: $got genera, $checked representatives checked"
    if [ "$rc" != 0 ] || [ "$got" != "$expected" ] || [ "$checked" != "$expected" ]; then
        echo "ERROR: the genera of $name, rank $m, det $det, signatures $sig:" \
             "\"$got\" genera and \"$checked\" representatives (exit status $rc)," \
             "expected \"$expected\"" >&2
        exit 1
    fi
}
while read -r name poly m det sig count mode; do
    case "$name" in \#*|"") continue ;; esac
    genera_case "$name" "$poly" "$m" "$det" "$sig" "$count" $mode
done < global_genera_counts.txt
# The dimension of the kernel of G_S -> V (QuadraticGenera.h), the 2-rank
# of Cl / <S>, S the primes over 2 and over those of n, found without the
# class group: kernel_dims.txt has the values of PARI/GP (bnfinit).
kernel_case() {
    ci_skip kernel_case "$@" && return 0
    poly=$1
    n=$2
    expected=$3
    got=$(../../src_genera/GENUS_GenusSymbols genera "$poly" 1 "$n" 2>&1 >/dev/null \
          | sed -n 's/.*has dimension //p')
    echo "kernel $poly n=$n: $got"
    if [ "$got" != "$expected" ]; then
        echo "ERROR: the kernel of $poly, det $n: \"$got\", expected \"$expected\"" >&2
        exit 1
    fi
}
while read -r poly n r; do
    case "$poly" in \#*|"") continue ;; esac
    kernel_case "$poly" "$n" "$r"
done < kernel_dims.txt
# The even and the odd genera over K (GENUS_GenusSymbols count and
# countodd over a field): the lines of parity_genera_counts.txt.
parity_case() {
    ci_skip parity_case "$@" && return 0
    name=$1
    poly=$2
    m=$3
    nmin=$4
    nmax=$5
    parity=$6
    shift 6
    expected="$*"
    if [ "$parity" = even ]; then
        prog_mode=count
    else
        prog_mode=countodd
    fi
    got=$(../../src_genera/GENUS_GenusSymbols $prog_mode "$poly" "$m" "$nmin" "$nmax" 2>/dev/null \
          | awk '{ print $3 }' | tr '\n' ' ' | sed 's/ $//')
    echo "$name m=$m n=$nmin..$nmax $parity: $got"
    if [ "$got" != "$expected" ]; then
        echo "ERROR: the $parity genera of $name, rank $m, n from $nmin to $nmax:" \
             "\"$got\", expected \"$expected\"" >&2
        exit 1
    fi
}
while read -r name poly m nmin nmax parity counts; do
    case "$name" in \#*|"") continue ;; esac
    parity_case "$name" "$poly" "$m" "$nmin" "$nmax" "$parity" $counts
done < parity_genera_counts.txt
# Over Q the positive definite genera of rank n and determinant d are the
# even and the odd ones of the Conway-Sloane symbols (GENUS_GenusSymbols
# count and countodd over Z), and those of the general code over K = Q
# (genera, and count and countodd over the field 0,1): two independent
# codes.
genera_q_case() {
    ci_skip genera_q_case "$@" && return 0
    n=$1
    d=$2
    even=$(../../src_genera/GENUS_GenusSymbols count "$n" "$d" "$d" 2>/dev/null | awk '{ print $3 }')
    odd=$(../../src_genera/GENUS_GenusSymbols countodd "$n" "$d" "$d" 2>/dev/null | awk '{ print $3 }')
    even_k=$(../../src_genera/GENUS_GenusSymbols count 0,1 "$n" "$d" "$d" 2>/dev/null | awk '{ print $3 }')
    odd_k=$(../../src_genera/GENUS_GenusSymbols countodd 0,1 "$n" "$d" "$d" 2>/dev/null | awk '{ print $3 }')
    got=$(../../src_genera/GENUS_GenusSymbols genera 0,1 "$n" "$d" 2>/dev/null \
          | awk '$2 == "genera" { print $1 }')
    echo "Q n=$n d=$d: $got genera, $even even and $odd odd, over K $even_k and $odd_k"
    if [ "$got" != "$((even + odd))" ] || [ "$even_k" != "$even" ] || [ "$odd_k" != "$odd" ]; then
        echo "ERROR: the genera over Q of rank $n and determinant $d:" \
             "\"$got\" (\"$even_k\" even, \"$odd_k\" odd), the Conway-Sloane" \
             "symbols give $even + $odd" >&2
        exit 1
    fi
}
for n in 1 2 3 4 5; do
    for d in $(seq 1 16); do
        genera_q_case "$n" "$d"
    done
done
ci_tier_end
