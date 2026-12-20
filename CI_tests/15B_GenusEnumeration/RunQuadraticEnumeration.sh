#!/bin/bash
# Quadratic lattices over the ring of integers of a totally real abelian
# field K = Q(theta) by GENUS_QuadraticEnumerate. A case: the tag (the form
# of quade_tag.form, B = sum_k theta^k B_k), the minimal polynomial of
# theta, K as the real subfield of Q(zeta_n) fixed by <H, -1> (n and the
# generators of H), the expected class number and mass. These are the
# lattices quadm_tag of RunIsometryMassTests.sh, whose masses are those of
# Hecke.jl; the enumeration must be complete, the sum of the 1/|O(L)|
# reaching the mass.
set -e
TMPD=$(mktemp -d)
trap 'rm -rf "$TMPD"' EXIT
quadenum_case() {
    tag=$1
    poly=$2
    n=$3
    H=$4
    n_class=$5
    mass=$6
    printf '&DATA\n FieldPolynomial = %s\n FormFile = "quade_%s.form"\n AbelianConductor = %s\n AbelianGenerators = %s\n/\n\n&METHOD\n max_prime = 100\n/\n\n&SYSTEM\n OutFile = "stdout"\n/\n' \
        "$poly" "$tag" "$n" "$H" > $TMPD/quade.nml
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
# Q(sqrt 5), theta = (1 + sqrt 5) / 2
quadenum_case s5m2 "-1, -1, 1" 5 1 3 1
quadenum_case s5abm2 "-1, -1, 1" 5 1 1 1/4
quadenum_case s5abm4 "-1, -1, 1" 5 1 34 205/32
# Q(sqrt 2) and Q(sqrt 3), theta = sqrt 2, sqrt 3
quadenum_case s2m2 "-2, 0, 1" 8 7 23 45/4
quadenum_case s3m2 "-3, 0, 1" 12 11 73 36
# the cubic fields Q(zeta_7)^+ and Q(zeta_9)^+, theta = zeta + zeta^{-1}
quadenum_case z7pm2 "-1, -2, 1, 1" 7 1 4 7/4
quadenum_case z9pm2 "1, -3, 0, 1" 9 1 11 21/4
