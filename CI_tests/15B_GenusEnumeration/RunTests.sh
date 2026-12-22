#!/bin/bash
# Enumerate a few genera and check the class number and the mass certificate.
#
# The cases are small on purpose so that the test stays quick, but they
# exercise the parts that matter: the p = 2 neighbor construction on an even
# lattice of odd determinant, the deduplication (most cases have several
# classes), the seed built from the genus symbol, which is the input, the
# mass computed by the program as the stopping criterion (checked against
# the mass given by Hecke where name_mass.txt exists), an odd genus, and the
# choice of the prime for a genus with two spinor genera.
#
# The expected class numbers come from Hecke and DefLatDB.
set -e
. ./Tiers.sh
ci_tier_begin enumerate
BIN=../../src_genera/GENUS_Enumerate

# The namelist of a case: its DATA and METHOD blocks (name.nml) and a SYSTEM
# block sending the Summary to stdout, written to a temporary directory. The
# file names in name.nml are relative to this directory.
TMPD=$(mktemp -d)
trap 'rm -rf "$TMPD"' EXIT
run_nml() {
    { cat $1.nml; printf '\n&SYSTEM\n OutFormat = "Summary"\n OutFile = "stdout"\n/\n'; } \
        > $TMPD/$1.nml
    $BIN $TMPD/$1.nml 2>/dev/null
}

# The namelist name.nml with use_mass = F in its METHOD block: the
# enumeration does not use the mass, must find the same class number, and the
# sum of the 1/|Aut| must be the mass. With a third argument "false", the
# prime does not connect the genus and it must not be reported as complete.
run_case_no_mass() {
    ci_skip run_case_no_mass "$@" && return 0
    name=$1
    expected=$2
    complete_expected=${3:-true}
    echo "--- $name, use_mass = F (expecting $expected classes) ---"
    awk '{print} /^&METHOD/{print " use_mass = F"}' $name.nml \
        > $TMPD/${name}_base.nml
    { cat $TMPD/${name}_base.nml; \
      printf '\n&SYSTEM\n OutFormat = "Summary"\n OutFile = "stdout"\n/\n'; } \
        > $TMPD/${name}_no_mass.nml
    out=$($BIN $TMPD/${name}_no_mass.nml 2>/dev/null)
    echo "$out"
    nb=$(echo "$out" | sed -n 's/^class number = //p')
    complete=$(echo "$out" | sed -n 's/^complete = //p')
    agrees=$(echo "$out" | sed -n 's/^mass agrees = //p')
    if [ "$nb" != "$expected" ] || [ "$complete" != "$complete_expected" ] || \
       [ "$agrees" != "$complete_expected" ]; then
        echo "ERROR: $name without the mass gave $nb classes," \
             "complete=$complete, mass agrees=$agrees" >&2
        exit 1
    fi
}

run_case() {
    ci_skip run_case "$@" && return 0
    name=$1
    expected=$2
    echo "--- $name (expecting $expected classes) ---"
    out=$(run_nml $name)
    echo "$out"
    nb=$(echo "$out" | sed -n 's/^class number = //p')
    complete=$(echo "$out" | sed -n 's/^complete = //p')
    if [ "$nb" != "$expected" ]; then
        echo "ERROR: $name gave $nb classes, expected $expected" >&2
        exit 1
    fi
    if [ "$complete" != "true" ]; then
        echo "ERROR: $name did not reach the mass, so the enumeration is not" \
             "certified complete" >&2
        exit 1
    fi
    # The mass is computed by the program; where the mass of the genus is
    # known independently (from Hecke, name_mass.txt as "num den"), the two
    # must agree.
    if [ -f ${name}_mass.txt ]; then
        known=$(tr -s ' \n' ' ' < ${name}_mass.txt | sed 's/ *$//' | sed 's# #/#')
        target=$(echo "$out" | sed -n 's/^target mass = //p')
        if [ "$target" != "$known" ]; then
            echo "ERROR: $name has the computed mass $target, the known one is" \
                 "$known" >&2
            exit 1
        fi
    fi
}

run_case E8 1
run_case rank8_det9 2
run_case rank8_det25 3
# An odd genus, the odd unimodular lattices of rank 12 (Z^12, E8 + Z^4 and
# D12+), enumerated through the genus of their even sublattices.
run_case I12_odd 3
# A genus with two spinor genera (DefLatDB c02371). The default prime of
# out_prime would be 5 anyway, but the program must find from the spinor
# kernels that 5 connects the two spinor genera, and close the mass with
# the single seed built from the symbol.
run_case spinor_two 3
# The same genus with the strategy two_plus_jumps: expansions at
# 2, and the jump prime computed from the spinor genera.
run_case spinor_two_jumps 3
# A genus with four spinor genera (rank 3, det 500094 = 2 3^6 7^3), built
# from its symbol: no single prime connects it, and two_plus_jumps takes the
# two jump primes 5 and 11 from the spinor genera and closes the mass from
# the one seed.
run_case spinor_four_jumps 38

# A negative case. The same genus at the prime 7, whose neighbour graph
# leaves out one of the two spinor genera: the program must terminate and
# report the enumeration as INCOMPLETE. Reporting completeness here, or
# looping, would mean the mass certificate is not doing its job, and every
# result of the program rests on that certificate.
if ! ci_skip spinor_disconnected; then
    echo "--- spinor_disconnected (expecting complete = false) ---"
    out=$(run_nml spinor_disconnected)
    echo "$out"
    complete=$(echo "$out" | sed -n 's/^complete = //p')
    if [ "$complete" != "false" ]; then
        echo "ERROR: a genus missing a spinor genus was reported as" \
             "complete=$complete" >&2
        exit 1
    fi
fi

# Without the mass: the same genera, even and odd, at one prime and with jump
# primes, and the prime that misses one of two spinor genera.
run_case_no_mass E8 1
run_case_no_mass rank8_det25 3
run_case_no_mass I12_odd 3
run_case_no_mass spinor_two 3
run_case_no_mass spinor_two_jumps 3
run_case_no_mass spinor_four_jumps 38
run_case_no_mass spinor_disconnected 1 false

# The numbers of proper and improper spinor genera (GENUS_SpinorGenera), one
# genus per line of spinor_genera_list.txt. In the first two genera three
# dimensions within the scales 2^k, ..., 2^{k+3} make every 2-adic unit a
# spinor norm, but not from the first Jordan component: the rotations of
# 32 I_3, and of diag(32, 32, 128), have the spinor norm 3, so there is one
# spinor genus where the first component alone would leave two. In the third
# one no four scales have three dimensions and there are two spinor genera.
if ! ci_skip spinor_genera; then
    echo "--- spinor_genera ---"
    out=$(../../src_genera/GENUS_SpinorGenera list spinor_genera_list.txt 2>/dev/null)
    echo "$out"
    if [ "$out" != "$(cat spinor_genera_expected.txt)" ]; then
        echo "ERROR: wrong numbers of spinor genera, expected:" >&2
        cat spinor_genera_expected.txt >&2
        exit 1
    fi
fi

# The genus symbols that no lattice has, or that cannot be read, one per line
# of invalid_symbols.txt: each must be refused by the parsing, with its
# message and the exit status 1 (a crash has another one).
if ! ci_skip invalid_symbols; then
    echo "--- invalid_symbols ---"
    while read -r symbol; do
        status=0
        out=$(../../src_genera/GENUS_SpinorGenera symbol "$symbol" 2>&1) || status=$?
        if [ "$status" != 1 ] || ! echo "$out" | grep -q "^GSYM:"; then
            echo "ERROR: the invalid symbol $symbol is not refused, status" \
                 "$status:" >&2
            echo "$out" >&2
            exit 1
        fi
        echo "$out" | grep "^GSYM:"
    done < invalid_symbols.txt
fi

# The fields that GENUS_HermitianEnumerate must refuse, one per line of
# invalid_fields.txt: the polynomial of theta, the image of theta by the
# involution and the expected message (Q(sqrt 5) with the identity, x^3 - 2
# with the identity, the product (x^2 + 1)(x^2 + 4) with theta -> -theta).
# The exit status must be 1, a crash or a run that does not end giving
# another one.
if ! ci_skip invalid_fields; then
    echo "--- invalid_fields ---"
    while IFS='|' read -r poly conj message; do
        printf '&DATA\n FieldPolynomial = %s\n FieldConjugate = %s\n GenusSymbol = "m=2"\n/\n\n&SYSTEM\n OutFile = "stderr"\n/\n' \
            "$poly" "$conj" > $TMPD/field.nml
        status=0
        out=$(../../src_genera/GENUS_HermitianEnumerate $TMPD/field.nml 2>&1) || status=$?
        if [ "$status" != 1 ] || ! echo "$out" | grep -qF "$message"; then
            echo "ERROR: the field $poly / $conj is not refused with" \
                 "\"$message\", status $status:" >&2
            echo "$out" >&2
            exit 1
        fi
        echo "$poly: $message"
    done < invalid_fields.txt
fi

# The quadratic lattices over a totally real field (RunQuadraticEnumeration.sh)
# its cases are timed by the script itself
ci_close
echo "--- quadratic_enumeration ---"
bash RunQuadraticEnumeration.sh

# A lattice in each genus of a determinant with a prime above 2^32, whose
# symbol must be the given one (3 * 4294967311).
if ! ci_skip large_primes; then
    echo "--- large_primes ---"
    for spec in "list 4" "listodd 3"; do
        read -r mode rank <<< "$spec"
        out=$(../../src_genera/GENUS_GenusSymbols "$mode" "$rank" 12884901933 build \
              2>/dev/null)
        echo "$out"
        n_genus=$(echo "$out" | grep -c .)
        n_built=$(echo "$out" | grep -c " built$" || true)
        if [ "$n_built" = 0 ] || [ "$n_built" != "$n_genus" ]; then
            echo "ERROR: $n_built lattices built for $n_genus genera" >&2
            exit 1
        fi
    done
fi

ci_tier_end
echo "All genus enumeration tests passed"
touch CI_CONCLUSION
