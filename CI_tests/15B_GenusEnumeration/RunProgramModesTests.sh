#!/bin/bash
# The modes and options of the programs that the other scripts do not use:
#   GENUS_GetGenusFromLattice; GENUS_GenusSymbols labels
#   GENUS_SpinorGenera symbol / gram
#   GENUS_Enumerate with recognition = isomorphism in the buckets of the
#     shortest vectors, and with a random walk over several primes
#   GENUS_MPI_Enumerate, one process (GENUS_MODES_MPI, default 1, for more)
#   GENUS_HermitianPieces writing the pieces, --jobs, invariants, genera
#   GENUS_GlueIsometry with the GAP output
#   GENUS_ComponentMass output=hecke
#   the refusal of the rings that are not number fields
# The expected values are those of the other cases of this directory (the
# symbols of name.nml, the class numbers and masses of Hecke), a second
# output of the same program, or PARI/GP for the Hecke characters.
set -e
. ./MassPrograms.sh
. ./Tiers.sh
ci_tier_begin program_modes
SRC=../../src_genera
TMPD=$(mktemp -d)
trap 'rm -rf "$TMPD"' EXIT

fail() {
    echo "ERROR: $*" >&2
    exit 1
}

# the genus symbol of name.nml
symbol_of() {
    sed -n 's/^ *GenusSymbol = "\(.*\)"/\1/p' "$1.nml"
}

LATTICES="rank8_det8 rank8_det9 rank8_det12 rank8_det16a rank8_det16b rank8_det25"

# The symbol of a lattice of Hecke against that of its genus.
if ! ci_skip genus_of_lattice; then
    for name in $LATTICES; do
        # name_lattice.txt is a list of one matrix
        tail -n +2 ${name}_lattice.txt > $TMPD/gram.txt
        got=$($SRC/GENUS_GetGenusFromLattice $TMPD/gram.txt 2>/dev/null)
        echo "--- $name: $got ---"
        [ "$got" = "$(symbol_of $name)" ] \
            || fail "$name has the symbol $got, expected $(symbol_of $name)"
    done
fi

# The same through the labels mode, which also builds a representative.
if ! ci_skip symbol_labels; then
    for name in $LATTICES; do
        # the line "label n g_11 g_12 ... g_nn", the upper triangle
        tail -n +2 ${name}_lattice.txt | awk -v label="$(symbol_of $name)" '
            NR == 1 { printf "%s %s", label, $1; next }
            NF > 0 { i++; for (j = i; j <= NF; j++) printf " %s", $j }
            END { printf "\n" }'
    done > $TMPD/labels.txt
    out=$($SRC/GENUS_GenusSymbols labels $TMPD/labels.txt 2>/dev/null)
    echo "$out" | awk '{ print $1, $2 }'
    [ "$(echo "$out" | tail -1)" = "n_ok=6 n_fail=0" ] || fail "labels: $out"
    # a Gram matrix (that of det 9) under the label of another genus
    sed -n 2p $TMPD/labels.txt | awk -v label="$(symbol_of rank8_det25)" \
        '{ $1 = label; print }' > $TMPD/wrong.txt
    out=$($SRC/GENUS_GenusSymbols labels $TMPD/wrong.txt 2>/dev/null)
    [ "$(echo "$out" | tail -1)" = "n_ok=0 n_fail=1" ] \
        || fail "labels accepts a wrong label: $out"
fi

# The report of the spinor genera: their number, and the prime 7, which
# does not connect the genus of spinor_two, against 5, which does
# (spinor_two.nml and spinor_disconnected.nml); no single prime connects
# that of spinor_four_jumps.
spinor_report() {
    ci_skip spinor_report "$1" && return 0
    name=$1
    n_improper=$2
    out=$($SRC/GENUS_SpinorGenera symbol "$(symbol_of $name)" 2>/dev/null)
    echo "$out"
    echo "$out" | grep -qx "improper spinor genera $n_improper" \
        || fail "$name should have $n_improper improper spinor genera"
    comp=$(echo "$out" | grep "^components")
    for want in "${@:3}"; do
        case "$comp " in
            *" $want "*) ;;
            *) fail "$name: expected the components $want in $comp" ;;
        esac
    done
    if [ "$n_improper" = 4 ] && echo "$comp" | grep -qE ' [0-9]+:1( |$)'; then
        fail "$name: a prime connects the genus: $comp"
    fi
}
spinor_report spinor_two 2 5:1 7:2
spinor_report spinor_four_jumps 4
if ! ci_skip spinor_report_gram; then
    tail -n +2 rank8_det25_lattice.txt > $TMPD/gram.txt
    out=$($SRC/GENUS_SpinorGenera gram $TMPD/gram.txt 2>/dev/null)
    echo "$out"
    echo "$out" | grep -qxF "genus $(symbol_of rank8_det25)" \
        || fail "the genus of rank8_det25_lattice.txt"
    echo "$out" | grep -qx "improper spinor genera 1" \
        || fail "rank8_det25 should have one improper spinor genus"
fi

# The class number, the certificate and the mass of the output $1.
check_enumeration() {
    echo "$1"
    [ "$(echo "$1" | sed -n 's/^class number = //p')" = "$3" ] \
        || fail "$2: expected $3 classes"
    [ "$(echo "$1" | sed -n 's/^complete = //p')" = true ] \
        || fail "$2: not complete"
}

# method_case name n_class line...: name.nml with the METHOD lines replaced
write_nml() {
    printf '&DATA\n GenusSymbol = "%s"\n/\n\n&METHOD\n' "$(symbol_of $1)"
    shift
    local block=METHOD kv
    for kv in "$@"; do
        case "$kv" in
            walk_prime_*|seed*|failed_draws_factor*)
                if [ $block = METHOD ]; then
                    block=RANDOM_WALK
                    printf '/\n\n&RANDOM_WALK\n'
                fi ;;
        esac
        printf ' %s\n' "$kv"
    done
    printf '/\n\n&SYSTEM\n OutFormat = "Summary"\n OutFile = "stdout"\n/\n'
}
method_case() {
    ci_skip method_case "$1" "$3 $4" && return 0
    name=$1
    n_class=$2
    shift 2
    echo "--- $name with $* ---"
    write_nml $name "$@" > $TMPD/method.nml
    out=$($SRC/GENUS_Enumerate $TMPD/method.nml 2>/dev/null)
    check_enumeration "$out" "$name" $n_class
}
method_case rank8_det25 3 'recognition = "isomorphism"' 'isomorphism_bucket = "shortest_family"'
method_case spinor_two 3 'recognition = "isomorphism"' 'isomorphism_bucket = "shortest_family"'
# walks at the primes 5 to 13: one of them must join the two spinor genera
method_case spinor_two 3 'strategy = "random_walk"' 'walk_prime_min = 5' 'walk_prime_max = 13'

# The enumeration over MPI, even and odd genera, the classes found by their
# canonical form or their invariant.
MODES_MPI=${GENUS_MODES_MPI:-1}
mpi_case() {
    ci_skip mpi_case "$1" "$3 $4" && return 0
    name=$1
    n_class=$2
    shift 2
    echo "--- $name over $MODES_MPI MPI processes with $* ---"
    write_nml $name "$@" > $TMPD/mpi.nml
    if [ "$MODES_MPI" = 1 ]; then
        out=$($SRC/GENUS_MPI_Enumerate $TMPD/mpi.nml 2>/dev/null)
    else
        out=$(mpirun --oversubscribe -np $MODES_MPI $SRC/GENUS_MPI_Enumerate \
                  $TMPD/mpi.nml 2>/dev/null)
    fi
    check_enumeration "$out" "$name" $n_class
}
mpi_case rank8_det25 3 'strategy = "out_prime"' 'recognition = "canonical"'
mpi_case rank8_det25 3 'strategy = "iterate"' 'recognition = "invariant"'
mpi_case I12_odd 3 'strategy = "out_prime"' 'recognition = "canonical"'

# The pieces of rank b over Z[zeta_d] written to a file: pairwise distinct,
# all found again by compare, the same from a jobs file; and the genera of
# one case of hermitian_genus_counts_hecke.txt.
pieces_case() {
    ci_skip pieces_case "$1 $2 $3" && return 0
    THP=$SRC/GENUS_HermitianPieces
    n=$($THP $1 $2 $3 $TMPD/pieces.txt 2>/dev/null \
            | sed -n 's/^.*: \([0-9]*\) pieces$/\1/p')
    echo "--- d=$1 b=$2 N=$3: $n pieces ---"
    [ "${n:-0}" -gt 0 ] || fail "no pieces written"
    out=$($THP invariants $TMPD/pieces.txt $1 2>/dev/null | tail -1)
    [ "$out" = "pieces=$n distinct=$n duplicates=0" ] || fail "invariants: $out"
    out=$($THP compare $TMPD/pieces.txt $1 $2 $3 2>/dev/null | tail -1)
    [ "$out" = "file=$n ours=$n missing=0" ] || fail "compare: $out"
    printf '# d b N E out\n%s %s %s 1 %s\n' $1 $2 $3 $TMPD/jobs_out.txt > $TMPD/jobs.txt
    $THP --jobs $TMPD/jobs.txt > /dev/null 2>&1 || true
    cmp $TMPD/pieces.txt $TMPD/jobs_out.txt || fail "--jobs writes other pieces"
}
pieces_case 10 1 250
pieces_case 10 2 20
if ! ci_skip pieces_genera; then
    read -r line < <(grep -v '^#' hermitian_genus_counts_hecke.txt | awk '$2 == 2')
    set -- $line
    out=$($SRC/GENUS_HermitianPieces genera $1 $2 $3 2>/dev/null)
    echo "--- hermitian genera: $out (Hecke $4) ---"
    [ "$out" = "$1 $2 $3 $4" ] || fail "hermitian genera: $out, expected $4"
fi

# The GAP output of the gluing against its Summary.
if ! ci_skip glue_gap; then
    for mode in glue enumerate; do
        args="glue_D4.txt glue_D4_id.txt glue_D4.txt glue_D4_mI.txt any"
        $SRC/GENUS_GlueIsometry $mode $args GAP $TMPD/glue.g 2>/dev/null
        sum=$($SRC/GENUS_GlueIsometry $mode $args Summary stdout 2>/dev/null)
        want=$(echo "$sum" | sed -n 's/^det = \([0-9]*\) glue order = \([0-9]*\).*/\1 \2/p')
        got=$(grep -o 'det:=[0-9]*, glue_order:=[0-9]*' $TMPD/glue.g \
                  | sed 's/det:=\([0-9]*\), glue_order:=\([0-9]*\)/\1 \2/')
        echo "--- $mode, GAP: $(echo $got) ---"
        [ -n "$got" ] && [ "$got" = "$want" ] \
            || fail "$mode: the GAP output has $got, the summary $want"
    done
fi

# The list modes of GENUS_GenusSymbols. Over Z with the Gram matrices
# (list n d build gram): each Gram matrix has the symbol it is printed
# under (GENUS_GetGenusFromLattice).
list_gram_case() {
    ci_skip list_gram "$@" && return 0
    rm -f $TMPD/lg_*.txt
    $SRC/GENUS_GenusSymbols $1 $2 $3 build gram 2>/dev/null | awk -v dir="$TMPD" '
        $2 == "built" { k++; sym[k] = $1; next }
        NF == 2 && k > 0 && !(k in head) { head[k] = 1; f = sprintf("%s/lg_%03d.txt", dir, k);
            print sym[k] > (f ".sym"); close(f ".sym") }
        k > 0 && NF > 0 { print > sprintf("%s/lg_%03d.txt", dir, k) }'
    n=0
    for f in $TMPD/lg_*.txt; do
        [ -e "$f" ] || continue
        got=$($SRC/GENUS_GetGenusFromLattice $f 2>/dev/null)
        [ "$got" = "$(cat $f.sym)" ] || fail "$1 $2 $3: a Gram matrix of $(cat $f.sym) has the symbol $got"
        n=$((n + 1))
    done
    echo "--- $1 $2 $3 build gram: $n Gram matrices of their symbol ---"
    [ $n -gt 0 ] || fail "$1 $2 $3 build gram: no Gram matrix"
}
list_gram_case list 4 12
list_gram_case listodd 3 12
# Over a field: the even and the odd genera are all the genera, and the
# even representatives are checked (parity_genera_cases.txt).
while read -r poly m det sig; do
    case "$poly" in \#*|"") continue ;; esac
    ci_skip list_parity $poly $m $det $sig && continue
    count() { $SRC/GENUS_GenusSymbols "$@" 2>/dev/null | grep -c '^m=' || true; }
    e=$(count list $poly $m $det $sig)
    o=$(count listodd $poly $m $det $sig)
    a=$(count genera $poly $m $det $sig)
    echo "--- $poly m=$m det=$det $sig: $e even + $o odd = $a genera ---"
    [ $((e + o)) = "$a" ] || fail "$poly m=$m det=$det: $e even and $o odd genera, $a in all"
    out=$($SRC/GENUS_GenusSymbols list $poly $m $det $sig build 2>/dev/null)
    [ "$(echo "$out" | sed -n 's/^\([0-9]*\) representatives checked$/\1/p')" = "$e" ] \
        || fail "$poly m=$m det=$det: the $e even representatives are not checked"
done < parity_genera_cases.txt

# The GAP output of the enumeration of the pairs against its Summary: the
# masses and the completeness, ListIsom for one isometry and ListListIsom
# for a group.
eiso_gap_case() {
    ci_skip eiso_gap "$@" && return 0
    args="eiso_$1.txt eiso_$2.txt eiso_mass_$2.txt"
    $SRC/GENUS_EnumerateIsometry $args GAP $TMPD/eiso.g 2>/dev/null
    sum=$($SRC/GENUS_EnumerateIsometry $args Summary stdout 2>/dev/null)
    want="$(echo "$sum" | sed -n 's/^accumulated mass = //p') $(echo "$sum" | sed -n 's/^target mass = //p') $(echo "$sum" | sed -n 's/^complete = //p')"
    got="$(tr -d ' \n' < $TMPD/eiso.g | sed -n 's/.*accumulated_mass:=\([^,]*\),target_mass:=\([^,]*\),complete:=\([a-z]*\),.*/\1 \2 \3/p')"
    echo "--- ($1, $2), GAP: $got ---"
    [ -n "$got" ] && [ "$got" = "$want" ] \
        || fail "($1, $2): the GAP output has $got, the summary $want"
    grep -q "$3:=" $TMPD/eiso.g || fail "($1, $2): no $3 in the GAP output"
}
eiso_gap_case d25 mI8 ListIsom
eiso_gap_case d25 klein8 ListListIsom

# The Hecke character chi_{E/K} of a quadratic lattice of rank 2 over K:
# the first coefficients of L(s, chi) = zeta_E(s) / zeta_K(s) and L(0, chi),
# by PARI/GP (hecke_characters_pari.txt, written by sage/HeckeCharacters.gp).
while IFS='|' read -r tag n H coeffs lval; do
    case "$tag" in ''|'#'*) continue ;; esac
    ci_skip hecke_character "$tag" && continue
    X=$(echo $coeffs | wc -w | tr -d ' ')
    out=$(component_mass field=abelian_real output=hecke \
              GramFile=quadm_${tag}_gram.txt OmegaFile=quadm_${tag}_omega.txt \
              n=$n H=$H hecke_X=$X hecke_prec_bits=80 2>/dev/null)
    a=$(echo "$out" | sed -n 's/^a: //p')
    L=$(echo "$out" | sed -n 's/^L: //p')
    echo "--- chi of $tag: a = $a, L(0) = $L (PARI $lval) ---"
    [ "$a" = "$coeffs" ] || fail "$tag: the coefficients should be $coeffs"
    LC_ALL=C awk -v a="$L" -v b="$lval" \
        'BEGIN { d = a - b; exit !(a != "" && d < 1e-12 && d > -1e-12) }' \
        || fail "$tag: L(0, chi) = $L, PARI has $lval"
done < hecke_characters_pari.txt

# The wrong command lines and the wrong values of the options are refused:
# status 1 (a TerminalException) or 255 (main returning -1 after the usage)
# and a message containing the given text, not a crash or a computation.
refused() {
    msg=$1
    shift
    status=0
    out=$("$@" 2>&1) || status=$?
    { [ $status = 1 ] || [ $status = 255 ]; } && echo "$out" | grep -q -F -- "$msg" \
        || fail "$* is not refused with \"$msg\", status $status: $out"
    echo "--- $(basename $1) ${*:2}: refused ---"
}
# The namelists of bad_hermitian_genera.txt: one or two lines of a valid
# namelist replaced (or added to their block), refused with the message.
if ! ci_skip refused_options bad_hermitian_genera; then
    while IFS=$'\t' read -r lines msg; do
        printf '&DATA\n FieldPolynomial = 15, 0, 1\n FieldConjugate = "0", "-1"\n Rank = 1\n Determinant = "1"\n Signatures = 0\n/\n\n&METHOD\n CheckSeed = F\n/\n\n&SYSTEM\n OutFormat = "GAP"\n OutFile = "stdout"\n/\n' \
            > $TMPD/bad_hg.nml
        IFS='|' read -r -a kvs <<< "$lines"
        for kv in "${kvs[@]}"; do
            k=${kv%% =*}
            if grep -q "^ $k =" $TMPD/bad_hg.nml; then
                sed -i.bak "s|^ $k = .*| $kv|" $TMPD/bad_hg.nml
            else
                case $k in
                    CheckSeed|CompareFile) block=METHOD ;;
                    OutFormat|OutFile) block=SYSTEM ;;
                    *) block=DATA ;;
                esac
                sed -i.bak "s|^&$block\$|\&$block\\
 $kv|" $TMPD/bad_hg.nml
            fi
        done
        refused "$msg" $SRC/GENUS_HermitianGenera $TMPD/bad_hg.nml
    done < <(grep -v '^#' bad_hermitian_genera.txt)
fi

# The Hermitian lattices given by generators of herm_generators_cases.txt:
# their genus symbol, or refused with the message.
if ! ci_skip herm_generators; then
    while IFS=$'\t' read -r file want; do
        case "$want" in
            "refused "*)
                refused "${want#refused }" $SRC/GENUS_HermitianGenusOfLattice $file stdout ;;
            *)
                got=$($SRC/GENUS_HermitianGenusOfLattice $file stdout 2>/dev/null | head -1)
                echo "--- $file: $got ---"
                [ "$got" = "$want" ] || fail "$file has the symbol $got, expected $want" ;;
        esac
    done < <(grep -v '^#' herm_generators_cases.txt)
fi

if ! ci_skip refused_options usage; then
    # every program built, without its arguments: its usage, naming it
    for prog in $SRC/GENUS_*; do
        case $(basename $prog) in *.*) continue ;; esac
        [ -x "$prog" ] || continue
        refused "$(basename $prog)" $prog < /dev/null
    done
    # and an unknown mode
    refused "GENUS_GenusSymbols count|countodd" $SRC/GENUS_GenusSymbols nomode 1 2
    refused "GENUS_HermitianPieces primes" $SRC/GENUS_HermitianPieces nomode x
    refused "GENUS_SpinorGenera symbol" $SRC/GENUS_SpinorGenera nomode x
fi
# the genus symbols of bad_genus_symbols.txt, one message each
if ! ci_skip refused_options bad_genus_symbols; then
    while IFS=$'\t' read -r sym msg; do
        refused "$msg" $SRC/GENUS_SpinorGenera symbol "$sym"
    done < <(grep -v '^#' bad_genus_symbols.txt)
fi
# the spec files of bad_glue_factors.txt (lines separated by |), and a spec
# file that does not exist
if ! ci_skip refused_options bad_glue_factors; then
    while IFS=$'\t' read -r spec msg; do
        echo "$spec" | tr '|' '\n' > $TMPD/bad.spec
        refused "$msg" $SRC/GENUS_GlueIsometry factors charpoly/A2I2.txt \
            $TMPD/bad.spec Summary stdout
    done < <(grep -v '^#' bad_glue_factors.txt)
    refused "cannot open" $SRC/GENUS_GlueIsometry factors charpoly/A2I2.txt \
        $TMPD/none.spec Summary stdout
fi
# the Hermitian symbols of bad_hermitian_symbols.txt in a CompareFile
if ! ci_skip refused_options bad_hermitian_symbols; then
    printf '&DATA\n FieldPolynomial = 15, 0, 1\n FieldConjugate = "0", "-1"\n Rank = 1\n Determinant = "1"\n/\n\n&METHOD\n CheckSeed = F\n CompareFile = "%s"\n/\n\n&SYSTEM\n OutFormat = "GAP"\n OutFile = "stdout"\n/\n' \
        $TMPD/cmp.txt > $TMPD/hg.nml
    while IFS=$'\t' read -r sym msg; do
        echo "$sym" > $TMPD/cmp.txt
        refused "$msg" $SRC/GENUS_HermitianGenera $TMPD/hg.nml
    done < <(grep -v '^#' bad_hermitian_symbols.txt)
fi
bad_option() {
    ci_skip refused_options "$2" && return 0
    write_nml rank8_det25 "$2" > $TMPD/bad.nml
    refused "$1" $SRC/GENUS_Enumerate $TMPD/bad.nml
}
bad_option "neither 0 nor a prime" 'prime = 4'
bad_option "unrecognized strategy" 'strategy = "nonsense"'
bad_option "jump_draws must be positive" 'jump_draws = 0'
bad_option "unrecognized recognition" 'recognition = "nonsense"'
bad_option "unrecognized isomorphism_bucket" 'isomorphism_bucket = "nonsense"'
bad_option "unrecognized order" 'order = "nonsense"'
bad_option "orbit_random_generators must be nonnegative" 'orbit_random_generators = -1'
bad_option "mixed_deficit and mixed_aut must be nonnegative" 'mixed_aut = -1'
bad_option "seed and failed_draws_factor must be nonnegative" 'seed = -1'

# The lattices over Z and over a quadratic ring given without a number field
# are read and refused with a message, not a crash.
if ! ci_skip refused_rings; then
    printf 'ring Z\ndimension 2\nform\n2 2\n2 1\n1 2\n' > $TMPD/ring_1.txt
    printf 'ring QuadraticImag 1 1\ndimension 1\nform\n1 1\n2\n1 1\n0\n' > $TMPD/ring_2.txt
    for f in $TMPD/ring_1.txt $TMPD/ring_2.txt; do
        status=0
        out=$($SRC/GENUS_HermitianGenusOfLattice $f 2>&1) || status=$?
        [ $status = 1 ] && echo "$out" | grep -q "must be given as" \
            || fail "$(head -1 $f) is not refused, status $status: $out"
        echo "--- $(head -1 $f): refused ---"
    done
fi

ci_tier_end
echo "All the tests of the program modes passed"
touch CI_CONCLUSION
