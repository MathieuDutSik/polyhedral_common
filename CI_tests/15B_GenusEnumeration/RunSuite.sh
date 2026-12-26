#!/bin/bash
# The tests of src_genera (15B_GenusEnumeration and 19B_AlgebraicModularForms)
# on the cases of the tiers chosen by CI_TIER (Tiers.sh; default all):
#   CI_TIER=10sec_a ./RunSuite.sh            the correctness suite
#   CI_TIER=30sec,5min,long ./RunSuite.sh    the benchmark suite
#   ./RunSuite.sh RunTests TestHermitianGenera   some tests only
# with the programs built as the suite wants them (the correctness suite:
# make -C src_genera CDEFS="-DGMP_POOL -DSANITY_CHECK", the build under
# which the tiers were timed; the benchmark suite: the default build).
# Every test is run, each must leave its CI_CONCLUSION; the failures are
# listed at the end (exit status 1). The tests:
TESTS_15B="RunTests RunIsometryMassTests RunEnumerateIsometryTests
RunGlueIsometryTests RunProgramModesTests CharPoly Group HomCount Sanity
TestIndefiniteRepresentatives TestHermitianIndefinite TestHermitianEnumeration
TestHermitianGenera TestLocalDensity"
TESTS_19B="TestAlgebraicModularForms TestHermitianAlgebraicModularForms
TestQuadraticAlgebraicModularForms"
# RunArithmeticTests.sh is not in it: it wants the build with every
# arithmetic (ENABLE_BOOST_TYPES=1).
#
# GAP is ../../gap.sh (the CI), else gap.sh of the PATH.
cd "$(dirname "$0")"
DIR_15B=$(pwd)
DIR_19B=$DIR_15B/../19B_AlgebraicModularForms
export CI_TIER=${CI_TIER:-all}
if [ -x ../../gap.sh ]; then
    GAP=$(cd ../.. && pwd)/gap.sh
else
    GAP=gap.sh
fi
LIST=${*:-$TESTS_15B $TESTS_19B}
failures=
summary=
for t in $LIST; do
    case " $(echo $TESTS_19B) " in
        *" $t "*) cd "$DIR_19B" ;;
        *) cd "$DIR_15B" ;;
    esac
    rm -f CI_CONCLUSION
    echo "=== $t (CI_TIER=$CI_TIER) ==="
    start=$(date +%s)
    case "$t" in
        CharPoly) bash RunCharPolyTests.sh charpoly_tests_ci.txt ;;
        Group) bash RunCharPolyTests.sh group_tests_ci.txt ;;
        HomCount) bash RunCharPolyTests.sh homcount_tests.txt ;;
        Sanity) bash RunCharPolyTests.sh sanity_tests.txt ;;
        Run*) bash "$t.sh" ;;
        Test*) "$GAP" < "$t.g" ;;
        *) echo "unknown test $t" >&2 ;;
    esac
    elapsed=$(( $(date +%s) - start ))
    if [ -f CI_CONCLUSION ]; then
        status=ok
    else
        status=FAILED
        failures="$failures $t"
    fi
    rm -f CI_CONCLUSION
    summary="$summary$(printf '%-36s %-6s %5d s' "$t" "$status" "$elapsed")\n"
done
echo "=== summary (CI_TIER=$CI_TIER) ==="
printf "$summary"
if [ -n "$failures" ]; then
    echo "FAILED:$failures"
    exit 1
fi
echo "All the tests passed"
