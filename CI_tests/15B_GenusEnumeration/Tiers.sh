# The tiers of the test cases, sourced by the Run*.sh scripts.
#
# Every case has a name, "function arg1 arg2" (the first two arguments of the
# function that runs it) or a fixed label, and a family, the script. Its
# time under the SANITY_CHECK build is recorded in tiers/FAMILY.txt, written
# by MakeTiers.py from the CI_CASE_TIME lines of a run: the lines
# "name<TAB>tier<TAB>sel<TAB>seconds", the tier one of
#   10sec  at most 10 s
#   30sec  10 s to 30 s
#   5min   30 s to 5 min
#   long   beyond 5 min
# and sel "a" for the selection of the tier (one case per kind, see
# MakeTiers.py), "-" otherwise.
#
# CI_TIER, a comma separated list, chooses the cases run: "10sec" all the
# cases of the tier, "10sec_a" its selection, "all" every case (the default).
# CI_QUICK=1, if CI_TIER is not set, is CI_TIER=10sec. A case not in
# tiers/FAMILY.txt (a new one) is always run, and reported as untimed.
#
# CI_EXCLUDE, a file of this directory with lines "FAMILY<TAB>name" (#
# comments), leaves out these cases whatever the tier: those too long for a
# build other than the one they were timed with (extensive_exclude.txt, for
# the SANITY_CHECK_*_EXTENSIVE).
#
# Usage in a script:
#   . ./Tiers.sh
#   ci_tier_begin FAMILY
#   my_case() { ci_skip my_case "$1" "$2" && return 0; ...; }
#   if ! ci_skip label; then ...; fi
#   ci_tier_end
# The time of a case runs from its ci_skip to the next ci_skip or to
# ci_tier_end, printed as "CI_CASE_TIME FAMILY seconds name".
#
# The times are written and compared with LC_ALL=C: in a locale with a
# decimal comma awk prints "2,0", which it then compares as a string with the
# bound of the tier, and which MakeTiers.py does not read.

if [ -z "${CI_TIER:-}" ] && [ "${CI_QUICK:-0}" = 1 ]; then
    CI_TIER=10sec
fi
CI_TIER=${CI_TIER:-all}

# the wall clock in seconds: EPOCHREALTIME (bash 5), else perl, else date
ci_now() {
    if [ -n "${EPOCHREALTIME:-}" ]; then
        echo "${EPOCHREALTIME/,/.}"
    elif command -v perl > /dev/null; then
        perl -MTime::HiRes=time -e 'printf "%.3f\n", time'
    else
        date +%s
    fi
}

ci_tier_begin() {
    ci_family=$1
    ci_tier_file=tiers/$1.txt
    ci_current=
    ci_n_run=0
    ci_n_skip=0
    # an exclusion that cannot be read would run the cases it leaves out
    if [ -n "${CI_EXCLUDE:-}" ] && [ ! -r "$CI_EXCLUDE" ]; then
        echo "Tiers.sh: cannot read CI_EXCLUDE=$CI_EXCLUDE" >&2
        exit 1
    fi
    ci_n_untimed=0
    ci_n_beyond=0
}

ci_close() {
    if [ -n "$ci_current" ]; then
        local sec
        sec=$(LC_ALL=C awk -v a="$ci_start" -v b="$(ci_now)" 'BEGIN { printf "%.1f", b - a }')
        echo "CI_CASE_TIME $ci_family $sec $ci_current"
        # a case beyond the bound of its tier: reported (the times vary with
        # the machine), to be timed again (MakeTiers.py)
        if [ -n "$ci_bound" ] && LC_ALL=C awk -v s="$sec" -v b="$ci_bound" 'BEGIN { exit !(s > b) }'; then
            echo "CI_BEYOND_TIER $ci_family $sec > $ci_bound $ci_current"
            ci_n_beyond=$((ci_n_beyond + 1))
        fi
        ci_current=
    fi
}

# whether the tier $1 with the selection flag $2 is chosen by CI_TIER
ci_chosen() {
    local want
    for want in ${CI_TIER//,/ }; do
        if [ "$want" = all ] || [ "$want" = "$1" ] \
               || { [ "$want" = "$1_a" ] && [ "$2" = a ]; }; then
            return 0
        fi
    done
    return 1
}

# ci_skip NAME...: status 0 if the case is not run; otherwise its time is
# measured from here
ci_skip() {
    ci_close
    local name="$*" entry
    name=${name//$'\t'/ }
    name=${name//$'\n'/ }
    if [ -n "${CI_EXCLUDE:-}" ] \
           && grep -qxF "$ci_family"$'\t'"$name" "$CI_EXCLUDE"; then
        echo "CI_EXCLUDED $ci_family $name"
        ci_n_skip=$((ci_n_skip + 1))
        return 0
    fi
    entry=
    if [ -f "$ci_tier_file" ]; then
        entry=$(awk -F'\t' -v n="$name" '$1 == n { print $2, $3; exit }' "$ci_tier_file")
    fi
    if [ -z "$entry" ]; then
        if [ "$CI_TIER" != all ]; then
            echo "CI_UNTIMED $ci_family $name"
        fi
        ci_n_untimed=$((ci_n_untimed + 1))
    elif ! ci_chosen $entry; then
        ci_n_skip=$((ci_n_skip + 1))
        return 0
    fi
    ci_bound=
    case "${entry%% *}" in
        10sec) ci_bound=10 ;;
        30sec) ci_bound=30 ;;
        5min) ci_bound=300 ;;
    esac
    ci_n_run=$((ci_n_run + 1))
    ci_current=$name
    ci_start=$(ci_now)
    return 1
}

ci_tier_end() {
    ci_close
    echo "CI_TIER $CI_TIER: $ci_n_run cases of $ci_family run ($ci_n_untimed untimed, $ci_n_beyond beyond their tier), $ci_n_skip skipped"
}
