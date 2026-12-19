# The quick check of a change (a few minutes): with CI_QUICK=1 in the
# environment, the cases listed in slow_cases.txt (more than 10 seconds
# each) are skipped. A case is named by its function (or loop) and its
# first two arguments, as is_slow_case receives them.
is_slow_case() {
    [ "${CI_QUICK:-0}" = 1 ] && grep -v '^#' slow_cases.txt | grep -qxF "$*"
}
