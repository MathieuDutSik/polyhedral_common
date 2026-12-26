# CLAUDE.md

## Work on `master`, never on a branch

All work goes on `master` directly, in this repository and in the
`basic_common_cpp` and `permutalib` submodules alike. Do not create a branch,
and do not offer to: there is no review-then-merge step here, and a branch
only puts the work somewhere the next clone will not see it.

This is deliberate rather than an oversight. Several clones of `master` are
worked on at once, and it stays workable because the work is on different
parts of the code. When two do touch the same file, the fix is to pull and
merge, not to have branched.

It overrides the usual assistant default of branching before committing to the
default branch. It does not change when to commit: commit when asked, not
otherwise.

## Local runs: one process, at most 10G of memory

By default local runs are one process running with a bound on memory usage of 10G.

The machine is used for many other tasks and should not be blocked by one of
them. So, unless asked otherwise: no parallel builds (`make -j`), no several
programs or tests run side by side, no `mpirun` with more than one process,
and a computation that would go over 10G is stopped or cut down to a smaller
case rather than left to grow.

### Every long or memory-risky run goes through `scripts/run_capped.sh`

    scripts/run_capped.sh <maxGB> <max_seconds> <logfile> <command> [args...]

It polls the summed RSS of the WHOLE process tree and kills it on breach
(exit 137 for memory, 124 for time; the command's own code otherwise), and
appends the reason and the peak RSS to the logfile. Do not write ad hoc
watchdog loops instead: a hand-rolled monitor that watches the PID of a
wrapper (`/usr/bin/time`, a shell) instead of the compute binary is blind,
which is how a GENUS_Enumerate run ate all the machine's memory on
2026-10-25. The tree-based script cannot be blinded that way. macOS has no
enforceable `ulimit -v`, so polling is the mechanism; a very fast allocation
spike can overshoot by what it allocates within one poll interval
(`RUN_CAPPED_POLL`, default 10 s).

To stop a capped run, kill its PID and its children (`pkill -P <pid>; kill
<pid>`), never `pkill -f run_capped.sh`: several sessions use this script at
the same time, and a pattern kill on its name stops every capped run on the
machine, as it did twice to a sweep on 2026-10-27. A pattern, if one is
needed, must contain something only your run has (its log or input file,
your scratchpad path).

### Long and unattended runs: the session must be woken when they end

A Claude session only acts when a message or a tool event arrives. A run
that nobody is notified about leaves the session idle: on the night of
2026-10-27 a 7-minute job was launched with a plain shell `&`, the turn
ended, and nothing ran from 21:40 to 06:04 although computations had been
asked until 06:00.

- Launch every run that outlives the tool call with the Bash tool's
  `run_in_background: true`. Never detach with `&`, `nohup`, `disown` or
  `( ... ) &` inside a foreground call: the harness does not track such a
  job, it sends no completion notification, and nothing wakes the session.
- Keep the PID for stopping (see above) by writing it from inside the
  background command (`echo $$ > queue.pid` as its first statement), not
  by detaching.
- For unattended work (overnight, or while the user is away), put the whole
  plan into one background queue script: the compute batches in order,
  then the analysis scripts that write their results to files. The queue
  advances without the session; the session is woken when it ends or
  fails, and then starts the next queue.
- Never end a turn with planned work outstanding unless a tracked
  background task or an armed Monitor (whose filter catches the end and the
  failures of the run) will wake the session. If neither exists, say
  explicitly that nothing will run until the user writes.
- When a Monitor expires before the run ends, re-arm it; a run that is not
  watched and not tracked is the same as no run.

## `basic_common_cpp/` and `permutalib/` are git submodules — do not edit in place

Both `basic_common_cpp/` and `permutalib/` inside this repo are git submodules of their respective upstream projects. Any edit made directly to a file under either directory will be silently overwritten the next time the submodule is updated and will not propagate to the upstream.

To change a file owned by one of these submodules (e.g. `Temp_common.h`, `Basic_random.h`, `TypeConversion.h`, `Boost_bitset_kernel.h`, `hash_functions.h` in `basic_common_cpp/`; any header under `permutalib/`):

1. Edit the file in the upstream working copy of that submodule.
2. Commit and push the change there.
3. From this repo, run `./update.sh` (which calls `git submodule update --remote`) to advance the submodule pointer, then commit that pointer bump.

If unsure whether a path lives inside a submodule, `cat .gitmodules` lists them.

### Beware: several top-level `src_*` directories are symlinks into `basic_common_cpp/`

`src_basic`, `src_number`, `src_matrix`, `src_comb`, and `src_graph` at the repo root are **git-tracked symlinks** (mode `120000`) pointing into the `basic_common_cpp/` submodule (e.g. `src_matrix -> basic_common_cpp/src_matrix/`). `AGENTS.md` and many `src_export_oscar/*.cpp` files are symlinks too. Editing `src_matrix/Makefile` therefore writes straight into the submodule — the same forbidden edit as above, just disguised, so it must follow the upstream-edit workflow.

`find` / `os.walk` do not follow these symlinks (sweep scripts correctly skip them), but a direct path edit does resolve through them. Before editing any path under a top-level `src_*`, confirm it is a real file, not a symlink: `git ls-files --stage <dir>` (mode `120000` = symlink) or `readlink <dir>`. List them all with `git ls-files --stage | awk '$1==120000'`.

## Print statements must be gated by named `#ifdef` blocks

Free-standing `std::cerr << ...`, `os << ...`, etc. that produce output unconditionally must not be added to the codebase. Every diagnostic line must live inside a named preprocessor gate, in one of six categories with different intents. The suffix is the **context** — usually the source-file area (`SHVEC`, `LATTICE_STAB_EQUI_CAN`, `TSPACE_FUNCTIONS`, …) — never a generic name like `DEBUG`.

The rule is for the library code: the headers and the functions they define. The `main` program files (`.cpp` files with a `main`, such as `POLY_redundancyGroup.cpp`) are the calling code and may print unconditionally: usage text, progress lines, results and the termination message need no gate.

### `#ifdef DEBUG_<CONTEXT>`
For development-time tracing. May print verbosely. **Must not abort, throw, or otherwise affect the execution path** when the macro is undefined or defined. Example:
```cpp
#ifdef DEBUG_SHVEC
  os << "SHVEC: entering enumeration loop, norm_bound=" << B << "\n";
#endif
```

### `#ifdef SANITY_CHECK_<CONTEXT>`
For invariant checking. **Prints only when the invariant is violated**, then signals a programming error (`throw TerminalException{1}` or equivalent). When everything is fine, the block is silent. Example:
```cpp
#ifdef SANITY_CHECK_INVARIANT_VECTOR_FAMILY
  if (!IsSymmetricMatrix(M)) {
    std::cerr << "InvariantVectorFamily: input is not symmetric\n";
    throw TerminalException{1};
  }
#endif
```

A check that is too expensive to run routinely (for example one that runs several methods only to check that they agree) goes under `SANITY_CHECK_<CONTEXT>_EXTENSIVE`. It is precisely not switched on by `-DSANITY_CHECK`, only by defining it explicitly. It starts with a `std::cerr` line saying that the check has begun, so that whoever runs it knows a possibly very long computation is under way, and ends with another one saying that it is done; otherwise it follows the rules above. Example:
```cpp
#ifdef SANITY_CHECK_LINEAR_PROGRAM_EXTENSIVE
  std::cerr << "LP: SANITY_CHECK_LINEAR_PROGRAM_EXTENSIVE, comparing the three "
               "methods of KernelLinearDeterminedByInequalitiesAndIndices\n";
  ...
  std::cerr << "LP: SANITY_CHECK_LINEAR_PROGRAM_EXTENSIVE, done\n";
#endif
```

### Where `TerminalException` is thrown

A `throw TerminalException{1}` in the library code (the headers) signals a
programming error, so it is almost always inside a `#ifdef
SANITY_CHECK_<CONTEXT>` block, as above: the check of an invariant that
holds when the code is right. Each header maps the general `SANITY_CHECK`
onto its contexts (`#ifdef SANITY_CHECK` then `# define
SANITY_CHECK_<CONTEXT>`), so that `-DSANITY_CHECK` turns them all on.

An incorrect input (a value of a namelist out of range, a file that cannot
be read or parsed, a matrix that is not of the expected kind) is not a
programming error: it is detected and the exception thrown in the `.cpp`
program that reads the input, before the library is called, or after a
library function has reported the failure to it (a `std::optional`, a
flag of the result).

The parsing code is the exception: a function that turns a text or a file
into an object (`ParseGenusSymbol`, the `Read*` functions) may throw a plain
`TerminalException{1}`, no guard, even though it is in a header. It checks
its input completely, since the code after it relies on that: not only that
the text can be read, but also that the object exists (a genus symbol that
some lattice has). The message names the input and what is wrong with it.

A computation that cannot be completed is one of four kinds:
- A search that cannot fail when the code is right (a prime not dividing
  the determinant, a lattice with a given symbol, a minimal polynomial):
  the failure is a programming error, under `SANITY_CHECK_<CONTEXT>`. A
  function that ends after such a search ends with the message and the
  throw under the guard, then `__builtin_unreachable();`. An iteration
  count put there as a safety net goes under the guard too.
- A bound on the time or the memory (a group of more than `max_group`
  elements, 2^24 vectors to list): a parameter of the function (a field of
  a bounds struct, an option of the program) or a named constant whose
  comment says what it bounds and how it was chosen, always active: the
  function returns early (an empty `std::optional`, a `too_long` flag of
  the result) and the caller decides. Never a preprocessor macro: an
  `#ifdef` must not change what is computed.
- A numerical failure that cannot be corrected (a precision that cannot
  be reached): a plain `TerminalException{1}`, no guard.
- A case not done (the dyadic ramified Hermitian genus, more than 64
  vectors in a bit mask, an overflow of `size_t`): a plain
  `TerminalException{1}`, no guard, with a message naming the case.

### Nested preprocessor directives are indented

Inside a conditional block, the directives are indented by one space
after the `#` per level, the include guard not counting:
```cpp
#ifdef SANITY_CHECK
# ifdef DEBUG
#  define DEBUG_GENUS_ENUMERATION
# endif
#endif
```

### `#ifdef TIMINGS_<CONTEXT>`
For wall-clock measurement. Prints elapsed times around the operation being measured. Should rely on the in-tree timing helpers (`HumanTime`, `MicrosecondTime`, etc.) so output is consistent. Example:
```cpp
#ifdef TIMINGS_LATTICE_STAB_EQUI_CAN
  MicrosecondTime time;
#endif
  result = ExpensiveCall(...);
#ifdef TIMINGS_LATTICE_STAB_EQUI_CAN
  os << "LATTICE_STAB_EQUI_CAN: ExpensiveCall took " << time << "\n";
#endif
```

### `#ifdef KEY_VALUE_<CONTEXT>`
For machine-readable output that is collected to tune the heuristics offline (the Thompson sampling). Prints lines of the form `KEY=(...) VALUE=(...)`, where the key describes the instance and the choice made and the value is the measurement. Like `DEBUG_`, it must not affect the execution path. Example:
```cpp
#ifdef KEY_VALUE_DUAL_DESC
  os << "DDD: KEY=(DirectFacetOrbitComputation_" << EXT.rows() << "_"
     << std::format("{}", prog) << ") VALUE=(" << time_total << ")\n";
#endif
```

### `#ifdef METHOD_COMPARISON_<CONTEXT>`
For comparing the performance (mainly the runtime) of two or more techniques that compute the same thing: each is run and measured, and the result of one of them is used. Like `DEBUG_`, it must not affect the result. It is distinct from the two neighbouring categories: `KEY_VALUE_` records data on the one method chosen, for offline tuning, and `SANITY_CHECK_<CONTEXT>_EXTENSIVE` runs several methods only to check that they agree. Example:
```cpp
#ifdef METHOD_COMPARISON_MATRIX_GROUP_SIMPLIFICATION
  MicrosecondTime time;
  std::optional<...> opt1 = ExhaustiveReductionComplexityKernel_V1(...);
  os << "|SIMP: ExhaustiveReductionComplexityKernel_V1|=" << time << "\n";
  std::optional<...> opt2 = ExhaustiveReductionComplexityKernel_V2(...);
  os << "|SIMP: ExhaustiveReductionComplexityKernel_V2|=" << time << "\n";
  return opt2;
#endif
```

### `#ifdef TRACK_INFO_<CONTEXT>`
For writing the data of a computation — its inputs, intermediate objects, test problems — to files or to a stream, for offline analysis or to turn a hard case into a test. Like `DEBUG_`, it must not affect the execution path. It is not switched on by `-DDEBUG`: it is enabled per context, or for all contexts by the parent `TRACK_INFO`. It is distinct from `KEY_VALUE_`, which prints measurements in the `KEY=(...) VALUE=(...)` format for tuning a heuristic. Example:
```cpp
#ifdef TRACK_INFO
#define TRACK_INFO_MATRIX_GROUP_SIMPLIFICATION
#endif
...
#ifdef TRACK_INFO_MATRIX_GROUP_SIMPLIFICATION
  write_matrix_group(ListM, "Call_to_ExhaustiveReductionComplexityGroupMatrix");
#endif
```

Existing macros in use can be discovered with `grep -rh '#ifdef \(DEBUG\|SANITY_CHECK\|TIMINGS\|KEY_VALUE\|METHOD_COMPARISON\|TRACK_INFO\)_' src_*/ | sort -u`. Reuse an existing context name when adding to that area rather than inventing a new one.

## Builds must be warning-clean

A build of polyhedral_common code must produce no compiler warnings. The only warnings tolerated are those emitted from upstream third-party headers (Boost, Eigen, GMP, cddlib, MPI, etc.) that we cannot patch. Warnings in code we own — including the submodules `basic_common_cpp/` and `permutalib/` (which should be patched upstream) — are bugs and must be fixed before merge.

When adding code, run a clean build and check the compiler output; do not assume "it worked last time" carries over.

## The integer types: what may be a machine integer

A machine integer wraps around silently, and gives a wrong result rather than
an error. Its use is decided by what the number is, not by how large it is in
the cases at hand:

- **The size of an object that exists in RAM** (the length of a list, an index
  into it): `size_t`.
- **The order of a group, the size of an orbit that is not listed**: `Tint` or
  `TintGroup`, never `size_t` or `int64_t`.
- **A determinant, a discriminant, an index of lattices, a mass**: `T` or
  `Tint`, never `int64_t`. So are their products, and the powers `p^k`.
- **A prime**: `Tint`, as the primes are those of determinants. Only the
  residue arithmetic (the vectors of F_p, the tables modulo p^k) uses
  `T_small_prime`, converted once, where it starts, with
  `UniversalScalarConversion<T_small_prime, Tint>`, which is checked (a
  ConversionError beyond 2^64; the machine-integer conversions are checked
  too, so `ResToSigned` is a ConversionError beyond 2^63). This holds for the primes of a neighbor search too: the
  lists, the options and the results are in `Tint`, and the enumeration of the
  lines at one prime converts it.
- **The entries of a Gram matrix or of a change of basis**: `T` or `Tint`. A
  kernel may use `int64_t` for speed when a bound on all of its intermediate
  values has been checked before, with the `Tint` version run otherwise
  (`OverlatticeFitsInt64` in `src_genera/LocalDensityOverlattice.h`).
- **An exact computation never goes through `double`**: the integer square
  root is `exact_integer_root` or `IntegerSquareRoot`.

A power in a machine integer (the number of vectors of F_p^k to list) is
computed with `CheckedPow` (`src_genera/CheckedArithmetic.h`), which ends with
an error when it does not fit, and not with `MyPow<int64_t>` or a loop of
`*=`. `UniversalScalarConversion` from `Tint` to a machine integer is checked.

When a bug of this kind is found, search for all the others of the same kind;
correcting the one that was seen is not enough.

## No raw pointers

Raw pointers (`T *`, `T const *`, `new`, `delete`, `nullptr` as "absent")
are not used outside a low-level context (a C library interface such as
`std::getenv` or `char *` MPI buffers):
- a value that may be present or not is a `std::optional<T>` (a parameter
  `std::optional<T> const &`), never a pointer that may be `nullptr`;
- an object that is referred to without being owned is a reference (a
  parameter `T const &`, a lambda capture), or, as a struct member, a
  `std::reference_wrapper<T const>` or a shared `std::shared_ptr`;
- an owned object is a value or a `std::unique_ptr`, never `new`;
- the stream chosen by `FILE_PrintStderrStdoutFile` is passed as a
  `std::ostream &` to the code that is run, not stored in a
  `std::ostream *os_ptr` read by a lambda defined before.

## Named structs, not tuples, for data with a meaning

A `std::tuple` or a `std::pair` whose entries have a meaning (a map key
of three counts, a function returning several results) is replaced by a
struct with named fields (and `auto operator<=>(...) const = default;` when
it is a key), so that the reader knows what each entry is. A pair stays
only where the two entries are generic (`std::pair<iterator, bool>`, a
key-value of a map).

## No unused `#include`

An `#include` whose header nothing in the file uses is removed (for
example `<tuple>` once the tuples are gone). A header includes what it
uses itself, rather than relying on what another header pulls in.

## Reuse existing utilities before writing new ones

The repo has accumulated a substantial library of helpers across `basic_common_cpp/src_basic`, `basic_common_cpp/src_number`, `basic_common_cpp/src_matrix`, `src_basic`, `src_matrix`, `src_number`, `src_poly`, etc. Before writing a new helper, search for an existing one:

- For predicates and matrix utilities: `grep -rn 'IsSymmetric\|IsPositive\|RankMat\|ReadMatrix\|WriteMatrix' src_matrix/ basic_common_cpp/src_matrix/`
- For number-theory or type conversion: `basic_common_cpp/src_number/`
- For combinatorial / bitset / hash: `basic_common_cpp/src_comb/`, `basic_common_cpp/src_basic/`
- Use the Serena MCP `find_symbol` / `search_for_pattern` tools rather than re-reading whole files.

If a near-fit exists but isn't quite right, prefer extending or templatizing it over duplicating its body. Two copies of the same logic in different files is a bug — when the original is updated, the copy rots silently.

## Tests live in the CI and in the code, not in `Test_` programs

There are no test programs (`Test_*.cpp`) next to the library code. A test
is one of three things:

1. **A check inside the code**, under `#ifdef SANITY_CHECK_<CONTEXT>` (or
   `SANITY_CHECK_<CONTEXT>_EXTENSIVE` when it is costly, such as computing
   the same object by a second method and comparing), following the rules
   of that section: silent while the invariant holds, a message and a
   `TerminalException` when it does not. A unit test of a function becomes
   such a check in the function itself, run on the inputs the real
   programs give it.
2. **A mode of a regular program** for a computation that only tests need
   (counting the genera of a range of determinants to compare with
   SageMath, a mass computed in several arithmetics, a comparison with
   files of another system). The mode must be general: it takes its cases
   from its input, never from a list written in the code.
3. **The CI**, which is the place of the tests: the cases and the expected
   values are input files of the CI directory (`CI_tests/15B_GenusEnumeration`
   for `src_genera`), and the workflow runs the regular programs on them,
   including a build with the `SANITY_CHECK_` macros of the area defined so
   that the checks of item 1 run.

Nothing specific to a test case is written in the code: no hard-coded list
of polynomials, lattices, primes or expected values in a `.cpp` or a header.
Such data goes into the CI inputs.

### Benchmark programs (`Bench_*`) are not tests

A `Bench_*.cpp` program measures the costs of methods in order to fit the
empirical parameters of a heuristic: which of two methods is predicted
cheaper, a threshold, the constants of a cost model. It checks nothing, so
the ban on `Test_` programs does not apply, and it is kept so that the
parameters can be refitted when the methods or the arithmetics change.

- It takes its lattices (or other cases) from input files, like any
  program, and prints one line of measurements per case.
- The code that uses the fitted parameters says which `Bench_` program and
  which sample they come from, and what the fit gave on it. Example:
  `InvariantFamilyCostBV` in `src_latt/LatticeInvariantFamily.h`, fitted
  with `src_genera/Bench_InvariantCost.cpp`.
- It is not run by the CI. Its measurements are wall-clock times, taken
  under the machine's usual load.

## CI is calendar-scheduled, one workflow per day

`.github/workflows/` follows a deliberately peculiar scheme that avoids saturating CI runners and keeps long-running test matrices spread out across the month. The rules:

1. **Each CI workflow runs at most once per day.** All triggers are `schedule: cron:` based; pushes do not trigger CI. (Workflows can also be fired by hand via `workflow_dispatch`.)
2. **The numeric index in the filename is the day of the month the workflow runs.** A file named `ci_NN_<slug>.yml` (or `ci_NNA_<slug>.yml` / `ci_NNB_<slug>.yml`) fires on day `NN`. For example `ci_14_schedule_full_sweep.yml` runs on the 14th: `cron: "0 0 14 * *"`.
3. **`A` / `B` suffix splits the day across alternating months.** When two workflows share a day, the `A` variant runs in odd months and `B` in even months:
   - `ci_04A_latt_aut_isom_can.yml` → `cron: "0 0 4 1,3,5,7,9,11 *"` (Jan, Mar, May, Jul, Sep, Nov)
   - `ci_04B_cmake.yml`             → `cron: "0 0 4 2,4,6,8,10,12 *"` (Feb, Apr, Jun, Aug, Oct, Dec)

   So an `A` workflow fires every two months; same for `B`; together they cover every month, alternating.

### Practical consequences

- **Adding a new workflow.** Pick an unused day, name the file `ci_NN_<slug>.yml`, and set `cron: "0 0 NN * *"`. If the day is already taken by exactly one workflow that runs every month, convert that workflow to `ci_NNA_*` (odd months) and add yours as `ci_NNB_*` (even months) — update its cron accordingly. If both A and B slots are occupied, pick a different day.
- **You will not see your push trigger CI.** A change merged today will first be exercised by whichever workflow's day comes next. To verify immediately, trigger by hand with `gh workflow run ci_NN_<slug>.yml` (or the Actions UI's "Run workflow" button) — this works because every workflow also declares `workflow_dispatch:`.
- **Reading logs after a failure.** The user fetches CI failure logs via `gh run download` (or downloads the `L_<name>` zip from the Actions UI). When asked to diagnose a CI failure, expect the log location to be provided explicitly; do not assume it is under any particular path.
- **Bi-monthly cadence on `A` / `B` workflows.** An issue introduced just after, say, `ci_10A`'s February run will not be caught by `ci_10A` again until April. If a change is suspected to affect an `A`/`B` workflow, trigger it manually rather than waiting two months.
