# TODO

## Dual description: speed up the double description (the workhorse)

The double description (`src_poly/POLY_DualDesc_double_description.h`) is what
copes with the degenerate cut / metric / TSP / perfect-form cones that dominate
this codebase (lrs reverse-search explodes on them). It is COMBINATORICS-bound:
the Fukuda-Prodon adjacency bitset scan dominates, not arithmetic (measured -
mpq and int64 kernels are within noise; a TryInt64 attempt/fallback was tried
and reverted as neutral). So the levers are all combinatorial/structural, taken
from reading normaliz `source/libnormaliz/full_cone.cpp` (which computes support
hyperplanes with the polar dual of our kernel). Ranked by expected payoff:

1. **Parallelization** -- the single biggest practical lever, and our
   architecture already suits it. The sign-classification loop and the
   positive/negative pair matching are embarrassingly parallel (per-thread
   `new_rays` buffers merged after the loop). The symmetry Adjacency
   Decomposition is also embarrassingly parallel across orbit representatives.
   For our scale this dwarfs any single-core tweak (cf. mplrs near-linear MPI
   scaling; normaliz parallel pyramid evaluation).
2. **Simplicial-ray fast path.** Rays whose tight set has exactly d-1 rows
   ("simplicial") admit direct enumeration of their (d-2)-subsets; matching
   positive/negative simplicial pairs through a hash map replaces the quadratic
   pair loop on the simplicial part (normaliz: `Pos_Simp`/`Neg_Simp` deques in
   `find_new_facets`). `zero_count` already classifies rays for free.
3. **Adaptive adjacency test.** Complement the Fukuda-Prodon comparison test
   with a fraction-free rank test (rank of the common tight rows must be d-2)
   and choose per-pair by a cost estimate. The rank test wins in the degenerate
   regime (large tight sets, long `row_tight` candidate lists, CUT polytopes);
   comparison wins when the answer is mostly "not adjacent" (normaliz
   full_cone.cpp ~line 2611).
4. **Pyramid decomposition** (Bruns & Ichim, J. Symbolic Computation 74, 2016).
   Past a pair-count threshold, replace global matching: for each negative
   ray r, the new rays adjacent to r are the extreme rays of the subcone cut
   out by the inequalities tight on r plus the inserted inequality -- a small
   recursive dual description. Independent subproblems, parallelizes well.
   Largest restructuring, so last; but it is THE algorithmic win for degenerate
   cones (what lets normaliz survive the pos x neg explosion).

Re-run the benchmark trio after each step. Evidence (2026-08-04, single-thread,
normaliz 3.11.1 no-OpenMP; s; ContactE8 240x9/19440, Example3 48x21/11432,
CUT_K7 64x22/116764):

| method                   | ContactE8 | Example3 | CUT_K7 |
|--------------------------|-----------|----------|--------|
| internal cdd (mpq_class) | 0.43      | 0.49     | 51     |
| normaliz                 | 0.13      | 1.10     | 36     |

normaliz wins where intermediate cones are simplicial-rich (ContactE8, 3x) and
on degenerate CUT_K7 (1.4x), loses on Example3 (2.2x): its edge is algorithmic
and bounded, worth importing but not a rewrite-level gap.

## Dual description: other algorithm families (literature survey 2026-08)

Honest framing: the vertex/facet enumeration ("representation conversion")
problem has NO known algorithm polynomial in input+output size (open problem).
There is no untapped serial family that would revolutionize facet enumeration
of degenerate symmetric polytopes -- the field's answer for exactly our inputs
IS double description + symmetry decomposition + pyramid decomposition +
parallelism, which we have or are planning above. Fourier-Motzkin is correctly
excluded (intermediate-redundancy explosion). Ranked verdict on the rest:

- **Primal-dual driven by our internal DD as the oracle** (Bremner-Fukuda-
  Marzetta, DCG 1998). We have pd_lrs (primal-dual with lrs as checker); the
  distinct idea is to use our fast ring-arithmetic DD as the LP/adjacency
  oracle instead. Payoff: avoids the intermediate non-facets that pure
  insertion generates -- output-sensitive-ish when facets << intermediate ray
  count. Moderate novelty, low effort (we own the pieces). Worth a prototype
  in POLY_DirectDualDesc.
- **Lawrence signed decomposition / volume-by-descent** (Normaliz volume
  paper, 2021). Only if exact VOLUME becomes a goal: volume as a signed sum
  over simplices from one apex, no stored triangulation. Not facet enumeration.
- **Skip (assessed, not worth it for our workload):**
  - Normaliz project-and-lift / dual mode -- solve lattice points / Hilbert
    bases, a DIFFERENT problem, not dual description.
  - BDD-based 0/1 enumeration (Behle-Eisenbrand azove) -- enumerates 0/1
    VERTICES given inequalities; for cut polytopes the vertices are already
    known, the hard direction is facets. Niche.
  - Optimization-oracle combinatorial generation (Merino-Mutze, SIAM J Comp
    2023, O(t_LP log n) delay) -- elegant and exact but VERTICES only, needs
    combinatorial structure; does not touch facets.
  - Gift-wrapping / output-sensitive oracle hulls (Emiris-Fisikopoulos) --
    floating-point / low-dimensional / projection-oriented, subsumed.

Refs: Bremner-Dutour Sikiric-Schurmann (representation conversion up to
symmetry, arXiv:math/0702239); Bruns-Ichim (pyramid decomposition, JSC 74);
Bremner-Fukuda-Marzetta (primal-dual, DCG 20:333, 1998); Avis-Jordan (mplrs,
MPC 2017; comparative results, arXiv:1510.02545); Behle-Eisenbrand (BDD 0/1,
ALENEX 2007); Merino-Mutze (arXiv:2304.08567); Seidel (Handbook chap. 26).

## Adjacency decomposition: order of the orbits and the Balinski criterion

The undone orbits of facets are processed by increasing incidence
(`FuncGetMinimalUndoneOrbit`, the map `CompleteList_SetUndone` is keyed by the
incidence), and the computation stops when the number of undone facets is at
most `CritSiz = rank - 2` (Balinski) or when the undone facets have a common
vertex (`ComputeIntersectionUndone`). The order is chosen for cheapness, but
it can prevent the Balinski stop and so cost a full extra dual description.

Measured on the local cone of the Igusa polyhedron at E6 (14319 rays,
dimension 21, group of order 51840, 7276 s with FLINT). Inside its facet A
(X[v] >= 1, 8565 rays, rank 20, so `CritSiz = 18`) the two expensive orbits
are the ridges A cap A':

  |v.w| = 1 : 5409 rays, orbit of 20 facets, 4038 s (direct normaliz)
  v.w = 0   : 4577 rays, orbit of 15 facets, 1361 s (direct normaliz)

By increasing incidence the 4577 orbit is done first; then 20 facets remain,
more than 18, and the 5409 orbit has to be done as well. Doing the 5409
orbit first leaves 15 <= 18 undone facets and the Balinski criterion skips
the 4577 orbit: 1361 s saved, 19% of the whole computation.

Idea: when the orbits that remain are few and expensive, choose the next one
so that the facets left undone fall under `CritSiz` (or have a common
vertex), e.g. by orbit size, rather than always the smallest incidence. The
instances are in `POLY_igusa/DualDesc_E6_local_cone/` (local cone, facet A
and the two ridges).

## Adjacency decomposition: the split decision sees the passed-down group, not the full one

The Splitting heuristic is evaluated in `DUALDESC_AdjacencyDecomposition_and_insert`
on the group passed down to the face (its stabilizer in the group of the parent),
while the full linear automorphism group of the face is computed only afterwards,
by AdditionalSymmetry, and only in the split path. So a large face can be refused
the split for lack of symmetry it actually has.

Measured on the local cone of E6 (2026-11-26), faces of the 4577 ray ridge A cap
A' (itself passed down with a group of order 96, full group 192):

  face of 1939 rays, rank 18: stabilizer 16 in the ridge group, full group 96
  face of  857 rays, rank 17: stabilizer 16, full group 16

The full group is now cheap above 1000 vertices (subset method: 0.4 s for the
1939 rays, 1.3 s for the 4577 rays), against more than 10 minutes for a direct
dual description at that size. Computing it before the decision for the faces
with more than 1000 vertices would cost little and let the rule see the true
symmetry; below 1000 vertices the order would stay as it is, AdditionalSymmetry
being useless in the no-split path. For now the instances override the default
Splitting heuristic with the rule `incidence > 1000 groupsize > 10 split` placed
before `level > 1 nosplit` (the `heuristics/Split.heu` of
`POLY_igusa/DualDesc_E6_local_cone/` and `DualDesc_Gauss4_E8_local_cone/`), which
compensates by a low threshold on the passed-down group; the default is
unchanged.

Method comparison on the ladder of faces of that ridge (direct, trivial group,
10 GB / 10 min caps, 2026-11-26): lrs and pd_lrs drop out at 267 and 174 rays
(degeneracy), bb at 857 rays; cdd and normaliz finish the 857 ray face (68 s and
42 s, 67 MB) and not the 1939 ray face in 10 min (cdd 248 MB, normaliz 1.2 GB).
The reverse problem (the 486 facets of the 857 ray face as input) is done by bb
in 1 s and by none of the others in 10 min (normaliz past 10 GB), so the choice
of the method depends on the direction.

## Integer arithmetic of the dual-description kernels (normaliz / lrs / bb / dd)

Background: the kernels currently run their machine-integer fast path over the
deferred-overflow TryCarryInt64 (exact per-operation detection, exact-ring
fallback). Micro-benchmarks (Apple Silicon) put the per-operation checking
cost at 1.6x-3x over raw int64_t on the hot loop shapes (scalar product, FM
combination, Bareiss row); end-to-end the arithmetic share is smaller, so the
observed whole-run overhead against a raw-int64 implementation is ~1.1x-1.4x.
The reference Normaliz long-long mode is NOT rigorous (unchecked hand-unrolled
scalar products; range checks applied to results after products that may
already have wrapped, which is UB); we do not want to copy that. The items
below are the rigorous ways to close the gap.

* **Hadamard-certified raw int64 for dimension <= 15.** For a submatrix with
  entries bounded by G, every Bareiss intermediate is a product of two
  consecutive minors, so Had_k(G) * Had_{k+1}(G) < 2^63 with
  Had_k(G) = (G*sqrt(k))^k certifies the whole elimination a priori --
  no runtime checks at all. With G = 1 this holds up to dimension ~15
  (fails at 16: ~1.4e20). Same regime covers scalar products and FM
  combinations (facet coefficients bounded by Had_{d-1}(G)). Applicable to
  all four backends on low-dimensional (sub)problems; useless at d ~ 98,
  where the Hadamard bound is ~1e96 while the measured coefficients on the
  P_9_6 hard family are <= 96.

* **Precondition-gated raw int64_t for high dimension.** Runtime-gated, but
  rigorous (contrast Normaliz): verify the precondition BEFORE running a
  block raw, never check results after possibly-wrapped operations.
  Invariants: generator entries <= G (checked at input conversion), stored
  facet coefficients <= B (checked at the number_hyperplane choke point,
  after gcd reduction), with B = sqrt(2^62 / (dim * G)); then every
  intermediate of a scalar product (<= dim*G*B) and of an FM combination
  (<= 2*dim*G*B^2) is provably wrap-free. For Bareiss eliminations track the
  max workspace entry E per step (one compare per write) and require
  2*E^2 < 2^63 before each row update; violation falls back per call
  (rank: to the comparison test), per object, or per run (to TryCarryInt64,
  then the exact ring). Measured headroom on the P_9_6 hard family:
  facet coefficients <= 96 against a budget of ~2.2e8 (the
  NMZ_COEFF_STATS instrumentation in POLY_DualDesc_normaliz.h measures
  this; the max-Bareiss-entry counterpart is still to be measured).
  Expected gain: the arithmetic share only, est. 5-15% on the hard family.

* **NEON widening multiplies for the classification loop.** AArch64 NEON has
  no 64x64 vector multiply (and AVX2 none either; vpmullq is AVX-512DQ), so
  int64 loops cannot vectorize on current targets -- this is why
  TrySimdInt64 cannot beat TryCarryInt64 there (measured: it is 10-30%
  slower; kept selectable via POLY_NORMALIZ_TRY_SIMD / POLY_LRS_TRY_SIMD for
  future ISAs). But 32x32->64 widening multiplies (smull/smlal) DO exist:
  when the tracked bounds certify coefficients < 2^31 (P_9_6 family: <= 96),
  storing facet normals as int32 makes the scalar products of the
  classification loop vectorizable 2-4 wide with 64-bit accumulation.
  To be pursued after the precondition-gated int64 mode exists, since it
  reuses the same bound bookkeeping.

## Shortest-vector enumeration: the native-integer fast path (disabled)

`src_latt/Shvec_exact.h` carries a complete int32_t / int64_t enumeration
path, currently OPT-IN behind `ENABLE_SHVEC_FAST_PATH` and therefore off.
It is correct and fully tested; it is disabled because it does not suit the
size regime of our current workloads, not because it is doubtful.

What it does: `computeIt` clears the denominators of the Gram matrix (factor
`D`) and of the coset (`cden`), computes a priori bounds on every quantity the
enumeration will form (Bareiss data and its intermediates, the state
Ttil / Bvec / Hval, the range-test products, the sanity-block norm), and if
that master bound is below 2^29 / 2^61 runs the SAME kernel instantiated at
int32_t / int64_t, else falls back to exact arithmetic. The kernel is
fraction-free (Bareiss `d` and `Nmat` instead of Cholesky quotients) and takes
a coset denominator so a fractional coset stays integral.

Measured (2026-08-21/22, interleaved A/B/C, 2 reps, counts identical):

| case        | ref   | nofast | final | structural | fast path |
|-------------|-------|--------|-------|------------|-----------|
| Coxeter9_5  | 33.01 | 32.83  | 33.25 | -0.5%      | +1.3%     |
| B_i67       | 14.53 | 14.28  | 14.54 | -1.7%      | +1.8%     |
| B_i29       | 13.95 | 13.82  | 13.97 | -0.9%      | +1.1%     |
| imag d=-23  |  5.00 |  4.89  |  5.11 | -2.2%      | +4.5%     |
| imag d=-19  |  2.91 |  2.87  |  2.94 | -1.4%      | +2.4%     |

Enumeration alone IS about 2x faster in native integers (E8 micro-benchmark:
2.0x at 624 vectors, 1.9x at 14k, tapering to 1.1x at 920k where the
per-vector int64 -> mpz output conversion dominates). But every `computeIt`
call pays a preparation that scales with the MATRIX, not with the number of
vectors: coset denominator scan, `Cnum`, the master-bound backward recursion,
and converting the Gram matrix and Bareiss data to the native type. On shells
of 10 to 500 vectors that exceeds the win -- note the regression is worst
exactly on the case with the smallest shells (imag d=-23, n_row median 10).

Perspectives, in order of expected payoff:

1. **Hoist the per-call preparation into `CVPSolver`, as was done for the
   Gram-only part (`ShvecFastPrep`).** Across a `fixed_norm_vectors` sweep the
   coset is fixed and only the bound changes, so `Cnum`, the native-type
   conversions and part of the master bound could be computed once per solver.
   This attacks the actual cause and could plausibly turn +1.3% into a small
   negative. Uncertain payoff, real work.
2. **Enable it for the large-lattice tools.** The 2x regime is real; nothing
   in the iso-Delaunay work reaches it, but `LATT_*` on higher-dimensional
   lattices (dim 16+ canonicalization, `LATT_ComputeShortestOrbits`) should.
   Measure there before choosing a default; the switch is one macro.
3. **A size predicate** choosing the path per call. Only worth it if 1 fails,
   since a good predicate needs the shell size, which is not known in advance.

What was kept from the effort because it is an unconditional win (measured
-0.5% to -2.2%, same sign on all five cases): the Bareiss decomposition moved
into `FullGramInfo` (computed once per matrix instead of once per `computeIt`
call -- it is 12-14% of a small enumeration: 4.1 / 10.9 / 30.5 us against
shells of 25.0 / 72.4 / 230.2 us for A4 / A6 / A9), the loop-scope hoisting of
`num` / `quot`, and the removal of the superseded `Infinitesimal_*` helpers.

## Insertion order of the incremental methods (measured 2026-09, Perf(E8))

The dual description of a cone does not depend on the basis: if `B = A X` with
`X` invertible then the face lattice is the same. The work of the incremental
methods does depend on it, because the insertion order is the lexicographic
order of the rows, which is not a linear invariant. Feeding Perf(E8) in a
reduced basis (max entry 36 -> 2) made the whole run 4% SLOWER instead of
faster, and that is the tip of a larger effect.

Everything below is measured on the facets of the perfect domain of E8 (rank
35, up to 13M facets) with the `rank_face_at_least` call counter, which is
deterministic: it is immune to machine load, so variants can be compared
without timing noise and without repetitions. The counter and the two hooks
used are in `POLY_DualDesc_normaliz.h`, all default-off: `NMZ_COEFF_STATS`
(counters), `NMZ_ORDER_KEEP_INPUT` (skip the internal lexicographic sort and
take the caller's row order), `NMZ_ADAPTIVE_ORDER=1|2|3` (cddlib's
min/max/mix cutoff rules, applied while the facet list is below
`NMZ_ADAPTIVE_LIMIT`).

What is established:

* **The work is a function of the insertion permutation alone.** Random
  permutations with the same seed give bit-identical counts on two different
  coordinate systems. Coordinates reach the algorithm through exactly one
  channel, the order the lexicographic sort induces.
* **Coefficient size is not the lever, at least once inside machine
  integers.** With the permutation held fixed, the reduced and unreduced forms
  of the same facet run in 163.6s and 162.8s: no difference. Both are in
  TryInt64, where a multiplication costs the same for operands 2 and 25.
  Reduction pays only when it changes the arithmetic width class (mpz limbs,
  or keeping a computation inside int64 that would otherwise overflow), not
  when it merely makes small numbers smaller.
* **The basis-induced spread is large.** Same cone, 7 bases (generated,
  reduced, 5 random unimodular), same lex order: 7.53M to 13.71M rank calls,
  a factor 1.82, for identical output. Correlation between maximum coefficient
  and work: 0.13, i.e. none. The best basis has entries up to 41, the reduced
  one with entries at most 2 sits in the slow half.
* **The spread across orderings is larger still**, up to 39x between the best
  and the worst of the tried orders on one facet.

What was tried and does NOT work:

* **A static invariant order.** Sorting the rows by an invariant profile of
  `M = A (A^T A)^-1 A^T` (invariant since `M(AX) = M(A)`) does deliver exact
  invariance -- the same count to the digit in both bases -- but it is 2.3x
  slower than lex. On a configuration with many symmetries most rows share a
  profile and the key degenerates into ties broken by index.
* **The cddlib cutoff rules.** Over 8 facets, wall clock with the rule's own
  cost included: mincut 0.88 of lex but 3 wins against 4 losses, maxcut 1.07,
  mixcut 1.16. The mincut aggregate rests on a single case (und_47_829,
  276504 -> 25893 rank calls) and it loses by 4x elsewhere. They are also NOT
  invariant: mincut gives 4.58M and 8.36M on the two bases of the same cone,
  because ties in the cutoff count are broken by index and the start simplex
  still comes from the lexicographically sorted rows. Adaptivity alone does
  not buy invariance.
* **revlex** is 0.72 of lex in aggregate over 15 facets and wins 9 times out
  of 15, but loses by 3.15x in the worst case. Not enough to switch the
  default, and note that Fukuda-Prodon recommend lex, not revlex; cddlib
  offers LexMin and LexMax as separate options, which is what one does when
  neither dominates.

Where to go next:

1. An invariant order that is also good. Invariance requires the order, the
   tie-break AND the start simplex to be invariant; the canonical form of
   `CanonicalizationPolytopePair` provides all three but costs a graph
   canonicalization. Worth measuring on a family with fewer symmetries, where
   the profile key does not degenerate.
2. Widen the corpus before concluding anything. Everything here is facets of
   one cone, unusually symmetric. The same measurements on the cut / metric /
   TSP families may well rank the orders differently.
3. The same question applies to `POLY_DualDesc_double_description.h`, which
   uses the lexicographic-minimum order and takes its initial basis as the
   first d independent rows in that order: both move under a change of basis.
   The reverse search is immune by construction, its order being on variable
   indices and not on coordinate values, which the measurements confirm (1.00
   ratio between the two bases).

Outcome (2026-11-27): facet coordinates. Changing the basis so that the
coordinates are the values on a full rank set of facets of large incidence
(`FullRankFacetSetBasis`, the facets of `GetFullRankFacetSet` by decreasing
incidence) makes the lexicographic order insert the rows of a large face first,
and the intermediate cones stay small. It is the `ApplyReorder` heuristic
(default no, applied only for cdd, normaliz and beneath_beyond).

* Why: the bad orders fail by the blow up of the intermediate sizes within the
  first few dozen insertions (cdd on a face of 857 rays of the local cone of
  E6: 166901 rays after 44 insertions, against at most 58729 over the whole run
  in a good basis and 1299 in facet coordinates). The good basis that made the
  face fast had leading coordinates that are valid inequalities with many
  zeros. Facets of small incidence do not do it (17 facets of 16 rays: as slow
  as a random basis), independence alone is not enough; the order among the
  chosen facets matters little.
* Local cone of E6, direct methods on its faces, as given / in facet
  coordinates (GetFullRankFacetSet included), normaliz: 857 rays 42 s (good
  basis) or > 10 min / 0.23 to 0.37 s; 1242 rays 2 min 55 s / 0.7 s; 1939 rays
  > 10 min / 3.7 s; ridges of 4577 and 5409 rays 1361 s and 4038 s (uncapped
  run) / 3 min 38 s and 6 min 18 s. normaliz beats cdd by 1.5 to 2.5x there.
  The whole dual description of the cone: 7276 s before, 3 min 59 s with the
  split above 2000 vertices, the sampling for the initial facets and the
  reordering from 200 vertices (`POLY_igusa/DualDesc_E6_local_cone/`).
* Facets of Perf(E8) (rank 35, incidence 47 to 52, up to 636760 facets):
  normaliz 2.5 to 3.7x faster in facet coordinates, cdd only 1.1 to 1.6x. The
  gain is smaller when the output is large and the input small.

Open: the default of the heuristic (a rule on delta and the program), the
choice of the facets (more than a full rank set, or the facets of a sampling),
and whether another invariant order does better still.

## LLL seeding of the shortest-vector enumerator (NOT attempted)

`CVPSolver` (`src_latt/Shvec_exact.h:973`) seeds the Fincke-Pohst enumeration
with `LLLreducedBasisDual`. Sixteen files depend on that enumerator: the
Delaunay codes, root systems, invariant vector families, Vinberg, Lorentzian
perfect forms, robust covering, Rankin. It is the workhorse.

On the reduction benchmark (`src_latt/TEST_ReductionBenchmark`) the dual
variant is the WORST of the available reductions: quality reached in 28 of 45
cases against 44 for direct LLL, geometric-mean squared orthogonality defect
34.07 against 21.30, and on vector families one to five orders of magnitude
worse on the facet-coefficient estimate. The comment in `ClassicLLL.h` says
the two "should work just as well"; on these measures they do not.

That is NOT sufficient reason to change it, and it has deliberately not been
changed. Enumeration cost depends on the SHAPE of the Gram-Schmidt profile,
not on the orthogonality defect, and reducing through the dual can give a
better profile for the enumeration tree while being a worse reduction by every
measure applied above. The dual seeding may well be deliberate and right.

If revisited, the experiment is: instrument `computeIt` with a node counter,
then run the existing shell computations seeded by direct / dual / seysen /
deep and compare NODE COUNTS, not defects. Only that settles it. Note the
general warning that applies here: a past attempt at reduced arithmetic in
this area produced a performance regression, so any change must be measured
end to end on real workloads before being adopted.

## Shortest-vector enumeration in floating point, as PARI does (NOT attempted)

The enumeration of `CVPSolver` (`compute_minimum` / `computeIt` in
`src_latt/Shvec_exact.h`) runs Fincke-Pohst in exact rational arithmetic, and
on large shells that is the dominant cost. Measured 2026-10-27 on the Leech
lattice (196560 minimal vectors, Gram matrix built from the Golay code):

| enumeration of the minimal vectors        | time   |
|-------------------------------------------|--------|
| ours, flint (inside `LATT_Canonicalize`)  | 13.0 s |
| ours, gmp, LLL-reduced input              | 60 s   |
| ours, gmp + `ENABLE_SHVEC_FAST_PATH`      | 53 s   |
| PARI `qfminim`, default (flag 0)          | 0.37 s |
| PARI `qfminim`, flag 2 (`fincke_pohst`)   | 4.4 s  |

The profile is all `gmpz_mul` / `gmpz_gcd` / `gmpq_aors`. The enumeration is
half of the 25.4 s Leech canonicalization (`plesken_souvignier` method; the
rest: orbit-split prefix selection 7.0 s, automorphism group 3.7 s).

What PARI does (`src/basemath/bibli1.c`, `minim0_dolll`; `qfauto` uses the same
code through `minim0_zm`):

1. It accepts only an integer Gram matrix and LLL-reduces it exactly
   (`lllgramint`), so the Cholesky coefficients satisfy |q_ij| <= 1/2.
2. The Gauss reduction is done in multiprecision reals (exact rational if that
   fails) and then cast to C `double`.
3. The whole enumeration runs in `double` (partial norms, centers) and `long`
   (coordinates): a few multiply-adds, one `sqrt` and one `floor` per node,
   no exact arithmetic at all.
4. The bound is `B * (1 + 1e-10)`; the norms being integers, the slack only
   keeps the norm-B vectors from being lost to rounding.
5. There is NO exact check of the output and no certified error bound: the
   norm of a vector is its double value rounded. The only failure detected is
   a bound too large for a `long` / `double` (`pari_err_PREC`). PARI's speed
   rests on a heuristic: integer input plus LLL makes the doubles good enough.

The careful variant (flag 2, `fincke_pohst`) does two LLLs, works in
multiprecision reals with comparisons that count a difference only when it is
about 24 bits above the rounding noise, and catches precision errors: 12x the
cost of flag 0 on Leech.

Why the native-integer fast path above does not get there: it keeps the EXACT
algorithm (Bareiss data, scaled numerators, exact divisions and floors) and only
changes the number type, so the work per node is the same and there is a
per-call preparation on top. Doubles change the algorithm itself: exact
arithmetic would be paid per output vector, not per node.

Proposed design, rigorous where PARI is not:

1. Enumerate in `double` on the LLL-reduced Gram matrix, with the bound B + 1/2
   instead of B (1 + 1e-10). For an integral form a spurious candidate has norm
   at least B + 1, so it needs an error above 1/2 to get in, and a genuine
   vector is lost only if the error exceeds 1/2: a margin about 10^9 times
   PARI's.
2. Check every candidate exactly: its integer norm, n^2 operations per output
   vector (about 1.1e8 for Leech, ~0.1 s). This removes the false positives.
3. Certify before running that the floating error stays below 1/2: an a
   priori bound from n, B and the size of the Cholesky data (errors of order
   n^2 B 2^-52), or an exact computation of the residual G - R~^T R~ of the
   floating Cholesky. When the certificate fails (very large or badly
   conditioned input) fall back to the current exact path, which also stays
   available as the reference.
4. Rational Gram matrices: clear the denominator first so that the norms are
   integers, as `ShvecFastPrep` already does.
5. Cosets / closest vectors (`nearest_vectors`): the same idea, with the
   integrality argument applied to the distances to the scaled center.

Test plan: counts and vector sets identical to the exact path on Leech, the 813
classes of the determinant-351 genus, and the LatticeAutBench datasets
(`../input/LatticeAutBench`), plus the existing shell computations of the
iso-Delaunay work, where the shells are small and the gain should be measured
rather than assumed (cf. the native fast path above, which lost there).

## EXT reduction before dual description (measured 2026-09-22)

`POLY_RecursiveDualDesc.h:2117` and `:2191` call
`ReduceVectorFamily(EXTred, "direct", os)`, that is classic LLL on the Gram
matrix of the columns. `src_latt/VectFamilyReduction.h` now offers seysen, bkz, slide,
seysen_best, seysen_lll, deep, deep-<d>, bkz-<b>, slide-<k> and `best`, the
last running a selection of all
of them plus the unreduced input and keeping whichever minimises
`sqr_estimate_facet_coefficients` (the Hadamard bound on the facet
coefficients the dual description will produce). Switching those two call
sites to `best` is a one-line change each; it is NOT done, pending an
end-to-end measurement.

Why it is not obvious. The coefficient-size gains over `direct` are real but
modest and instance-dependent, and no single method wins:

| instance   | size    | direct  | best single      | winner     |
|------------|---------|---------|------------------|------------|
| ContactE8  | 240x9   | 1.46e8  | 1.00e8           | seysen     |
| Perfect E7 | 63x28   | 2.43e24 | 1.41e24          | deep       |
| ER35       | 35x8    | 6.0e4   | 6.0e4, L1 112->105 | seysen_lll |
| CUT_7      | 64x22   | 9.07e22 | 9.07e22          | direct     |
| 24cell     | 24x5    | 81      | 81               | all tie    |

So 2 of 5 gain, 3 tie, and `best` can never lose since the input is among its
candidates. Cost of `best` is 3x to 18x one reduction, 30 to 370 ms on these,
negligible against the dual description itself.

What is missing is the only number that settles it: the effect on dual
description RUNTIME, not on the coefficient-size proxy. Measure on the
benchmark corpus below, CUT_K8 (~90 s) and PerfectE7 being the cases with
enough runtime for a difference to show. Two outcomes are possible and both
are informative: the facet estimate predicts runtime, in which case switch and
keep the estimate as the selection criterion everywhere; or it does not, in
which case the estimate is the wrong proxy and the selection criterion inside
`ReduceVectorFamilyBest` should be revisited before anything is switched.

Also recorded while measuring: `dual` is consistently the WORST of the methods
on this criterion, by one to five orders of magnitude, and it is one of the two
methods `VectFamily_Reduction` originally offered. Nothing currently calls it
in the dual-description path, but `SublatticeBasisReductionKernel` alternates
it with `direct`, which is worth revisiting on the same evidence.

## Method-selection reference (for the heuristics)

On CI_tests/23B_SimpleDualDesc: cdd is fastest; lrs is far behind on the
degenerate cut/metric/TSP polytopes (reverse search explodes -- lrs on CUT_K7/K8
does not finish); bb sits between (Example6 METP6: bb 0.18s vs lrs 5.4s). The
heuristics should keep steering degenerate / high-incidence cases away from lrs,
to cdd (or bb as fallback).

## Benchmark corpus

scratch bench/ (regenerate from CI_tests + the session's python generator):
24cell, ContactE8, cross8, cube5/6, CUT_K7, CUT_K8, cyclic4_12, cyclic6_12,
Example3, rand01_10_40, and CI_tests/23B_SimpleDualDesc Example4-7. CUT_K8 is
the ~90s gold-standard cdd case; lrs corpus is the _lrs_-marked SimpleDualDesc
entries (Example6/7 overflow int64) plus ContactE8 and Example3.

## src_polarization: abandoned

`src_polarization` holds independent work that did not lead to anything
useful. Its Makefile does not build (no GMP / Boost include path, and
`PROGRAM` lists `test_hot` and `test_hot_param`, which have no source) and no
CI builds it. It is left as is, not maintained: to be removed or reworked if
the work is ever taken up again.

## src_enum_schemes/POLY_EquivariantDecomposition.h: unfinished

The equivariant decomposition of a polytope into components
(`get_full_decomposition` and the structures around it) is unfinished: no
file includes the header, and its templates would not compile if they were
instantiated. `GetTriangulationFacet` is called without its `rev_search::`
namespace (the triangulation with facets now goes through
`DirectTriangulationFacet` in `POLY_DirectTriangulation.h`), the undefined
`Tint` is used in `DecompositionEquiv<T, Tint>`, and `ComponentDecomposition`
is given one template argument where it takes two. To be finished if the
decomposition approach is taken up.

## src_robust_covering: `check_p_voronoi` connectivity test too strong

`check_p_voronoi` (`enum_robust_covering.h`, run under
`SANITY_CHECK_ENUM_P_POLYTOPES`, which `-DSANITY_CHECK` in
`Makefile_exact_robust` turns on) merges the orbit of the p-Voronoi cell under
the parallelotope stabilizer and requires `connected_components_decomposition`
to give one component per orbit image ("pairwise not connected"). It was
introduced in commit `9341e673` and makes CI 11B fail.

The requirement does not hold in general. On A2 (measured 2026-10-16), the
first p-Voronoi cell has an orbit of length 3: the triangles (0,0), (2/3,1/3),
(1,0) / (2/3,1/3), (1,0), (1,1) / (0,0), (2/3,1/3), (1,1). They tile the
Delaunay triangle and share edges at the deep hole, so `|lconn|=1` while
`orbit_len=3`. Z2 (the two mirror images share the edge x = 1) and R12 fail
the same way. With the sanity check off the results are right: A2 8/3, Z2 2,
R12 3, Z3 3, A3 4, A3* 177/32.

To decide: the property actually meant (images with disjoint interiors, or
each image connected on its own), then rewrite the test accordingly.

In dimension 1 (Z, which works since the 0-dimensional polytopes were added
to src_polygen) the check fails earlier: the parallelotope of the single
minimal robust matrix has one vertex, which `get_parall_stabilizer` recenters
to the zero vector, and `LinPolytopeIntegral_Stabilizer` (through
`SublatticeBasisChange` in `src_group/MatrixGroup.h`) requires a full-rank
configuration, so an Eigen size assertion fires. To be fixed together with
the connectivity test.

## src_genera: recognition by the BV invariant, untested

`recognition = "invariant"` and `isomorphism_bucket = "bv"` in
`GENUS_Enumerate` (2026-11-14) use the invariant of Chenevier and Taïbi
(`LatticeBV` in `src_latt/LatticeInvariantBV.h`: the vectors of norm at most
M up to sign, A_ij = f(b(v_i, v_j)), the sorted rows of (A, A^2) hashed).
They compile but have not been run. To do:

* a CI case, e.g. `rank8_det25` with `recognition = "invariant"`;
* the genera of Chenevier-Taïbi that failed with the canonical forms (memory
  of the Leech-like classes): p1_n25, p3_n25, p3_n26, p5_n24, p5_n25 in
  `Hard_instances/chenevier_taibi_benchmark`; check that the invariant
  separates the classes (the mass closes) and compare the time with
  `recognition = "canonical"`;
* which `bv_function` (parity, absolute, modular) separates the classes of
  even genera, where the parity graph can be poor; Chenevier and Taïbi glue
  their even genera of determinant p, 2p into odd unimodular lattices with
  marked vectors, which is not ported;
* the choice of M (`bv_min_vectors`): N too small separates badly, N large
  costs N^3.

## Adjacency schemes: memory increase with the known adjacencies, unexplained

With the adjacencies known from the other side (`AdjacencyKnown`, commit
`e367d832`), the iso-Delaunay enumeration of the star of the identity in the
classic GL_5(Z) T-space (`TypeTspace = "Classic"`, `ClassicDim = 5`,
`CommonGramMat` the identity, 21188 domains) has a peak memory of 9.8 GB
against 7.5 GB before (measured 2026-11-14, flint arithmetic, peak tree RSS
of `scripts/run_capped.sh`, sampled every 10 s). The CPU time went down as
for the other cases (1086 s -> 693 s). The other cases measured do not show
it: star of A_5 247/247 MB, periodic Z^4 + {0, (1/3,1/3,1/3,1/3)} 311/313 MB,
n=3 d=-4 169/168 MB.

The recorded adjacencies (`l_known` in `EnumerateAndStore_Serial`, one
`IsoDelaunayDomain_AdjO` per adjacency to an object not yet treated, freed
when it is treated) should account for a few hundred MB at most, so the cause
is not known. To check: the peak with a finer sampling (`RUN_CAPPED_POLL`) to
exclude a sampling artifact, then the size of `l_known` along the run, and
whether the order of the treated objects changes the number of objects alive
at the same time. The 10 GB local limit is close for this case.

## Adjacency schemes: an abstraction for the (L,k)-types that is not slower

The `*Func` structs (`DataIsoDelaunayDomainsFunc`, ...) separate the
enumeration code (`EnumerateAndStore_Serial`, its MPI version) from what is
enumerated. The (L,k)-types of `src_k_coverings` do not use it:
`DataIsoKDelaunayDomainsFunc` (`IsoKDelaunayDomains.h`) is kept but called by
nothing, and `EnumerateIsoKDelaunayDomains` is a loop of its own (commit
`dd9ae312`), because it performs better. Wanted: the abstraction under which
the generic code is as fast and as small in memory as the specific loop, and
the k enumeration through it.

What the specific loop does that the generic one does not:
* A found domain is a stub: its interior form and invariant family (what the
  hash and the equivalence test read) and the recipe of its tiling, the
  domain of origin and the wall crossed. The tiling is rebuilt by one flip
  when the stub is processed, and the tiling of a domain is freed when its
  last child is processed. The generic scheme keeps a found object whole
  until it is treated.
* The domains are processed first in first out, so that the parents with
  pending children are those of the last layer. The generic scheme takes
  `notdone[0]` and moves the last one found into its place
  (`get_notdone_idx`), which is closer to last in first out.

An attempt (2026-12-31, not committed, the diff kept apart): the Func
completed with `f_reverse` / `f_adj_known`, the stub as `Tobj` holding a
`std::shared_ptr` to the compact tiling of its domain of origin (freed with
its last child), run through `EnumerateAndStore_Serial`. The results are the
same as the specific loop's (03B cases, detailed output and rays as sets, the
covering optima to 8 digits), the complete (3,3) run as fast (71 s against
70 s, 34 MB against 28 MB), but on (3,4) cut at 300 s it processed 1121
domains against 1413, found 6503 against 2338, with a peak of 183 MB
against 98 MB. The order of `get_notdone_idx` is the first suspect (more
parents waiting with live tilings, a wider frontier to compare with); a
first in first out order in the generic scheme, or an order given by the
enumeration (the `f_complexity` idea at the top of `POLY_AdjacencyScheme.h`),
would test it. It may also bear on the memory increase of the previous
section.

Found on the way: `SlimDomains = F` has no effect in the specific loop, which
returns the domains without their tiling in all cases (ObjectGAP and the
archives of `PrefixIsoKDelaunayDomains` have no tiles), and the namelist
documentation of `SlimDomains` describes a behaviour that neither code has.

## src_genera: survey of the small groups (2026-11-15, stopped at 3 hours)

Every SmallGroup of order <= 48, each faithful rational irreducible
representation on a minimal left ideal of Z[G] (rank <= 24), then L + L
and a maximal G-sublattice at p = 2, 3, 5. For each case: GENUS_IsometryMass,
GENUS_EnumerateIsometry with that mass as target (must close), and a
saturation run with twice the mass (must find nothing more). Scripts and
results in Paper_genus_enumeration/results/small_groups_survey/ (gen.g,
derive.g, run.sh, run2.sh, results*.tsv; the paths still point at a scratch
directory). Restart: the 140 derived cases not run (from g40_4 on), orders
beyond 48, longer caps.

- 145 base cases: 140 masses, all closed, no extra class; 4 genera with >= 2
  classes. 409 of 549 derived cases: 385 masses, all closed, no extra class;
  21 genera with >= 2 classes (up to 5).
- Unsupported then: g40_1_c11 and g48_1_c19 (complex character with Schur
  index 2: a quaternion algebra over a CM field with an involution of the
  second kind). Now MassUnitaryInnerForm.h (Tamagawa number of the inner
  form of U_2), on X = L_rho only: g48_1_c19 1/48 (5 min), its index-2
  sublattice 1/16 (2.3 min), both closed by enumeration. Still open: the
  reduction X = L cap e V_rho when G spans M_s(D), s > 1; the speed of the
  image searches on the whole block of rank 16 (g40_1_c11 beyond 10 min,
  at 5, ramified in K; the g48_1 sublattices at 3 and 5 beyond 5 min).
- Unsupported after 234 s: g28_1_c5 + itself (Dic_7, type III of rank 2
  over Q(zeta_7)^+), beyond the search bounds.
- Mass beyond 300 s: g44_1_c10 (type III over Q(zeta_11)^+, rank 20), the
  sublattices of g28_1_c5 at 2, 3, 5 (type III over Q(zeta_7)^+; dividing
  the Gram matrix by its content does not help), g32_20_c8 at 2, 3,
  g40_4_c8 at 2, 3, and the sums g20_1_c5, g24_4_c8, g32_42_c11, g36_1_c10.
- Saturation runs beyond 300 s on the cyclotomic lattices of rank >= 16
  (inconclusive, not failures).

## src_latt: making the Eichler decomposition usable, and the heuristic

The method `eichler_heuristic` (`LatticeEichlerHeuristic.h`, 2026-11-16)
decomposes a lattice into its indecomposable orthogonal summands (Eichler,
`LatticeEichlerDecomposition.h`) and applies `heuristic` to each. Measured on
the 121 classes of rank 25 and determinant 2 of Chenevier-Taïbi
(`Hard_instances/chenevier_taibi_benchmark/p1_n25`), release build, under
load, canonical form plus automorphism group:

* c023 = A1 + a rank 24 lattice: beyond 18 GB with `heuristic`, 175 s with
  `eichler_heuristic` (the A1 root sends `heuristic` to `weyl_chamber`,
  whose family on the root-free rank 24 part explodes);
* the 93 indecomposable classes: 113.0 s against 128.4 s, +14%, the
  decomposition done once for the canonical form and once more for the
  group;
* the 25 other decomposable classes: 34.5 s against 93.4 s, mostly in the
  automorphism groups of the summands (c013: 0.73 s against 0.12 s);
* c119 and c120 (indecomposable) fail with both.

It is an option, not the default. To make it usable as the default:

* do the decomposition once per lattice rather than once per computation
  (canonical form, group, isometry);
* find why the automorphism group of a summand is slower than that of the
  whole lattice (the LLL-reduced basis of the summand, from the Hermite
  normal form of `GetZbasis`, may be worse than that of the lattice);
* a cheaper indecomposability test: a lower bound of min(L) without the
  shortest vector enumeration (min_i |b_i^*|^2 of the Gram-Schmidt basis is
  one, for any basis) would spare the fixed-distance searches on most basis
  vectors;
* then decide whether `heuristic` itself should try the decomposition, for
  instance only when it would choose `weyl_chamber` for a lattice whose
  roots do not span it, which is where the gain is.

More generally `heuristic` (`ChooseHeuristicMethod`) needs work: c119 and
c120 exceed the memory cap whatever the method, and its choice rests on two
invariants only (vectors of norm at most 2, the number of minimal vectors).

Timings must come from a release build: the `CHOICE_COMPILATION` of the
environment adds `-DDEBUG -DTIMINGS -DSANITY_CHECK` to every build, which
slowed the measurements above by up to a factor of 10 before it was noticed.

## src_genera: genera with 8 and 16 spinor genera

The CI (15B, `spinor_four_jumps`) has a genus with s = 4 spinor genera: rank
3, det 500094 = 2 3^6 7^3, `II{1}^{2}_{II}{2}^{1}_{1}{9}^{-1}{81}^{-1}{7}^{1}{49}^{1}`,
mass 9, 38 classes in 4 s. Larger s, found by building the even genus
symbols of rank 3 and 4 from scratch (`EnumerateGenusSymbols` and
`GenusSpinorData`, 2026-11-20):

* s = 8: rank 3, det 5832000000 = 2^9 3^6 5^6,
  `II{2}^{1}_{1}{8}^{1}_{1}{32}^{1}_{1}{9}^{-1}{81}^{-1}{25}^{-1}{625}^{-1}`,
  mass 675 (Sage agrees, and on s = 8), seed diag(162, 1800, 20000); the
  smallest mass among the 28 genera with s = 8 found for
  det = 2^a 3^b 5^c 7^e, b, c, e in {0, 3, 6}, a <= 12. Neither iterate nor
  two_plus_jumps finished in 30 min: the full restriction of the spinor
  norms at 2, 3 and 5 (rank one Jordan components, scales 1, q^2, q^4)
  leaves no neighbor at these primes, so every class is expanded at 7 or
  beyond. Its class number and the comparison of the two strategies are
  still to be done, with a cap of a few hours.
* s = 16: none found up to det 8 10^12 in rank 3. It needs a fourth place
  of fully restricted spinor norms, a factor 7^6 at least, and the mass
  would be of the order of 10^5.

A large s forces, at some prime q, Jordan components of rank one only, so
v_q(det) >= n(n-1)/2 at an odd q (Conway-Sloane's criterion), and the
genera with s > 1 are in rank <= 5 within det <= 2 10^5; their enumeration
is slow for the same reason. To decide: whether these genera are worth an
enumeration at all, as tests of two_plus_jumps with three and four jump
primes.

## src_perfect: the outer elements in the form of a cell of small rank (to clarify)

The cells of small rank (`perfect_low_dim.h`) are compared through the form
R_M = (sum_{c in C} sum_{v in M} (v c)^T (v c))^{-1}, where C is {Id} and
ListComm closed under the conjugation by the outer elements. The matrices of
ListComm commute with the group G of the T-space, which makes R_M equivariant
(R_{M x^{-1}} = x R_M x^T) and positive definite for the Hermitian spaces,
whose cells span K^m without always spanning Q^{2m}. The outer elements
(the Galois conjugation) only normalize G, so they are not in C.

Experiment (2026-11-22): the outer elements added to C, GL_3 over the rings
of discriminant -4, -3, -7, UseOuterElements = T, numbers of orbits by rank:

| d  | correct (full complex)  | outer elements in C        |
|----|-------------------------|----------------------------|
| -4 | 0,0,2,3,4,5,3,1,1       | 0,0,5,8,10,10,3,1,1        |
| -3 | 0,0,1,2,3,4,3,2,2       | 0,0,3,5,7,7,4,3,2          |
| -7 | 0,0,2,5,8,10,7,2,2      | 0,0,20,39,42,28,11,3,2     |

Never fewer orbits and no wrong identification (the marking of the cell
vectors by +-k v in SHVdisc keeps the identifications right), but too many at
the low ranks, while the top ranks are mostly right. So the outer elements do
not give an equivariant form this way. Open questions:
- why the top ranks are right: a large cell is perhaps closer to being stable
  under the outer element;
- whether the outer elements can be used in another way to get a full rank
  configuration, for instance for the T-spaces with outer elements and no
  ListComm, where R_M is singular and the program stops; a K-invariant can be
  made from the K-orbit (as LINSPA_Invariant_SHV does), but the form has to
  transform under each element, which a symmetrization over the orbit does
  not obviously give.

## src_isotropy: LATT_AutomorphyReduction increases the determinant

`LATT_AutomorphyReduction` applies `DeterminantMinimization` with
`only_equivariant = true` to a form and to the primitive integral multiple
of its inverse. Its help says the point is that "the determinant may be
reduceable and the problem easier", but on the scrambled indefinite forms of
`CI_tests/02A_FindPositiveVectors/LGramReflect` the determinant of the result
is larger than that of the input in 40 cases out of 60 (2026-11-25), for
example -12 -> -24, -49 -> -343, -100 -> -1000, -45 -> -405. The result is
still correct (`P Q P^T` a multiple of `Mred`, `Mred` integral), and the
non-equivariant `LATT_DetMinimization` decreases the determinant on the same
forms. To clarify:
- whether an equivariant step may increase the determinant by design (an
  operation forced to be canonical, applied even when it does not help), and
  then whether such a step should simply not be applied;
- or whether it is a bug in the equivariant branch of
  `src_isotropy/DeterminantMinimization.h`.
`TestReductions.g` of 02A only prints a note when the determinant increases;
the check can become strict once this is settled.

## src_genera: Hermitian lattices, Kirschmer's tables (2026-11-27)

Kirschmer's classification of the definite Hermitian lattices of class
number 1 and 2 (`res_herm.m` of www.math.rwth-aachen.de/~kirschme/forms/,
2016): a space diag(1, ..., 1, d) over E / K and the lattice spanned over
O_E by the rows of a matrix (m rows, or m + 1 for a lattice that is not
free). Over K = Q, 2512 lattices of ranks 2 to 9: the symbol by
GENUS_HermitianGenusOfLattice (generators), then GENUS_HermitianEnumerate,
caps 30 min and 10G. 2504 were run: 2502 have Kirschmer's class number and
close on the mass, 2 did not finish (below), no inconsistency. Open:

* Performance, the seed: `Result7CN2_1_3` (rank 7 over Q(sqrt -3),
  3: (0,1,-)(3,6,-)) and `Result8CN1_0_0` (rank 8, 3: (1,8,+)) do not build
  their seed in 30 min. The target has a block of high scale at a ramified
  prime: many descent steps from the norm maximal lattice, each computing the
  local symbols of thousands of sublattices of rank 14-16 over Z, and every
  intermediate symbol explored. Ideas: reach a block of scale s by
  multiplying by the ideal P (P L shifts the scales by 2 at a ramified P),
  and descend only from there; order the descent by the target.
* Performance, the memory: rank 7 over Q(sqrt -3) takes 7.9 GB
  (`Result7CN2_1_4`, `Result7CN2_1_6`), to understand before rank 8 and 9.
* Not run: the last 8 lattices of rank 8 and 9 over Q(sqrt -3) and Q(i), and
  the ~420 lattices over K of degree 2 to 4 (E / K given by a relative
  polynomial: an absolute polynomial and the conjugate are needed, by
  SageMath or Hecke.jl).
* CI: 15B has 33 of these genera as symbols; the input of a lattice by
  generators (GENUS_HermitianGenusOfLattice) is not in the CI yet.
* Fixed on the way: the primes of the enumeration by increasing norm N(P)
  (an inert prime of norm 49 came before the split prime of norm 17 that
  changes the special genus, Q(sqrt -15)), and the norm maximal lattice of
  the seed from the radical of the residue form only (instead of all the
  lines of L / P L).

## src_genera: quadratic lattices over totally real fields (planned)

Hecke.jl's QuadLat, absent here. Test data: Kirschmer's `res_orth.m` (about
30000 genera of class number 1 or 2 over 75 totally real fields, ranks 3 to
16, counts equal to Theorems 7.4.1 and 7.4.2 of his habilitation; in rank 3
the file has 4202 and 18754 genera against the 4194 and 18538 order types of
Theorem 7.3.7, to explain), `unimod.m` (the unimodular lattices over K != Q,
with their masses), the K = Q case against GENUS_Enumerate, Kirschmer-Nebe
(quaternary lattices and quaternion ideals) and, for the algebraic modular
forms later, Hein-Tornaria-Voight and the LMFDB Hilbert modular forms.

## src_genera: other gaps with Hecke.jl and SageMath

* Indefinite binary forms over Z (rank 2): classes from the class group of a
  real quadratic order, not the spinor genera; refused by
  GENUS_IndefiniteRepresentatives.
* The list of all Hermitian genera of a rank, determinant and signatures:
  done (GENUS_HermitianGenera, 2026-11-28), see below.
* Indefinite Hermitian lattices over the imaginary quadratic fields: done
  (GENUS_HermitianIndefinite), except the case W != 0 below. Over K_0 != Q
  (class and unit groups of K_0) and for relative quadratic extensions that
  are not CM: not done.
* Primitive extensions: GENUS_GlueIsometry agrees with OSCAR, see below. The
  primitive embeddings into a genus (OSCAR's primitive_embeddings) and
  torsion quadratic modules as objects of their own: not done.
* SageMath's local tools for quadratic forms (representation numbers, local
  normal forms): partly.

## src_genera: isotropy at the primes above 2^31 (not done)

`GENUS_Isotropy` (quadratic and hermitian) throws "not done" when the norm of
a diagonal entry (or of -a_1 a_2 for a binary Hermitian form) has a rational
prime ell above 2^QUAD_GENERA_MAX_PRIME_BITS = 2^31
(`QuadIsotropyOddValuationPrimes`, `HermIsotropyOverE`). The bound comes from
`PrimeIdealsAbove`, whose factorization of Phi modulo ell and residue fields
use the small-prime arithmetic (`T_small_prime`, the 2^28 bounds of
`PowXModMonicSmall`); the genera code avoids such elements in its searches,
but the isotropy test cannot choose its elements. Random forms over fields of
degree 4 and 6 with entries of 2 or 3 digits already reach it (18 of 220 such
cases, 2026-12-30). What it would take: only the primes where an entry has an
odd valuation matter, and there only the residue character (the Legendre
symbol, or the quadratic character of F_{ell^f}) is needed. The primes of
residue degree 1, (ell, theta - r) for a root r of Phi modulo ell, are the
common case and only need the root and the Legendre symbol in Tint; the
higher residue degrees need the factorization of Phi and F_{ell^f} with Tint
coefficients.

## src_genera: the night of 2026-11-27 to 28, Hermitian genera and glue

Checked, nothing inconsistent found:
* GENUS_HermitianGenera against Hecke.jl 0.40.1 hermitian_genera: 1008
  cases (20 imaginary quadratic fields, ranks 1 to 4, determinants n O_E
  for n up to 25; Q(zeta_5), Q(zeta_8), Q(sqrt -2, sqrt -7), ranks 1 to 3),
  4091 genera, the same lists up to the equivalence of the local symbols;
  with one negative entry at a real place (odd signature), 752 cases, the
  same. CI 15B: 39 of these cases (TestHermitianGenera.g), a lattice built
  in each genus.
* GENUS_HermitianEnumerate on the genera of that list: 2068 genera closed
  on the mass (all of ranks 1 and 2, 749 of rank 3), 87362 classes, up to
  3603 in a genus. 34 of rank 3 beyond the time cap (15 min, later 3 min),
  the large masses (e.g. 208677/8 over Q(sqrt -2, sqrt -7)). Not run for
  lack of time: 477 genera of rank 3 and the 1536 of rank 4.
* GENUS_HermitianIndefinite against Hecke.jl genus_representatives
  (spinor_genera_in_genus): 558 indefinite lattices O_E^m, 32 imaginary
  quadratic fields, ranks 2 to 4, the same number of classes (1 to 10)
  in all of them, the representatives in the genus.
* GENUS_GlueIsometry glue against OSCAR 1.8.2
  equivariant_primitive_extensions: 2823 pairs of even definite lattices
  with an isometry (root lattices up to E8, D8, A8 and their sums, rescaled
  and binary ones; isometries of order 1, 2, 3, 4, 6), total rank <= 16, up
  to 14 classes, the same number of classes and the same glue orders.
  OSCAR refuses the pairs of a lattice with itself, even with a new
  integer_lattice of the same Gram matrix (165 cases, not compared).
* CI 15B: TestHermitianIndefinite.g, 54 of the 558 indefinite cases, with
  and without the SANITY_CHECK macros (every neighbor has the local symbols
  of its lattice, HermSameLocalSymbolsAbove, now shared with the
  enumeration).

Open:
* GENUS_HermitianIndefinite, even rank with W != 0 (ramified primes where
  every Jordan block has an even rank and an odd scale): Hecke.jl's cocycle
  on C / C_0 x W, needing a generator of I / conj(I) of norm 1. Reported as
  not done; it did not occur among the 558 cases, so that path is untested.
* The genus symbols at a dyadic ramified prime are not canonical strings:
  two equivalent symbols (signs of the blocks exchanged) print differently.
  A canonical form would make the outputs comparable as strings.
* The seed of GENUS_HermitianGenera with CheckSeed for Q(sqrt -2, sqrt -7),
  rank 3, determinant 4: more than 25 minutes (left out of the CI), the
  same slow descent as in the Kirschmer section above.
* TestHermitianGenera.g takes about 35 minutes, mostly the seeds of rank 4.

