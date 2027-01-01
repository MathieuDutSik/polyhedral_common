# src_genera: enumeration of a genus of integral positive definite lattices

`GENUS_Enumerate` lists the isometry classes of a genus by Kneser
p-neighbors, deduplicating by canonical form and stopping when the
Smith-Minkowski-Siegel mass is reached.

    GENUS_Enumerate [file.nml]

The namelist has four blocks; run the program without argument for the
full list of entries, their defaults and their documentation.

    &DATA
     arithmetic = "gmp"
     GenusSymbol = "II{1}^{8}_{II}"
    /

    &METHOD
     strategy = "iterate"
     prime = 0
     recognition = "canonical"
     canonical_method = "weyl_chamber"
     isomorphism_method = "plesken_souvignier"
     automorphism_method = "weyl_chamber"
     hecke = F
     order = "mixed"
    /

    &RANDOM_WALK
     seed = 1
     hits_factor = 0.25
     failed_draws_factor = 16
     walk_prime_min = 2
     walk_prime_max = 2
    /

    &SYSTEM
     OutFormat = "Summary"
     OutFile = "stdout"
    /

* `DATA` -- the genus, `GenusSymbol` (see "Getting the input" below), the
  only input on the genus. The seed of the enumeration is built from it,
  and the mass is computed from that seed by the mass formula of Conway and
  Sloane (`GenusMass` in `MassGenus.h`); both take well under a second up
  to rank 26.
* `METHOD` -- the `strategy`: `out_prime` (the default, one prime, `prime`
  or the smallest one not dividing det), `iterate` or `random_walk` (see
  `NeighborStrategy` in `GenusEnumeration.h`); the `recognition` of a known
  class, by its canonical form (`canonical`), by the isometry test within
  the buckets of a cheap invariant (`isomorphism`, the buckets being chosen
  by `isomorphism_bucket`), or by the BV invariant of Chenevier and Taïbi
  alone (`invariant`, see `src_latt/LatticeInvariantBV.h` and the entries
  `bv_function`, `bv_modulus`, `bv_min_vectors`, `bv_max_vectors`), with the
  `canonical_method`, `isomorphism_method` and `automorphism_method` of
  `src_latt/LatticeMethods.h`, the same methods as `LATT_Canonicalize`,
  `LATT_Isomorphism` and `LATT_Automorphism` (see `GenusMethods`); `hecke`
  to skip the expansions whose neighbors are all expanded classes (see
  `GenusEnumerationState`); and the `order` of the expansions, `creation`,
  `deficit`, `aut` or `mixed` with its proportions `mixed_deficit` and
  `mixed_aut` (see `GenusExpansionOrder`); `use_mass`, true by default
  (see "Enumeration without the mass"); and `orbit_random_generators`,
  0 by default, the number of random products of the automorphism
  generators used for the orbits of points at p = 2.
* `RANDOM_WALK` -- the parameters of the `random_walk` strategy.
* `SYSTEM` -- `OutFormat`, `GAP` (default), `CPP` or `Summary`, and
  `OutFile`, a file name, `stderr` (default) or `stdout`.

A block that is omitted takes its defaults. The file names are relative to
the directory the program runs in: `TestData/E8.nml` is run from
`TestData`.

## Why this is not an adjacency scheme

The enumerations in `src_perfect`, `src_delaunay` and friends are built on
an adjacency relation: orbits are joined by flipping across a facet, and the
enumeration is over when the orbit list is closed under that relation. Their
`DataFunc` machinery encodes exactly that, and it does not apply here. In a
genus every class is a p-neighbor of some other after enough steps, there is
no facet, and closure of the neighbor graph is not what certifies the answer.

What certifies it is arithmetic:

    mass(G) = sum over the classes L of the genus of 1 / |Aut(L)| .

The enumeration accumulates that sum and stops on equality. Since the mass is
supplied independently, this is a proof of completeness rather than a
termination heuristic: an error in the neighbor construction cannot return a
short list silently, it shows up as a mass that never closes.

## Enumeration without the mass

With `use_mass = F` the mass decides nothing, which checks the mass formula
and the enumeration against each other. The enumeration is then complete
when every class found has been fully expanded at primes whose neighbor
graphs together connect the genus (see "Spinor genera"): the given prime with
`out_prime` (`complete = false` when it does not connect the genus), the jump
primes of the spinor genera with the other strategies, or 2 alone for an odd
det and one spinor genus. The mass is still computed and the `Summary` output
has a line `mass agrees`. This is a debugging tool: it expands more classes
than needed, requires a rank of at least 3, and is refused with
`recognition = "invariant"` and by `GENUS_MPI_Enumerate`.

## Recognition by an invariant

With `recognition = "invariant"` a neighbor is taken for a known class when
its BV invariant (Chenevier-Taïbi, cubic in the number of short vectors) is
that of a known class; no canonical form and no isometry test are computed,
only one automorphism group per class. Different invariants prove that two
lattices are not isometric, so the classes found are distinct and the mass
cannot overshoot. If two classes share an invariant, one of them is lost,
the mass falls short and the run reports `complete = false`: switch then to
`isomorphism` with `isomorphism_bucket = "bv"`, which uses the same invariant
for the buckets and settles the collisions by the isometry test. When the
mass closes, the list is certified complete either way.

## Spinor genera

For a prime p not dividing det, the p-neighbor graph is connected on a
SPINOR genus, not on a genus, and its neighbors move from one spinor genus to
the one given by the class of p in the group of spinor genera. With
`out_prime`, which stays at one prime, the enumeration of a genus with
several spinor genera from its one seed covers all of them only if that
prime connects them; otherwise it converges to a proper subset, the mass
falls short, and the program reports `complete = false` and says why rather
than presenting a partial list as an answer. `iterate` and `random_walk`
bring in further primes until the mass closes, and the classes of these
primes reach every spinor genus.

The number of spinor genera is computed from the genus symbol, without any
enumeration (`GenusSpinor.h`, the method of Conway-Sloane, Chapter 15, 9.6,
as in SageMath), and so is, for every prime l not dividing 2 det, the
number of connected components of the l-neighbour graph. With `out_prime`
and `prime = 0`, `GENUS_Enumerate` prints the number of spinor genera of the
enumerated genus and, when there are several, uses the smallest odd prime
whose neighbour graph is connected, so that one seed suffices. The program
`GENUS_SpinorGenera` reports these numbers for a symbol (`symbol`), a Gram
matrix (`gram`) or a list of lattices (`list`); on the 4768 even DefLatDB
genera of rank >= 3 and 2 <= h <= 300 its proper and improper counts are
those of SageMath.

Over a number field K the spinor genera of a genus of rank >= 3 come
from `QuadraticSpinor.h` (`GENUS_GenusSymbols spinor` on description
files): the local spinor norms (Kneser at the odd primes, Beli at the
dyadic ones, from a good BONG of a maximal norm splitting, as
`spinor_norm` of Hecke.jl), and the global group by its dual, the y of
K^* / K^*2 of even valuation outside S that pair trivially with the local
spinor norms. That dual is a subspace of the group G_S of
`QuadraticGenera.h`, so neither the ray class group nor the units are
needed. A P-neighbour moves the spinor genus by the quadratic character
at P, which gives the components of each P-neighbour graph. The CI
(`spinor_cases.txt`) compares it over Z with `GENUS_SpinorGenera`. Over K
it checks the components at one prime against the enumeration restricted
to that prime: its classes carry 1 / c of the mass of the genus.

## Getting the input

The genus is given by its symbol, for instance

    GenusSymbol = "II{1}^{8}_{II}{2}^{2}_{2}{5}^{2}"

in the notation of the DefLatDB labels (Conway-Sloane symbols, with
`[ ... ]_{t}` for a compartment of total oddity t; the unimodular components
at the odd primes may be omitted, and the prefix `rank.n_plus.det.level.` of
the labels is accepted). For a genus known through one of its lattices,

    GENUS_GetGenusFromLattice lattice.txt

prints the symbol of the Gram matrix in `lattice.txt`, in milliseconds.

The program builds one lattice of the genus (`GenusSymbolRepresentative` in
`GenusSymbol.h`) as Hecke and SageMath do: a rational quadratic form with the
local invariants of the symbol, an even lattice in it that is maximal at
every prime, then a descent at each p dividing 2 det to the local class of
the symbol, in at most 0.61 s up to rank 26. The genus of the result is
checked against the symbol, and the mass is then computed from it. A single
seed suffices: when the genus has several spinor genera, `out_prime` picks a
prime that connects them if there is one, and `iterate` and `random_walk`
bring in further primes (see above).

## Performance notes

* The neighbor is LLL-reduced once before anything else touches it. The
  basis coming from `GetZbasis` divided by p is arbitrary and can be very
  skewed, and both the canonical form and the automorphism group start by
  enumerating short vectors. The reduction is done by the dispatchers of
  `src_latt/LatticeMethods.h`, which reduce their input once and give the
  result back in the basis of the input, for every method.
* The projective points are cut into orbits under the automorphism group
  before neighbors are formed. In rank 14 at p = 2 that is 16383 points, and
  on the determinant-243 seed they fall into 8 orbits.
* Deduplication is by canonical form (`ComputeCanonicalFormWeylChamber`,
  the characteristic vectors in one Weyl chamber and the simple roots), so
  recognizing an already known class is a dictionary lookup and not a test
  against every class found so far; the pairwise scheme is quadratic in the
  class number, which is what makes it the bottleneck of a large enumeration.
* Both the canonical form and the automorphism group work from the FULL RANK
  invariant vector family rather than from one spanning Z^n. On the rank-14
  lattices of interest those families have 2358 and 24702 members, the gap
  coming from a single index-2 obstruction (see `TestData/SlowCanonic`), and
  it decides whether the computation is feasible: the extraction alone drops
  from 1.3 s to 13 ms.
* `|Aut|` is read off the permutation action of the generators returned by
  `GetIntAutomorphism_ListMat_Vdiag`, which restricts to the transformations
  preserving the LATTICE. Reading it off the raw permutation group of a full
  rank family instead counts rational isometries that do not preserve the
  lattice: on one class of the determinant-243 genus that gave 713451110400
  instead of 356725555200.

## Validation

`TestData/` holds three genera generated with Hecke. The determinant-243
rank-14 genus is checked class by class against a certified complete list
(21 classes, every `|Aut|` known), which is how both bugs listed above were
found.

## Theta series

`GENUS_ThetaSeries` gives the theta series of positive definite integral
lattices (`ThetaSeries.h`), for a list of Gram matrices, up to a norm N:

    GENUS_ThetaSeries FileListGram N [degree] [OutFormat] [FileO]

of degree 1, the numbers r(k) of the vectors x with x^T G x = k, and of
degree 2, the numbers of the pairs (x, y) of Gram matrix [[a, b], [b, c]] for
the reduced 0 <= 2b <= a <= c <= N (as `theta_series` of Hecke.jl and
`theta_series`, `theta_series_degree_2` of SageMath). The test
`theta_series` of `TestLocalDensity.g` checks every coefficient against the
vectors listed by GAP, and, over the classes of enumerated genera, Siegel's
theorem: the average of the coefficients weighted by 1 / |Aut| is the
`mass_ratio` of `GENUS_LocalDensity` at S = [k] or [[a, b], [b, c]].

## Indefinite binary lattices

`GENUS_IndefiniteRepresentatives` treats the rank 2 too
(`BinaryIndefinite.h`), where a spinor genus may hold several classes: by
the reduction theory of the indefinite binary forms (Gauss; Cohen, Section
5.6), the classes of discriminant -4 det G are listed by the cycles of
their reduced forms (the forms (0, s, C), 0 <= C < s, when the discriminant
is a square s^2), and those with the genus symbol of G are kept. The counts
agree with `Genus(G).representatives()` of SageMath on 242 lattices (the
cases of `indefinite_cases.g` are a sample of them).

## Indefinite lattices over a number field

`GENUS_QuadraticIndefinite` (`QuadraticIndefinite.h`) gives the classes of
the genus of a quadratic lattice of rank >= 3 over a number field K,
indefinite at some real place (always when K has a complex place), given
by a description file as for `GENUS_GenusSymbols`. By strong approximation its isometry classes are its
improper spinor genera (`QuadraticSpinor.h`). A P-neighbour moves the
spinor genus by the quadratic characters at P, so the representatives come
from a search on the group of the spinor genera, as over Z. The output has
the trace forms of the representatives and their generators, in the format
of the description files. The CI (`quadratic_indefinite_cases.txt`) checks
two things. Over Q, the counts must be those of
`GENUS_IndefiniteRepresentatives`. Over K and over Q, the representatives
must be in the genus (`GENUS_GenusSymbols same_genus`). The counts over K
are those of `genus_representatives` of Hecke.jl 0.41.5 with its
`has_propertyA` corrected: it prints that a Jordan component of rank > 2
violates Beli's property A but does not return false, and then gives half
the classes when 2 ramifies (11 of the cases, over Q(sqrt 2), Q(sqrt 3)
and Q(i)). Over Q, sampled genera with 2 classes have
representatives that `INDEF_FORM_TestEquivalence` finds not isometric.

### Fields with complex places

The quadratic lattices over a number field with complex places (with the
identity involution, `allow_complex_places` of `NumberFieldOrderOfInput`)
are handled by the modes of `GENUS_GenusSymbols` (local and global genera,
`same_genus`, `spinor`) and by `GENUS_QuadraticIndefinite`. The definite
programs keep refusing them. The trace form is then indefinite, so it
cannot order the searches of elements of O_K, which use the coordinates
on the basis of O_K instead (`search_form`). The roots of unity are +-1
when K has a real place; they are not computed for a totally complex K,
which only the Hermitian code would need. The Minkowski bound of the
class group carries the factor (4 / pi)^{r_2}. The search of G_S starts
from the short vectors of the primes of S, without which a prime of S of
large norm made it run out of memory. A product of image zero is tested
for the kernel at probe primes whose characters are computed only on its
factors, and which are kept only when they prove a new kernel element:
before, the primes added for each product that turned out a square were
kept, and over Q(cbrt 42) they grew to thousands, each costing a
character on every element met (beyond 2 minutes, now below a second).
The CI compares the kernel of G_S with the 2-rank of Cl(K) / <S> of
PARI/GP over imaginary quadratic and pure cubic fields
(`kernel_dims.txt`). The genera counts over these fields are those of
`quadratic_genera` of Hecke.jl in ranks 2 and 4. In rank 3 Hecke.jl finds
fewer, as it misses the unimodular local genera of Witt invariant -1 at the
primes over 2 with e = 1; Hecke.jl's own `genus` of our representatives
gives that many distinct genera, of the right determinant ideal.

## Discriminant forms, overlattices, primitive embeddings

`GENUS_DiscriminantForm` (`DiscriminantForm.h`) gives, for an integral
lattice of any signature:

* `form`: the discriminant group L^# / L by the Smith normal form, its
  generators and the matrix of b and q on them;
* `isometric`: whether two even lattices have isometric discriminant forms,
  by adding even unimodular lattices to reach the same signature and
  comparing the genera (Nikulin 1.3.1 and 1.9.4);
* `overlattices`: the even (or integral) overlattices, the isotropic
  subgroups of D, for |D| up to a bound given;
* `embedding`: the primitive embeddings of an even lattice S into the
  genus of an even lattice M, of any signatures (Nikulin 1.15.1): the glue
  subgroups of q_S (+) (-q_M) give the discriminant forms of the
  complements K, whose genera are found among the even genera of their
  signature; per complement genus a lattice M' of the genus of M
  containing S (+) K, both primitive, is given as a certificate;
* `unimodular_embedding`: the same into the even unimodular lattices of a
  given signature (Nikulin 1.6.1: the complement has the discriminant form
  -q_S, its genus is unique when it exists).

The genera of the complements, definite or not, come from the genus
symbols with a signature (`GenusSymbol::n_minus`): the oddity formula with
n_plus - n_minus, the signs of the local symbols from the determinant
(-1)^n_minus |d|, and a lattice of the genus built from a rational form
with n_minus negative squares (`EnumerateGenusSymbolsSignature`,
`GenusSymbolRepresentative`; `GENUS_GenusSymbols countsig` and `listsig`,
checked against `genera()` of SageMath for definite and indefinite
signatures in `TestGlueIsometry.g`).

`TestDiscriminantForm.g` checks them against GAP (the Smith normal form, a
search of the isometries of the discriminant forms, the isotropic
subspaces of GF(p)^r, all the embeddings of S into the classes of a
definite genus by the short vectors, and the certificates) and against
SageMath (the normal forms of the discriminant forms, `genera()`, the
classes of the genus by `representatives()`).

## Isotropic vectors of quadratic and Hermitian spaces over number fields

`GENUS_Isotropy quadratic File` decides whether a quadratic space over a
number field K has an isotropic vector (`QuadIsotropyOverK` of
`QuadraticIsotropy.h`), by Hasse-Minkowski: for the diagonal form
<a_1, ..., a_n>, of determinant d and Hasse invariants c_v, the local
conditions are that -d is a square (n = 2, a global test,
`NumberFieldSquareRoot.h`), c_v = (-1, -d)_v (n = 3), d not a square or
c_v = (-1, -1)_v (n = 4), none at the finite places for n >= 5, and an
indefinite form at the real places. Only the primes dividing 2 and those
of odd valuation of some a_i are looked at. The primes above a rational
prime beyond 2^31 are those of `PrimeIdealLarge.h`, in Tint (the
factorization of the polynomial of theta modulo ell by `PrimeFieldInt`,
the square class of a unit by the Legendre symbol of its norm); such a
prime dividing the discriminant of that polynomial is not done.

`GENUS_Isotropy hermitian File` does the same for a Hermitian space over
E / K_0, E any number field with an involution (not only a CM field:
`HermIsotropyOverE` of `HermitianIsotropy.h`). With the diagonal form
<a_1, ..., a_n>, a_i in K_0, h is isotropic iff the quadratic form
h(x, x) = sum a_i N(x_i) of dimension 2n over K_0 is, so by
Hasse-Minkowski: an indefinite form at the real places of K_0 ramified in
E (the split real places and the complex places impose nothing), always
for n >= 3, and for n = 2 -a_1 a_2 a norm from E (Hasse's norm theorem),
checked at the ramified primes and those of odd valuation by
`HermLocalNormClass`. The real places of K_0 are found on a generator of
O_E cap K_0, and E is given by its polynomial and the image of theta.

`TestIsotropy.g` runs the quadratic mode on `isotropy_cases.txt`: sums of
squares over fields of known level, hyperbolic planes in random bases,
binary forms whose answer is that of a square test, and the instances of
Hecke.jl, SageMath and PARI/GP, each with its expected answer, and over Q
the answers of `is_isotropic` of `src_isotropy`, among them forms whose
entries have prime factors above 2^31 (over Q and Q(sqrt 2), the latter
checked with PARI/GP `nfhilbert`). It runs the Hermitian
mode on `hermitian_isotropy_cases.txt` (CM and non-CM fields, the
instances of Hecke.jl, random forms), every answer being compared with
that of the quadratic form h(x, x) over K_0.

## The mass of a genus of lattices with an isometry

`GENUS_IsometryMass` computes, for an even positive definite L and an
isometry g of finite order (g^T A g = A), the mass

    mass(L, g) = sum over the classes of pairs (L', g) in the genus of the
                 pair of 1 / |C_{O(L')}(g)| ,

the certificate an enumeration of the g-stable lattices needs.

    GENUS_IsometryMass file.nml

reads the Gram matrix (GramFile) and the generators (GeneratorsFile: one
isometry, or a number and the matrices) and, with mode = mass, computes
the mass (GroupGenusMass, the code being under `Mass.h`), with mode =
check the brute-force check over O(L) (check_kind = conjugates: the
groups <tau> for the tau like g; centralizer: the groups <g, tau>). The
namelist is printed when the program is run without argument.

For a finite group G generated by several isometries: for
commuting ones the components are the L cap V_chi for the Galois orbits of
characters chi, on which G acts through one element g_chi, and the mass is
computed as for g_chi on each. For a non-abelian G the components are the
rational isotypic parts, the common eigenspaces of the rational class
sums; where G acts through a cyclic quotient they are treated as above,
and where End_G = Q the mass is that of the multiplicity lattice
L cap (l (x) U), l (x) U the image of an idempotent of Q[H] of rank one on
the irreducible W, times the local factors [O(X_p) : Stab(L_p)] at the p
dividing |G| (`MassMultiplicityLocalFactor.h`): the orbit of L_p / N_p in
N_p^# / N_p, N = Z[G] X, under the image of O(X_p) modulo p^c. That image
grows like p^{m(m-1)/2} in the multiplicity m, so it is given by
generators, complete by construction (`LocalOrthogonalImageGenerators`):
its reduction modulo p by the stabilizer chain of the basis vectors (for
each new image of e_i, one element of the stabilizer of e_0, ..., e_{i-1}
found by a search column by column), then the layers of the elements
congruent to 1 modulo p^j, F_p-spaces (by linear algebra when p is odd
and e = 1). Membership is decided by a solution modulo p^{e+2t+1} and the
Newton steps of the Lemma give the isometry; for e = 1 the search runs in
a basis adapted to the radical of A mod p, whose image and form A/p are
kept. The factors need not be 1: 2 for W(A2) acting diagonally on the
A2^3 of E6 (mass 1/12), 8 on the A2^4 of E8, 8 on E6 + E6 (mass 7/1152,
an image of order about 10^15) and 80 on E6^3 (mass 697/124416, order
about 10^35), the last two closed by enumerations. With a center K, when
the pi-adic search below gives up, the same construction runs within the
integral commutant of O_K: the lifts in its coordinates, the images of
the basis vectors forced where O_K-linearity determines them, the
conditions B(w y_k, y) = B(w e_k, e_j) for w in a basis of O_K, and a
projection onto the commutant before the Newton steps (which keep
K-linearity). F21 acting diagonally on A6^3 (multiplicity 3 over Q(sqrt
-7), an image of order about 8 10^7 at 7) is so computed, mass 1/42
closed by enumeration. At a ramified prime the conditions modulo p = pi^2
admit many images that do not lift, so there the chain runs pi-adically
in `LocalImagePiAdic`: rows modulo pi over the residue field, completed
row by row and lifted pi-level by pi-level; F21 on A6^4 (multiplicity 4,
an image of order about 6 10^13) in 4 s, mass 5/1008 closed by
enumeration. The orbit of L/N is taken on the Howell normal forms of the
subgroups (`HowellFormPrimePower`), not on their element lists.

Tests: built with -DSANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE, every image computed by generators
is compared with the listed image where the list fits (equality of the
generated group element by element; for the K-linear generators,
membership and equal order), and the Howell orbit with the orbit on
element lists; under `SANITY_CHECK_HOWELL_FORM_EXTENSIVE` the form is
checked against brute force (its span, its order, and the form of the
form) on the small subgroups, in the sanity step of the 15B CI.

A split prime of a CM center goes to the K-linear chain over Z_p: C4 x S5
on E8 (x) Z[i] (center Q(i), 5 split, multiplicity 2) has the factor 6 at
5, mass 3/16 closed by enumeration; an inert prime likewise, C3 x S5 on
E8 (x) A2 (center Q(zeta_3), 5 inert, image 720 = |U_2(F_5)|, factor 6,
mass 1/12). F55 = C11 : C5 never reaches its split
prime 5 (the component is induced from C11, Z_5[G] e_rho is maximal);
F55 on A10^2 (mass 5/24) exercises the ramified 11.

Not done or not tested: layers by linear algebra beyond p odd and e = 1;
p = 2, e >= 2, c >= 3 and a layer whose basis does not all lift, for the
generators; a CM center of degree 4; residue fields with q^m > 2^24 points;
the first column of the image search when F_p^m is large and the local
group is not of rank one over a maximal order (it is enumerated, with only
quadratic conditions); the lifts at e >= 2 or p = 2, which go through e +
2t + 1 levels by a depth-first search (affine filter from the second level
only: a rank-4 lattice at 2 with e = 4 is beyond the bounds). Candidate
lattices are listed in TODO.md, not yet built or
checked. Beyond the bounds the result says local_correction_open. When End_G has a CM center K (Q(sqrt -7) for the
Frobenius group F21 on seven points), the multiplicity lattice is Hermitian
over K: K is recognized from the class sums (sigma_a fixes K iff C_g and
C_{g^a} agree on the component), O_K acts through the order they generate
(required maximal), and the mass is the Hermitian mass over K times the
local factors, computed with the K-linear endomorphisms. When the center
K is totally real (Q(sqrt 5) for the dihedral group D5 in W(A4)) the
multiplicity lattice is quadratic over K and its mass is the quadratic
mass below; for D5 on two A4, one in each E8 of E8+E8, the mass
13/921600 is closed by GENUS_EnumerateIsometry with 2 classes. When the
local factors of such components are found first by a pi-adic search
over the primes of K over p (`LocalImagePiAdic` in
`MassAbelianQuadratic.h`): the solutions of g H g^* = H are lifted one
pi-digit at a time over O_P rather than one p-digit at a time on the
Z-lattice, where at a ramified prime the trace form only controls the
form modulo pi (on A4^3 with D5 at 5: an image of order 30000 against
about 5 10^8 solutions modulo 5). D5 on the three A4 of E8 + A4 gets the
factor 2 at 5 that way, and its mass 1/8 is closed by the seed. When the
bounds and the searches all fail, the bounds are tried again with a
p-part of D(N) of up to 2^17 elements.

When End_G = M_r(D), D a totally definite quaternion algebra over a real
center K (recognized by the dimension c r (2r + 1) of the skew-adjoint
part of End_G, that of Sp_2r), the mass comes from MassQuaternionic.h by
comparison with the principal lattice S = O^r, O a maximal order of D
(found by enlarging the multiplier ring of X), whose mass is Prasad's
formula prod_i 2^-c |zeta_K(1 - 2i)| prod_{P | d(D)} prod_i (N P^i +
(-1)^i) (Hashimoto-Ibukiyama over Q): mass(X) = mass(S) prod_p vol
U(S_p) / vol U(X_p), with vol U(Z_p) = |U(Z_p) mod p^c| p^{-c dim u}
|disc u(Z)|_p^{1/2} by the Cayley transform (c = 1, or 2 at p = 2), u(Z)
the integral skew-adjoint D-linear maps and the trace form. The image
orders are exact, from the certified generators (commuting with a Z-basis
of the multiplier ring; the candidates are also required to lie in the
integral commutant modulo p, which commuting with generators modulo p
does not imply). When G spans D (s = 1), X = L_rho; when G spans M_s(D),
X = L cap F, F = e V_rho of dimension 4 c r found as the kernel of
Phi_d(g) for one or two elements (any End_G-submodule of that dimension:
its orthogonal projection is in the span of G and self-adjoint), D acting
on F by the e g e, and the mass of X is multiplied by the factors of
MultiplicityLocalFactor (quaternionic: no pi-adic search, the forms of
the trace dual imposed). Checked for s = 2 with Q8 x S3 on D4 (x) A2 and
its square (1/24, 1/1152), on a sublattice of index 3^4 of (D4 (x) W)^2,
W the weight lattice of A2 scaled by 3 (5/64, 3 classes), and on D4 (x)
A2 + D4 (x) W (5/576, 2 classes), and D4 (x) A2 + I (x) W, I a left ideal
of index 9 of the Hurwitz order (factor 4 at 3, 1/6), all closed by
enumeration. Other centers: the dicyclic groups Dic_n on Z[z] + Z[z] j
(center Q(z + 1/z)): Q(sqrt 2), Q(sqrt 5), Q(sqrt 3) and the cubic
Q(zeta_9)^+ and Q(zeta_7)^+ with D ramified at the prime over 3, resp. 7
(1/16, 1/20, 1/24, 1/36, 1/28), closed by enumeration. When r = 1 and the
multiplier ring is maximal at p, X_p = O_p x and the right multiplication
by x^{-1} is a similitude onto S_p: the ratio is 1 without the image
search (whose first column would run over an orbit of size about p^{dim
u}), the Lie discriminants being checked equal.

The image search (MassLocalImage.h) works in a Jordan basis
(JordanBasisModPW) for e >= 1: the images of the columns of level l have
zero coordinates on the lower columns, B(y, y) known modulo p^{l + 1}
(modulo 4 at level 0 and p = 2), the pairings of two columns of the same
level l modulo p^{l + 1} (between different levels only modulo p: the
image differs from its representative by p X^(l - 1), not p X^(l)). The
basis has entries modulo p^W, so products are reduced as they go (an
unreduced triple product overflowed 128 bits). Under
`SANITY_CHECK_LOCAL_IMAGE_EXTENSIVE` the whole search is checked against an
independent listing, in the sanity step of the 15B CI. The maximal order: first the left and right orders
of O cap p O^#, then the candidates y / p, restricted when O contains O_K
to the y with a y in p O (a the radical of p in O_K, the kernel of a
Frobenius) and filtered by Tr trd(y^2) = 0 mod p^2 and y^2 = 0 mod p O in
integers. Checked for s = 1:
Q8 on D4, D4^2, D4^3 (1/24, 1/1152, 1/82944, the principal genus), on E8
as a Hurwitz lattice (1/1920, the non-principal genus), on 2Z^4 (the
Lipschitz order, 1/8), on E8 + D4 (1/46080); 2I on the icosian E8 and
E8^2 (center Q(sqrt 5), 1/120 and 1/28800); each a single class confirmed
by GENUS_EnumerateIsometry. In rank 16: Q8 on D4^4 (17/39813120, 2
classes) and on the Lipschitz order squared (1/128); 2I on {(x, y) in
I^2 : x = y (1 + i) mod 2 I} (17/1800 through a local ratio 272 at 2, 3
classes); all closed by enumeration.

What makes p = 2 in rank 16 feasible, in LocalOrthogonalImageGeneratorsCore:
the images of the e_j satisfy B(y, y) = A_jj modulo 4; further integral
bilinear forms N (here B(w x, y) for w in the trace dual of the order)
are imposed modulo p column by column, which fixes the Hermitian form
modulo p O where B alone fixes it modulo the prime above p (without them
nearly all the solutions modulo 2 failed to lift); a placed column must
keep the columns independent; the lifts g + p^j Delta are searched on the
affine subspace of the Delta for which the next level is solvable (the
residual is affine in Delta for j >= 2, checked under SANITY_CHECK_MULTIPLICITY_LOCAL_FACTOR_EXTENSIVE,
and checked on pairs for j = 1); the inverse used by the projection onto
the commutant is cached; the orbits are closed incrementally; the basis
of O starts with 1, so that the first vectors of S generate free modules.
D4^4 went from out of budget to 17 s.

`GENUS_ComponentMass` with field = abelian_cm, n and H (the h_i), and
output = standard_mass (rank m) or output = mass (GramFile, OmegaFile)
gives the standard and rank-one masses over the subfield of Q(zeta_n)
fixed by the subgroup generated by the h_i, and the mass of a Hermitian
lattice over it, given by its trace Gram matrix and the actions of a
Z-basis of O_E (`MassAbelianHermitian.h`): at each prime the machinery of
the cyclotomic case runs on a generator of O_E with the prime not dividing
its index, or, at a common index divisor unramified in E, on idempotents
refined from several elements; the ramified primes of K are treated over
a residue field of any degree, with the valuations and residues read
through their idempotents, so also when they are not alone over q, the
dyadic ones with the relative different exponent. Checked against
Hecke.jl on 116 lattices over Q(sqrt -D), Q(sqrt 5, sqrt -7),
Q(sqrt 5, sqrt -3), Q(i, sqrt 5), Q(zeta_7)^+(sqrt -3), and, for the
primes not alone, Q(sqrt 5, sqrt -11), Q(sqrt 5, sqrt -19),
Q(sqrt 13, sqrt -3), Q(sqrt 17, i) and Q(sqrt 17, sqrt -2).

`GENUS_ComponentMass` with field = abelian_real, and output =
standard_mass (rank m; HE = square or the g_i) or output = local_factors
(GramFile, OmegaFile), gives the standard mass of a quadratic lattice of rank m over the totally
real subfield K of Q(zeta_n) fixed by <h_i, -1>, and the mass, the local
mass and the local factors of a quadratic lattice over K given by its
trace Gram matrix and the actions of a Z-basis of O_K
(`MassAbelianQuadratic.h` and its local part `MassAbelianQuadraticLocal.h`,
after Hecke.jl's MassQuad.jl). At each prime q
the form is written over K on a local O_K-basis and each prime of K over
q is treated with the exact arithmetic of K, the valuations and residues
being read through its idempotent: the odd primes by the Jordan
decomposition, the dyadic primes, of any ramification, by the closed
formula of Cho, Lee and Lee (A uniform closed formula for local densities
of dyadic quadratic lattices, Theorem 8.1), computed from one Jordan
splitting: the canonical quadratic spaces V^i over the residue field, the
exponent N and the number beta of components (`LocalFactorDyadic`). The
former methods, Cho's formula at the primes unramified over 2 and, at the
ramified ones, the maximal and unimodular formulas (with the corrections of
Kirschmer's Theorem 4.4.10) or the chain of integral overlattices with
Kirschmer's local isometry test, are kept as the check of
`SANITY_CHECK_ABELIAN_QUADRATIC_MASS_EXTENSIVE`, and agree with it on every
lattice of the CI.
A common index divisor unramified in K with primes of residue degree 1
(2 in Q(sqrt 17, sqrt 41)) is treated on the idempotents refined from
several elements, the local lattice being then a Z_q-lattice. With
primes of residue degree f > 1 (2 in Q(sqrt 5, sqrt 17), two primes with
residue field F_4) a generator theta_p is searched for each prime p over
q, such that the factor of its minimal polynomial modulo q belonging to p
is simple: Z_q[theta_p] is then maximal at p, and the local arithmetic of
p, the local factor and chi_{E/K} at p come from it
(`QuadPrimeGenerators`). The same holds for a common index divisor
ramified in K (2 in Q(sqrt 2) K_31 and Q(sqrt 3) K_31, K_31 the cubic
field of conductor 31: three primes over 2 with e = 2, f = 1): the factor
of the prime is then g^e, and Z_q[theta_p] is maximal at p by Dedekind's
criterion (g does not divide (f - prod g_i^{e_i}) / q modulo q). Checked
against Hecke.jl on 18 local factors and 17 masses over the four fields,
and the characters against PARI.
For m even the discriminant d is tested exactly for being a square, and
E = K(sqrt d) is taken as K(sqrt D) for a fundamental discriminant D
(then abelian) when possible. Otherwise E is tested for being abelian
over Q, exactly: the automorphisms of K (an LLL relation on the real
roots, checked by f(g) = 0 in K), sigma(d) / d a square for every sigma,
and the lifts commuting; its character group is then the subgroup of
index 2 of the lift of H modulo a conductor bound N that the split primes
single out. For a non-abelian E, L(1 - r, chi_{E/K}) is computed
numerically with MPFR (`MassQuadraticHeckeL.h`) by the smoothed functional
equation of Lambda(s) = A^s Gamma_R(s + delta)^n L(s), A^2 = |D_K| N(f):
the character chi(P) and the conductor are read prime by prime (at the
good primes from a trace in O_K / p, without factoring; at the bad ones
with the local arithmetic of the local factors, the dyadic conductor by
quadratic defects), the kernel G_s(t) + G_{1-s}(t) from its series at the
poles of the gamma factor, interpolated in log t. The mass is then made
exact as in Hecke.jl: mu num(local) times the standard mass is an
integer, mu a multiple of the order of the finite subgroups of GL_m(K)
(Minkowski, Guralnick-Lorenz). Checked against Hecke.jl on 753 local
factors over 15 fields and the masses of 40 lattices, and for E not
abelian the masses of 57 lattices; the characters and Dirichlet
coefficients (110 lattices) and the values L(1 - r) (44, r = 1, 2)
against PARI/GP. The number of terms X is about A times a power of the
precision, and the sum is organized so that only the a_k != 0 are
visited, in memory O(sqrt X): the sqrt(X)-smooth k by a walk over the
local series of the small primes, and the k = j q with a prime q >
sqrt(X) as c_1(q) times a_j, j <= X / q, the primes being sieved by
segments and those with c_1(q) = 0 skipped; c_1(q) is computed by the
trace in F_q[x] / (f) in Montgomery arithmetic, and only for the q that
split completely. Each term needs F(k / A) to abs_bits + log2 F relative
bits: double precision, double-double or MPFR according to the segment.
A cubic field with A^2 about 5 10^11 takes 0.6 s, a quartic one with A^2
about 4 10^17 about 20 minutes (X about 10^10).
`GENUS_ComponentMass` with output = hecke prints the character data, the
coefficients and L(1 - r) of a lattice.
The method is a choice, `QuadLValueMethod { Double, Mpfr, Arb }` (an
argument of `QuadraticMassAbelianLattice`, the field `lvalue` of
`IsometryMassBounds`, and the option `lvalue=double` / `lvalue=mpfr` /
`lvalue=arb` of `GENUS_IsometryMass` and `GENUS_GlueIsometry`, mpfr by
default). With Double every term of the sum is evaluated in double
precision (the kernel is still built with MPFR at the nodes): about 50
bits, enough when the integer to round has at most about 26 bits, the
mass being left not computed otherwise; about twice as fast as Mpfr on
the cubic examples. With Arb, which needs a build with
flint (`make ENABLE_FLINT_SUPPORT=1`) and takes about twice the time, the
rounding is certified: the same sum evaluated in balls, with
proven bounds for the truncation of the series at the poles (Cauchy on
circles around them), for the Chebyshev interpolation (a majorant on the
Bernstein ellipse) and for the terms beyond X (G_s(t) <= gamma(sigma)
t^{-sigma} as phi > 0, and |a_k| <= tau_n(k)); the ball of mu num(local)
times the standard mass must contain the integer found with MPFR and no
other. The 54 masses of rank 2 and 19 of rank 4 are certified. The kernel, the
interpolation and the sum are one template on the real type Tfloat
(`QuadHeckeLNegative<Tfloat>`, over double, DoubleDouble, mpreal or
ArbReal through `RealFunctions.h` of basic_common_cpp): a ball type adds
the bounds to its radius, and the other types evaluate each term in the
cheapest of double, DoubleDouble and Tfloat that has the bits it needs.

With L_d = L cap ker Phi_d(g) and L_0 = (+)_d L_d, the stabilizer of L in
the adelic centralizer is a subgroup of finite index of that of L_0, so

    mass(L, g) = prod_d mass(L_d, g) * prod_q |G_q . H_q| ,

H_q the glue L / L_0 at q in the discriminant group of L_0 and G_q the
image of the local stabilizer of L_0 (see `MassGlue.h`). The masses of
the orthogonal components (d = 1, 2) come from `GenusMass`. Those of the
Hermitian components (d >= 3, lattices over Z[zeta_d]) of rank one are
computed (`MassCyclotomicHermitian.h`: the mass is 2^{1-n} |L(0,
chi_{E/K})|, halved when d is a prime power, that is h^- / w, the
L-values being products of generalized Bernoulli numbers taken exactly
through norms in Q(zeta_e)). In higher rank the mass is the standard
mass times the local factors of Hecke.jl at the bad primes, from the
Hermitian Jordan decompositions read off the trace form and the action of
zeta_d: at the primes of K unramified in E (all of them when d is not a
prime power) through the idempotents of Z_q[x]/Phi_d and the invariants of
the discriminant module under 1 - zeta^{d'}, and at the ramified prime
(d = q^a, q odd) by a Jordan splitting of the Hermitian form computed in E,
with the norm classes of the blocks of even scale. At the dyadic ramified
prime (4 | d) the factor is that of Hecke.jl: the formula for a maximal
lattice when L is maximal there, and otherwise the generic method, a chain
of overlattices of index 2 up to a maximal one with, at each step, the
numbers of sublattices and superlattices of index 2 locally isometric to
the neighbors in the chain, the local isometry being decided by the genus
symbol of Kirschmer. All the masses over Q(zeta_d) are thus computed.
Checked against Hecke.jl on 78 Hermitian lattices of rank 2 and 3 over
Q(zeta_d), d = 3, 4, 5, 7, 8, 9, 11, 12, 13, 15, 16.
`GENUS_ComponentMass` with field = cyclotomic, n = d and rank = m prints
the standard mass of rank m over Q(zeta_d) and, for m = 1, the mass. The glue factor is computed exhaustively: the isometries of
each primary discriminant module commuting with g are listed by
backtracking, and the orbit of the glue is closed under them. For d = 1, 2
these are the image of the local group (Nikulin, Theorem 1.9.5). For the
other components (d >= 3, and the components of a non-abelian group) the
image of the local centralizer is computed: first the group generated by
-1 and sigma, which settles it when it is already all the equivariant
isometries; otherwise the solutions of g A g^T = A modulo q^c in the
commutant Lambda of the action, lifted level by level to where the Newton
step g -> g - (1/2) E g^{-T} A^{-1} converges (it stays in Lambda). The
glue then uses that image (`image:=` in the output says "full" or
"proper" per module). Only beyond the bounds of the search are all the
equivariant isometries taken, and the result says so (`image_assumed`).

When the groups are too large to be listed, the orbit length is |G| /
|Stab_G(H)| with both orders taken from graph automorphism groups: a
bijection of a module preserving the nondegenerate b is additive, so the
isometries (commuting with g) are the automorphisms of the complete graph
on the elements with the colors q(x), b(x, y) and y = g(x), and adding one
vertex per element of the glue, joined to its components, gives the
stabilizer. This works up to some thousands of vertices: an involution of
the determinant-30 genus with eigenspaces of rank 9 and 10 (glue (Z/2)^9,
modules of 512 and 1024 elements, groups of order up to 9 10^10) takes
20 s; E8+E8 with the exchange of the factors gives |O+_8(2)| = 348364800
as glue factor, as it must.

Validation (`check` mode): the elements tau of O(L) with the
characteristic polynomial of g are listed, grouped by the mass of (L, tau)
and the genera of the components, and for a genus of class number one the
count of each group divided by |O(L)| times the mass must be the number of
genera of pairs in it. On A1^3, A3, A2+A2, D4, D5 and E6 with every
product of orthogonal reflections, and on A2, D4 and E6 with elements of
order 3, 4, 5 and 6 whose Hermitian components have rank one (mass 1/6,
1/4, 1/10 over Z[zeta_3], Z[i], Z[zeta_5]), every ratio is exactly 1,
with glue factors up to 6, including cases where `image_assumed` is set.

## Enumeration of the lattices with an isometry

`GENUS_EnumerateIsometry` enumerates the classes of pairs (L, g) in the
genus of a pair, g an isometry of finite order m, and stops when the mass
computed by `GENUS_IsometryMass` is reached.

    GENUS_EnumerateIsometry [Gram] [Isometry] [Mass] [OutFormat] [OutFile]
                            [prime] [max_prime]

The code is in `GenusEnumerationGroup.h` and reuses `GenusEnumeration.h`
without changing its cost: `GenusNeighbor` is split into
`GenusNeighborKernel`, which also returns the basis of the neighbor, and
the reduction.

* The neighbors are the sigma-stable ones: at a good prime p (p not
  dividing m det), N = L_v + Z v/p for v an eigenvector modulo p^2 of an
  eigenvalue in F_p, obtained by the projector R(P) / R(lambda') with
  lambda' the Teichmueller lift and R = (x^m - 1) / (x - lambda'). For
  lambda != +-1 every eigenvector is isotropic; for lambda = +-1 the
  isotropic lines are corrected modulo p^2 inside the eigenlattice.
* The lines are cut into orbits of the centralizer C_{O(L)}(g), eigenspace
  by eigenspace, the small ones first.
* A pair is identified either by the canonical form of (A, A g^T) or by
  Plesken-Souvignier isometry tests against the classes on the same
  lattice (bucketed by the canonical form of the lattice, so that the
  Z-spanning family is computed once per lattice); the first neighbors
  try both and the cheaper on average is used. Its weight is
  1 / |C_{O(L)}(g)|, the automorphism group of the pair of forms.
* The projective spaces are cut into orbits up to 5 10^6 points; up to
  2 10^7 random points come first and the orbits before a new prime;
  beyond, random points in growing rounds. The mass certifies the result.
* The primes: the good ones (p not dividing m det) in the order of the
  number of points of the projective spaces of their eigenspaces over F_p.
  At p != 1 mod m only some eigenvalues are in F_p, which is often enough
  and much cheaper. For g = +-1 every prime not dividing det is good and
  the lattice alone gives the canonical form and the automorphism group.
  A single prime can be imposed.
* Several isometries per seed (k per Gram matrix in the Isometry file)
  give the classes of (L, G) for the group they generate, told apart by
  the forms (A, A g_1^T, ..., A g_k^T). Commuting ones use the common
  eigenvectors. For a non-abelian G, at odd p not dividing |G| det, the
  neighbors are those of the irreducible totally isotropic G-submodules S
  of L/pL, of index p^dim S (`GroupNeighborModP.h`): the points of
  P^{m-1}(F_q) for each irreducible type with End = F_q and multiplicity
  m, cut into orbits of the centralizer, or sampled at random beyond
  2 10^6 points. "mass exceeded = true" in the summary flags a target mass
  that is too small.

The seeds (one per genus of pairs and per component of the neighbor
graph) are input, or come from gluing:

    GENUS_GlueIsometry [glue|enumerate] [Gram1] [Isom1] [Gram2] [Isom2] [det]
                       [OutFormat] [OutFile]

gives the classes of the g-stable primitive extensions of (L_1, g_1) (+)
(L_2, g_2), g = g_1 (+) g_2, of the given determinant or of any, from the
g-stable isotropic subgroups of D(L_1) (+) D(L_2) meeting neither summand,
taken up to the centralizers of the g_i (`IsometryGlue.h`). In the
enumerate mode each genus of pairs met is enumerated by its mass; since the
genus of a glued pair depends only on the genera of the pieces and the
local glue, this gives all the classes of pairs whose pieces lie in the
genera of the (L_i, g_i). `TestGlueIsometry.g` checks it. `CI_tests/15B_GenusEnumeration/TestEnumerateIsometry.g`
checks the even unimodular genus of rank 16 with -1, a root reflection and
an element of order 3, and the genus of rank 8 and determinant 25 with -1
and a root reflection.
