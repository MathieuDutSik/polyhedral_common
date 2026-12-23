The Hecke matrices of the algebraic modular forms over Z
(GENUS_MPI_AlgebraicModularForms), from the classes of a genus, with and
without a level structure: E8 at levels 1 and 5, II_16, and a genus of 25
classes of DefLatDB at levels 1 and 11 (1365 states), and the even ternary
genera of discriminants 11 and 37, whose eigenvalues are checked against
the weight 2 newforms of Birch's correspondence (p + 1 and a_p of the
curves 11a, for the primes up to 47, and 37b; at level 3, the old form of
11a twice and the newform of 33a): a check independent of the code. Each
result is compared with the expected one and checked in GAP: rows summing
to the number of neighbors, self-adjoint for the mass inner product, the
operators at two primes commuting; some cases also on two MPI processes,
and the whole again with the SANITY_CHECK macros.

Over totally real fields (TestQuadraticAlgebraicModularForms.g,
quadratic_cases.g): the classes of a genus of quadratic lattices by
GENUS_QuadraticEnumerate, then the Hecke matrices by
GENUS_MPI_AlgebraicModularForms with Ring = Quadratic (the code of the
Hermitian lattices with the identity involution), at every prime above the
given odd primes. Over Q it gives the operators of the Z code (the ternary
genus of discriminant 11 against 11a, E8); over Q(sqrt 5), Q(zeta_9)^+ and
the non-Galois cubic field of discriminant 229, genera of ranks 2 to 4,
checked by amf_checks.g. The larger cases (I_4 over the cubic field, a
genus of 34 classes over Q(sqrt 5)) are in the benchmark tiers.

Over CM fields (TestHermitianAlgebraicModularForms.g, hermitian_cases.g):
the classes of a Hermitian genus by GENUS_HermitianEnumerate, then the
Hecke matrices by GENUS_MPI_AlgebraicModularForms with Ring = Hermitian, at
every prime above the given rational primes, with and without a level, an
ideal of O_E: a prime (inert, split, ramified, the dyadic (1+i) of Z[i]) or
composite ((1+i)^4, (2+i)(2-i), 3(1+i), 4 over Q(sqrt -7)). Over Q(sqrt -7),
Q(sqrt -11), Z[sqrt -5] and Z[i] the values are those of the former
GENUS_AlgebraicModularForms (which the levels of su21_hecke.tex were
validated with against PARI); there are also two non-Galois CM quartics and
a sextic CM field over a non-Galois cubic. The masses are computed from
certified L-values (flint). At a split prime the operator is adjoint to the
one at the conjugate prime. Hecke operators at the dyadic ramified prime
too, over Z[i], Q(sqrt -2), Q(sqrt -5), Q(sqrt -6) and Q(sqrt -14), odd and
even genera.

At a dyadic ramified level the test of a level line is h(x, x) in I = Tr(n)
+ the h(y, y), y in n L (Tr(n) alone does not decide it on L / n L): I_4
over Q(sqrt -2) at the level (sqrt -2). Some cases are run again with
LevelBlocks, whose blocks (the orbits of the local unitary groups on the
level lines, the operators being block diagonal) are compared with the
expected ones: two at that level, one of them the space of level 1. The
type Gamma_0 of each block (ListBlockIsotropic: its lines are reductions of
primitive isotropic vectors of L_P) is compared too: both blocks of that
level are of type Gamma_0, and the level line of I_2 over Z[i] at (1+i),
anisotropic at 2, is not.
