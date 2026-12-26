Enumeration of a genus of lattices by Kneser p-neighbours, the class number
and the Smith-Minkowski-Siegel mass being checked against Hecke; and a
negative case with an unreachable mass, where the enumeration must report
itself incomplete rather than loop or claim completeness, since every result
of the program rests on that certificate.

The genera of Hermitian lattices over CM fields (GENUS_HermitianEnumerate,
TestHermitianEnumeration.g on hermitian_enumeration_cases.g): from their
genus symbols, the seed built and the genus enumerated by neighbours until
the mass, over abelian fields given by (n, H), where the mass is computed,
and over fields given by a polynomial, with the class numbers, the orders of
the unitary groups and the masses of Hecke.jl; for three CM fields that are
not abelian the program computes the mass itself (the zeta values of the
real subfield by Siegel's formula, the L-values of the relative character
numerically and certified with Arb). The unimodular genera of
Schiemann's tables over imaginary quadratic fields (A. Schiemann, J. Symbolic
Comput. 26 (1998)), for 18 entries (field, rank) from Q(sqrt -3) to
Q(sqrt -163): the class numbers of the genera of an entry sum to his. Genera of
Kirschmer's classification of the Hermitian lattices of class number 1 and 2
(over Q, ranks 2 to 4, free and not free), with his class numbers. Over
the fields where 2 ramifies the enumeration uses the neighbors at the dyadic
ramified prime first, and the test is run again with the SANITY_CHECK macros,
which check that every neighbor has the local symbols of its lattice.

The classes of indefinite genera of rank >= 3 (TestIndefiniteRepresentatives.g,
indefinite_cases.g): GENUS_IndefiniteRepresentatives gives one lattice per
improper spinor genus, on genera with 1, 2, 4 and 8 classes in ranks 3, 4,
5 and 10, again with the SANITY_CHECK macros. The numbers of classes are
those of SageMath's spinor kernel; the representatives of the genera with
4 and 8 classes were checked with Hecke.jl (in the genus, pairwise
non-isometric).

The modes and options of the programs that the other scripts do not use
(RunProgramModesTests.sh): the symbol of a lattice, the report of the spinor
genera, the enumeration over MPI, by isomorphism and by random walks, the
files of Hermitian pieces, the GAP output of the gluing and of the
enumeration of pairs, the list modes of GENUS_GenusSymbols (the even and
the odd genera, parity_genera_cases.txt), the Hermitian lattices given by
generators (herm_generators_cases.txt), and the Hecke characters of
quadratic lattices against PARI/GP (hecke_characters_pari.txt, written by
sage/HeckeCharacters.gp). It also checks that the programs refuse a bad
input with its message: the usage of every program, the bad options of
GENUS_Enumerate, and the files bad_genus_symbols.txt,
bad_glue_factors.txt, bad_hermitian_symbols.txt and bad_hermitian_genera.txt.

The fallbacks of the local image search (the option local_image of
GENUS_IsometryMass and GENUS_GlueIsometry, generators by default, listing
or bounds) are forced on a few cases of RunIsometryMassTests.sh; setting
MASS_LOCAL_IMAGE runs the whole isometry and gluing suites with one of
them.

The scheduled workflow also runs four of the suites with every
SANITY_CHECK_*_EXTENSIVE of src_genera, a second method compared with the
first.
