# The cases of TestIndefiniteRepresentatives.g: indefinite lattices over Z
# and the number of classes of their genus (in rank >= 3 one per improper
# spinor genus, Eichler). The genera with 2 classes are those found by
# Hecke.jl (integer_genera, signatures (2,1) and (1,2), |det| <= 400; none
# of rank 4 or 5 there). The genera with 4 and 8 classes are built with
# primes p = 1 mod 8 that are squares modulo each other (17, 89, 409),
# so that each keeps a spinor bit. For all of them the number of classes is
# |A / K| of SageMath's improper spinor kernel, and for T, Y, the rank 4
# case with 4 classes and T doubled the representatives of
# GENUS_IndefiniteRepresentatives were checked with Hecke.jl: in the genus,
# pairwise non-isometric. Hecke.jl (v0.40.1): spinor_genera_in_genus
# returns 2^(C-1) lattices for C classes (one prime per element of the
# group is taken as a basis: 8 for T, 128 for Y, isometric in pairs by
# its own is_isometric). SageMath (10.9): Genus.spinor_generators returns
# a single prime (U = Q.subgroup((g,) + Q.gens()) is the whole group after
# the first one), so Genus.representatives() gives 2 lattices for T and for
# Y. Both are right only up to 2 classes.
# The binary lattices (rank 2, by the reduction theory of the indefinite
# binary forms, BinaryIndefinite.h): their numbers of classes are those of
# SageMath 10.9, Genus(G).representatives(), on 242 binary lattices
# (diag(1, -d), diag(2, -d), diag(3, -d), [[2, 1], [1, -d]] for d <= 40,
# the square discriminants [[0, n], [n, m]] for n <= 8, m < 2n, and a few
# others): all agree; here are those with several classes and a sample of
# the others.
return [
  rec(name:="Hecke.jl, signature (2,1), det -128", gram:=[[63, 64, -2], [64, 64, 0], [-2, 0, -2]], n_class:=2),
  rec(name:="Hecke.jl, signature (2,1), det -250", gram:=[[88, 95, -5], [95, 100, 0], [-5, 0, -10]], n_class:=2),
  rec(name:="Hecke.jl, signature (2,1), det -256", gram:=[[-930, 0, -976], [0, 1, 0], [-976, 0, -1024]], n_class:=2),
  rec(name:="Hecke.jl, signature (1,2), det 128", gram:=[[-63, -64, 0], [-64, -64, 0], [0, 0, -2]], n_class:=2),
  rec(name:="Hecke.jl, signature (1,2), det 250", gram:=[[-2, -15, 0], [-15, -100, 0], [0, 0, -10]], n_class:=2),
  rec(name:="Hecke.jl, signature (1,2), det 256", gram:=[[-225, -226, -240], [-226, -226, -240], [-240, -240, -256]], n_class:=2),
  rec(name:="T = diag(1, -P^2, P^4), P = 17*89", gram:=[[1, 0, 0], [0, -2289169, 0], [0, 0, 5240294710561]], n_class:=4),
  rec(name:="Y = diag(1, -P^2, P^4), P = 17*89*409", gram:=[[1, 0, 0], [0, -382934479489, 0], [0, 0, 146638815581511361701121]], n_class:=8),
  rec(name:="diag(1, -17^2, 17^4, -17^6)", gram:=[[1, 0, 0, 0], [0, -289, 0, 0], [0, 0, 83521, 0], [0, 0, 0, -24137569]], n_class:=2),
  rec(name:="diag(1, -P^2, P^4, -P^6), P = 17*89", gram:=[[1, 0, 0, 0], [0, -2289169, 0, 0], [0, 0, 5240294710561, 0], [0, 0, 0, -11995920202280213809]], n_class:=4),
  rec(name:="T doubled, even", gram:=[[2, 0, 0], [0, -4578338, 0], [0, 0, 10480589421122]], n_class:=4),
  rec(name:="I_{2,1}", gram:=[[1, 0, 0], [0, 1, 0], [0, 0, -1]], n_class:=1),
  rec(name:="I_{2,2}", gram:=[[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]], n_class:=1),
  rec(name:="diag(1, -P^2, P^4, -1, 1)", gram:=[[1, 0, 0, 0, 0], [0, -2289169, 0, 0, 0], [0, 0, 5240294710561, 0, 0], [0, 0, 0, -1, 0], [0, 0, 0, 0, 1]], n_class:=1),
  rec(name:="II_{9,1} = E8 + U", gram:=[[2, -1, 0, 0, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, -1, 0, 0], [0, 0, -1, 2, -1, 0, 0, 0, 0, 0], [0, 0, 0, -1, 2, -1, 0, 0, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0, 0, 0], [0, 0, 0, 0, 0, -1, 2, 0, 0, 0], [0, 0, -1, 0, 0, 0, 0, 2, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], [0, 0, 0, 0, 0, 0, 0, 0, 1, 0]], n_class:=1),
  rec(name:="binary, [[2, 1], [1, -12]]", gram:=[[2, 1], [1, -12]], n_class:=2),
  rec(name:="binary, [[2, 0], [0, -17]]", gram:=[[2, 0], [0, -17]], n_class:=2),
  rec(name:="binary, [[2, 1], [1, -24]]", gram:=[[2, 1], [1, -24]], n_class:=2),
  rec(name:="binary, [[1, 0], [0, -25]]", gram:=[[1, 0], [0, -25]], n_class:=2),
  rec(name:="binary, [[1, 0], [0, -34]]", gram:=[[1, 0], [0, -34]], n_class:=2),
  rec(name:="binary, [[1, 0], [0, -37]]", gram:=[[1, 0], [0, -37]], n_class:=2),
  rec(name:="binary, [[2, 1], [1, -39]]", gram:=[[2, 1], [1, -39]], n_class:=2),
  rec(name:="binary, [[2, 1], [1, -40]]", gram:=[[2, 1], [1, -40]], n_class:=2),
  rec(name:="binary, [[0, 5], [5, 1]]", gram:=[[0, 5], [5, 1]], n_class:=2),
  rec(name:="binary, [[0, 5], [5, 2]]", gram:=[[0, 5], [5, 2]], n_class:=2),
  rec(name:="binary, [[0, 5], [5, 8]]", gram:=[[0, 5], [5, 8]], n_class:=2),
  rec(name:="binary, [[0, 5], [5, 9]]", gram:=[[0, 5], [5, 9]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 1]]", gram:=[[0, 7], [7, 1]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 2]]", gram:=[[0, 7], [7, 2]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 3]]", gram:=[[0, 7], [7, 3]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 4]]", gram:=[[0, 7], [7, 4]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 5]]", gram:=[[0, 7], [7, 5]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 6]]", gram:=[[0, 7], [7, 6]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 8]]", gram:=[[0, 7], [7, 8]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 9]]", gram:=[[0, 7], [7, 9]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 10]]", gram:=[[0, 7], [7, 10]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 11]]", gram:=[[0, 7], [7, 11]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 12]]", gram:=[[0, 7], [7, 12]], n_class:=2),
  rec(name:="binary, [[0, 7], [7, 13]]", gram:=[[0, 7], [7, 13]], n_class:=2),
  rec(name:="binary, [[0, 8], [8, 1]]", gram:=[[0, 8], [8, 1]], n_class:=2),
  rec(name:="binary, [[0, 8], [8, 7]]", gram:=[[0, 8], [8, 7]], n_class:=2),
  rec(name:="binary, [[0, 8], [8, 9]]", gram:=[[0, 8], [8, 9]], n_class:=2),
  rec(name:="binary, [[0, 8], [8, 15]]", gram:=[[0, 8], [8, 15]], n_class:=2),
  rec(name:="binary, [[1, 0], [0, -223]]", gram:=[[1, 0], [0, -223]], n_class:=2),
  rec(name:="binary, [[1, 0], [0, -226]]", gram:=[[1, 0], [0, -226]], n_class:=3),
  rec(name:="binary, [[1, 0], [0, -399]]", gram:=[[1, 0], [0, -399]], n_class:=2),
  rec(name:="binary, [[1, 0], [0, -1]]", gram:=[[1, 0], [0, -1]], n_class:=1),
  rec(name:="binary, [[3, 0], [0, -4]]", gram:=[[3, 0], [0, -4]], n_class:=1),
  rec(name:="binary, [[1, 0], [0, -8]]", gram:=[[1, 0], [0, -8]], n_class:=1),
  rec(name:="binary, [[3, 0], [0, -11]]", gram:=[[3, 0], [0, -11]], n_class:=1),
  rec(name:="binary, [[2, 1], [1, -15]]", gram:=[[2, 1], [1, -15]], n_class:=1),
  rec(name:="binary, [[1, 0], [0, -19]]", gram:=[[1, 0], [0, -19]], n_class:=1),
  rec(name:="binary, [[3, 0], [0, -22]]", gram:=[[3, 0], [0, -22]], n_class:=1),
  rec(name:="binary, [[3, 0], [0, -26]]", gram:=[[3, 0], [0, -26]], n_class:=1),
  rec(name:="binary, [[1, 0], [0, -30]]", gram:=[[1, 0], [0, -30]], n_class:=1),
  rec(name:="binary, [[3, 0], [0, -33]]", gram:=[[3, 0], [0, -33]], n_class:=1),
  rec(name:="binary, [[3, 0], [0, -37]]", gram:=[[3, 0], [0, -37]], n_class:=1),
  rec(name:="binary, [[6, 3], [3, -13]]", gram:=[[6, 3], [3, -13]], n_class:=1),
  rec(name:="binary, [[0, 1], [1, 0]]", gram:=[[0, 1], [1, 0]], n_class:=1),
  rec(name:="binary, [[0, 3], [3, 0]]", gram:=[[0, 3], [3, 0]], n_class:=1),
  rec(name:="binary, [[0, 4], [4, 0]]", gram:=[[0, 4], [4, 0]], n_class:=1),
  rec(name:="binary, [[0, 4], [4, 6]]", gram:=[[0, 4], [4, 6]], n_class:=1),
  rec(name:="binary, [[0, 5], [5, 6]]", gram:=[[0, 5], [5, 6]], n_class:=1),
  rec(name:="binary, [[0, 6], [6, 4]]", gram:=[[0, 6], [6, 4]], n_class:=1),
  rec(name:="binary, [[0, 6], [6, 10]]", gram:=[[0, 6], [6, 10]], n_class:=1),
  rec(name:="binary, [[0, 8], [8, 3]]", gram:=[[0, 8], [8, 3]], n_class:=1),
  rec(name:="binary, [[0, 8], [8, 11]]", gram:=[[0, 8], [8, 11]], n_class:=1)
];
