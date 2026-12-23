# The cases of TestAlgebraicModularForms.g: the classes of the genus (all of
# them), the level, the Hecke primes, and the expected result
# expected_<name>.g. With mpi:=true, the case is also run on two MPI
# processes, which must give the same result.
#
# - E8, level 1, p = 2, 3: the numbers of neighbors, 135 and 1120.
# - E8, level 5, p = 2, 3: the two orbits of Aut(E8) on the isotropic lines
#   mod 5, of sizes 7560 and 12096.
# - II_16 (E8+E8 and D16+), level 1, p = 2: eigenvalues 32895 and 1800.
# - The 25 classes of the genus 4.4.945.945 of DefLatDB, level 1 at
#   p = 2, 11, and level 11 at p = 2, 13 (1365 states).
# - The even ternary genera of discriminants 11 and 37 (2 classes each),
#   level 1: by Birch's correspondence the eigenvalues are p + 1 and a_p
#   of the weight 2 newform of the curve 11a (the primes p < 50 other than
#   2 and 11: a_3, a_5, a_7, a_13 = -1, 1, -2, 4, ...), and at p = 3, 5, 7
#   of the curve 37b (1, 0, -1); and the genus of
#   discriminant 11 at level 3, p = 5, 7: p + 1, the old form of 11a twice
#   and the newform of 33a (a_5 = -2, a_7 = 4).
# - Larger cases, in the benchmark tiers by their times: II_16 at p = 3
#   and at level 3 (p = 2), E8 at p = 11, 13 and at level 13 (9 orbits on
#   the isotropic lines mod 13), and the genus of DefLatDB at level 13
#   (2135 states).
return [
  rec(name:="E8_L1", classes:="classes_E8.txt", level:=1, primes:=[2, 3], mpi:=false),
  rec(name:="E8_L5", classes:="classes_E8.txt", level:=5, primes:=[2, 3], mpi:=false),
  rec(name:="II16_L1", classes:="classes_II16.txt", level:=1, primes:=[2], mpi:=false),
  rec(name:="c04293_L1", classes:="classes_c04293.txt", level:=1, primes:=[2, 11], mpi:=false),
  rec(name:="c04293_L11", classes:="classes_c04293.txt", level:=11, primes:=[2, 13], mpi:=true),
  rec(name:="T11_L1", classes:="classes_T11.txt", level:=1, primes:=[3, 5, 7, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47], mpi:=false,
      eigenvalues:=[[4, -1], [6, 1], [8, -2], [14, 4], [18, -2], [20, 0], [24, -1], [30, 0], [32, 7], [38, 3], [42, -8], [44, -6], [48, 8]]),
  rec(name:="T37_L1", classes:="classes_T37.txt", level:=1, primes:=[3, 5, 7], mpi:=false,
      eigenvalues:=[[4, 1], [6, 0], [8, -1]]),
  rec(name:="T11_L3", classes:="classes_T11.txt", level:=3, primes:=[5, 7], mpi:=true,
      eigenvalues:=[[6, 1, 1, -2], [8, -2, -2, 4]]),
  rec(name:="c04293_L13", classes:="classes_c04293.txt", level:=13, primes:=[2], mpi:=false),
  rec(name:="E8_L1_p1113", classes:="classes_E8.txt", level:=1, primes:=[11, 13], mpi:=false),
  rec(name:="E8_L13", classes:="classes_E8.txt", level:=13, primes:=[2, 3], mpi:=false),
  rec(name:="II16_L1_p3", classes:="classes_II16.txt", level:=1, primes:=[3], mpi:=false),
  rec(name:="II16_L3", classes:="classes_II16.txt", level:=3, primes:=[2], mpi:=false)
];
