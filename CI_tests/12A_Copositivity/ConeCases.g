# The cases of the copositivity on a polyhedral cone with a symmetry group,
# used by TestCone.g.
#
# A cone is given by its extreme rays EXT, its facets FAC (the inequalities
# f . x >= 0, used by the brute force check) and the matrices of GL_n(Z)
# generating its group, acting on the row vectors by x -> x g. The group of
# permutations of the rays is computed from them in TestCone.g.
#
# The short vector cases give a bound MaxNorm and a box [-K..K]^n that
# contains all the vectors x of the cone with A[x] <= MaxNorm, for the brute
# force; min_split is the MinSplitGroupSize of the program (2 is the default,
# a large value triangulates the cone without the group).

ConeOrthant:=function(n)
  local EXT;
  EXT:=IdentityMat(n);
  return rec(EXT:=EXT, FAC:=IdentityMat(n));
end;

# The permutation matrix of a permutation of the coordinates.
CoordinatePermutationMatrix:=function(n, p)
  return List([1..n], i->List([1..n], function(j)
    if OnPoints(i, p) = j then
      return 1;
    fi;
    return 0;
  end));
end;

# The cone over the square of vertices (3, +-1, +-1).
SquareCone:=rec(EXT:=[[3, 1, 1], [3, 1, -1], [3, -1, -1], [3, -1, 1]],
                FAC:=[[1, -3, 0], [1, 3, 0], [1, 0, -3], [1, 0, 3]]);
# The rotation by a quarter turn and the reflection x3 -> -x3.
SquareRotation:=[[1, 0, 0], [0, 0, 1], [0, -1, 0]];
SquareReflection:=[[1, 0, 0], [0, 1, 0], [0, 0, -1]];

# The cone over the cube of vertices (+-1, +-1, +-1, 2).
CubeCone:=rec(EXT:=List(Tuples([1, -1], 3), t->Concatenation(t, [2])),
              FAC:=Concatenation(List([1..3], i->List([1, -1], function(s)
                local f;
                f:=[0, 0, 0, 1];
                f[i]:=-2 * s;
                return f;
              end))));
# The group of the cube: a sign change and the permutations of the first
# three coordinates.
CubeGenerators:=[DiagonalMat([-1, 1, 1, 1]),
                 CoordinatePermutationMatrix(4, (1, 2)),
                 CoordinatePermutationMatrix(4, (1, 2, 3))];

HornMatrix:=[[1, -1, 1, 1, -1], [-1, 1, -1, 1, 1], [1, -1, 1, -1, 1],
             [1, 1, -1, 1, -1], [-1, 1, 1, -1, 1]];
# The dihedral group of order 10 acting on the Horn matrix.
DihedralFiveGenerators:=[CoordinatePermutationMatrix(5, (1, 2, 3, 4, 5)),
                         CoordinatePermutationMatrix(5, (2, 5)(3, 4))];

ListConeShortVectorCases:=[
  rec(name:="orthant4_S4", cone:=ConeOrthant(4),
      generators:=[CoordinatePermutationMatrix(4, (1, 2)),
                   CoordinatePermutationMatrix(4, (1, 2, 3, 4))],
      eMat:=IdentityMat(4) + List([1..4], i->List([1..4], j->1)),
      MaxNorm:=12, K:=4, min_split:=2),
  rec(name:="orthant5_Horn_plus_I_D5", cone:=ConeOrthant(5),
      generators:=DihedralFiveGenerators,
      eMat:=HornMatrix + IdentityMat(5), MaxNorm:=8, K:=3, min_split:=2),
  rec(name:="square_D4", cone:=SquareCone,
      generators:=[SquareRotation, SquareReflection],
      eMat:=DiagonalMat([1, -2, -2]), MaxNorm:=60, K:=11, min_split:=2),
  rec(name:="square_C4", cone:=SquareCone, generators:=[SquareRotation],
      eMat:=DiagonalMat([1, -2, -2]), MaxNorm:=60, K:=11, min_split:=2),
  rec(name:="square_D4_raw", cone:=SquareCone,
      generators:=[SquareRotation, SquareReflection],
      eMat:=DiagonalMat([1, -2, -2]), MaxNorm:=60, K:=11, min_split:=1000),
  rec(name:="cube_B3", cone:=CubeCone, generators:=CubeGenerators,
      eMat:=DiagonalMat([-1, -1, -1, 2]), MaxNorm:=30, K:=5, min_split:=2),
  rec(name:="cube_B3_raw", cone:=CubeCone, generators:=CubeGenerators,
      eMat:=DiagonalMat([-1, -1, -1, 2]), MaxNorm:=30, K:=5,
      min_split:=1000),
  rec(name:="cube_trivial", cone:=CubeCone, generators:=[],
      eMat:=DiagonalMat([-1, -1, -1, 2]), MaxNorm:=20, K:=5, min_split:=2)];

# The tests of copositivity, with the expected answers: mode is "copositive"
# or "strict".
ListConeTestCases:=[
  rec(name:="square_D4_neg", cone:=SquareCone,
      generators:=[SquareRotation, SquareReflection],
      eMat:=DiagonalMat([1, -5, -5]), mode:="strict", reply:=false),
  rec(name:="square_D4_neg_copositive", cone:=SquareCone,
      generators:=[SquareRotation, SquareReflection],
      eMat:=DiagonalMat([1, -5, -5]), mode:="copositive", reply:=false),
  rec(name:="orthant5_Horn_D5", cone:=ConeOrthant(5),
      generators:=DihedralFiveGenerators, eMat:=HornMatrix,
      mode:="copositive", reply:=true),
  rec(name:="orthant5_Horn_D5_strict", cone:=ConeOrthant(5),
      generators:=DihedralFiveGenerators, eMat:=HornMatrix, mode:="strict",
      reply:=false),
  rec(name:="cube_B3_pos", cone:=CubeCone, generators:=CubeGenerators,
      eMat:=DiagonalMat([-1, -1, -1, 2]), mode:="strict", reply:=true),
  # Zero on the rays: copositive, not strictly.
  rec(name:="cube_B3_zero", cone:=CubeCone, generators:=CubeGenerators,
      eMat:=DiagonalMat([-4, -4, -4, 3]), mode:="copositive", reply:=true),
  rec(name:="cube_B3_zero_strict", cone:=CubeCone, generators:=CubeGenerators,
      eMat:=DiagonalMat([-4, -4, -4, 3]), mode:="strict", reply:=false),
  rec(name:="cube_B3_neg", cone:=CubeCone, generators:=CubeGenerators,
      eMat:=DiagonalMat([-1, -1, -1, 1]) + DiagonalMat([0, 0, 0, -1/2]),
      mode:="copositive", reply:=false)];
