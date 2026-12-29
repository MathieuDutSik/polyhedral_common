Read("../common.g");
Read("../access_points.g");
Print("Beginning TestCone\n");

# The copositivity on a polyhedral cone with a symmetry group
# (CP_ConeTestCopositivity, CP_ConeShortVectorOrbits) on the cases of
# ConeCases.g. The orbits of short vectors are checked against a brute force
# enumeration of the box of the case, split into orbits by GAP.
Read("ConeCases.g");

# The group of permutations of the rays induced by the matrices.
RayPermutationGroup:=function(EXT, generators)
  local ListPerm, g, eList;
  ListPerm:=[];
  for g in generators do
    eList:=List(EXT, r->Position(EXT, r * g));
    if fail in eList then
      Error("a generator does not preserve the rays");
    fi;
    Add(ListPerm, PermList(eList));
  od;
  return Group(ListPerm, ());
end;

IsInCone:=function(cone, x)
  return ForAll(cone.FAC, f->f * x >= 0);
end;

CheckShortVectorCase:=function(eCase)
  local n, EXT, GRP, U, ListVect, x, MatGrp, ListOrbit, f_orbit_index, ListIndex, eOrb, expected, found, i;
  n:=Length(eCase.eMat);
  EXT:=eCase.cone.EXT;
  GRP:=RayPermutationGroup(EXT, eCase.generators);
  U:=cone_short_vector_orbits(eCase.eMat, EXT, GRP, eCase.MaxNorm,
                              rec(min_split:=eCase.min_split));
  if is_error(U) then
    Print("  Error: the program failed\n");
    return false;
  fi;
  if U.isStrictlyCopositive = false then
    Print("  Error: the matrix is reported not strictly copositive\n");
    return false;
  fi;
  # The brute force.
  ListVect:=[];
  for x in Tuples([-eCase.K..eCase.K], n) do
    if x <> 0 * x and IsInCone(eCase.cone, x) and x * eCase.eMat * x <= eCase.MaxNorm then
      Add(ListVect, x);
    fi;
  od;
  if ForAny(ListVect, x->Maximum(List(x, AbsInt)) = eCase.K) then
    Print("  Error: the box of the brute force is too small\n");
    return false;
  fi;
  if Length(eCase.generators) = 0 then
    ListOrbit:=List(ListVect, x->[x]);
  else
    MatGrp:=Group(eCase.generators);
    ListOrbit:=Orbits(MatGrp, ListVect, OnRight);
  fi;
  f_orbit_index:=function(x)
    return First([1..Length(ListOrbit)], i->x in ListOrbit[i]);
  end;
  ListIndex:=[];
  for eOrb in U.ListOrbit do
    x:=eOrb.vect;
    if not IsInCone(eCase.cone, x) or x * eCase.eMat * x <> eOrb.norm or eOrb.norm > eCase.MaxNorm then
      Print("  Error: the representative ", x, " is not valid\n");
      return false;
    fi;
    i:=f_orbit_index(x);
    if i = fail or i in ListIndex then
      Print("  Error: the representative ", x, " is missing or repeated\n");
      return false;
    fi;
    Add(ListIndex, i);
    if Length(ListOrbit[i]) <> eOrb.orbitSize then
      Print("  Error: the orbit of ", x, " has size ", Length(ListOrbit[i]),
            " and not ", eOrb.orbitSize, "\n");
      return false;
    fi;
  od;
  expected:=Length(ListOrbit);
  found:=Length(U.ListOrbit);
  Print("  |vectors|=", Length(ListVect), " |orbits|=", expected, " found=", found, " nbPiece=", U.nbPiece, "\n");
  return expected = found;
end;

CheckTestCase:=function(eCase)
  local EXT, GRP, U, V, val;
  EXT:=eCase.cone.EXT;
  GRP:=RayPermutationGroup(EXT, eCase.generators);
  U:=cone_test_copositivity(eCase.eMat, EXT, GRP, eCase.mode);
  if is_error(U) then
    Print("  Error: the program failed\n");
    return false;
  fi;
  if U.isCopositive <> eCase.reply then
    Print("  Error: isCopositive=", U.isCopositive, " but the expected answer is ", eCase.reply, "\n");
    return false;
  fi;
  if U.isCopositive = false then
    V:=U.V;
    val:=V * eCase.eMat * V;
    if V = 0 * V or not IsInCone(eCase.cone, V) or val > 0 or (eCase.mode = "copositive" and val = 0) then
      Print("  Error: the violation V=", V, " of value ", val, " is not valid\n");
      return false;
    fi;
  fi;
  return true;
end;

n_error:=0;
ListCaseError:=[];
for eCase in ListConeShortVectorCases
do
  Print("ConeShortVectorOrbits name=", eCase.name, "\n");
  if not CheckShortVectorCase(eCase) then
    n_error:=n_error + 1;
    Add(ListCaseError, eCase.name);
  fi;
od;
for eCase in ListConeTestCases
do
  Print("ConeTestCopositivity name=", eCase.name, " mode=", eCase.mode, "\n");
  if not CheckTestCase(eCase) then
    n_error:=n_error + 1;
    Add(ListCaseError, eCase.name);
  fi;
od;

Print("n_error=", n_error, " ListCaseError=", ListCaseError, "\n");
if n_error > 0 then
    # Error case
    Print("Error case\n");
    GAP_EXIT_CODE(1);
else
    # No error case
    Print("Normal case\n");
    GAP_EXIT_CODE(0);
fi;
