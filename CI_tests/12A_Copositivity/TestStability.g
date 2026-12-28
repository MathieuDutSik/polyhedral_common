Read("../common.g");
Read("../access_points.g");
Print("Beginning TestStability\n");

# The matrices p (I + A_Gamma) - q J of graphs Gamma, whose copositivity,
# strict copositivity and copositive minimum are known from the stability
# number of Gamma (see generate_stability_cases.py, which computes the
# expected values by brute force). They exercise the reductions of
# CopositivityReduction and CopositiveMinimumReduction: the tree alone needs
# minutes from 13 vertices on.
Read("StabilityCases.g");

n_error:=0;
ListCaseError:=[];

for eCase in ListStabilityCopositivityCases
do
    Print("Copositivity name=", eCase.name, "\n");
    U:=test_copositivity(eCase.eMat);
    if is_error(U) or U.isCopositive <> eCase.isCopositive then
        Print("  Error: expected isCopositive=", eCase.isCopositive, "\n");
        n_error:=n_error + 1;
        Add(ListCaseError, eCase.name);
    fi;
    U:=test_strict_copositivity(eCase.eMat);
    if is_error(U) or U.isCopositive <> eCase.isStrictlyCopositive then
        Print("  Error: expected isStrictlyCopositive=", eCase.isStrictlyCopositive, "\n");
        n_error:=n_error + 1;
        Add(ListCaseError, eCase.name);
    fi;
od;

for eCase in ListStabilityMinimumCases
do
    Print("Minimum name=", eCase.name, "\n");
    U:=copositive_minimum(eCase.eMat);
    if is_error(U) then
        Print("  Error: the program failed\n");
        n_error:=n_error + 1;
        Add(ListCaseError, eCase.name);
    else
        n:=Length(eCase.eMat);
        test:=U.eMin = eCase.min and Length(Set(U.SHV)) = eCase.nbVect
              and Length(U.SHV) = eCase.nbVect
              and ForAll(U.SHV, v->v * eCase.eMat * v = eCase.min
                                     and ForAll(v, x->x >= 0));
        if test=false then
            Print("  Error: expected min=", eCase.min, " nbVect=", eCase.nbVect,
                  " got min=", U.eMin, " nbVect=", Length(U.SHV), "\n");
            n_error:=n_error + 1;
            Add(ListCaseError, eCase.name);
        fi;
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
