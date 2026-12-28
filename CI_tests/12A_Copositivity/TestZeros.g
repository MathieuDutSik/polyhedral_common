Read("../common.g");
Read("../access_points.g");
Print("Beginning TestZeros\n");

# Copositive matrices with known minimal zeros (graph matrices, the Horn
# matrix, matrices with entries in {-1, 0, 1} and their rescalings), see
# generate_zero_cases.py, which computes the expected values independently.
Read("ZeroCases.g");

n_error:=0;
ListCaseError:=[];

for eCase in ListZeroCases
do
    Print("Zeros name=", eCase.name, "\n");
    U:=copositive_minimal_zeros(eCase.eMat);
    if is_error(U) then
        Print("  Error: the program failed\n");
        n_error:=n_error + 1;
        Add(ListCaseError, eCase.name);
    elif U.isCopositive <> eCase.isCopositive then
        Print("  Error: expected isCopositive=", eCase.isCopositive, "\n");
        n_error:=n_error + 1;
        Add(ListCaseError, eCase.name);
    elif U.isCopositive then
        if Set(U.ListZero) <> Set(eCase.ListZero)
           or Length(U.ListZero) <> Length(eCase.ListZero) then
            Print("  Error: expected ", Length(eCase.ListZero),
                  " minimal zeros, got ", Length(U.ListZero), "\n");
            n_error:=n_error + 1;
            Add(ListCaseError, eCase.name);
        fi;
    else
        if ForAny(U.eVect, x->x < 0) or U.eVect * eCase.eMat * U.eVect >= 0 then
            Print("  Error: the violating vector is not one\n");
            n_error:=n_error + 1;
            Add(ListCaseError, eCase.name);
        fi;
    fi;
    # The copositivity tests give the same answer.
    U:=test_copositivity(eCase.eMat);
    if is_error(U) or U.isCopositive <> eCase.isCopositive then
        Print("  Error: test_copositivity, expected isCopositive=", eCase.isCopositive, "\n");
        n_error:=n_error + 1;
        Add(ListCaseError, eCase.name);
    fi;
    U:=test_strict_copositivity(eCase.eMat);
    if is_error(U) or U.isCopositive <> (eCase.isCopositive and Length(eCase.ListZero) = 0) then
        Print("  Error: test_strict_copositivity\n");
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
