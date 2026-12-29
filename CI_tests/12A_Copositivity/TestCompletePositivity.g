Read("../common.g");
Read("../access_points.g");
Print("Beginning TestCompletePositivity\n");


# Sponsel, J., Dür, M.: Factorization and cutting planes for completely positive matrices by copositive
# projection. Math. Program. Ser. A 143, 211–229 (2014)
case1:=rec(eMat:=[ [ 2, 1, 1, 1, 2 ], [ 1, 2, 2, 1, 1 ], [ 1, 2, 6, 5, 1 ], [ 1, 1, 5, 6, 2 ], [ 2, 1, 1, 2, 3 ] ],
           name:="Sec41_Sponsel_Dur", reply:=true);;
case2:=rec(eMat:=[ [ 1, 1, 0, 0, 1 ], [ 1, 2, 1, 0, 0 ], [ 0, 1, 3, 1, 0 ], [ 0, 0, 1, 4, 1 ], [ 1, 0, 0, 1, 5 ] ],
           name:="Berman_Example2_7", reply:=true);;
case3:=rec(eMat:=[ [ 6, 4, 1, 2, 2 ], [ 4, 6, 0, 1, 3 ], [ 1, 0, 3, 1, 2 ], [ 2, 1, 1, 2, 1 ], [ 2, 3, 2, 1, 5 ] ],
           name:="Example6_1_Nie", reply:=true);;
case4:=rec(eMat:=[ [ 1, 1, 0, 0, 1 ], [ 1, 2, 1, 0, 0 ], [ 0, 1, 2, 1, 0 ], [ 0, 0, 1, 2, 1 ], [ 1, 0, 0, 1, 6 ] ],
           name:="Example6_2_Nie", reply:=false);;
case5:=rec(eMat:=[ [ 2, 1, 0, 0, 1 ], [ 1, 2, 1, 0, 0 ], [ 0, 1, 2, 1, 0 ], [ 0, 0, 1, 2, 1 ], [ 1, 0, 0, 1, 2 ] ],
           name:="Berman_Example2_22", reply:=true);;
case6:=rec(eMat:=[ [ 6, 0, 2, 2 ], [ 0, 5, 4, 2 ], [ 2, 4, 6, 0 ], [ 2, 2, 0, 6 ] ],
           name:="Berman_Example2_28", reply:=true);;
case7:=rec(eMat:=[ [ 2, 1, 1, 0, 0 ], [ 1, 2, 0, 0, 1 ], [ 1, 0, 2, 1, 0 ], [ 0, 0, 1, 2, 1 ], [ 0, 1, 0, 1, 2 ] ],
           name:="Berman_Example2_16", reply:=true);;
case8:=rec(eMat:=[ [ 2, 0, 0, 1, 1 ], [ 0, 2, 0, 1, 1 ], [ 0, 0, 2, 1, 1 ], [ 1, 1, 1, 2, 0 ], [ 1, 1, 1, 0, 2 ] ],
           name:="Berman_p122_Example2_17", reply:=false);;
case9:=rec(eMat:=[ [ 6, 5, 3, 0 ], [ 5, 11, 4, 0 ], [ 3, 4, 2, 0 ], [ 0, 0, 0, 0 ] ],
           name:="Berman_p128_Exercise2_45", reply:=true);;
case10:=rec(eMat:=[ [ 4, 5, 4, 6, 4, 2 ], [ 5, 1, 4, 7, 4, 6 ], [ 4, 4, 4, 2, 5, 4 ], [ 6, 7, 2, 0, 3, 7 ], [ 4, 4, 5, 3, 1, 6 ], [ 2, 6, 4, 7, 6, 4 ] ],
            name:="Fan_Zhou_Example5_4", reply:=false);;
case11:=rec(eMat:=[ [ 2, 0, 0, 1, 1 ], [ 0, 2, 0, 1, 1 ], [ 0, 0, 2, 1, 1 ], [ 1, 1, 1, 3, 0 ], [ 1, 1, 1, 0, 3 ] ],
            name:="Prakash_etal_Example3_1_cprank4", reply:=true);;
case12:=rec(eMat:=[ [ 2, 1, 0, 0, 0, 0, 1 ], [ 1, 2, 1, 0, 0, 0, 0 ], [ 0, 1, 2, 1, 0, 0, 0 ], [ 0, 0, 1, 2, 1, 0, 0 ], [ 0, 0, 0, 1, 2, 1, 0 ], [ 0, 0, 0, 0, 1, 2, 1 ], [ 1, 0, 0, 0, 0, 1, 2 ] ],
            name:="Zhou_Fan_Example5_2", reply:=true);;

# Jarre, F., Schmallowsky, K.: On the computation of C* certificates. J. Global Optim. 45, 281–296 (2009)
case13:=rec(eMat:=[ [ 3, 0, 0, 1, 1, 1 ], [ 0, 3, 0, 1, 1, 1 ], [ 0, 0, 3, 1, 1, 1 ], [ 1, 1, 1, 3, 0, 0 ], [ 1, 1, 1, 0, 3, 0 ], [ 1, 1, 1, 0, 0, 3 ] ],
            name:="Jarre_Schmallowsky_3_3", reply:=true);;


# Checks the answer and what comes with it: for a completely positive
# matrix, the factorization sum val V V^T with val > 0 and V >= 0; otherwise
# a certificate with a non-positive scalar product with the matrix.
TestCompletePositivity:=function(eCase)
    local U, n, eSum, eRec, scal;
    U:=test_complete_positivity(eCase.eMat);
    if is_error(U) then
        Print("  Error: the program failed\n");
        return false;
    fi;
    if U.result <> eCase.reply then
        Print("  Error: result=", U.result, " expected=", eCase.reply, "\n");
        return false;
    fi;
    n:=Length(eCase.eMat);
    if U.result then
        eSum:=NullMat(n, n);
        for eRec in U.RealizingFamily
        do
            if eRec.val <= 0 or Minimum(eRec.V) < 0 then
                Print("  Error: a term of the factorization is not admissible\n");
                return false;
            fi;
            eSum:=eSum + eRec.val * TransposedMat([eRec.V]) * [eRec.V];
        od;
        if eSum <> eCase.eMat then
            Print("  Error: the factorization does not sum to the matrix\n");
            return false;
        fi;
    else
        scal:=Sum(List([1..n], i->U.Certificate[i] * eCase.eMat[i]));
        if scal > 0 then
            Print("  Error: the certificate has a positive scalar product\n");
            return false;
        fi;
    fi;
    return true;
end;


ListCase:=[case1, case2, case3, case4, case5, case6,
           case7, case8, case9, case10, case11, case12, case13];;
# Only the cases of dimension at most 6 are run by the CI.
MaxDimension:=6;
ListCase:=Filtered(ListCase, x->Length(x.eMat) <= MaxDimension);;
# The cases settled by the reductions (trees, bipartite graphs, pendant
# vertices, components, non-DNN matrices) are fast, and run in every
# dimension, see generate_cp_cases.py.
Read("CPCases.g");
Append(ListCase, ListCPCases);

n_error:=0;
for iCase in [1..Length(ListCase)]
do
    eCase:=ListCase[iCase];
    Print("iCase=", iCase, " name=", eCase.name, "\n");
    test:=TestCompletePositivity(eCase);
    if test=false then
        n_error:=n_error + 1;
    fi;
od;
Print("n_error=", n_error, "\n");
if n_error > 0 then
    # Error case
    Print("Error case\n");
    GAP_EXIT_CODE(1);
else
    # No error case
    Print("Normal case\n");
    GAP_EXIT_CODE(0);
fi;

