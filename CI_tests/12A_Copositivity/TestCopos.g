Read("../common.g");
Read("../access_points.g");
Print("Beginning Test copositivity\n");


case1:=rec(eMat:=[ [ 1, -1, 1, 0, 0, 1, -1 ], [ -1, 1, -1, 1, 0, 0, 1 ], [ 1, -1, 1, -1, 1, 0, 0 ], [ 0, 1, -1, 1, -1, 1, 0 ],
                   [ 0, 0, 1, -1, 1, -1, 1 ], [ 1, 0, 0, 1, -1, 1, -1 ], [ -1, 1, 0, 0, 1, -1, 1 ] ],
           name:="Hoffman_Pereira", reply:=true);;

case2:=rec(eMat:=[ [ 1, -1, 1, 1, -1 ], [ -1, 1, -1, 1, 1 ], [ 1, -1, 1, -1, 1 ], [ 1, 1, -1, 1, -1 ], [ -1, 1, 1, -1, 1 ] ],
           name:="Horn", reply:=true);;

case3:=rec(eMat:=[ [ 1, -1, 1, 1, -1 ], [ -1, 1, -1, 1, 1 ], [ 1, -1, 1, -1, 1 ], [ 1, 1, -1, 1, -1 ], [ -1, 1, 1, -1, 1 - 1/100 ] ],
           name:="Horn_perturb", reply:=false);;

case4:=rec(eMat:=[ [ 3, 4, 3, -3, -2 ], [ 4, 2, 0, 1, -2 ], [ 3, 0, 3, -1, -2 ], [ -3, 1, -1, 5, 3 ], [ -2, -2, -2, 3, 3 ] ],
           name:="Dannenberg1", reply:=false);;

case5:=rec(eMat:=[ [ 100, -72, -59, 120 ], [ -72, 100, -60, -46 ], [ -59, -60, 100, -60 ], [ 120, -46, -60, 100 ] ],
           name:="Dannenberg2", reply:=false);;

ListCase_block1:=[case1, case2, case3, case4, case5];

# Matrices with a zero z (z A z = 0, z >= 0) in the interior of a face of
# dimension at least 3. The subdivision has to have z as a ray in order to
# conclude, and the balanced split alone does not terminate on them.
# case_z1 comes from the flipping of TestCompletePositivity (Berman, Exercise 2.45),
# with z = [0,1,1,2]. The psd ones are L^T L + N with L z = 0 and N >= 0, and
# the neg ones are the same with an entry within the support of z lowered.
case_z1:=rec(eMat:=[ [ 1, 1/2, -5/2, 3/2 ], [ 1/2, 1, -2, 1/2 ], [ -5/2, -2, 7, -5/2 ], [ 3/2, 1/2, -5/2, 1 ] ],
             name:="zero_in_face_cpflip", reply:=true);;
case_z2:=rec(eMat:=[ [ 2158, 897, 952, -1820 ], [ 897, 563, 631, -1160 ], [ 952, 631, 859, -1376 ], [ -1820, -1160, -1376, 2428 ] ],
             name:="zero_in_face_psd_4", reply:=true);;
case_z3:=rec(eMat:=[ [ 4216, -882, -2880, 706, -1138 ], [ -882, 639, 361, -387, -324 ], [ -2880, 361, 2703, 721, 540 ],
                     [ 706, -387, 721, 3271, -1408 ], [ -1138, -324, 540, -1408, 1759 ] ],
             name:="zero_in_face_psd_5", reply:=true);;
case_z4:=rec(eMat:=[ [ 4216, -882, -2880, 706, -1138 ], [ -882, 639, 361, -387, -324 ], [ -2880, 361, 2703, 721, 540 ],
                     [ 706, -387, 721, 3271, -90113/64 ], [ -1138, -324, 540, -90113/64, 1759 ] ],
             name:="zero_in_face_neg_5", reply:=false);;
case_z5:=rec(eMat:=[ [ 6685, -199, -1211, -3184, -4958, 4112 ], [ -199, 13495, -6859, -9915, -11191, -13374 ],
                     [ -1211, -6859, 5605, 2693, 5301, 6446 ], [ -3184, -9915, 2693, 14340, 16027, 6085 ],
                     [ -4958, -11191, 5301, 16027, 30752, 1767 ], [ 4112, -13374, 6446, 6085, 1767, 17876 ] ],
             name:="zero_in_face_psd_6a", reply:=true);;
case_z6:=rec(eMat:=[ [ 6685, -199, -1211, -3184, -4958, 4112 ], [ -199, 13495, -6859, -9915, -11191, -13374 ],
                     [ -1211, -6859, 5605, 2693, 5301, 6446 ], [ -3184, -9915, 2693, 14340, 16027, 389439/64 ],
                     [ -4958, -11191, 5301, 16027, 30752, 1767 ], [ 4112, -13374, 6446, 389439/64, 1767, 17876 ] ],
             name:="zero_in_face_neg_6a", reply:=false);;
case_z7:=rec(eMat:=[ [ 7897, -767, 1105, -1389, -2817, 1372 ], [ -767, 7849, -1917, 4587, 567, -5636 ],
                     [ 1105, -1917, 7776, 288, -5326, 3985 ], [ -1389, 4587, 288, 3537, -747, -2892 ],
                     [ -2817, 567, -5326, -747, 4905, -2556 ], [ 1372, -5636, 3985, -2892, -2556, 5152 ] ],
             name:="zero_in_face_psd_6b", reply:=true);;

ListCase_block1:=Concatenation(ListCase_block1, [case_z1, case_z2, case_z3, case_z4, case_z5, case_z6, case_z7]);

TheDir:="Examples_from_Alexander_Oertel";


GetCases_90:=function()
    local TheCommand, TheFileLS, ListFiles, ListCases, eFile, fFile, eMat, eCase;
    TheFileLS:=Filename(DirectoryTemporary(), "LS_file");
    TheCommand:=Concatenation("(cd ", TheDir, " && find . -name \"cop*\" > ", TheFileLS, ")");
    Print("TheCommand=", TheCommand, "\n");
    Exec(TheCommand);
    ListFiles:=ReadTextFile(TheFileLS);
    #
    ListCases:=[];
    for eFile in ListFiles
    do
      	fFile:=Concatenation(TheDir, "/", eFile);
	Print("fFile=", fFile, "\n");
        eMat:=ReadMatrixFile(fFile);
        eCase:=rec(eMat:=eMat, reply:=true, name:=eFile);
        Add(ListCases, eCase);
    od;
    return ListCases;
end;

ListCase_block2:=GetCases_90();

# The subdivision tree is only guaranteed to finish in reasonable time for
# small dimension, so the CI runs the cases of dimension at most 6.
MaxDimension:=6;
ListCase:=Filtered(Concatenation(ListCase_block1, ListCase_block2),
                   x->Length(x.eMat) <= MaxDimension);
Print("Number of cases of dimension at most ", MaxDimension, " : ", Length(ListCase), "\n");
# The hard instances of known answer (generate_hard_cases.g), of dimension up
# to 70, that the reductions and the local search decide quickly.
Read("HardCases.g");
Append(ListCase, ListHardCases);
Print("Number of cases with the hard instances : ", Length(ListCase), "\n");
#ListCase:=ListCase_block1;


TestCopositivity:=function(eCase)
    local U, test;
    U:=test_copositivity(eCase.eMat);
    test:=eCase.reply = U.isCopositive;
    if test=false then
        Print("We have eCase.reply=", eCase.reply, " but U.isCopositive=", U.isCopositive, "\n");
        Print("That is inconsistent\n");
    fi;
    return test;
end;


ProcessAllCases:=function()
    local n_error, ListCaseError, i_case, eCase, test;
    n_error:=0;
    ListCaseError:=[];
    i_case:=0;
    for eCase in ListCase
    do
        i_case:=i_case + 1;
        Print("TestCopositivity, i_case=", i_case, " name=", eCase.name, "\n");
        test:=TestCopositivity(eCase);
        if test=false then
            n_error:=n_error + 1;
            Add(ListCaseError, eCase);
        fi;
    od;
    Print("n_case=", Length(ListCase), " n_error=", n_error, "\n");
    return rec(n_error:=n_error, ListCaseError:=ListCaseError);
end;

RecResult:=ProcessAllCases();
Print("RecResult.n_error=", RecResult.n_error, "\n");

if RecResult.n_error > 0 then
    # Error case
    Print("Error case\n");
    GAP_EXIT_CODE(1);
else
    # No error case
    Print("Normal case\n");
    GAP_EXIT_CODE(0);
fi;

