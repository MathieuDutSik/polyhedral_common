Read("../common.g");
Read("../access_points.g");
Print("Beginning of TestEnumerateIsometry\n");

# The enumeration of the classes of pairs (L, g) in the genus of a pair
# (GENUS_EnumerateIsometry), stopped by the mass of GENUS_IsometryMass, on
# the cases of enumerate_isometry_cases.g (the family enumerate_isometry of
# the tiers): the number of classes, the mass closed (complete = true), or
# the exit status that a wrong input must give.

# The time after which a run is killed, a failure.
EnumerateIsometryTimeout:=3600;

EnumerateIsometryCaseTest:=function(eCase)
    local R;
    R:=run_program_summary("GENUS_EnumerateIsometry",
                           [Concatenation("eiso_", eCase.lat, ".txt"),
                            Concatenation("eiso_", eCase.isom, ".txt"), eCase.mass_file],
                           eCase.after, EnumerateIsometryTimeout);
    if eCase.kind = "classes" then
        if R.status <> 0 then
            Print(R.error);
            return false;
        fi;
        Print("  ", summary_field(R.summary, "classes_of_pairs"), " classes (expecting ",
              eCase.classes, "), complete=", summary_field(R.summary, "complete"), "\n");
        return summary_field(R.summary, "classes_of_pairs") = eCase.classes
               and summary_field(R.summary, "complete") = "true";
    fi;
    Print("  exit status ", R.status, " (expecting ", eCase.status, ")\n");
    if R.status <> eCase.status then
        return false;
    fi;
    return not IsBound(eCase.line) or eCase.line in R.lines;
end;

FullTest:=function()
    local ListCase, n_fail, eCase;
    ListCase:=CI_TierCases("enumerate_isometry",
                           ReadAsFunction("enumerate_isometry_cases.g")());
    n_fail:=0;
    for eCase in ListCase do
        CI_CaseStart("enumerate_isometry", eCase.name);
        Print("Case ", eCase.name, "\n");
        if EnumerateIsometryCaseTest(eCase) <> true then
            Print("ERROR: the case ", eCase.name, " failed\n");
            n_fail:=n_fail + 1;
        fi;
    od;
    CI_CaseEnd();
    Print(Length(ListCase), " cases, ", n_fail, " failures\n");
    return n_fail = 0;
end;

result:=FullTest();
CI_Decision_Reset();
if result<>true then
    Print("Error case\n");
else
    Print("Normal case\n");
    CI_Write_Ok();
fi;
