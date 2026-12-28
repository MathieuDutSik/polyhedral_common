# The genera of pairs (L, sigma) from the tables of lines "LAT sig mass"
# (TestCharPoly.g, TestGroup.g, TestHomCount.g, TestSanity.g): for each
# line, GENUS_GlueIsometry factors on the genus of charpoly/LAT.txt with the
# factors of charpoly/LAT_sig.spec must give the total mass of the oracle
# (CharPolyOracle.g, GroupOracle.g: the sum over the classes Lambda of the
# genus and the sigma in O(Lambda) of the given characteristic polynomial,
# or the representations of the given group, of 1 / |O(Lambda)|), every
# genus of pairs closed. The oracle's mass is passed as the target, so that
# the program itself certifies that no genus of pairs is missing
# ("certified = true"); with target_auto the program computes the target
# itself (MassGroupHomCount.h), and the total is still compared with the
# oracle. For an odd lattice (I4, I8, I9, A2I2) the pairs of its even
# sublattice are enumerated, then their odd overlattices
# (IsometryGlueFactors.h).
#
# The data: MakeCharPolyTests.py and MakeGroupTests.py (the spec files and
# the tables). The cases are those of the tiers chosen by CI_TIER of the
# family (common.g), a case named "LAT sig". Every case is run, the
# failures are counted.
#
# For a run by hand, the environment variable CI_TABLE replaces the table
# (another list of cases of the same family, such as group_tests_todo.txt
# for the family group), and CI_TIMEOUT the time in seconds after which a
# case is killed, a failure (default 600).

CharPolyTableCases:=function(TableFile)
    local ListCase, line, w;
    ListCase:=[];
    for line in CI_DataLines(TableFile) do
        w:=SplitString(line, " ", " ");
        if Length(w) > 0 then
            if Length(w) <> 3 then
                Error("CharPolyTableCases: the line \"", line, "\" of ", TableFile,
                      " is not \"LAT sig mass\"");
            fi;
            Add(ListCase, rec(name:=Concatenation(w[1], " ", w[2]),
                              lat:=w[1], sig:=w[2], mass:=w[3]));
        fi;
    od;
    return ListCase;
end;

# The test of the table TableFile, of the tiers of family, with the target
# computed by the program when target_auto: true if every case passes.
CharPolyTableTest:=function(TableFile, family, target_auto)
    local env, tmax, ListCase, n_fail, eCase, target, FileGram, FileSpec, R, total;
    env:=GAPInfo.SystemEnvironment;
    if IsBound(env.CI_TABLE) and env.CI_TABLE <> "" then
        TableFile:=env.CI_TABLE;
    fi;
    tmax:=600;
    if IsBound(env.CI_TIMEOUT) and env.CI_TIMEOUT <> "" then
        tmax:=Int(env.CI_TIMEOUT);
    fi;
    ListCase:=CI_TierCases(family, CharPolyTableCases(TableFile));
    n_fail:=0;
    for eCase in ListCase do
        CI_CaseStart(family, eCase.name);
        if target_auto then
            target:="auto";
        else
            target:=eCase.mass;
        fi;
        FileGram:=Concatenation("charpoly/", eCase.lat, ".txt");
        FileSpec:=Concatenation("charpoly/", eCase.lat, "_", eCase.sig, ".spec");
        R:=get_glue_isometry_factors(FileGram, FileSpec, target, tmax);
        # is_error prints the error
        if is_error(R) then
            CI_PrintLine("--- ", eCase.name, ": failure ---\n");
            n_fail:=n_fail + 1;
        else
            total:=summary_field(R, "total_mass");
            CI_PrintLine("--- ", eCase.name, ": total mass ", total, " (expecting ",
                         eCase.mass, ") ---\n");
            if total <> eCase.mass or summary_field(R, "complete") <> "true"
               or summary_field(R, "certified") <> "true" then
                CI_PrintLine("ERROR: ", eCase.name, " gave ", total, ", complete=",
                             summary_field(R, "complete"), ", certified=", summary_field(R, "certified"), "\n");
                n_fail:=n_fail + 1;
            fi;
        fi;
    od;
    CI_CaseEnd();
    CI_PrintLine(Length(ListCase), " cases, ", n_fail, " failures\n");
    return n_fail = 0;
end;

# The end of a test: CI_CONCLUSION written when result is true.
CharPolyTableConclusion:=function(result)
    CI_Decision_Reset();
    if result <> true then
        Print("Error case\n");
    else
        Print("Normal case\n");
        CI_Write_Ok();
    fi;
end;
