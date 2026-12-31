Read("../common.g");
Read("../access_points.g");
Print("Beginning TestIsotropy\n");

# GENUS_Isotropy quadratic on the cases of isotropy_cases.txt and
# GENUS_Isotropy hermitian on those of hermitian_isotropy_cases.txt, for
# every arithmetic of the program: it must end normally, give one answer
# per case, without FAIL (an answer different from the expected one),
# FAIL_Q (over Q, an answer different from that of is_isotropic of
# src_isotropy) nor FAIL_TRACE (a Hermitian form whose answer differs from
# that of its quadratic form h(x, x) over K_0), and here every answer is
# compared again with the expected one of the case file, the last field of
# its line when it is iso or aniso.

ListMode:=[rec(mode:="quadratic", file:="isotropy_cases.txt"),
           rec(mode:="hermitian", file:="hermitian_isotropy_cases.txt")];

# The expected answers of the cases: a record with the names of the cases,
# in order, and the answers ("isotropic", "anisotropic" or fail).
ReadIsotropyCases:=function(FileCases)
    local ListName, ListExpected, line, w, last;
    ListName:=[];
    ListExpected:=[];
    for line in CI_DataLines(FileCases) do
        w:=Filtered(SplitString(line, " "), x -> Length(x) > 0);
        Add(ListName, w[1]);
        last:=w[Length(w)];
        if last = "iso" then
            Add(ListExpected, "isotropic");
        elif last = "aniso" then
            Add(ListExpected, "anisotropic");
        else
            Add(ListExpected, fail);
        fi;
    od;
    return rec(ListName:=ListName, ListExpected:=ListExpected);
end;

# The number of errors of the run of the mode eMode with the arithmetic
# arith.
TestIsotropyArith:=function(eProg, eMode, arith, Cases)
    local R, lines, n_error, i, w;
    R:=run_program_output(eProg, [eMode.mode, eMode.file, Concatenation("arithmetic=", arith)]);
    if R.status <> 0 then
        Print("  ", eMode.mode, " ", arith, ": ", R.error, "\n");
        return 1;
    fi;
    lines:=Filtered(R.lines, x -> Length(x) > 0);
    if Length(lines) <> Length(Cases.ListName) then
        Print("  ", eMode.mode, " ", arith, ": ", Length(lines), " answers for ", Length(Cases.ListName), " cases\n");
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(lines)] do
        w:=SplitString(lines[i], " ");
        if w[1] <> Cases.ListName[i] then
            Print("  ", eMode.mode, " ", arith, ": the answer ", i, " is of ", w[1], " instead of ", Cases.ListName[i], "\n");
            n_error:=n_error + 1;
        elif PositionSublist(lines[i], "FAIL") <> fail then
            Print("  ", eMode.mode, " ", arith, ": ", lines[i], "\n");
            n_error:=n_error + 1;
        elif Cases.ListExpected[i] <> fail and w[2] <> Cases.ListExpected[i] then
            Print("  ", eMode.mode, " ", arith, ": ", lines[i], " but ", Cases.ListExpected[i], " expected\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  ", eMode.mode, " ", arith, ": ", Length(lines), " cases, ", Number(Cases.ListExpected, x -> x <> fail),
          " with an expected answer, ", n_error, " errors\n");
    return n_error;
end;

TestIsotropy:=function()
    local eProg, n_error, arith, eCase, eMode, Cases;
    eProg:=GetBinaryFilename("GENUS_Isotropy");
    n_error:=0;
    # A case file is one case of the tiers, named by its mode: it runs in
    # seconds.
    for eCase in CI_TierCases("isotropy", List(ListMode, x -> rec(name:=x.mode))) do
        CI_CaseStart("isotropy", eCase.name);
        eMode:=First(ListMode, x -> x.mode = eCase.name);
        Cases:=ReadIsotropyCases(eMode.file);
        for arith in AvailableArithmetics("GENUS_Isotropy") do
            n_error:=n_error + TestIsotropyArith(eProg, eMode, arith, Cases);
        od;
    od;
    CI_CaseEnd();
    return n_error;
end;

n_error:=TestIsotropy();
Print("TestIsotropy: n_error=", n_error, "\n");
if n_error = 0 then
    CI_Write_Ok();
fi;
