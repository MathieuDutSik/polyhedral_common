Read("../common.g");
Read("../access_points.g");
Print("Beginning of TestEnumerate\n");

# The enumeration of a few genera (GENUS_Enumerate), the class number and
# the mass certificate, the family enumerate of the tiers. The cases are
# small on purpose so that the test stays quick, but they exercise the parts
# that matter: the p = 2 neighbor construction on an even lattice of odd
# determinant, the deduplication (most cases have several classes), the
# seed built from the genus symbol, which is the input, the mass computed by
# the program as the stopping criterion (checked against the mass given by
# Hecke where name_mass.txt exists), an odd genus, and the choice of the
# prime for a genus with two spinor genera. The expected class numbers come
# from Hecke and DefLatDB.
#
# - run_case: the namelist name.nml (its DATA and METHOD blocks), the class
#   number, complete = true, and the mass of name_mass.txt when it exists:
#   * I12_odd: an odd genus, the odd unimodular lattices of rank 12 (Z^12,
#     E8 + Z^4 and D12+), enumerated through the genus of their even
#     sublattices;
#   * spinor_two: a genus with two spinor genera (DefLatDB c02371); the
#     default prime of out_prime would be 5 anyway, but the program must
#     find from the spinor kernels that 5 connects the two spinor genera,
#     and close the mass with the single seed built from the symbol;
#   * spinor_two_jumps: the same genus with the strategy two_plus_jumps,
#     expansions at 2, and the jump prime computed from the spinor genera;
#   * spinor_four_jumps: a genus with four spinor genera (rank 3, det
#     500094 = 2 3^6 7^3), built from its symbol: no single prime connects
#     it, and two_plus_jumps takes the two jump primes 5 and 11 from the
#     spinor genera and closes the mass from the one seed;
#   * binary_det31, binary_det34: odd binary genera of 2 classes (Sage),
#     whose classes are not neighbors at the smallest prime not dividing
#     the determinant of the even sublattices (3, inert): with the default
#     prime, the program takes the schedule of iterate below rank 3.
# - spinor_disconnected: a negative case, the genus of spinor_two at the
#   prime 7, whose neighbour graph leaves out one of the two spinor genera:
#   the program must terminate and report the enumeration as incomplete.
#   Reporting completeness here, or looping, would mean that the mass
#   certificate is not doing its job, and every result of the program rests
#   on that certificate.
# - run_case_no_mass: the same genera with use_mass = F in the METHOD
#   block, even and odd, at one prime and with jump primes: the enumeration
#   does not use the mass, must find the same class number, and the sum of
#   the 1/|Aut| must be the mass; for the prime that misses one of two
#   spinor genera, the enumeration must not be reported as complete.
# - spinor_genera: the numbers of proper and improper spinor genera
#   (GENUS_SpinorGenera), one genus per line of spinor_genera_list.txt. In
#   the first two genera three dimensions within the scales 2^k, ...,
#   2^{k+3} make every 2-adic unit a spinor norm, but not from the first
#   Jordan component: the rotations of 32 I_3, and of diag(32, 32, 128),
#   have the spinor norm 3, so there is one spinor genus where the first
#   component alone would leave two. In the third one no four scales have
#   three dimensions and there are two spinor genera.
# - invalid_symbols: the genus symbols that no lattice has, or that cannot
#   be read, one per line of invalid_symbols.txt: each must be refused by the
#   parsing, with its message and the exit status 1 (a crash has another
#   one).
# - invalid_fields: the fields that GENUS_HermitianEnumerate must refuse,
#   one per line of invalid_fields.txt: the polynomial of theta, the image of
#   theta by the involution and the expected message (Q(sqrt 5) with the
#   identity, x^3 - 2 with the identity, the product (x^2 + 1)(x^2 + 4)
#   with theta -> -theta), the exit status 1.
# - large_primes: a lattice in each genus of a determinant with a prime
#   above 2^32, whose symbol must be the given one (3 * 4294967311).

EnumTmpDir:=DirectoryTemporary();

# The namelist name.nml, with the line extra after the line &METHOD when it
# is not fail, and a SYSTEM block sending the Summary to stdout, in the
# temporary directory: the lines of the output of GENUS_Enumerate on it.
EnumerateRun:=function(name, extra)
    local FileN, lines, str, line;
    FileN:=Filename(EnumTmpDir, Concatenation(name, ".nml"));
    str:="";
    for line in SplitString(StringFile(Concatenation(name, ".nml")), "\n") do
        Append(str, Concatenation(line, "\n"));
        if extra <> fail and StartsWith(line, "&METHOD") then
            Append(str, Concatenation(extra, "\n"));
        fi;
    od;
    Append(str, "\n&SYSTEM\n OutFormat = \"Summary\"\n OutFile = \"stdout\"\n/\n");
    RemoveFileIfExist(FileN);
    WriteStringFile(FileN, str);
    lines:=get_program_output_lines("GENUS_Enumerate", [FileN]);
    if is_error(lines) then
        return fail;
    fi;
    return lines;
end;

# The value of the line "key = value" of lines, fail if there is none.
EnumValueOf:=function(lines, key)
    local line, head;
    head:=Concatenation(key, " = ");
    for line in lines do
        if StartsWith(line, head) then
            return line{[Length(head) + 1..Length(line)]};
        fi;
    od;
    return fail;
end;

RunCaseTest:=function(eCase)
    local lines, known, w;
    lines:=EnumerateRun(eCase.lattice, fail);
    if lines = fail then
        return false;
    fi;
    Print("  ", EnumValueOf(lines, "class number"), " classes (expecting ", eCase.n_class,
          "), complete=", EnumValueOf(lines, "complete"), "\n");
    if EnumValueOf(lines, "class number") <> eCase.n_class or EnumValueOf(lines, "complete") <> "true" then
        return false;
    fi;
    # where the mass of the genus is known independently (from Hecke,
    # name_mass.txt as "num den"), it must be the mass computed
    if IsExistingFile(Concatenation(eCase.lattice, "_mass.txt")) then
        w:=SplitString(StringFile(Concatenation(eCase.lattice, "_mass.txt")), " \n", " \n");
        known:=Concatenation(w[1], "/", w[2]);
        Print("  target mass ", EnumValueOf(lines, "target mass"), " (known ", known, ")\n");
        return EnumValueOf(lines, "target mass") = known;
    fi;
    return true;
end;

SpinorDisconnectedTest:=function(eCase)
    local lines;
    lines:=EnumerateRun("spinor_disconnected", fail);
    if lines = fail then
        return false;
    fi;
    Print("  complete=", EnumValueOf(lines, "complete"), "\n");
    return EnumValueOf(lines, "complete") = "false";
end;

RunCaseNoMassTest:=function(eCase)
    local lines;
    lines:=EnumerateRun(eCase.lattice, " use_mass = F");
    if lines = fail then
        return false;
    fi;
    Print("  ", EnumValueOf(lines, "class number"), " classes (expecting ", eCase.n_class,
          "), complete=", EnumValueOf(lines, "complete"), ", mass agrees=",
          EnumValueOf(lines, "mass agrees"), "\n");
    return EnumValueOf(lines, "class number") = eCase.n_class
           and EnumValueOf(lines, "complete") = eCase.complete
           and EnumValueOf(lines, "mass agrees") = eCase.complete;
end;

SpinorGeneraTest:=function(eCase)
    local lines;
    lines:=get_program_output_lines("GENUS_SpinorGenera", ["list", "spinor_genera_list.txt"]);
    if is_error(lines) then
        return false;
    fi;
    return lines = SplitString(StringFile("spinor_genera_expected.txt"), "\n");
end;

InvalidSymbolsTest:=function(eCase)
    local symbol, R, gsym;
    for symbol in CI_DataLines("invalid_symbols.txt") do
        R:=run_program_output(GetBinaryFilename("GENUS_SpinorGenera"), ["symbol", symbol]);
        gsym:=Filtered(Concatenation(R.lines, SplitString(R.err, "\n")), x -> StartsWith(x, "GSYM:"));
        if R.status <> 1 or gsym = [] then
            Print("  the invalid symbol ", symbol, " is not refused, status ", R.status, "\n");
            return false;
        fi;
        CI_PrintLine("  ", gsym[1], "\n");
    od;
    return true;
end;

InvalidFieldsTest:=function(eCase)
    local line, w, FileN, R;
    FileN:=Filename(EnumTmpDir, "field.nml");
    for line in CI_DataLines("invalid_fields.txt") do
        w:=SplitString(line, "|");
        RemoveFileIfExist(FileN);
        WriteStringFile(FileN, Concatenation("&DATA\n FieldPolynomial = ", w[1], "\n FieldConjugate = ",
                                             w[2], "\n GenusSymbol = \"m=2\"\n/\n\n&SYSTEM\n",
                                             " OutFile = \"stderr\"\n/\n"));
        R:=run_program_output(GetBinaryFilename("GENUS_HermitianEnumerate"), [FileN]);
        if R.status <> 1 or PositionSublist(Concatenation(JoinStringsWithSeparator(R.lines, "\n"), R.err), w[3]) = fail then
            Print("  the field ", w[1], " / ", w[2], " is not refused with \"", w[3], "\", status ",
                  R.status, "\n");
            return false;
        fi;
        Print("  ", w[1], ": ", w[3], "\n");
    od;
    return true;
end;

LargePrimesTest:=function(eCase)
    local spec, lines, n_genus, n_built;
    for spec in [["list", "4"], ["listodd", "3"]] do
        lines:=get_program_output_lines("GENUS_GenusSymbols", [spec[1], spec[2], "12884901933", "build"]);
        if is_error(lines) then
            return false;
        fi;
        n_genus:=Number(lines, x -> Length(x) > 0);
        n_built:=Number(lines, x -> EndsWith(x, " built"));
        Print("  ", spec[1], " ", spec[2], ": ", n_built, " lattices built for ", n_genus, " genera\n");
        if n_built = 0 or n_built <> n_genus then
            return false;
        fi;
    od;
    return true;
end;

EnumerateCases:=function()
    local ListCase, c;
    ListCase:=[];
    for c in [["E8", "1"], ["rank8_det9", "2"], ["rank8_det25", "3"], ["I12_odd", "3"],
              ["spinor_two", "3"], ["spinor_two_jumps", "3"], ["spinor_four_jumps", "38"],
              ["binary_det31", "2"], ["binary_det34", "2"]] do
        Add(ListCase, rec(name:=Concatenation("run_case ", c[1], " ", c[2]), test:=RunCaseTest,
                          lattice:=c[1], n_class:=c[2]));
    od;
    Add(ListCase, rec(name:="spinor_disconnected", test:=SpinorDisconnectedTest));
    for c in [["E8", "1"], ["rank8_det25", "3"], ["I12_odd", "3"], ["spinor_two", "3"],
              ["spinor_two_jumps", "3"], ["spinor_four_jumps", "38"]] do
        Add(ListCase, rec(name:=Concatenation("run_case_no_mass ", c[1], " ", c[2]),
                          test:=RunCaseNoMassTest, lattice:=c[1], n_class:=c[2], complete:="true"));
    od;
    Add(ListCase, rec(name:="run_case_no_mass spinor_disconnected 1 false", test:=RunCaseNoMassTest,
                      lattice:="spinor_disconnected", n_class:="1", complete:="false"));
    Add(ListCase, rec(name:="spinor_genera", test:=SpinorGeneraTest));
    Add(ListCase, rec(name:="invalid_symbols", test:=InvalidSymbolsTest));
    Add(ListCase, rec(name:="invalid_fields", test:=InvalidFieldsTest));
    Add(ListCase, rec(name:="large_primes", test:=LargePrimesTest));
    return ListCase;
end;

FullTest:=function()
    local ListCase, n_fail, eCase;
    ListCase:=CI_TierCases("enumerate", EnumerateCases());
    n_fail:=0;
    for eCase in ListCase do
        CI_CaseStart("enumerate", eCase.name);
        Print("Case ", eCase.name, "\n");
        if eCase.test(eCase) <> true then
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
