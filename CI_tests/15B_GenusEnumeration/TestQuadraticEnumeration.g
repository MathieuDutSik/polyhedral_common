Read("../common.g");
Read("../access_points.g");
Print("Beginning of TestQuadraticEnumeration\n");

# The quadratic lattices over the ring of integers of a totally real field
# K = Q(theta), the family quadratic_enumeration of the tiers:
# - enum, mass, zsymbol: the cases of quadratic_enumeration_cases.g (see
#   there), GENUS_QuadraticEnumerate and GENUS_HermitianGenusOfLattice;
# - samegenus: the genera of lists of quadratic lattices over totally real
#   fields and over Z (GENUS_GenusSymbols same_genus, the dyadic symbols
#   compared by O'Meara 93:28): the case CASE of same_genus_cases.txt, the
#   partition expected on its line "expect CASE", and over Z the partition
#   by the Conway-Sloane symbols equal to it;
# - localgen_files: the local genera at 2 (GENUS_GenusSymbols local_genera
#   with lattice files): the local symbols of the lattices of a case of
#   same_genus_cases.txt are in the lists (determinant valuation dv up to
#   2, scales up to dv: over a cubic field the lattice files take most of
#   the time, and dv = 4 a minute more), and some lattices are of these
#   valuations;
# - localgen: the numbers of local genera at the primes over p
#   (GENUS_GenusSymbols local_genera), the lines of
#   local_genera_counts.txt;
# - genera: the numbers of genera of quadratic lattices (GENUS_GenusSymbols
#   genera), the lines of global_genera_counts.txt; genera_reps also builds
#   a lattice of each genus and checks its symbol, with the mode "count"
#   the genera are counted only;
# - kernel: the dimension of the kernel of G_S -> V (QuadraticGenera.h),
#   the 2-rank of Cl / <S>, S the primes over 2 and over those of n, found
#   without the class group: kernel_dims.txt has the values of PARI/GP
#   (bnfinit);
# - parity: the even and the odd genera over K (GENUS_GenusSymbols count
#   and countodd over a field), the lines of parity_genera_counts.txt;
# - genera_q: over Q the positive definite genera of rank n <= 5 and
#   determinant d <= 16 are the even and the odd ones of the Conway-Sloane
#   symbols (GENUS_GenusSymbols count and countodd over Z), and those of the
#   general code over K = Q (genera, and count and countodd over the field
#   0,1): two independent codes;
# - spinor: the spinor genera (GENUS_GenusSymbols spinor), the lines of
#   spinor_cases.txt: over Z against GENUS_SpinorGenera (two independent
#   codes), over K the components of the neighbour graph at one prime
#   against the mass reached by the enumeration at that prime (see there).
# The name of a case of a data file is its kind and the words of its line.

QuadTmpDir:=DirectoryTemporary();
QuadTmpFile:=function(name)
    return Filename(QuadTmpDir, name);
end;

# The file FileName with the text str, replacing it (WriteStringFile
# appends).
QuadWriteFile:=function(FileName, str)
    RemoveFileIfExist(FileName);
    WriteStringFile(FileName, str);
end;

QuadWords:=function(line)
    return SplitString(line, " ", " ");
end;

# The standard output of GENUS_GenusSymbols with list_arg, its lines, fail
# for a failure (printed).
GenusSymbolsLines:=function(list_arg)
    local R;
    R:=get_program_output_lines("GENUS_GenusSymbols", list_arg);
    if is_error(R) then
        return fail;
    fi;
    return R;
end;

# The words w[pos] of the lines whose words satisfy filter.
QuadColumn:=function(lines, pos, filter)
    local res, w;
    res:=[];
    for w in List(lines, QuadWords) do
        if Length(w) >= pos and filter(w) then
            Add(res, w[pos]);
        fi;
    od;
    return res;
end;

# The text after the first word of the first line whose first word is head.
QuadRestOf:=function(lines, head)
    local line, w;
    for line in lines do
        w:=QuadWords(line);
        if Length(w) > 0 and w[1] = head then
            return JoinStringsWithSeparator(w{[2..Length(w)]}, " ");
        fi;
    od;
    return "";
end;

# GENUS_QuadraticEnumerate on the namelist of a case, its standard output
# and error.
QuadraticEnumerateRun:=function(eCase, max_prime, method, out_file)
    local FileN;
    FileN:=QuadTmpFile("quade.nml");
    QuadWriteFile(FileN, Concatenation(
        "&DATA\n FieldPolynomial = ", eCase.poly, "\n FormFile = \"quade_", eCase.tag,
        ".form\"\n AbelianConductor = ", eCase.n, "\n AbelianGenerators = ", eCase.H,
        "\n/\n\n&METHOD\n max_prime = ", max_prime, "\n", method, "\n/\n\n&SYSTEM\n OutFile = \"",
        out_file, "\"\n/\n"));
    return run_program_output(GetBinaryFilename("GENUS_QuadraticEnumerate"), [FileN]);
end;

QuadEnumTest:=function(eCase)
    local R, lines, line, want;
    R:=QuadraticEnumerateRun(eCase, "100", eCase.method, "stdout");
    lines:=Concatenation(R.lines, SplitString(R.err, "\n"));
    want:=Concatenation("GENUS_QuadraticEnumerate: ", eCase.n_class, " classes, mass ",
                        eCase.mass, " of ", eCase.mass, ", complete");
    line:=First(lines, x -> StartsWith(x, "GENUS_QuadraticEnumerate: ")
                            and Length(QuadWords(x)) >= 3 and QuadWords(x)[3] = "classes,");
    Print("  ", eCase.tag, ": ", line, "\n");
    return R.status = 0 and line = want;
end;

# The mass alone, for a genus too large to enumerate: the neighbors at the
# primes up to 2 only (none, 2 being dyadic), the mass printed before.
QuadMassTest:=function(eCase)
    local R, lines, line;
    R:=QuadraticEnumerateRun(eCase, "2", "", "/dev/null");
    lines:=Concatenation(R.lines, SplitString(R.err, "\n"));
    line:=First(lines, x -> StartsWith(x, "GENUS_QuadraticEnumerate: mass "));
    Print("  ", eCase.tag, " (", eCase.n, "): ", line, "\n");
    return R.status = 0 and line <> fail
           and StartsWith(line, Concatenation("GENUS_QuadraticEnumerate: mass ", eCase.mass, " ("));
end;

QuadZSymbolTest:=function(eCase)
    local FileZ, lines;
    FileZ:=QuadTmpFile("zsym.txt");
    QuadWriteFile(FileZ, Concatenation("ring NumberField 1 0 1 conj 0\ndimension 3\nform 3 3 ",
                                       eCase.gram, "\n"));
    lines:=get_program_output_lines("GENUS_HermitianGenusOfLattice", [FileZ]);
    if is_error(lines) then
        return false;
    fi;
    Print("  [", eCase.gram, "]: ", lines, "\n");
    return lines = [eCase.symbol];
end;

# The lattices of the case name of same_genus_cases.txt in files, their
# names in the order of the lines.
SameGenusFiles:=function(name)
    local ListFile, line, w, c, d, m, conj, str, p, k, i, FileL;
    ListFile:=[];
    for line in CI_DataLines("same_genus_cases.txt") do
        w:=QuadWords(line);
        if w[1] = name then
            c:=SplitString(w[2], ",");
            d:=Length(c) - 1;
            m:=Int(w[3]);
            conj:="0";
            if d > 1 then
                conj:=JoinStringsWithSeparator(Concatenation(["0", "1"], ListWithIdenticalEntries(d - 2, "0")), " ");
            fi;
            str:=Concatenation("ring NumberField ", String(d), " ", JoinStringsWithSeparator(c, " "),
                               " conj ", conj, "\ndimension ", String(m), "\nform");
            p:=4;
            for k in [1..d] do
                Append(str, Concatenation(" ", String(m), " ", String(m)));
                for i in [1..m * m] do
                    Append(str, Concatenation(" ", w[p]));
                    p:=p + 1;
                od;
            od;
            FileL:=QuadTmpFile(Concatenation("sg_", String(Length(ListFile) + 1), ".txt"));
            QuadWriteFile(FileL, Concatenation(str, "\n"));
            Add(ListFile, FileL);
        fi;
    od;
    return ListFile;
end;

SameGenusTest:=function(eCase)
    local expected, lines, got, got_cs;
    expected:=QuadRestOf(List(Filtered(CI_DataLines("same_genus_cases.txt"),
                                       x -> QuadWords(x)[1] = "expect"),
                              x -> JoinStringsWithSeparator(QuadWords(x){[2..Length(QuadWords(x))]}, " ")),
                         eCase.case_name);
    lines:=GenusSymbolsLines(Concatenation(["same_genus"], SameGenusFiles(eCase.case_name)));
    if lines = fail then
        return false;
    fi;
    got:=QuadRestOf(lines, "genus");
    got_cs:=QuadRestOf(lines, "genus_conway_sloane");
    Print("  ", eCase.case_name, ": ", got, "\n");
    return expected <> "" and got = expected and (got_cs = "" or got_cs = got);
end;

LocalGenFilesTest:=function(eCase)
    local files, w, n_lat, dv, R;
    files:=SameGenusFiles(eCase.case_name);
    w:=QuadWords(First(CI_DataLines("same_genus_cases.txt"), x -> QuadWords(x)[1] = eCase.case_name));
    n_lat:=0;
    for dv in ["0", "1", "2"] do
        R:=run_program_output(GetBinaryFilename("GENUS_GenusSymbols"),
                              Concatenation(["local_genera", w[2], "2", w[3], dv, dv], files));
        if R.status <> 0 or ForAny(R.lines, x -> PositionSublist(x, "not listed") <> fail) then
            Print("  local_genera of ", eCase.case_name, " at 2, dv=", dv, ": status ", R.status, "\n");
            return false;
        fi;
        n_lat:=n_lat + Sum(List(QuadColumn(R.lines, 2, x -> Length(x) >= 3 and x[3] = "lattices,"), Int));
    od;
    Print("  ", eCase.case_name, ": ", n_lat, " local symbols at 2 in the lists of local_genera\n");
    return n_lat > 0;
end;

LocalGenTest:=function(eCase)
    local w, lines, got;
    w:=eCase.words;
    lines:=GenusSymbolsLines(["local_genera", w[2], w[3], w[4], w[5], w[5]]);
    if lines = fail then
        return false;
    fi;
    got:=SortedList(List(QuadColumn(lines, 2, x -> Length(x) >= 3 and x[3] = "local"), Int));
    Print("  ", w[1], " p=", w[3], " m=", w[4], " dv=", w[5], ": ", got, "\n");
    return got = List(w{[6..Length(w)]}, Int);
end;

GeneraTest:=function(eCase)
    local w, count_only, lines, got, checked;
    w:=eCase.words;
    count_only:=Length(w) >= 7 and w[7] = "count";
    if count_only then
        lines:=GenusSymbolsLines(["genera", w[2], w[3], w[4], w[5]]);
    else
        lines:=GenusSymbolsLines(["genera_reps", w[2], w[3], w[4], w[5]]);
    fi;
    if lines = fail then
        return false;
    fi;
    got:=QuadColumn(lines, 1, x -> Length(x) >= 2 and x[2] = "genera");
    if count_only then
        checked:=got;
    else
        checked:=QuadColumn(lines, 1, x -> Length(x) >= 3 and x[2] = "representatives" and x[3] = "checked");
    fi;
    Print("  ", w[1], " m=", w[3], " det=", w[4], " sig=", w[5], ": ", got, " genera, ",
          checked, " representatives checked\n");
    return got = [w[6]] and checked = [w[6]];
end;

KernelTest:=function(eCase)
    local w, R, got, line, pos;
    w:=eCase.words;
    R:=run_program_output(GetBinaryFilename("GENUS_GenusSymbols"), ["genera", w[1], "1", w[2]]);
    got:=[];
    for line in SplitString(R.err, "\n") do
        pos:=PositionSublist(line, "has dimension ");
        if pos <> fail then
            Add(got, line{[pos + Length("has dimension ")..Length(line)]});
        fi;
    od;
    Print("  kernel ", w[1], " n=", w[2], ": ", got, "\n");
    return got = [w[3]];
end;

ParityTest:=function(eCase)
    local w, mode, lines, got;
    w:=eCase.words;
    if w[6] = "even" then
        mode:="count";
    else
        mode:="countodd";
    fi;
    lines:=GenusSymbolsLines([mode, w[2], w[3], w[4], w[5]]);
    if lines = fail then
        return false;
    fi;
    got:=QuadColumn(lines, 3, x -> true);
    Print("  ", w[1], " m=", w[3], " n=", w[4], "..", w[5], " ", w[6], ": ", got, "\n");
    return got = w{[7..Length(w)]};
end;

GeneraQTest:=function(eCase)
    local n, d, column3, even, odd, even_k, odd_k, lines, got;
    n:=eCase.n;
    d:=eCase.d;
    column3:=function(list_arg)
        local lines;
        lines:=GenusSymbolsLines(list_arg);
        if lines = fail then
            return fail;
        fi;
        return QuadColumn(lines, 3, x -> true);
    end;
    even:=column3(["count", n, d, d]);
    odd:=column3(["countodd", n, d, d]);
    even_k:=column3(["count", "0,1", n, d, d]);
    odd_k:=column3(["countodd", "0,1", n, d, d]);
    lines:=GenusSymbolsLines(["genera", "0,1", n, d]);
    if fail in [even, odd, even_k, odd_k, lines] or Length(even) <> 1 or Length(odd) <> 1 then
        return false;
    fi;
    got:=QuadColumn(lines, 1, x -> Length(x) >= 2 and x[2] = "genera");
    Print("  Q n=", n, " d=", d, ": ", got, " genera, ", even, " even and ", odd, " odd, over K ",
          even_k, " and ", odd_k, "\n");
    return got = [String(Int(even[1]) + Int(odd[1]))] and even_k = even and odd_k = odd;
end;

# The spinor genera of the lattice of the description file desc: the
# numbers of proper and improper spinor genera, and the words "NAME:c" of
# the neighbour graphs; fail for a failure.
SpinorOfDescription:=function(desc)
    local R, lp, ln;
    R:=GenusSymbolsLines(["spinor", desc]);
    if R = fail then
        return fail;
    fi;
    lp:=First(R, x -> StartsWith(x, "spinor "));
    ln:=First(R, x -> StartsWith(x, "neighbours "));
    if lp = fail or ln = fail then
        return fail;
    fi;
    return rec(proper:=QuadWords(lp)[4], improper:=QuadWords(lp)[6],
               nb:=QuadWords(ln){[3..Length(QuadWords(ln))]});
end;

SpinorZTest:=function(eCase)
    local w, m, entries, FileG, FileD, str, i, R, lines, pr, im, co;
    w:=eCase.words;
    m:=Int(w[3]);
    entries:=w{[4..3 + m * m]};
    FileG:=QuadTmpFile("spinz.gram");
    FileD:=QuadTmpFile("spinz.desc");
    str:=Concatenation(String(m), " ", String(m), "\n");
    for i in [1..m] do
        Append(str, Concatenation(JoinStringsWithSeparator(entries{[(i - 1) * m + 1..i * m]}, " "), "\n"));
    od;
    QuadWriteFile(FileG, str);
    QuadWriteFile(FileD, Concatenation("ring NumberField 1 0 1 conj 0\ndimension ", String(m),
                                       "\nform ", String(m), " ", String(m), " ",
                                       JoinStringsWithSeparator(entries, " "), "\n"));
    R:=SpinorOfDescription(FileD);
    lines:=get_program_output_lines("GENUS_SpinorGenera", ["gram", FileG]);
    if R = fail or is_error(lines) then
        return false;
    fi;
    pr:=First(lines, x -> StartsWith(x, "proper spinor genera "));
    im:=First(lines, x -> StartsWith(x, "improper spinor genera "));
    co:=First(lines, x -> StartsWith(x, "components of the l-neighbour graph"));
    if pr = fail or im = fail or co = fail then
        return false;
    fi;
    co:=SplitString(co, ":", ":");
    co:=QuadWords(JoinStringsWithSeparator(co{[2..Length(co)]}, ":"));
    Print("  ", w[2], ": proper ", R.proper, ", improper ", R.improper, ", neighbours ",
          JoinStringsWithSeparator(R.nb, " "), "\n");
    return R.proper = QuadWords(pr)[4] and R.improper = QuadWords(im)[4] and R.nb = co;
end;

# The rational prime under the label of a prime in the neighbours line:
# "ell" or "(ell,[...])".
SpinorLabelPrime:=function(lab)
    if lab[1] = '(' then
        return SplitString(lab{[2..Length(lab)]}, ",")[1];
    fi;
    return lab;
end;

SpinorKTest:=function(eCase)
    local w, c, d, m, ell, conj, str, str_f, k, i, p, FileD, FileF, FileN, R, counts, x, RE, txt, line, found, total;
    w:=eCase.words;
    c:=SplitString(w[3], ",");
    d:=Length(c) - 1;
    m:=Int(w[4]);
    ell:=w[5];
    conj:="0";
    if d > 1 then
        conj:=JoinStringsWithSeparator(Concatenation(["0", "1"], ListWithIdenticalEntries(d - 2, "0")), " ");
    fi;
    str:=Concatenation("ring NumberField ", String(d), " ", JoinStringsWithSeparator(c, " "),
                       " conj ", conj, "\ndimension ", String(m), "\nform");
    str_f:="";
    p:=6;
    for k in [1..d] do
        Append(str, Concatenation(" ", String(m), " ", String(m)));
        Append(str_f, Concatenation(String(m), " ", String(m), "\n"));
        for i in [1..m * m] do
            Append(str, Concatenation(" ", w[p]));
            Append(str_f, w[p]);
            if i mod m = 0 then
                Append(str_f, "\n");
            else
                Append(str_f, " ");
            fi;
            p:=p + 1;
        od;
    od;
    FileD:=QuadTmpFile("spink.desc");
    FileF:=QuadTmpFile("spink.form");
    FileN:=QuadTmpFile("spink.nml");
    QuadWriteFile(FileD, Concatenation(str, "\n"));
    QuadWriteFile(FileF, str_f);
    R:=SpinorOfDescription(FileD);
    if R = fail then
        return false;
    fi;
    if SpinorLabelPrime(SplitString(R.nb[1], ":")[1]) <> ell then
        Print("  ", w[2], ": the first prime outside S is not over ", ell, "\n");
        return false;
    fi;
    counts:=Set(List(Filtered(R.nb, x -> SpinorLabelPrime(SplitString(x, ":")[1]) = ell),
                     x -> Int(SplitString(x, ":")[2])));
    if Length(counts) <> 1 then
        Print("  ", w[2], ": the primes over ", ell, " give different components ", counts, "\n");
        return false;
    fi;
    QuadWriteFile(FileN, Concatenation(
        "&DATA\n FieldPolynomial = ", JoinStringsWithSeparator(c, ", "), "\n FormFile = \"", FileF,
        "\"\n AbelianConductor = 0\n/\n\n&METHOD\n max_prime = ", ell,
        "\n strategy = \"out_prime\"\n/\n\n&SYSTEM\n OutFile = \"/dev/null\"\n/\n"));
    RE:=run_program_output(GetBinaryFilename("GENUS_QuadraticEnumerate"), [FileN]);
    txt:=Concatenation(RE.lines, SplitString(RE.err, "\n"));
    line:=First(txt, x -> StartsWith(x, "GENUS_QuadraticEnumerate: ")
                          and Length(QuadWords(x)) >= 7 and QuadWords(x)[3] = "classes,");
    if RE.status <> 0 or line = fail then
        Print("  ", w[2], ": the enumeration failed, status ", RE.status, "\n");
        return false;
    fi;
    found:=EvalString(QuadWords(line)[5]);
    total:=EvalString(ReplacedString(QuadWords(line)[7], ",", ""));
    Print("  ", w[2], ": ", counts[1], " components at the primes over ", ell, ", ", line, "\n");
    return total / found = counts[1];
end;

QuadraticCases:=function()
    local ListCase, eCase, test, line, w, name, n, d;
    ListCase:=[];
    for eCase in ReadAsFunction("quadratic_enumeration_cases.g")() do
        if eCase.kind = "enum" then
            eCase.test:=QuadEnumTest;
        elif eCase.kind = "mass" then
            eCase.test:=QuadMassTest;
        else
            eCase.test:=QuadZSymbolTest;
        fi;
        Add(ListCase, eCase);
    od;
    for name in QuadColumn(CI_DataLines("same_genus_cases.txt"), 2, x -> x[1] = "expect") do
        Add(ListCase, rec(name:=Concatenation("samegenus_case ", name), case_name:=name,
                          test:=SameGenusTest));
    od;
    for name in QuadColumn(CI_DataLines("same_genus_cases.txt"), 2, x -> x[1] = "expect") do
        Add(ListCase, rec(name:=Concatenation("localgen_files_case ", name), case_name:=name,
                          test:=LocalGenFilesTest));
    od;
    for test in [["localgen_case", "local_genera_counts.txt", LocalGenTest],
                 ["genera_case", "global_genera_counts.txt", GeneraTest],
                 ["kernel_case", "kernel_dims.txt", KernelTest],
                 ["parity_case", "parity_genera_counts.txt", ParityTest]] do
        for line in CI_DataLines(test[2]) do
            w:=QuadWords(line);
            Add(ListCase, rec(name:=Concatenation(test[1], " ", JoinStringsWithSeparator(w, " ")),
                              words:=w, test:=test[3]));
        od;
    od;
    for line in CI_DataLines("spinor_cases.txt") do
        w:=QuadWords(line);
        if w[1] = "z" then
            Add(ListCase, rec(name:=Concatenation("spinor_z_case ", w[2]), words:=w, test:=SpinorZTest));
        else
            Add(ListCase, rec(name:=Concatenation("spinor_k_case ", w[2]), words:=w, test:=SpinorKTest));
        fi;
    od;
    for n in [1..5] do
        for d in [1..16] do
            Add(ListCase, rec(name:=Concatenation("genera_q_case ", String(n), " ", String(d)),
                              n:=String(n), d:=String(d), test:=GeneraQTest));
        od;
    od;
    return ListCase;
end;

FullTest:=function()
    local ListCase, n_fail, eCase;
    ListCase:=CI_TierCases("quadratic_enumeration", QuadraticCases());
    n_fail:=0;
    for eCase in ListCase do
        CI_CaseStart("quadratic_enumeration", eCase.name);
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
