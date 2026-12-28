Read("../common.g");
Read("../access_points.g");
Print("Beginning of TestProgramModes\n");

# The modes and options of the programs that the other tests do not use,
# the family program_modes of the tiers:
#   GENUS_GetGenusFromLattice; GENUS_GenusSymbols labels and the list modes
#   GENUS_SpinorGenera symbol / gram
#   GENUS_Enumerate with recognition = isomorphism in the buckets of the
#     shortest vectors, and with a random walk over several primes
#   GENUS_MPI_Enumerate, one process (the environment variable
#     GENUS_MODES_MPI, default 1, for more)
#   GENUS_HermitianPieces writing the pieces, --jobs, invariants, genera
#   GENUS_GlueIsometry and GENUS_EnumerateIsometry with the GAP output
#   GENUS_ComponentMass output=hecke
#   the refusal of the wrong command lines, options, symbols and rings
# The expected values are those of the other cases of this directory (the
# symbols of name.nml, the class numbers and masses of Hecke), a second
# output of the same program, or PARI/GP for the Hecke characters. The data
# of the refusals are the files bad_*.txt and herm_generators_cases.txt.

ModesTmpDir:=DirectoryTemporary();
ModesTmpFile:=function(name)
    return Filename(ModesTmpDir, name);
end;

# The file FileName with the text str, replacing it (WriteStringFile
# appends).
ModesWriteFile:=function(FileName, str)
    RemoveFileIfExist(FileName);
    WriteStringFile(FileName, str);
end;

# The lattices of Hecke of which the symbol is that of name.nml.
ModesLattices:=["rank8_det8", "rank8_det9", "rank8_det12", "rank8_det16a",
                "rank8_det16b", "rank8_det25"];

# The genus symbol of name.nml.
ModesSymbolOf:=function(name)
    local line, pos, rest;
    for line in SplitString(StringFile(Concatenation(name, ".nml")), "\n") do
        pos:=PositionSublist(line, "GenusSymbol = \"");
        if pos <> fail then
            rest:=line{[pos + Length("GenusSymbol = \"")..Length(line)]};
            return rest{[1..Position(rest, '"') - 1]};
        fi;
    od;
    Error("ModesSymbolOf: no GenusSymbol in ", name, ".nml");
end;

# The lines of name_lattice.txt after the first (a list of one matrix): the
# matrix, with its line of dimensions.
ModesLatticeLines:=function(name)
    local lines;
    lines:=CI_DataLines(Concatenation(name, "_lattice.txt"));
    return lines{[2..Length(lines)]};
end;

# The words of a line.
ModesWords:=function(line)
    return SplitString(line, " ", " ");
end;

# The text of lines, one per line.
ModesText:=function(lines)
    return Concatenation(List(lines, x -> Concatenation(x, "\n")));
end;

# The standard output of a program, its lines; a failure is printed.
ModesOutput:=function(prog, list_arg)
    local R;
    R:=get_program_output_lines(prog, list_arg);
    if is_error(R) then
        return fail;
    fi;
    return R;
end;

# A namelist of GENUS_Enumerate for the genus of name.nml, with the lines
# kvs in the METHOD block, those of the random walk in their block.
WriteEnumerateNamelist:=function(FileName, name, kvs)
    local str, block, kv;
    str:=Concatenation("&DATA\n GenusSymbol = \"", ModesSymbolOf(name), "\"\n/\n\n&METHOD\n");
    block:="METHOD";
    for kv in kvs do
        if (StartsWith(kv, "walk_prime_") or StartsWith(kv, "seed")
            or StartsWith(kv, "failed_draws_factor")) and block = "METHOD" then
            block:="RANDOM_WALK";
            Append(str, "/\n\n&RANDOM_WALK\n");
        fi;
        Append(str, Concatenation(" ", kv, "\n"));
    od;
    Append(str, "/\n\n&SYSTEM\n OutFormat = \"Summary\"\n OutFile = \"stdout\"\n/\n");
    ModesWriteFile(FileName, str);
end;

# The value of the line "key = value" of lines, fail if there is none.
ModesValueOf:=function(lines, key)
    local line, head;
    head:=Concatenation(key, " = ");
    for line in lines do
        if StartsWith(line, head) then
            return line{[Length(head) + 1..Length(line)]};
        fi;
    od;
    return fail;
end;

# The class number and the completeness of an enumeration.
ModesCheckEnumeration:=function(lines, n_class)
    Print("  class number ", ModesValueOf(lines, "class number"), " (expecting ", n_class,
          "), complete=", ModesValueOf(lines, "complete"), "\n");
    return ModesValueOf(lines, "class number") = n_class and ModesValueOf(lines, "complete") = "true";
end;

# The program of path eProg with list_arg must be refused: status 1 (a
# TerminalException) or 255 (main returning -1 after the usage), and a
# message containing msg, not a crash or a computation.
ModesRefused:=function(msg, eProg, list_arg)
    local R, text;
    R:=run_program_output(eProg, list_arg);
    text:=Concatenation(ModesText(R.lines), R.err);
    if (R.status = 1 or R.status = 255) and PositionSublist(text, msg) <> fail then
        CI_PrintLine("  ", eProg, " ", JoinStringsWithSeparator(list_arg, " "), ": refused\n");
        return true;
    fi;
    CI_PrintLine("  ", eProg, " ", JoinStringsWithSeparator(list_arg, " "), " is not refused with \"",
                 msg, "\", status ", R.status, ": ", text, "\n");
    return false;
end;

ModesRefusedProg:=function(msg, prog, list_arg)
    return ModesRefused(msg, GetBinaryFilename(prog), list_arg);
end;

# The lines "a<TAB>b" of a data file, as pairs [a, b].
ModesTabPairs:=function(FileName)
    return List(CI_DataLines(FileName), function(line)
        local pos;
        pos:=Position(line, '\t');
        return [line{[1..pos-1]}, line{[pos+1..Length(line)]}];
    end);
end;

# The symbol of a lattice of Hecke against that of its genus.
GenusOfLatticeTest:=function(eCase)
    local name, lines;
    for name in ModesLattices do
        ModesWriteFile(ModesTmpFile("gram.txt"), ModesText(ModesLatticeLines(name)));
        lines:=ModesOutput("GENUS_GetGenusFromLattice", [ModesTmpFile("gram.txt")]);
        if lines = fail then
            return false;
        fi;
        Print("  ", name, ": ", JoinStringsWithSeparator(lines, " "), "\n");
        if lines <> [ModesSymbolOf(name)] then
            return false;
        fi;
    od;
    return true;
end;

# The same through the labels mode, which also builds a representative.
SymbolLabelsTest:=function(eCase)
    local labels, name, lines, n, i, line, w, lines_out, wrong;
    labels:=[];
    for name in ModesLattices do
        # the line "label n g_11 g_12 ... g_nn", the upper triangle
        lines:=ModesLatticeLines(name);
        n:=Int(ModesWords(lines[1])[1]);
        line:=Concatenation(ModesSymbolOf(name), " ", String(n));
        for i in [1..n] do
            w:=ModesWords(lines[i + 1]);
            Append(line, Concatenation(List(w{[i..n]}, x -> Concatenation(" ", x))));
        od;
        Add(labels, line);
    od;
    ModesWriteFile(ModesTmpFile("labels.txt"), ModesText(labels));
    lines_out:=ModesOutput("GENUS_GenusSymbols", ["labels", ModesTmpFile("labels.txt")]);
    if lines_out = fail or lines_out[Length(lines_out)] <> "n_ok=6 n_fail=0" then
        return false;
    fi;
    # a Gram matrix (that of det 9) under the label of another genus
    w:=ModesWords(labels[2]);
    w[1]:=ModesSymbolOf("rank8_det25");
    ModesWriteFile(ModesTmpFile("wrong.txt"), ModesText([JoinStringsWithSeparator(w, " ")]));
    lines_out:=ModesOutput("GENUS_GenusSymbols", ["labels", ModesTmpFile("wrong.txt")]);
    return lines_out <> fail and lines_out[Length(lines_out)] = "n_ok=0 n_fail=1";
end;

# The report of the spinor genera: their number, and the prime 7, which
# does not connect the genus of spinor_two, against 5, which does
# (spinor_two.nml and spinor_disconnected.nml); no single prime connects
# that of spinor_four_jumps.
SpinorReportTest:=function(eCase)
    local lines, comp, want, w;
    lines:=ModesOutput("GENUS_SpinorGenera", ["symbol", ModesSymbolOf(eCase.lattice)]);
    if lines = fail then
        return false;
    fi;
    Print(ModesText(lines));
    if not Concatenation("improper spinor genera ", eCase.n_improper) in lines then
        return false;
    fi;
    comp:=First(lines, x -> StartsWith(x, "components"));
    if comp = fail then
        return false;
    fi;
    w:=ModesWords(comp);
    for want in eCase.components do
        if not want in w then
            return false;
        fi;
    od;
    # a component "p:1" is a prime that connects the genus
    if eCase.n_improper = "4" and ForAny(w, x -> EndsWith(x, ":1") and x <> ":1") then
        return false;
    fi;
    return true;
end;

SpinorReportGramTest:=function(eCase)
    local lines;
    ModesWriteFile(ModesTmpFile("gram.txt"), ModesText(ModesLatticeLines("rank8_det25")));
    lines:=ModesOutput("GENUS_SpinorGenera", ["gram", ModesTmpFile("gram.txt")]);
    if lines = fail then
        return false;
    fi;
    Print(ModesText(lines));
    return Concatenation("genus ", ModesSymbolOf("rank8_det25")) in lines
           and "improper spinor genera 1" in lines;
end;

# GENUS_Enumerate with the options of the case.
MethodTest:=function(eCase)
    local lines;
    WriteEnumerateNamelist(ModesTmpFile("method.nml"), eCase.lattice, eCase.kvs);
    lines:=ModesOutput("GENUS_Enumerate", [ModesTmpFile("method.nml")]);
    return lines <> fail and ModesCheckEnumeration(lines, eCase.n_class);
end;

# The enumeration over MPI, even and odd genera, the classes found by their
# canonical form or their invariant.
MpiTest:=function(eCase)
    local env, n_proc, eProg, R;
    env:=GAPInfo.SystemEnvironment;
    n_proc:="1";
    if IsBound(env.GENUS_MODES_MPI) and env.GENUS_MODES_MPI <> "" then
        n_proc:=env.GENUS_MODES_MPI;
    fi;
    WriteEnumerateNamelist(ModesTmpFile("mpi.nml"), eCase.lattice, eCase.kvs);
    eProg:=GetBinaryFilename("GENUS_MPI_Enumerate");
    if n_proc = "1" then
        R:=run_program_output(eProg, [ModesTmpFile("mpi.nml")]);
    else
        R:=run_program_output(GetBinaryFilename("mpirun"),
                              ["--oversubscribe", "-np", n_proc, eProg, ModesTmpFile("mpi.nml")]);
    fi;
    if R.status <> 0 then
        Print(R.error);
        return false;
    fi;
    return ModesCheckEnumeration(R.lines, eCase.n_class);
end;

# The pieces of rank b over Z[zeta_d] written to a file: pairwise distinct,
# all found again by compare, the same from a jobs file.
PiecesTest:=function(eCase)
    local d, b, N, FileP, lines, line, n, pos, FileJ, FileJO;
    d:=eCase.d;
    b:=eCase.b;
    N:=eCase.N;
    FileP:=ModesTmpFile("pieces.txt");
    lines:=ModesOutput("GENUS_HermitianPieces", [d, b, N, FileP]);
    if lines = fail then
        return false;
    fi;
    # the line "...: n pieces"
    n:=fail;
    for line in lines do
        if EndsWith(line, " pieces") then
            pos:=Maximum(Filtered([1..Length(line) - 1], i -> line{[i, i + 1]} = ": "));
            n:=line{[pos + 2..Length(line) - Length(" pieces")]};
        fi;
    od;
    Print("  d=", d, " b=", b, " N=", N, ": ", n, " pieces\n");
    if n = fail or Int(n) = fail or Int(n) = 0 then
        return false;
    fi;
    lines:=ModesOutput("GENUS_HermitianPieces", ["invariants", FileP, d]);
    if lines = fail or lines[Length(lines)] <> Concatenation("pieces=", n, " distinct=", n, " duplicates=0") then
        return false;
    fi;
    lines:=ModesOutput("GENUS_HermitianPieces", ["compare", FileP, d, b, N]);
    if lines = fail or lines[Length(lines)] <> Concatenation("file=", n, " ours=", n, " missing=0") then
        return false;
    fi;
    FileJ:=ModesTmpFile("jobs.txt");
    FileJO:=ModesTmpFile("jobs_out.txt");
    ModesWriteFile(FileJ, Concatenation("# d b N E out\n", d, " ", b, " ", N, " 1 ", FileJO, "\n"));
    # the status of --jobs is not that of the pieces: the file is compared
    run_program_output(GetBinaryFilename("GENUS_HermitianPieces"), ["--jobs", FileJ]);
    return IsExistingFile(FileJO) and StringFile(FileJO) = StringFile(FileP);
end;

# The genera of one case of hermitian_genus_counts_hecke.txt.
PiecesGeneraTest:=function(eCase)
    local w, lines;
    w:=ModesWords(First(CI_DataLines("hermitian_genus_counts_hecke.txt"), x -> ModesWords(x)[2] = "2"));
    lines:=ModesOutput("GENUS_HermitianPieces", ["genera", w[1], w[2], w[3]]);
    if lines = fail then
        return false;
    fi;
    Print("  hermitian genera: ", JoinStringsWithSeparator(lines, " "), " (Hecke ", w[4], ")\n");
    return lines = [JoinStringsWithSeparator(w{[1..4]}, " ")];
end;

# The GAP output of the gluing against its Summary: the determinants and
# the glue orders of the genera of pairs (of their seeds in the enumerate
# mode).
GlueGapTest:=function(eCase)
    local mode, args, FileG, R, want, got, line, w;
    for mode in ["glue", "enumerate"] do
        args:=[mode, "glue_D4.txt", "glue_D4_id.txt", "glue_D4.txt", "glue_D4_mI.txt", "any"];
        FileG:=ModesTmpFile("glue.g");
        R:=run_program_output(GetBinaryFilename("GENUS_GlueIsometry"),
                              Concatenation(args, ["GAP", FileG]));
        if R.status <> 0 then
            Print(R.error);
            return false;
        fi;
        # a genus of pairs of the enumerate mode holds its seed
        got:=List(ReadAsFunction(FileG)(), function(x)
            if IsBound(x.seed) then
                x:=x.seed;
            fi;
            return [x.det, x.glue_order];
        end);
        R:=run_program_summary("GENUS_GlueIsometry", args, [], 3600);
        if R.status <> 0 then
            Print(R.error);
            return false;
        fi;
        want:=[];
        for line in R.lines do
            w:=ModesWords(line);
            if Length(w) >= 7 and w[1] = "det" and w[4] = "glue" and w[5] = "order" then
                Add(want, [Int(w[3]), Int(w[7])]);
            fi;
        od;
        Print("  ", mode, ", GAP: ", got, "\n");
        if got = [] or got <> want then
            return false;
        fi;
    od;
    return true;
end;

# The list modes of GENUS_GenusSymbols over Z with the Gram matrices (list
# n d build gram): each Gram matrix has the symbol it is printed under
# (GENUS_GetGenusFromLattice).
ListGramTest:=function(eCase)
    local lines, blocks, line, w, n, block, got;
    lines:=ModesOutput("GENUS_GenusSymbols", [eCase.mode, eCase.n, eCase.d, "build", "gram"]);
    if lines = fail then
        return false;
    fi;
    # a line "symbol built", then the matrix with its line of dimensions
    blocks:=[];
    for line in lines do
        w:=ModesWords(line);
        if Length(w) = 2 and w[2] = "built" then
            Add(blocks, rec(symbol:=w[1], lines:=[]));
        elif Length(blocks) > 0 and Length(w) > 0 then
            Add(blocks[Length(blocks)].lines, line);
        fi;
    od;
    n:=0;
    for block in blocks do
        ModesWriteFile(ModesTmpFile("lg.txt"), ModesText(block.lines));
        got:=ModesOutput("GENUS_GetGenusFromLattice", [ModesTmpFile("lg.txt")]);
        if got <> [block.symbol] then
            Print("  a Gram matrix of ", block.symbol, " has the symbol ", got, "\n");
            return false;
        fi;
        n:=n + 1;
    od;
    Print("  ", eCase.mode, " ", eCase.n, " ", eCase.d, " build gram: ", n,
          " Gram matrices of their symbol\n");
    return n > 0;
end;

# Over a field: the even and the odd genera are all the genera, and the
# even representatives are checked (parity_genera_cases.txt).
ListParityTest:=function(eCase)
    local count, e, o, a, lines, line, n_checked;
    count:=function(mode)
        local lines;
        lines:=ModesOutput("GENUS_GenusSymbols", Concatenation([mode], eCase.args));
        if lines = fail then
            return fail;
        fi;
        return Number(lines, x -> StartsWith(x, "m="));
    end;
    e:=count("list");
    o:=count("listodd");
    a:=count("genera");
    Print("  ", e, " even + ", o, " odd = ", a, " genera\n");
    if fail in [e, o, a] or e + o <> a then
        return false;
    fi;
    lines:=ModesOutput("GENUS_GenusSymbols", Concatenation(["list"], eCase.args, ["build"]));
    if lines = fail then
        return false;
    fi;
    n_checked:=fail;
    for line in lines do
        if EndsWith(line, " representatives checked") then
            n_checked:=Int(ModesWords(line)[1]);
        fi;
    od;
    return n_checked = e;
end;

# The GAP output of the enumeration of the pairs against its Summary: the
# masses and the completeness, ListIsom for one isometry and ListListIsom
# for a group.
EisoGapTest:=function(eCase)
    local args, FileG, R, G, want, got;
    args:=[Concatenation("eiso_", eCase.lat, ".txt"), Concatenation("eiso_", eCase.isom, ".txt"),
           Concatenation("eiso_mass_", eCase.isom, ".txt")];
    FileG:=ModesTmpFile("eiso.g");
    R:=run_program_output(GetBinaryFilename("GENUS_EnumerateIsometry"),
                          Concatenation(args, ["GAP", FileG]));
    if R.status <> 0 then
        Print(R.error);
        return false;
    fi;
    G:=ReadAsFunction(FileG)();
    R:=get_program_summary("GENUS_EnumerateIsometry", args, [], 3600);
    if is_error(R) then
        return false;
    fi;
    want:=[summary_field(R, "accumulated_mass"), summary_field(R, "target_mass"),
           summary_field(R, "complete")];
    got:=[String(G.accumulated_mass), String(G.target_mass), String(G.complete)];
    Print("  GAP: ", got, ", summary: ", want, "\n");
    return got = want and IsBound(G.(eCase.list_name));
end;

# The Hecke character chi_{E/K} of a quadratic lattice of rank 2 over K: the
# first coefficients of L(s, chi) = zeta_E(s) / zeta_K(s) and L(0, chi), by
# PARI/GP (hecke_characters_pari.txt, written by sage/HeckeCharacters.gp).
HeckeCharacterTest:=function(eCase)
    local FileN, lines, a, L;
    FileN:=ModesTmpFile("hecke.nml");
    ModesWriteFile(FileN, Concatenation(
        "&DATA\n field = \"abelian_real\"\n GramFile = \"quadm_", eCase.tag, "_gram.txt\"\n",
        " OmegaFile = \"quadm_", eCase.tag, "_omega.txt\"\n n = ", eCase.n, "\n H = \"", eCase.H,
        "\"\n/\n\n&METHOD\n output = \"hecke\"\n hecke_X = ", String(Length(ModesWords(eCase.coeffs))),
        "\n hecke_prec_bits = 80\n/\n"));
    lines:=ModesOutput("GENUS_ComponentMass", [FileN]);
    if lines = fail then
        return false;
    fi;
    a:=First(lines, x -> StartsWith(x, "a: "));
    L:=First(lines, x -> StartsWith(x, "L: "));
    Print("  chi of ", eCase.tag, ": a = ", a, ", ", L, " (PARI ", eCase.lval, ")\n");
    if a = fail or L = fail or a{[4..Length(a)]} <> eCase.coeffs then
        return false;
    fi;
    return AbsoluteValue(Float(L{[4..Length(L)]}) - Float(eCase.lval)) < 1.0e-12;
end;

# The namelists of bad_hermitian_genera.txt: one or two lines of a valid
# namelist replaced (or added to their block), refused with the message.
BadHermitianGeneraTest:=function(eCase)
    local base, pair, lines, kv, key, pos, block, ok;
    base:=["&DATA", " FieldPolynomial = 15, 0, 1", " FieldConjugate = \"0\", \"-1\"",
           " Rank = 1", " Determinant = \"1\"", " Signatures = 0", "/", "", "&METHOD",
           " CheckSeed = F", "/", "", "&SYSTEM", " OutFormat = \"GAP\"",
           " OutFile = \"stdout\"", "/"];
    ok:=true;
    for pair in ModesTabPairs("bad_hermitian_genera.txt") do
        lines:=ShallowCopy(base);
        for kv in SplitString(pair[1], "|") do
            key:=kv{[1..PositionSublist(kv, " =") - 1]};
            pos:=PositionProperty(lines, x -> StartsWith(x, Concatenation(" ", key, " =")));
            if pos <> fail then
                lines[pos]:=Concatenation(" ", kv);
            else
                if key in ["CheckSeed", "CompareFile"] then
                    block:="&METHOD";
                elif key in ["OutFormat", "OutFile"] then
                    block:="&SYSTEM";
                else
                    block:="&DATA";
                fi;
                pos:=Position(lines, block);
                lines:=Concatenation(lines{[1..pos]}, [Concatenation(" ", kv)],
                                     lines{[pos+1..Length(lines)]});
            fi;
        od;
        ModesWriteFile(ModesTmpFile("bad_hg.nml"), ModesText(lines));
        ok:=ModesRefusedProg(pair[2], "GENUS_HermitianGenera", [ModesTmpFile("bad_hg.nml")]) and ok;
    od;
    return ok;
end;

# The Hermitian lattices given by generators of herm_generators_cases.txt:
# their genus symbol, or refused with the message.
HermGeneratorsTest:=function(eCase)
    local pair, lines, ok;
    ok:=true;
    for pair in ModesTabPairs("herm_generators_cases.txt") do
        if StartsWith(pair[2], "refused ") then
            ok:=ModesRefusedProg(pair[2]{[Length("refused ") + 1..Length(pair[2])]},
                            "GENUS_HermitianGenusOfLattice", [pair[1], "stdout"]) and ok;
        else
            lines:=ModesOutput("GENUS_HermitianGenusOfLattice", [pair[1], "stdout"]);
            Print("  ", pair[1], ": ", lines, "\n");
            ok:=lines <> fail and Length(lines) > 0 and lines[1] = pair[2] and ok;
        fi;
    od;
    return ok;
end;

# Every program built, without its arguments: its usage, naming it; and an
# unknown mode.
UsageTest:=function(eCase)
    local ok, file, prog, eProg;
    ok:=true;
    for file in SortedList(DirectoryContents("../../src_genera")) do
        if StartsWith(file, "GENUS_") and EndsWith(file, ".cpp") then
            prog:=file{[1..Length(file) - 4]};
            eProg:=FindBinaryFilename(prog);
            if eProg <> fail then
                ok:=ModesRefused(prog, eProg, []) and ok;
            fi;
        fi;
    od;
    ok:=ModesRefusedProg("GENUS_GenusSymbols count|countodd", "GENUS_GenusSymbols",
                    ["nomode", "1", "2"]) and ok;
    ok:=ModesRefusedProg("GENUS_HermitianPieces primes", "GENUS_HermitianPieces", ["nomode", "x"]) and ok;
    ok:=ModesRefusedProg("GENUS_SpinorGenera symbol", "GENUS_SpinorGenera", ["nomode", "x"]) and ok;
    return ok;
end;

# The genus symbols of bad_genus_symbols.txt, one message each.
BadGenusSymbolsTest:=function(eCase)
    return ForAll(List(ModesTabPairs("bad_genus_symbols.txt"),
                       x -> ModesRefusedProg(x[2], "GENUS_SpinorGenera", ["symbol", x[1]])), y -> y);
end;

# The spec files of bad_glue_factors.txt (lines separated by |), and a spec
# file that does not exist.
BadGlueFactorsTest:=function(eCase)
    local ok, pair, FileS;
    ok:=true;
    FileS:=ModesTmpFile("bad.spec");
    for pair in ModesTabPairs("bad_glue_factors.txt") do
        ModesWriteFile(FileS, ModesText(SplitString(pair[1], "|")));
        ok:=ModesRefusedProg(pair[2], "GENUS_GlueIsometry",
                        ["factors", "charpoly/A2I2.txt", FileS, "Summary", "stdout"]) and ok;
    od;
    return ModesRefusedProg("cannot open", "GENUS_GlueIsometry",
                       ["factors", "charpoly/A2I2.txt", ModesTmpFile("none.spec"), "Summary",
                        "stdout"]) and ok;
end;

# The Hermitian symbols of bad_hermitian_symbols.txt in a CompareFile.
BadHermitianSymbolsTest:=function(eCase)
    local FileC, FileN, ok, pair;
    FileC:=ModesTmpFile("cmp.txt");
    FileN:=ModesTmpFile("hg.nml");
    ModesWriteFile(FileN, Concatenation(
        "&DATA\n FieldPolynomial = 15, 0, 1\n FieldConjugate = \"0\", \"-1\"\n Rank = 1\n",
        " Determinant = \"1\"\n/\n\n&METHOD\n CheckSeed = F\n CompareFile = \"", FileC,
        "\"\n/\n\n&SYSTEM\n OutFormat = \"GAP\"\n OutFile = \"stdout\"\n/\n"));
    ok:=true;
    for pair in ModesTabPairs("bad_hermitian_symbols.txt") do
        ModesWriteFile(FileC, Concatenation(pair[1], "\n"));
        ok:=ModesRefusedProg(pair[2], "GENUS_HermitianGenera", [FileN]) and ok;
    od;
    return ok;
end;

# A wrong value of an option of GENUS_Enumerate.
BadOptionTest:=function(eCase)
    WriteEnumerateNamelist(ModesTmpFile("bad.nml"), "rank8_det25", [eCase.kv]);
    return ModesRefusedProg(eCase.msg, "GENUS_Enumerate", [ModesTmpFile("bad.nml")]);
end;

# The lattices over Z and over a quadratic ring given without a number
# field are read and refused with a message, not a crash.
RefusedRingsTest:=function(eCase)
    local ok, text, FileR, R;
    ok:=true;
    for text in ["ring Z\ndimension 2\nform\n2 2\n2 1\n1 2\n",
                 "ring QuadraticImag 1 1\ndimension 1\nform\n1 1\n2\n1 1\n0\n"] do
        FileR:=ModesTmpFile("ring.txt");
        ModesWriteFile(FileR, text);
        R:=run_program_output(GetBinaryFilename("GENUS_HermitianGenusOfLattice"), [FileR]);
        Print("  ", SplitString(text, "\n")[1], ": status ", R.status, "\n");
        ok:=ok and R.status = 1
            and PositionSublist(Concatenation(ModesText(R.lines), R.err), "must be given as") <> fail;
    od;
    return ok;
end;

ProgramModesCases:=function()
    local ListCase, kvs, w, line, opt;
    ListCase:=[rec(name:="genus_of_lattice", test:=GenusOfLatticeTest),
               rec(name:="symbol_labels", test:=SymbolLabelsTest),
               rec(name:="spinor_report spinor_two", test:=SpinorReportTest,
                   lattice:="spinor_two", n_improper:="2", components:=["5:1", "7:2"]),
               rec(name:="spinor_report spinor_four_jumps", test:=SpinorReportTest,
                   lattice:="spinor_four_jumps", n_improper:="4", components:=[]),
               rec(name:="spinor_report_gram", test:=SpinorReportGramTest)];
    for kvs in [["rank8_det25", "3", "recognition = \"isomorphism\"", "isomorphism_bucket = \"shortest_family\""],
                ["spinor_two", "3", "recognition = \"isomorphism\"", "isomorphism_bucket = \"shortest_family\""],
                # walks at the primes 5 to 13: one of them must join the two spinor genera
                ["spinor_two", "3", "strategy = \"random_walk\"", "walk_prime_min = 5", "walk_prime_max = 13"]] do
        Add(ListCase, rec(name:=Concatenation("method_case ", kvs[1], " ", kvs[3], " ", kvs[4]),
                          test:=MethodTest, lattice:=kvs[1], n_class:=kvs[2],
                          kvs:=kvs{[3..Length(kvs)]}));
    od;
    for kvs in [["rank8_det25", "3", "strategy = \"out_prime\"", "recognition = \"canonical\""],
                ["rank8_det25", "3", "strategy = \"iterate\"", "recognition = \"invariant\""],
                ["I12_odd", "3", "strategy = \"out_prime\"", "recognition = \"canonical\""]] do
        Add(ListCase, rec(name:=Concatenation("mpi_case ", kvs[1], " ", kvs[3], " ", kvs[4]),
                          test:=MpiTest, lattice:=kvs[1], n_class:=kvs[2],
                          kvs:=kvs{[3..Length(kvs)]}));
    od;
    for w in [["10", "1", "250"], ["10", "2", "20"]] do
        Add(ListCase, rec(name:=Concatenation("pieces_case ", JoinStringsWithSeparator(w, " ")),
                          test:=PiecesTest, d:=w[1], b:=w[2], N:=w[3]));
    od;
    Add(ListCase, rec(name:="pieces_genera", test:=PiecesGeneraTest));
    Add(ListCase, rec(name:="glue_gap", test:=GlueGapTest));
    for w in [["list", "4", "12"], ["listodd", "3", "12"]] do
        Add(ListCase, rec(name:=Concatenation("list_gram ", JoinStringsWithSeparator(w, " ")),
                          test:=ListGramTest, mode:=w[1], n:=w[2], d:=w[3]));
    od;
    for line in CI_DataLines("parity_genera_cases.txt") do
        w:=ModesWords(line);
        Add(ListCase, rec(name:=Concatenation("list_parity ", JoinStringsWithSeparator(w, " ")),
                          test:=ListParityTest, args:=w));
    od;
    for w in [["d25", "mI8", "ListIsom"], ["d25", "klein8", "ListListIsom"]] do
        Add(ListCase, rec(name:=Concatenation("eiso_gap ", JoinStringsWithSeparator(w, " ")),
                          test:=EisoGapTest, lat:=w[1], isom:=w[2], list_name:=w[3]));
    od;
    for line in CI_DataLines("hecke_characters_pari.txt") do
        w:=SplitString(line, "|");
        Add(ListCase, rec(name:=Concatenation("hecke_character ", w[1]), test:=HeckeCharacterTest,
                          tag:=w[1], n:=w[2], H:=w[3], coeffs:=w[4], lval:=w[5]));
    od;
    Add(ListCase, rec(name:="refused_options bad_hermitian_genera", test:=BadHermitianGeneraTest));
    Add(ListCase, rec(name:="herm_generators", test:=HermGeneratorsTest));
    Add(ListCase, rec(name:="refused_options usage", test:=UsageTest));
    Add(ListCase, rec(name:="refused_options bad_genus_symbols", test:=BadGenusSymbolsTest));
    Add(ListCase, rec(name:="refused_options bad_glue_factors", test:=BadGlueFactorsTest));
    Add(ListCase, rec(name:="refused_options bad_hermitian_symbols", test:=BadHermitianSymbolsTest));
    for opt in [["neither 0 nor a prime", "prime = 4"],
                ["unrecognized strategy", "strategy = \"nonsense\""],
                ["jump_draws must be positive", "jump_draws = 0"],
                ["unrecognized recognition", "recognition = \"nonsense\""],
                ["unrecognized isomorphism_bucket", "isomorphism_bucket = \"nonsense\""],
                ["unrecognized order", "order = \"nonsense\""],
                ["orbit_random_generators must be nonnegative", "orbit_random_generators = -1"],
                ["mixed_deficit and mixed_aut must be nonnegative", "mixed_aut = -1"],
                ["seed and failed_draws_factor must be nonnegative", "seed = -1"]] do
        Add(ListCase, rec(name:=Concatenation("refused_options ", opt[2]), test:=BadOptionTest,
                          msg:=opt[1], kv:=opt[2]));
    od;
    Add(ListCase, rec(name:="refused_rings", test:=RefusedRingsTest));
    return ListCase;
end;

FullTest:=function()
    local ListCase, n_fail, eCase;
    ListCase:=CI_TierCases("program_modes", ProgramModesCases());
    n_fail:=0;
    for eCase in ListCase do
        CI_CaseStart("program_modes", eCase.name);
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
