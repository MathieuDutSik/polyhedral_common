is_error:=function(input)
    local test;
    if IsString(input)=false then
        return false;
    fi;
    test:=starts_with(input, "program failure")<>fail;
    if test then
        Print("Something went wrong with error=", input, "\n");
    fi;
    return test;
end;

# The exit status of a program from the value of Process, which is fail for
# the status 255 (that of a main returning -1).
process_status:=function(status)
    if status = fail then
        return 255;
    fi;
    return status;
end;

# Runs binary with the arguments list_arg (a list of strings) and its
# standard error redirected to FileE, and returns its exit status. The
# arguments are passed as such, not through a shell command line, so
# that paths may contain spaces.
run_binary:=function(binary, list_arg, FileE)
    return process_status(Process(DirectoryCurrent(), "/bin/sh", InputTextNone(), OutputTextUser(),
        Concatenation(["-c", "f=\"$1\"; shift; exec \"$@\" 2> \"$f\"", "sh", FileE, binary], list_arg)));
end;

# The "program failure" string (see is_error) for a run of binary that
# ended with a nonzero exit status. It contains the command and the end
# of the standard error. The files are kept for inspection.
binary_failure:=function(binary, list_arg, status, FileE)
    local lines, n_line, err;
    err:="";
    if IsExistingFile(FileE) then
        lines:=SplitString(StringFile(FileE), "\n");
        n_line:=Length(lines);
        err:=JoinStringsWithSeparator(lines{[Maximum(1, n_line-40)..n_line]}, "\n");
    fi;
    return Concatenation("program failure: exit status ", String(status), "\n",
                         "  binary=", binary, "\n",
                         "  arguments=", String(list_arg), "\n",
                         "  end of the standard error (", FileE, "):\n", err, "\n");
end;

# As run_binary, but a nonzero exit status is an error.
run_binary_checked:=function(binary, list_arg, FileE)
    local status;
    status:=run_binary(binary, list_arg, FileE);
    if status <> 0 then
        Error(binary_failure(binary, list_arg, status, FileE));
    fi;
end;

# The arithmetics by library ("gmp", "flint") that the program ProgName was
# built with, read off its usage text: flint is there only in a build with
# ENABLE_FLINT_SUPPORT, gmp only in a build without DISABLE_GMP_ARITHMETIC.
# None is an error (the program is not built, or does not start): a test over
# an empty list of arithmetics would run no case and pass.
AvailableArithmetics:=function(ProgName)
    local TmpDir, FileE, text, ListArith;
    TmpDir:=DirectoryTemporary();
    FileE:=Filename(TmpDir, "usage.err");
    run_binary(GetBinaryFilename(ProgName), [], FileE);
    text:=StringFile(FileE);
    ListArith:=[];
    if PositionSublist(text, "GMP mpq_class") <> fail then
        Add(ListArith, "gmp");
    fi;
    if PositionSublist(text, "FLINT") <> fail then
        Add(ListArith, "flint");
    fi;
    if Length(ListArith) = 0 then
        Error("No arithmetic found in the usage text of ", ProgName, ": ", text);
    fi;
    RemoveFile(FileE);
    return ListArith;
end;

# The default arithmetic of a test run of binary: default_gmp ("gmp",
# "mpq_class" or "mpz_class") when the binary was built with the GMP
# arithmetics, its flint counterpart otherwise (a build with
# DISABLE_GMP_ARITHMETIC), read once off its usage text.
DefaultArithmetic_Cache:=rec();
DefaultArithmetic:=function(binary, default_gmp)
    local key, TmpDir, FileE, words, flint_name, ret;
    key:=Concatenation(binary, ":", default_gmp);
    if IsBound(DefaultArithmetic_Cache.(key)) then
        return DefaultArithmetic_Cache.(key);
    fi;
    flint_name:=rec(gmp:="flint", mpq_class:="fmpq_class", mpz_class:="fmpz_class").(default_gmp);
    TmpDir:=DirectoryTemporary();
    FileE:=Filename(TmpDir, "usage.err");
    run_binary(binary, [], FileE);
    words:=SplitString(StringFile(FileE), "", " \n\t:,;()[]=/'\"");
    RemoveFile(FileE);
    ret:=default_gmp;
    if not default_gmp in words and flint_name in words then
        ret:=flint_name;
    fi;
    DefaultArithmetic_Cache.(key):=ret;
    return ret;
end;

extract_runtime_from_log:=function(FileE)
    local lines, line, prefix, rest, idx;
    if IsExistingFile(FileE)=false then
        return "unknown";
    fi;
    lines:=SplitString(StringFile(FileE), "\n");
    prefix:="runtime = ";
    for line in lines do
        if Length(line) >= Length(prefix) and line{[1..Length(prefix)]}=prefix then
            rest:=line{[Length(prefix)+1..Length(line)]};
            idx:=PositionSublist(rest, " timeanddate=");
            if idx <> fail then
                rest:=rest{[1..idx-1]};
            fi;
            return rest;
        fi;
    od;
    return "unknown";
end;

get_grp_automorphy:=function(arg)
    local EXT, options, arith, method, print_info, TmpDir, FileI, FileO, FileE, eProg, TheGRP_rat, runtime_str, list_arg, status;
    EXT:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("GRP_LinPolytope_Automorphism"), "mpq_class");
    method:=fail;
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.method) then
            method:=options.method;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, EXT);
    eProg:=GetBinaryFilename("GRP_LinPolytope_Automorphism");
    list_arg:=[arith, FileI, "RecGAP", FileO];
    if method <> fail then
        Add(list_arg, method);
    fi;
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " command=GRP_LinPolytope_Automorphism runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GRP_LinPolytope_Automorphism did not return anything, likely crash";
    fi;
    TheGRP_rat:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return TheGRP_rat;
end;

# The hashes of the faces ListFace (lists of 0/1) by the limited weight
# matrix of POLY_HashWeightMatrixLimited, built from the polytope EXT
# (input="EXT") or from a permutation group on its vertices (input="GRP").
# Returns the list of hashes or a string on a program failure.
get_hash_weight_matrix_limited:=function(input, EXT, GRP, ListFace, max_offdiag)
    local TmpDir, FileI, FileF, FileO, FileE, eProg, U, list_arg, status;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Hash.in");
    FileF:=Filename(TmpDir, "Hash.faces");
    FileO:=Filename(TmpDir, "Hash.out");
    FileE:=Filename(TmpDir, "Hash.err");
    if input="EXT" then
        WriteMatrixFile(FileI, EXT);
    else
        WriteGroupFile(FileI, Length(EXT), GRP);
    fi;
    WriteMatrixFile(FileF, ListFace);
    eProg:=GetBinaryFilename("POLY_HashWeightMatrixLimited");
    list_arg:=[DefaultArithmetic(eProg, "mpq_class"), input, FileI, FileF, String(max_offdiag), "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: POLY_HashWeightMatrixLimited failed to create a file";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileF);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

get_grp_integral_automorphy:=function(arg)
    local EXT, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, TheGRP_int, runtime_str, list_arg, status;
    EXT:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("GRP_LinPolytopeIntegral_Automorphism"), "mpz_class");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, EXT);
    eProg:=GetBinaryFilename("GRP_LinPolytopeIntegral_Automorphism");
    list_arg:=[arith, FileI, "RecGAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " command=GRP_LinPolytopeIntegral_Automorphism runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GRP_LinPolytopeIntegral_Automorphism did not return anything, likely crash";
    fi;
    TheGRP_int:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return TheGRP_int;
end;

get_double_cosets_matrix_group:=function(arg)
    local EXT, GRPperm, options, arith, print_info, TmpDir, FileI, FileO, FileE, FileGRP_V, eProg, RecResult, runtime_str, list_arg, status;
    EXT:=arg[1];
    GRPperm:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("GRP_LinPolytopeIntegral_Automorphism_DoubleCoset"), "mpz_class");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    FileGRP_V:=Filename(TmpDir, "Test.grp_V");
    WriteMatrixFile(FileI, EXT);
    WriteGroupFile(FileGRP_V, Length(EXT), GRPperm);
    eProg:=GetBinaryFilename("GRP_LinPolytopeIntegral_Automorphism_DoubleCoset");
    list_arg:=[arith, FileI, FileGRP_V, "RecGAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " command=GRP_LinPolytopeIntegral_Automorphism_DoubleCoset runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GRP_LinPolytopeIntegral_Automorphism_DoubleCoset should have created a file";
    fi;
    RecResult:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    RemoveFile(FileGRP_V);
    return RecResult;
end;

get_linear_space_stabilizer_double_cosets:=function(arg)
    local GRPmatr, TheSpace, GRP_Vmatr, options, print_info, TmpDir, FileGRP, FileSPA, FileGRP_V, FileO, FileE, eProg, RecResult, runtime_str, list_arg, status;
    GRPmatr:=arg[1];
    TheSpace:=arg[2];
    GRP_Vmatr:=arg[3];
    print_info:=false;
    if Length(arg) >= 4 then
        options:=arg[4];
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileGRP:=Filename(TmpDir, "Test.grp");
    FileSPA:=Filename(TmpDir, "Test.space");
    FileGRP_V:=Filename(TmpDir, "Test.grp_V");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteListMatrixFile(FileGRP, GRPmatr);
    WriteMatrixFile(FileSPA, TheSpace);
    WriteListMatrixFile(FileGRP_V, GRP_Vmatr);
    eProg:=GetBinaryFilename("GRP_LinearSpace_Stabilizer_DoubleCoset");
    list_arg:=[FileGRP, FileSPA, FileGRP_V, FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  TheSpace=", Length(TheSpace), "x", Length(TheSpace[1]), " command=GRP_LinearSpace_Stabilizer_DoubleCoset runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GRP_LinearSpace_Stabilizer_DoubleCoset should have created a file";
    fi;
    RecResult:=ReadAsFunction(FileO)();
    RemoveFile(FileGRP);
    RemoveFile(FileSPA);
    RemoveFile(FileGRP_V);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return RecResult;
end;


get_linpolytopeintegral_aut_rightcoset:=function(arg)
    local EXT, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, result, runtime_str, list_arg, status;
    EXT:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("GRP_LinPolytopeIntegral_Automorphism_RightCoset"), "mpz_class");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, EXT);
    eProg:=GetBinaryFilename("GRP_LinPolytopeIntegral_Automorphism_RightCoset");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " command=GRP_LinPolytopeIntegral_Automorphism_RightCoset runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GRP_LinPolytopeIntegral_Automorphism_RightCoset should have created a file";
    fi;
    result:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return result;
end;





test_polytope_integral_equivalence:=function(arg)
    local EXT1, EXT2, options, arith, print_info, TmpDir, File1, File2, FileO, FileE, eProg, result, runtime_str, list_arg, status;
    EXT1:=arg[1];
    EXT2:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("GRP_LinPolytopeIntegral_Isomorphism"), "mpz_class");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    File1:=Filename(TmpDir, "Test1.in");
    File2:=Filename(TmpDir, "Test2.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(File1, EXT1);
    WriteMatrixFile(File2, EXT2);
    eProg:=GetBinaryFilename("GRP_LinPolytopeIntegral_Isomorphism");
    list_arg:=[arith, File1, File2, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT1=", Length(EXT1), "x", Length(EXT1[1]), " EXT2=", Length(EXT2), "x", Length(EXT2[1]), " arith=", arith, " command=GRP_LinPolytopeIntegral_Isomorphism runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: The GRP_LinPolytopeIntegral_Isomorphism has not created a file";
    fi;
    result:=ReadAsFunction(FileO)();
    RemoveFileIfExist(File1);
    RemoveFileIfExist(File2);
    RemoveFileIfExist(FileO);
    RemoveFileIfExist(FileE);
    return result;
end;

get_canonic_form:=function(arg)
    local EXT, options, arith, method, print_info, TmpDir, FileI, FileO, FileE, eProg, EXT_can, runtime_str, list_arg, status;
    EXT:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("GRP_LinPolytope_Canonic"), "mpq_class");
    method:=fail;
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.method) then
            method:=options.method;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Can.in");
    FileO:=Filename(TmpDir, "Can.out");
    FileE:=Filename(TmpDir, "Can.err");
    WriteMatrixFile(FileI, EXT);
    eProg:=GetBinaryFilename("GRP_LinPolytope_Canonic");
    list_arg:=[arith, FileI, "GAP", FileO];
    if method <> fail then
        Add(list_arg, method);
    fi;
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " command=GRP_LinPolytope_Canonic runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: The GRP_LinPolytope_Canonic did not return anything";
    fi;
    EXT_can:=ReadAsFunction(FileO)();
    RemoveFileIfExist(FileI);
    RemoveFileIfExist(FileO);
    RemoveFileIfExist(FileE);
    return EXT_can;
end;

get_isomorphism_result:=function(arg)
    local EXT1, EXT2, options, arith, method, print_info, TmpDir, File1, File2, FileO, FileE, eProg, result, runtime_str, list_arg, status;
    EXT1:=arg[1];
    EXT2:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("GRP_LinPolytope_Isomorphism"), "mpq_class");
    method:=fail;
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.method) then
            method:=options.method;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    File1:=Filename(TmpDir, "Test1.in");
    File2:=Filename(TmpDir, "Test2.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(File1, EXT1);
    WriteMatrixFile(File2, EXT2);
    eProg:=GetBinaryFilename("GRP_LinPolytope_Isomorphism");
    list_arg:=[arith, File1, File2, "GAP", FileO];
    if method <> fail then
        Add(list_arg, method);
    fi;
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT1=", Length(EXT1), "x", Length(EXT1[1]), " EXT2=", Length(EXT2), "x", Length(EXT2[1]), " arith=", arith, " command=GRP_LinPolytope_Isomorphism runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: The GRP_LinPolytope_Isomorphism did not return anything";
    fi;
    result:=ReadAsFunction(FileO)();
    RemoveFile(File1);
    RemoveFile(File2);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return result;
end;


get_saturated_space:=function(arg)
    local ListMat, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, ListMatRet, runtime_str;
    ListMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("TSPACE_IntegralSaturation"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Saturation.in");
    FileO:=Filename(TmpDir, "Saturation.out");
    FileE:=Filename(TmpDir, "Saturation.err");
    WriteListMatrixFile(FileI, ListMat);

    eProg:=GetBinaryFilename("TSPACE_IntegralSaturation");
    run_binary_checked(eProg, [arith, FileI, "GAP", FileO], FileE);
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  |ListMat|=", Length(ListMat), " arith=", arith, " command=TSPACE_IntegralSaturation runtime=", runtime_str, "\n");
    fi;

    ListMatRet:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListMatRet;
end;

get_latt_canonical_form:=function(arg)
    local eMat, options, arith, method, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_Canonicalize"), "gmp");
    method:="graph";
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.method) then
            method:=options.method;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Can.in");
    FileO:=Filename(TmpDir, "Can.out");
    FileE:=Filename(TmpDir, "Can.err");
    WriteMatrixFile(FileI, eMat);
    #
    eProg:=GetBinaryFilename("LATT_Canonicalize");
    list_arg:=[arith, FileI, "GAP_full", FileO, method];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " command=LATT_Canonicalize runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: The LATT_Canonicalize has failed";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

get_latt_automorphism_group:=function(arg)
    local eMat, options, arith, method, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_Automorphism"), "gmp");
    method:="graph";
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.method) then
            method:=options.method;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Aut.in");
    FileO:=Filename(TmpDir, "Aut.out");
    FileE:=Filename(TmpDir, "Aut.err");
    WriteListMatrixFile(FileI, [eMat]);
    #
    eProg:=GetBinaryFilename("LATT_Automorphism");
    list_arg:=[arith, FileI, "GAP", FileO, method];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        Print(binary_failure(eProg, list_arg, status, FileE), "\n");
        return fail;
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " command=LATT_Automorphism runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        Print("get_latt_automorphism_group, no return file\n");
        return fail;
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# Reduction of a positive definite Gram matrix by LATT_Reduction. Returns the
# record rec(GramMat, Pmat, method) with Pmat * eMat * TransposedMat(Pmat)
# = GramMat. A rejected method name or a crash leaves the output file empty,
# since LATT_Reduction opens it before running, so emptiness is the failure test.
get_lattice_reduction:=function(arg)
    local eMat, method, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    method:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_Reduction"), "gmp");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Red.in");
    FileO:=Filename(TmpDir, "Red.out");
    FileE:=Filename(TmpDir, "Red.err");
    WriteMatrixFile(FileI, eMat);
    #
    eProg:=GetBinaryFilename("LATT_Reduction");
    list_arg:=[arith, method, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " method=", method, " command=LATT_Reduction runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false or Length(StringFile(FileO))=0 then
        return "program failure: LATT_Reduction has failed";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

get_fullrank_invariant_family:=function(arg)
    local eG, method, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eG:=arg[1];
    method:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_GenerateCharacteristicVectorSet"), "gmp");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Fullrank.in");
    FileO:=Filename(TmpDir, "Fullrank.out");
    FileE:=Filename(TmpDir, "Fullrank.err");
    WriteMatrixFile(FileI, eG);
    eProg:=GetBinaryFilename("LATT_GenerateCharacteristicVectorSet");
    list_arg:=[arith, method, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eG=", Length(eG), "x", Length(eG[1]), " arith=", arith, " method=", method, " command=LATT_GenerateCharacteristicVectorSet runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: LATT_GenerateCharacteristicVectorSet did not return anything";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The volume by POLY_volume; options.method is lrs (the default) or
# beneath_beyond.
get_ext_volume:=function(arg)
    local EXT, options, arith, method, print_info, TmpDir, FileI, FileO, FileE, eProg, the_volume, runtime_str, list_arg, status;
    EXT:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_volume"), "mpq_class");
    method:="lrs";
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.method) then
            method:=options.method;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, EXT);
    eProg:=GetBinaryFilename("POLY_volume");
    list_arg:=[arith, method, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " method=", method, " command=POLY_volume runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: POLY_volume should have created a file";
    fi;
    the_volume:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return the_volume;
end;

# The triangulation by POLY_triangulation; options.method is lrs (the
# default) or beneath_beyond.
get_triangulation_of_polytope:=function(arg)
    local EXT, options, arith, method, print_info, TmpDir, FileI, FileO, FileE, eProg, one_triangulation, runtime_str, list_arg, status;
    EXT:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_triangulation"), "mpq_class");
    method:="lrs";
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.method) then
            method:=options.method;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, EXT);
    eProg:=GetBinaryFilename("POLY_triangulation");
    list_arg:=[arith, method, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " method=", method, " command=POLY_triangulation runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: POLY_triangulation should have created a file";
    fi;
    one_triangulation:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return one_triangulation;
end;


get_polygen_difference:=function(arg)
    local gp1, gp2, options, arith, print_info, TmpDir, File1, File2, FileO, FileE, eProg, result, runtime_str, list_arg, status;
    gp1:=arg[1];
    gp2:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("PolyGen_Difference"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    File1:=Filename(TmpDir, "Test.in1");
    File2:=Filename(TmpDir, "Test.in2");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteListMatrixFile(File1, gp1);
    WriteListMatrixFile(File2, gp2);
    eProg:=GetBinaryFilename("PolyGen_Difference");
    list_arg:=[arith, File1, File2, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  |gp1|=", Length(gp1), " |gp2|=", Length(gp2), " arith=", arith, " command=PolyGen_Difference runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: PolyGen_Difference should have created a file";
    fi;
    result:=ReadAsFunction(FileO)();
    RemoveFile(File1);
    RemoveFile(File2);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return result;
end;

get_polygen_vertices:=function(arg)
    local gp, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, result, runtime_str, list_arg, status;
    gp:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("PolyGen_vertices"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteListMatrixFile(FileI, gp);
    eProg:=GetBinaryFilename("PolyGen_vertices");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  |gp|=", Length(gp), " arith=", arith, " command=PolyGen_vertices runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: PolyGen_vertices should have created a file";
    fi;
    result:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return result;
end;

get_polygen_info:=function(arg)
    local gp, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, result, runtime_str, list_arg, status;
    gp:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("PolyGen_Info"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteListMatrixFile(FileI, gp);
    eProg:=GetBinaryFilename("PolyGen_Info");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  |gp|=", Length(gp), " arith=", arith, " command=PolyGen_Info runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: PolyGen_Info should have created a file";
    fi;
    result:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return result;
end;

get_interior_point:=function(arg)
    local FAC, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, TheV, runtime_str, list_arg, status;
    FAC:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_GeometricallyUniqueInteriorPoint"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Interior.in");
    FileO:=Filename(TmpDir, "Interior.out");
    FileE:=Filename(TmpDir, "Interior.err");
    WriteMatrixFile(FileI, FAC);
    eProg:=GetBinaryFilename("POLY_GeometricallyUniqueInteriorPoint");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  FAC=", Length(FAC), "x", Length(FAC[1]), " arith=", arith, " command=POLY_GeometricallyUniqueInteriorPoint runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: POLY_GeometricallyUniqueInteriorPoint failed to create an output file";
    fi;
    TheV:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return TheV;
end;




get_latt_isomorphism_test:=function(arg)
    local eMat1, eMat2, options, arith, method, print_info, TmpDir, FileIn1, FileIn2, FileOut, FileErr, eProg, U, runtime_str, list_arg, status;
    eMat1:=arg[1];
    eMat2:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_Isomorphism"), "gmp");
    method:="graph";
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.method) then
            method:=options.method;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileIn1:=Filename(TmpDir, "Isom1.in");
    FileIn2:=Filename(TmpDir, "Isom2.in");
    FileOut:=Filename(TmpDir, "Aut.out");
    FileErr:=Filename(TmpDir, "Aut.err");
    WriteListMatrixFile(FileIn1, [eMat1]);
    WriteListMatrixFile(FileIn2, [eMat2]);
    #
    eProg:=GetBinaryFilename("LATT_Isomorphism");
    list_arg:=[arith, FileIn1, FileIn2, "GAP", FileOut, method];
    status:=run_binary(eProg, list_arg, FileErr);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileErr);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileErr);
        Print("  eMat1=", Length(eMat1), "x", Length(eMat1[1]), " eMat2=", Length(eMat2), "x", Length(eMat2[1]), " arith=", arith, " command=LATT_Isomorphism runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileOut)=false then
        return "program failure: LATT_Isomorphism failed to create a file";
    fi;
    U:=ReadAsFunction(FileOut)();
    RemoveFile(FileIn1);
    RemoveFile(FileIn2);
    RemoveFile(FileOut);
    RemoveFile(FileErr);
    return U;
end;



get_group_skeleton:=function(arg)
    local EXT, GRP, LevSearch, options, arith, print_info, TmpDir, FileEXT, FileGRP, FileInputNml, FileGrpOut, FileResultOut, FileE, strOut, output, eProg, GRPout, result, runtime_str, list_arg, status;
    EXT:=arg[1];
    GRP:=arg[2];
    LevSearch:=arg[3];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_FaceLatticeGen"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 4 then
        options:=arg[4];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileEXT:=Filename(TmpDir, "Test.ext");
    FileGRP:=Filename(TmpDir, "Test.grp");
    FileInputNml:=Filename(TmpDir, "Test.nml");
    FileGrpOut:=Filename(TmpDir, "Test.grp");
    FileResultOut:=Filename(TmpDir, "Test.result");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileEXT, EXT);
    WriteGroupFile(FileGRP, Length(EXT), GRP);
    #
    strOut:="&PROC\n";
    strOut:=Concatenation(strOut, " FACfile = \"", FileEXT, "\"\n");
    strOut:=Concatenation(strOut, " EXTfile = \"unset.ext\"\n");
    strOut:=Concatenation(strOut, " GRPfile = \"", FileGRP, "\"\n");
    strOut:=Concatenation(strOut, " OutFile =\"", FileResultOut, "\"\n");
    strOut:=Concatenation(strOut, " ComputeTotalNumberFaces = T\n");
    strOut:=Concatenation(strOut, " method_spann = \"LinearProgramming\"\n");
    strOut:=Concatenation(strOut, " method_final = \"all\"\n");
    strOut:=Concatenation(strOut, " Arithmetic = \"", arith, "\"\n");
    strOut:=Concatenation(strOut, " LevSearch = ", String(LevSearch), "\n");
    strOut:=Concatenation(strOut, "/\n");
    strOut:=Concatenation(strOut, "\n");
    strOut:=Concatenation(strOut, "&GROUP\n");
    strOut:=Concatenation(strOut, " ComputeAutGroup = T\n");
    strOut:=Concatenation(strOut, " OutFormat = \"GAP\"\n");
    strOut:=Concatenation(strOut, " FileGroup = \"", FileGrpOut, "\"\n");
    strOut:=Concatenation(strOut, "/\n");
    #
    WriteStringFile(FileInputNml, strOut);
    #
    eProg:=GetBinaryFilename("POLY_FaceLatticeGen");
    list_arg:=[FileInputNml];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " LevSearch=", LevSearch, " command=POLY_FaceLatticeGen runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileGrpOut)=false then
        return "program failure: POLY_FaceLatticeGen failed to create the group file";
    fi;
    if IsExistingFile(FileResultOut)=false then
        return "program failure: POLY_FaceLatticeGen failed to create the result file";
    fi;
    GRPout:=ReadAsFunction(FileGrpOut)();
    result:=ReadAsFunction(FileResultOut)();
    RemoveFile(FileEXT);
    RemoveFile(FileGRP);
    RemoveFile(FileInputNml);
    RemoveFile(FileGrpOut);
    RemoveFile(FileResultOut);
    RemoveFile(FileE);
    return [GRPout, result];
end;


sample_facet_polytope:=function(arg)
    local EXT, method, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, result, runtime_str, list_arg, status;
    EXT:=arg[1];
    method:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_sampling_facets"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, EXT);
    #
    eProg:=GetBinaryFilename("POLY_sampling_facets");
    list_arg:=[arith, method, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " method=", method, " command=POLY_sampling_facets runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: POLY_sampling_facets failed to create the output";
    fi;
    result:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return result;
end;


test_matrix_group_finiteness:=function(arg)
    local GRPmatr, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    GRPmatr:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("GRP_TestFiniteness"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Finiteness_test.input");
    FileO:=Filename(TmpDir, "Finiteness_test.result");
    FileE:=Filename(TmpDir, "Finiteness_test.err");
    WriteListMatrixFile(FileI, GRPmatr);
    #
    eProg:=GetBinaryFilename("GRP_TestFiniteness");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    #
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  |GRPmatr|=", Length(GRPmatr), " arith=", arith, " command=GRP_TestFiniteness runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GRP_TestFiniteness failed to create the output";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;



get_integral_interior_point:=function(arg)
    local FAC, method, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, EXTint, runtime_str, list_arg, status;
    FAC:=arg[1];
    method:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_IntegralPoints"), "gmp");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.fac");
    FileO:=Filename(TmpDir, "Test.vertint");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, FAC);
    eProg:=GetBinaryFilename("POLY_IntegralPoints");
    list_arg:=[arith, method, FileI, "CPP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  FAC=", Length(FAC), "x", Length(FAC[1]), " arith=", arith, " method=", method, " command=POLY_IntegralPoints runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: POLY_IntegralPoints failed to create the file";
    fi;
    EXTint:=ReadMatrixFile(FileO);
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return EXTint;
end;

get_dual_desc_kernel:=function(arg)
    local choice, EXT, method, options, arith, input, print_info, TmpDir, FileI, FileO, FileE, eProg, FAC, runtime_str, list_arg, status;
    choice:=arg[1];
    EXT:=arg[2];
    method:=arg[3];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_dual_description"), "mpq_class");
    # "general": any rows; "vertices": the rows are distinct extreme rays.
    input:="general";
    print_info:=false;
    if Length(arg) >= 4 then
        options:=arg[4];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.input) then
            input:=options.input;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, EXT);
    eProg:=GetBinaryFilename("POLY_dual_description");
    list_arg:=[arith, method, input, choice, FileI, FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " command=", method, " runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        RemoveFile(FileI);
        RemoveFile(FileE);
        return "program failure: POLY_dual_description failed to create the file";
    fi;
    FAC:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return FAC;
end;

get_dual_desc:=function(arg)
    return CallFuncList(get_dual_desc_kernel, Concatenation(["GAP"], arg));
end;

get_dual_desc_incidence:=function(arg)
    return CallFuncList(get_dual_desc_kernel, Concatenation(["GAPincidence"], arg));
end;


# Run POLY_cdd_skeletons (cdd::DualDescriptionAdjacencies).
# Returns rec(FAC, nbVertSkel, SkelEdges, nbVertRidge, RidgeEdges) on
# success, or a string starting with "program failure: ..." on error.
get_cdd_skeletons:=function(arg)
    local EXT, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, eRec, runtime_str, list_arg, status;
    EXT:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_cdd_skeletons"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, EXT);
    eProg:=GetBinaryFilename("POLY_cdd_skeletons");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT=", Length(EXT), "x", Length(EXT[1]), " arith=", arith, " command=POLY_cdd_skeletons runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        RemoveFile(FileI);
        RemoveFile(FileE);
        return "program failure: POLY_cdd_skeletons did not create the output";
    fi;
    eRec:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return eRec;
end;


# Run POLY_LinearDetermineByInequalities.  Given an H-representation
# matrix FAC, returns a matrix whose rows span the affine span of the
# polytope (so a 4x4 identity when the polytope is full-dimensional in
# 4 columns, fewer rows when the system has implicit linearities).
# Returns a string starting with "program failure: ..." on error.
get_linear_determine_by_inequalities:=function(arg)
    local FAC, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, Mat, runtime_str, list_arg, status;
    FAC:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_LinearDetermineByInequalities"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, FAC);
    eProg:=GetBinaryFilename("POLY_LinearDetermineByInequalities");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  FAC=", Length(FAC), "x", Length(FAC[1]), " arith=", arith, " command=POLY_LinearDetermineByInequalities runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        RemoveFile(FileI);
        RemoveFile(FileE);
        return Concatenation("program failure: ",
                             "POLY_LinearDetermineByInequalities ",
                             "did not create the output");
    fi;
    Mat:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return Mat;
end;

# Whether the convex hulls of the rows of EXT1 and EXT2 (points with first
# coordinate 1) are disjoint, by POLY_check_empty_intersection: true or
# false, or a string in case of failure.
check_empty_intersection:=function(arg)
    local EXT1, EXT2, options, arith, print_info, TmpDir, File1, File2, FileO, FileE, eProg, result, runtime_str, list_arg, status;
    EXT1:=arg[1];
    EXT2:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_check_empty_intersection"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    File1:=Filename(TmpDir, "Test1.in");
    File2:=Filename(TmpDir, "Test2.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(File1, EXT1);
    WriteMatrixFile(File2, EXT2);
    eProg:=GetBinaryFilename("POLY_check_empty_intersection");
    list_arg:=[arith, File1, File2, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  EXT1=", Length(EXT1), "x", Length(EXT1[1]), " EXT2=", Length(EXT2), "x", Length(EXT2[1]), " arith=", arith, " command=POLY_check_empty_intersection runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        RemoveFile(File1);
        RemoveFile(File2);
        RemoveFile(FileE);
        return "program failure: POLY_check_empty_intersection did not create the output";
    fi;
    result:=ReadAsFunction(FileO)();
    RemoveFile(File1);
    RemoveFile(File2);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return result;
end;


# Solve the linear program: minimize ineq[1] + Sum_j ineq[j+1] x_j over
# { x : FAC[i][1] + Sum_j FAC[i][j+1] x_j >= 0 }.
# Returns a record with OptimalValue and, depending on the outcome:
# --- Optimal: primal_solution, dual_solution and face (the tight rows);
# --- Infeasible: only dual_solution (a Farkas certificate);
# --- Unbounded: only primal_solution (an unbounded ray).
get_linear_programming:=function(arg)
    local FAC, ineq, options, arith, print_info, TmpDir, FileFAC, FileIneq, FileO, FileE, output, eProg, TheLP, runtime_str, list_arg, status;
    FAC:=arg[1];
    ineq:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("POLY_cdd_LinearProgramming"), "mpq_class");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileFAC:=Filename(TmpDir, "Test.fac");
    FileIneq:=Filename(TmpDir, "Test.ineq");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileFAC, FAC);
    output:=OutputTextFile(FileIneq, true);
    SetPrintFormattingStatus(output, false);
    WriteVector(output, ineq);
    CloseStream(output);
    eProg:=GetBinaryFilename("POLY_cdd_LinearProgramming");
    list_arg:=[arith, FileFAC, FileIneq, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  FAC=", Length(FAC), "x", Length(FAC[1]), " arith=", arith, " command=POLY_cdd_LinearProgramming runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        RemoveFile(FileFAC);
        RemoveFile(FileIneq);
        RemoveFile(FileE);
        return Concatenation("program failure: ",
                             "POLY_cdd_LinearProgramming ",
                             "did not create the output");
    fi;
    TheLP:=ReadAsFunction(FileO)();
    RemoveFile(FileFAC);
    RemoveFile(FileIneq);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return TheLP;
end;


test_shortest_realizability:=function(arg)
    local SHV, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, eRec, runtime_str, list_arg, status;
    SHV:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("SHORT_TestRealizability"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    #
    WriteMatrixFile(FileI, SHV);
    eProg:=GetBinaryFilename("SHORT_TestRealizability");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  SHV=", Length(SHV), "x", Length(SHV[1]), " arith=", arith, " command=SHORT_TestRealizability runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: SHORT_TestRealizability did not return a file";
    fi;
    #
    eRec:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return eRec;
end;


quadratic_form_isotropic_test_generic:=function(arg)
    local eProg, mat, options, arith, print_info, TmpDir, FileI, FileO, FileE, U, runtime_str, list_arg, status;
    eProg:=arg[1];
    mat:=arg[2];
    arith:=DefaultArithmetic(eProg, "mpq_class");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    RemoveFileIfExist(FileI);
    RemoveFileIfExist(FileO);
    RemoveFileIfExist(FileE);
    #
    WriteMatrixFile(FileI, mat);
    #
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  mat=", Length(mat), "x", Length(mat[1]), " arith=", arith, " command=", eProg, " runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: Isotropic program errors";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

quadratic_form_is_isotropic:=function(arg)
    local mat, eProg, result;
    mat:=arg[1];
    eProg:=GetBinaryFilename("LATT_TestIsotropic");
    result:=CallFuncList(quadratic_form_isotropic_test_generic, Concatenation([eProg], arg));
    if is_error(result) then
        return result;
    fi;
    return result.has_isotropic;
end;


quadratic_form_isotropic_vector:=function(arg)
    local mat, eProg, result;
    mat:=arg[1];
    eProg:=GetBinaryFilename("LATT_FindIsotropic");
    result:=CallFuncList(quadratic_form_isotropic_test_generic, Concatenation([eProg], arg));
    if is_error(result) then
        return result;
    fi;
    if result.has_isotropic then
        return result.V;
    else
        return fail;
    fi;
end;

get_lattice_covering:=function(arg)
    local eMat, options, arith, print_info, TmpDir, FileI, FileN, FileO, FileE, output, strOut, eProg, U, UseMpi, runtime_str, list_arg, status;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_SerialComputeDelaunay"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "DelaunayEnum.in");
    FileN:=Filename(TmpDir, "DelaunayEnum.nml");
    FileO:=Filename(TmpDir, "DelaunayEnum.out");
    FileE:=Filename(TmpDir, "DelaunayEnum.err");
    #
    WriteMatrixFile(FileI, eMat);
    Print("TestEnumeration, FileIn created\n");
    #
    UseMpi:=false;
    if UseMpi then
        strOut:="&DATA\n";
        strOut:=Concatenation(strOut, " arithmetic = \"gmp\"\n");
        strOut:=Concatenation(strOut, " GRAMfile = \"", FileI, "\"\n");
        strOut:=Concatenation(strOut, " SVRfile = \"unset\"\n");
        strOut:=Concatenation(strOut, " OutFormat = \"GAP\"\n");
        strOut:=Concatenation(strOut, " OutFile = \"", FileO, "\"\n");
        strOut:=Concatenation(strOut, " max_runtime_second = 10800\n");
        strOut:=Concatenation(strOut, "/\n");
        strOut:=Concatenation(strOut, "\n");
        strOut:=Concatenation(strOut, "&STORAGE\n");
        strOut:=Concatenation(strOut, " Saving = F\n");
        strOut:=Concatenation(strOut, " Prefix = \"DATA/\"\n");
        strOut:=Concatenation(strOut, "/\n");
        #
        WriteStringFile(FileN, strOut);
        Print("TestEnumeration, FileNml created\n");
        #
        eProg:=GetBinaryFilename("LATT_MPI_ComputeDelaunay");
    else
        strOut:="&SYSTEM\n";
        strOut:=Concatenation(strOut, " OutFormat = \"GAP_Covering\"\n");
        strOut:=Concatenation(strOut, " OutFile = \"", FileO, "\"\n");
        strOut:=Concatenation(strOut, " max_runtime_second = 0\n");
        strOut:=Concatenation(strOut, " Saving = F\n");
        strOut:=Concatenation(strOut, "/\n");
        strOut:=Concatenation(strOut, "\n");
        strOut:=Concatenation(strOut, "&DATA\n");
        strOut:=Concatenation(strOut, " arithmetic = \"", arith, "\"\n");
        strOut:=Concatenation(strOut, " GRAMfile = \"", FileI, "\"\n");
        strOut:=Concatenation(strOut, " SVRfile = \"unset\"\n");
        strOut:=Concatenation(strOut, " CacheFile = \"none\"\n");
        strOut:=Concatenation(strOut, "/\n");
        strOut:=Concatenation(strOut, "\n");
        strOut:=Concatenation(strOut, "&QUERIES\n");
        strOut:=Concatenation(strOut, " FileQuantization = \"null\"\n");
        strOut:=Concatenation(strOut, "/\n");
        #
        WriteStringFile(FileN, strOut);
        Print("TestEnumeration, FileNml created\n");
        #
        eProg:=GetBinaryFilename("LATT_SerialComputeDelaunay");
    fi;
    list_arg:=[FileN];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " command=LATT_SerialComputeDelaunay runtime=", runtime_str, "\n");
    fi;
    #
    if IsExistingFile(FileO)=false then
        Print("The output file is not existing. That qualifies as a fail\n");
        return "program failure: get gap covering";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

get_robust_lattice_covering_density:=function(arg)
    local eMat, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, the_result, runtime_str;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("Robust_ExactRobustCoveringDensity"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "RobustEnum.in");
    FileO:=Filename(TmpDir, "RobustEnum.out");
    FileE:=Filename(TmpDir, "RobustEnum.err");
    #
    WriteMatrixFile(FileI, eMat);
    Print("TestEnumeration, FileIn created\n");

    eProg:=GetBinaryFilename("Robust_ExactRobustCoveringDensity");
    run_binary_checked(eProg, [arith, FileI, "GAP", FileO], FileE);
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " command=Robust_ExactRobustCoveringDensity runtime=", runtime_str, "\n");
    fi;
    the_result:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return the_result;
end;


find_positive_vectors:=function(arg)
    local M, CritNorm, StrictIneq, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, V, runtime_str, list_arg, status;
    M:=arg[1];
    CritNorm:=arg[2];
    StrictIneq:=arg[3];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_FindPositiveVector"), "gmp");
    print_info:=false;
    if Length(arg) >= 4 then
        options:=arg[4];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    #
    WriteMatrixFile(FileI, M);
    #
    eProg:=GetBinaryFilename("LATT_FindPositiveVector");
    list_arg:=[arith, FileI, String(CritNorm), String(StrictIneq), "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  M=", Length(M), "x", Length(M[1]), " arith=", arith, " CritNorm=", CritNorm, " command=LATT_FindPositiveVector runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: LATT_FindPositiveVector did not return anything, likely crash";
    fi;
    V:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return V;
end;


get_orbit_shortest:=function(arg)
    local eG, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eG:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_ComputeShortestOrbits"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, eG);
    #
    eProg:=GetBinaryFilename("LATT_ComputeShortestOrbits");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eG=", Length(eG), "x", Length(eG[1]), " arith=", arith, " command=LATT_ComputeShortestOrbits runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: LATT_ComputeShortestOrbits did not return anything, likely crash";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The minimum and the minimal vectors of a positive definite Gram matrix by
# the certified Gauss sieve of LATT_ShvecSieve. Returns rec(min, SHV) with the
# rows of SHV in pairs v, -v, or a string on a program failure.
get_shvec_sieve:=function(arg)
    local eMat, options, arith, TmpDir, FileI, FileO, FileE, eProg, U, list_arg, status;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_ShvecSieve"), "gmp");
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Sieve.in");
    FileO:=Filename(TmpDir, "Sieve.out");
    FileE:=Filename(TmpDir, "Sieve.err");
    WriteMatrixFile(FileI, eMat);
    eProg:=GetBinaryFilename("LATT_ShvecSieve");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: LATT_ShvecSieve failed to create a file";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;







INDEF_FORM_Stabilizer:=function(arg)
    local eGram, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eGram:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("INDEF_FORM_AutomorphismGroup"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=GetFreeFile("Err_indef_form_autom_");
    WriteMatrixFile(FileI, eGram);
    eProg:=GetBinaryFilename("INDEF_FORM_AutomorphismGroup");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eGram=", Length(eGram), "x", Length(eGram[1]), " arith=", arith, " command=INDEF_FORM_AutomorphismGroup runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: INDEF_FORM_Stabilizer did not return anything, likely crash";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return Group(U);
end;

INDEF_FORM_TestEquivalence:=function(arg)
    local eGram1, eGram2, options, arith, print_info, TmpDir, eProg, FileM1, FileM2, FileO, FileE, U, runtime_str, list_arg, status;
    eGram1:=arg[1];
    eGram2:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("INDEF_FORM_TestEquivalence"), "gmp");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileM1:=Filename(TmpDir, "Mat1.in");
    FileM2:=Filename(TmpDir, "Mat2.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileM1, eGram1);
    WriteMatrixFile(FileM2, eGram2);
    eProg:=GetBinaryFilename("INDEF_FORM_TestEquivalence");
    list_arg:=[arith, FileM1, FileM2, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eGram1=", Length(eGram1), "x", Length(eGram1[1]), " eGram2=", Length(eGram2), "x", Length(eGram2[1]), " arith=", arith, " command=INDEF_FORM_TestEquivalence runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: Nothing returned by INDEF_FORM_TestEquivalence, maybe a crash";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileM1);
    RemoveFile(FileM2);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;


INDEF_FORM_GetOrbitRepresentative:=function(arg)
    local eGram, Xnorm, options, arith, print_info, TmpDir, eProg, FileM, FileO, FileE, U, runtime_str, list_arg, status;
    eGram:=arg[1];
    Xnorm:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("INDEF_FORM_GetOrbitRepresentative"), "gmp");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileM:=Filename(TmpDir, "Mat.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileM, eGram);
    eProg:=GetBinaryFilename("INDEF_FORM_GetOrbitRepresentative");
    list_arg:=[arith, FileM, String(Xnorm), "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eGram=", Length(eGram), "x", Length(eGram[1]), " arith=", arith, " Xnorm=", Xnorm, " command=INDEF_FORM_GetOrbitRepresentative runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: Nothing returned by INDEF_FORM_GetOrbitRepresentative, likely crash or something";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileM);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

INDEF_FORM_GetOrbitIsotropic:=function(arg)
    local eGram, kDim, choice, options, arith, print_info, TmpDir, eProg, FileM, FileO, FileE, U, runtime_str, list_arg, status;
    eGram:=arg[1];
    kDim:=arg[2];
    choice:=arg[3];
    arith:=DefaultArithmetic(GetBinaryFilename("INDEF_FORM_GetOrbit_IsotropicKplane"), "gmp");
    print_info:=false;
    if Length(arg) >= 4 then
        options:=arg[4];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileM:=Filename(TmpDir, "Mat.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileM, eGram);
    eProg:=GetBinaryFilename("INDEF_FORM_GetOrbit_IsotropicKplane");
    list_arg:=[arith, FileM, String(kDim), choice, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eGram=", Length(eGram), "x", Length(eGram[1]), " arith=", arith, " kDim=", kDim, " choice=", choice, " command=INDEF_FORM_GetOrbit_IsotropicKplane runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: Nothing returned by INDEF_FORM_GetOrbitIsotropic, likely crash or something";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileM);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;





GetReflectivityInformation:=function(arg)
    local LorMat, options, print_info, arith, n, TmpDir, FileI, FileN, FileO, FileE, strOut, eProg, U, runtime_str, list_arg, status;
    LorMat:=arg[1];
    print_info:=false;
    arith:=DefaultArithmetic(GetBinaryFilename("LORENTZ_FundDomain_AllcockEdgewalk"), "gmp");
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
    fi;
    n:=Length(LorMat);
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileN:=Filename(TmpDir, "Test.nml");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    #
    WriteMatrixFile(FileI, LorMat);
    #
    strOut:="&PROC\n";
    strOut:=Concatenation(strOut, " FileLorMat = \"", FileI, "\"\n");
    strOut:=Concatenation(strOut, " OptionInitialVertex = \"isotropic_vinberg\"\n");
    strOut:=Concatenation(strOut, " OutFormat = \"GAP\"\n");
    strOut:=Concatenation(strOut, " FileOut = \"", FileO, "\"\n");
    strOut:=Concatenation(strOut, " OptionNorms = \"all\"\n");
    strOut:=Concatenation(strOut, " EarlyTerminationIfNotReflective = T\n");
    strOut:=Concatenation(strOut, " ComputeAllSimpleRoots = T\n");
    strOut:=Concatenation(strOut, " Arithmetic = \"", arith, "\"\n");
    strOut:=Concatenation(strOut, "/\n");
    #
    WriteStringFile(FileN, strOut);
    #
    eProg:=GetBinaryFilename("LORENTZ_FundDomain_AllcockEdgewalk");
    list_arg:=[FileN];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  LorMat=", Length(LorMat), "x", Length(LorMat[1]), " command=LORENTZ_FundDomain_AllcockEdgewalk runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
#        Print(NullMat(5));
        return "program failure: Nothing returned by LORENTZ_FundDomain_AllcockEdgewalk, likely crash or something";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;



# IsStronglySemiEutactic reports on stderr only, so the result is
# recovered by reading the log. The returned record has the fields
# min, n_shv, n_node, resolved, is_sse and, when a certificate was
# found, mu, siz and subset (row indices in the shortest vector
# matrix used by the program).
# Enumeration of the x in {0,1}^n with A x = b. The solutions are read
# from the GAP formatted output file, the statistics from the log. The
# returned record has the fields solutions, n_solution, n_node and
# resolved, the last one being false when the node budget was hit, in
# which case the list of solutions is possibly incomplete.
get_zero_one_solutions:=function(arg)
    local A, b, options, arith, max_node, lp_max_depth, print_info, TmpDir, FileA, FileB, FileO, FileE, eProg, U, lines, line, rest, LStr, is_normal, runtime_str, list_arg, status;
    A:=arg[1];
    b:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_ZeroOneSolutions"), "gmp");
    max_node:=0;
    lp_max_depth:=fail;
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.max_node) then
            max_node:=options.max_node;
        fi;
        if IsBound(options.lp_max_depth) then
            lp_max_depth:=options.lp_max_depth;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileA:=Filename(TmpDir, "Test.matrix");
    FileB:=Filename(TmpDir, "Test.rhs");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileA, A);
    WriteVectorFile(FileB, b);
    eProg:=GetBinaryFilename("LATT_ZeroOneSolutions");
    list_arg:=[arith, FileA, FileB, "GAP", FileO];
    if max_node > 0 or lp_max_depth <> fail then
        # The two are positional, so a budget has to be passed along
        # with the depth. The default stands for "no budget".
        if max_node = 0 then
            max_node:=1000000000000;
        fi;
        Add(list_arg, String(max_node));
        if lp_max_depth <> fail then
            Add(list_arg, String(lp_max_depth));
        fi;
    fi;
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  A=", Length(A), "x", Length(A[1]), " arith=", arith, " command=LATT_ZeroOneSolutions runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: LATT_ZeroOneSolutions did not return anything, likely crash";
    fi;
    U:=rec(solutions:=ReadAsFunction(FileO)(), n_node:=fail, n_solution:=fail, resolved:=fail);
    is_normal:=false;
    lines:=ReadTextFile(FileE);
    for line in lines
    do
        if starts_with(line, "n_node=")<>fail then
            LStr:=SplitString(line, " ");
            U.n_node:=Int(starts_with(LStr[1], "n_node="));
            U.n_solution:=Int(starts_with(LStr[2], "n_solution="));
        fi;
        if starts_with(line, "The enumeration is UNRESOLVED")<>fail then
            U.resolved:=false;
        fi;
        if starts_with(line, "The enumeration is complete")<>fail then
            U.resolved:=true;
        fi;
        if starts_with(line, "Normal termination of LATT_ZeroOneSolutions")<>fail then
            is_normal:=true;
        fi;
    od;
    RemoveFile(FileA);
    RemoveFile(FileB);
    RemoveFile(FileO);
    RemoveFile(FileE);
    if is_normal=false then
        return "program failure: LATT_ZeroOneSolutions did not terminate normally";
    fi;
    if U.resolved=fail then
        return "program failure: LATT_ZeroOneSolutions did not report a conclusion";
    fi;
    return U;
end;


# The same enumeration, by the pruned lattice search of
# MILP_ZeroOneLattice rather than by the branch and bound. The
# solutions are read from the output file, one line of characters 0
# and 1 per solution, the statistics from the log. The returned record
# has the fields solutions, n_solution, n_node and resolved.
get_zero_one_lattice_solutions:=function(arg)
    local A, b, options, max_node, print_info, TmpDir, FileA, FileB, FileO, FileE, eProg, U, line, LStr, sol, is_normal, runtime_str, list_arg, status;
    A:=arg[1];
    b:=arg[2];
    max_node:=0;
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.max_node) then
            max_node:=options.max_node;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileA:=Filename(TmpDir, "Test.matrix");
    FileB:=Filename(TmpDir, "Test.rhs");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileA, A);
    WriteVectorFile(FileB, b);
    eProg:=GetBinaryFilename("MILP_ZeroOneLattice");
    list_arg:=[FileA, FileB, "solve", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  A=", Length(A), "x", Length(A[1]), " command=MILP_ZeroOneLattice runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: MILP_ZeroOneLattice did not return anything, likely crash";
    fi;
    U:=rec(solutions:=[], n_node:=fail, n_solution:=fail, resolved:=true);
    for line in ReadTextFile(FileO)
    do
        if Length(line) > 0 then
            sol:=List([1..Length(line)], i->Int(line{[i]}));
            Add(U.solutions, sol);
        fi;
    od;
    is_normal:=false;
    for line in ReadTextFile(FileE)
    do
        if starts_with(line, "n_node=")<>fail then
            LStr:=SplitString(line, " ");
            U.n_node:=Int(starts_with(LStr[1], "n_node="));
            U.n_solution:=Int(starts_with(LStr[2], "n_solution="));
        fi;
        if starts_with(line, "The enumeration is UNRESOLVED")<>fail then
            U.resolved:=false;
        fi;
        if starts_with(line, "Normal termination of MILP_ZeroOneLattice")<>fail then
            is_normal:=true;
        fi;
    od;
    RemoveFile(FileA);
    RemoveFile(FileB);
    RemoveFile(FileO);
    RemoveFile(FileE);
    if is_normal=false then
        return "program failure: MILP_ZeroOneLattice did not terminate normally";
    fi;
    if U.n_node=fail then
        return "program failure: MILP_ZeroOneLattice did not report its statistics";
    fi;
    return U;
end;


# G_mat, the group of the permutations of the columns of A for which
# some permutation of the rows leaves A and b unchanged. ColColour is
# optional and asks for the subgroup preserving a colouring of the
# columns, a partial assignment for instance. The returned record has
# the group itself and the order the program reported, which GAP
# recomputing gives a cross-check.
get_system_symmetry:=function(arg)
    local A, b, options, ColColour, print_info, TmpDir, FileA, FileB, FileC, FileO, FileE, eProg, U, line, is_normal, size_reported, runtime_str, list_arg, status;
    A:=arg[1];
    b:=arg[2];
    ColColour:=fail;
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.ColColour) then
            ColColour:=options.ColColour;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileA:=Filename(TmpDir, "Test.matrix");
    FileB:=Filename(TmpDir, "Test.rhs");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileA, A);
    WriteVectorFile(FileB, b);
    FileC:="none";
    if ColColour <> fail then
        FileC:=Filename(TmpDir, "Test.colour");
        WriteVectorFile(FileC, ColColour);
    fi;
    eProg:=GetBinaryFilename("MILP_SystemSymmetry");
    list_arg:=[FileA, FileB, FileC, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  A=", Length(A), "x", Length(A[1]), " command=MILP_SystemSymmetry runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: MILP_SystemSymmetry did not return anything, likely crash";
    fi;
    size_reported:=fail;
    is_normal:=false;
    for line in ReadTextFile(FileE)
    do
        if starts_with(line, "|G_mat|=")<>fail then
            size_reported:=Int(starts_with(line, "|G_mat|="));
        fi;
        if starts_with(line, "Normal termination of MILP_SystemSymmetry")<>fail then
            is_normal:=true;
        fi;
    od;
    U:=rec(group:=ReadAsFunction(FileO)(), size_reported:=size_reported);
    RemoveFile(FileA);
    RemoveFile(FileB);
    RemoveFile(FileO);
    RemoveFile(FileE);
    if is_normal=false then
        return "program failure: MILP_SystemSymmetry did not terminate normally";
    fi;
    return U;
end;

# G_aff, the group of the permutations of the coordinates preserving
# the affine subspace {x : A x = b}. It contains G_mat, and unlike it
# does not depend on the rows that were written down.
get_affine_symmetry:=function(arg)
    local A, b, options, print_info, TmpDir, FileA, FileB, FileO, FileE, eProg, U, line, is_normal, size_reported, runtime_str, list_arg, status;
    A:=arg[1];
    b:=arg[2];
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileA:=Filename(TmpDir, "Test.matrix");
    FileB:=Filename(TmpDir, "Test.rhs");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileA, A);
    WriteVectorFile(FileB, b);
    eProg:=GetBinaryFilename("MILP_AffineSymmetry");
    list_arg:=[FileA, FileB, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  A=", Length(A), "x", Length(A[1]), " command=MILP_AffineSymmetry runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: MILP_AffineSymmetry did not return anything, likely crash";
    fi;
    size_reported:=fail;
    is_normal:=false;
    for line in ReadTextFile(FileE)
    do
        if starts_with(line, "|G_aff|=")<>fail then
            size_reported:=Int(starts_with(line, "|G_aff|="));
        fi;
        if starts_with(line, "Normal termination of MILP_AffineSymmetry")<>fail then
            is_normal:=true;
        fi;
    od;
    U:=rec(group:=ReadAsFunction(FileO)(), size_reported:=size_reported);
    RemoveFile(FileA);
    RemoveFile(FileB);
    RemoveFile(FileO);
    RemoveFile(FileE);
    if is_normal=false then
        return "program failure: MILP_AffineSymmetry did not terminate normally";
    fi;
    return U;
end;


test_strongly_semi_eutactic:=function(arg)
    local GramMat, options, arith, max_node, print_info, TmpDir, FileI, FileE, eProg, lines, line, rest, LStr, U, is_normal, runtime_str, list_arg, status;
    GramMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("IsStronglySemiEutactic"), "gmp");
    max_node:=0;
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.max_node) then
            max_node:=options.max_node;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, GramMat);
    eProg:=GetBinaryFilename("IsStronglySemiEutactic");
    list_arg:=[arith, FileI];
    if max_node > 0 then
        Add(list_arg, String(max_node));
    fi;
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  n=", Length(GramMat), " arith=", arith, " command=IsStronglySemiEutactic runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileE)=false then
        return "program failure: IsStronglySemiEutactic did not write any log";
    fi;
    U:=rec(min:=fail, n_shv:=fail, n_node:=fail, resolved:=fail, is_sse:=fail);
    is_normal:=false;
    lines:=ReadTextFile(FileE);
    for line in lines
    do
        if starts_with(line, "min=")<>fail then
            LStr:=SplitString(line, " ");
            U.min:=Rat(starts_with(LStr[1], "min="));
            U.n_shv:=Int(starts_with(LStr[2], "|SHV|="));
        fi;
        rest:=starts_with(line, "n_node=");
        if rest<>fail then
            U.n_node:=Int(rest);
        fi;
        if starts_with(line, "The determination is UNRESOLVED")<>fail then
            U.resolved:=false;
        fi;
        if starts_with(line, "The matrix is not strongly semi-eutactic")<>fail then
            U.resolved:=true;
            U.is_sse:=false;
        elif starts_with(line, "The matrix is strongly semi-eutactic")<>fail then
            U.resolved:=true;
            U.is_sse:=true;
        fi;
        if starts_with(line, "mu=")<>fail then
            LStr:=SplitString(line, " ");
            U.mu:=Rat(starts_with(LStr[1], "mu="));
            U.siz:=Int(starts_with(LStr[2], "|S|="));
        fi;
        rest:=starts_with(line, "S={");
        if rest<>fail then
            U.subset:=List(Filtered(SplitString(rest{[1..Length(rest)-1]}, ","), x->Length(x)>0), Int);
        fi;
        if starts_with(line, "Normal termination of the program")<>fail then
            is_normal:=true;
        fi;
    od;
    RemoveFile(FileI);
    RemoveFile(FileE);
    if is_normal=false then
        return "program failure: IsStronglySemiEutactic did not terminate normally";
    fi;
    if U.resolved=fail then
        return "program failure: IsStronglySemiEutactic did not report any conclusion";
    fi;
    return U;
end;


test_copositivity:=function(arg)
    local eMat, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("CP_TestCopositivity"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, eMat);
    #
    eProg:=GetBinaryFilename("CP_TestCopositivity");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " command=CP_TestCopositivity runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: CP_TestCopositivity did not return anything";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

test_complete_positivity:=function(arg)
    local eMat, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("CP_TestCompletePositivity"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, eMat);
    #
    eProg:=GetBinaryFilename("CP_TestCompletePositivity");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " command=CP_TestCompletePositivity runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: CP_TestCompletePositivity did not return anything";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

test_strict_copositivity:=function(arg)
    local eMat, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("CP_TestStrictCopositivity"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, eMat);
    #
    eProg:=GetBinaryFilename("CP_TestStrictCopositivity");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " command=CP_TestStrictCopositivity runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: CP_TestStrictCopositivity did not return anything";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The (strict) copositivity of eMat on the cone of the rays EXT, with a group
# GRP of permutations of the rays (see CP_ConeTestCopositivity).
# mode is "copositive" or "strict"; options.min_split sets MinSplitGroupSize.
cone_test_copositivity:=function(arg)
    local eMat, EXT, GRP, mode, options, arith, print_info, min_split, TmpDir, FileM, FileEXT, FileGRP, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    EXT:=arg[2];
    GRP:=arg[3];
    mode:=arg[4];
    arith:=DefaultArithmetic(GetBinaryFilename("CP_ConeTestCopositivity"), "gmp");
    print_info:=false;
    min_split:=2;
    if Length(arg) >= 5 then
        options:=arg[5];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
        if IsBound(options.min_split) then
            min_split:=options.min_split;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileM:=Filename(TmpDir, "Test.mat");
    FileEXT:=Filename(TmpDir, "Test.ext");
    FileGRP:=Filename(TmpDir, "Test.grp");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileM, eMat);
    WriteMatrixFile(FileEXT, EXT);
    WriteGroupFile(FileGRP, Length(EXT), GRP);
    #
    eProg:=GetBinaryFilename("CP_ConeTestCopositivity");
    list_arg:=[arith, mode, FileM, FileEXT, FileGRP, "GAP", FileO, String(min_split)];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  n=", Length(eMat), " |EXT|=", Length(EXT), " arith=", arith, " command=CP_ConeTestCopositivity runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: CP_ConeTestCopositivity did not return anything";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileM);
    RemoveFile(FileEXT);
    RemoveFile(FileGRP);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The orbits under GRP of the integral vectors x != 0 of the cone of the rays
# EXT with eMat[x] <= MaxNorm (see CP_ConeShortVectorOrbits).
# options.min_split sets MinSplitGroupSize.
cone_short_vector_orbits:=function(arg)
    local eMat, EXT, GRP, MaxNorm, options, arith, print_info, min_split, TmpDir, FileM, FileEXT, FileGRP, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    EXT:=arg[2];
    GRP:=arg[3];
    MaxNorm:=arg[4];
    arith:=DefaultArithmetic(GetBinaryFilename("CP_ConeShortVectorOrbits"), "gmp");
    print_info:=false;
    min_split:=2;
    if Length(arg) >= 5 then
        options:=arg[5];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
        if IsBound(options.min_split) then
            min_split:=options.min_split;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileM:=Filename(TmpDir, "Test.mat");
    FileEXT:=Filename(TmpDir, "Test.ext");
    FileGRP:=Filename(TmpDir, "Test.grp");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileM, eMat);
    WriteMatrixFile(FileEXT, EXT);
    WriteGroupFile(FileGRP, Length(EXT), GRP);
    #
    eProg:=GetBinaryFilename("CP_ConeShortVectorOrbits");
    list_arg:=[arith, FileM, FileEXT, FileGRP, String(MaxNorm), "GAP", FileO, String(min_split)];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  n=", Length(eMat), " |EXT|=", Length(EXT), " arith=", arith, " command=CP_ConeShortVectorOrbits runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: CP_ConeShortVectorOrbits did not return anything";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileM);
    RemoveFile(FileEXT);
    RemoveFile(FileGRP);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

copositive_minimum:=function(arg)
    local eMat, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("CP_CopositiveMin"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, eMat);
    #
    eProg:=GetBinaryFilename("CP_CopositiveMin");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " command=CP_CopositiveMin runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: CP_CopositiveMin did not return anything";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;



copositive_minimal_zeros:=function(arg)
    local eMat, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    eMat:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("CP_CopositiveZeros"), "gmp");
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteMatrixFile(FileI, eMat);
    #
    eProg:=GetBinaryFilename("CP_CopositiveZeros");
    list_arg:=[arith, FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  eMat=", Length(eMat), "x", Length(eMat[1]), " arith=", arith, " command=CP_CopositiveZeros runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: CP_CopositiveZeros did not return anything";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;



get_matrix_group_mod_information:=function(arg)
    local ListGen, p_val, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    ListGen:=arg[1];
    p_val:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_ResolveModAction"), "mpz_class");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteListMatrixFile(FileI, ListGen);
    eProg:=GetBinaryFilename("LATT_ResolveModAction");
    list_arg:=[arith, FileI, String(p_val), "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  |ListGen|=", Length(ListGen), " arith=", arith, " p_val=", p_val, " command=LATT_ResolveModAction runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: Nothing returned by LATT_ResolveModAction, likely crash or something";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;


test_equivalent_lorentzian_matrices:=function(arg)
    local mat1, mat2, options, print_info, TmpDir, File1, File2, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    mat1:=arg[1];
    mat2:=arg[2];
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    #
    TmpDir:=DirectoryTemporary();
    File1:=Filename(TmpDir, "Indef_Equi.mat1");
    File2:=Filename(TmpDir, "Indef_Equi.mat2");
    FileO:=Filename(TmpDir, "Indef_Equi.out");
    FileE:=Filename(TmpDir, "Indef_Equi.err");
    WriteMatrixFile(File1, mat1);
    WriteMatrixFile(File2, mat2);
    #
    eProg:=GetBinaryFilename("LORENTZ_PERF_Isomorphism");
    list_arg:=[File1, File2, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  mat1=", Length(mat1), "x", Length(mat1[1]), " mat2=", Length(mat2), "x", Length(mat2[1]), " command=LORENTZ_PERF_Isomorphism runtime=", runtime_str, "\n");
    fi;
    #
    if IsExistingFile(FileO)=false then
        return "program failure: LORENTZ_PERF_Isomorphism failure for perfect matrices";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(File1);
    RemoveFile(File2);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

stabilizer_lorentzian_matrix:=function(arg)
    local mat, options, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    mat:=arg[1];
    print_info:=false;
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    #
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Indef_Stab.mat");
    FileO:=Filename(TmpDir, "Indef_Stab.out");
    FileE:=Filename(TmpDir, "Indef_Stab.err");
    #
    WriteMatrixFile(FileI, mat);
    #
    eProg:=GetBinaryFilename("LORENTZ_PERF_Automorphism");
    list_arg:=[FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  mat=", Length(mat), "x", Length(mat[1]), " command=LORENTZ_PERF_Automorphism runtime=", runtime_str, "\n");
    fi;
    #
    if IsExistingFile(FileO)=false then
        return "program failure: LORENTZ_PERF_Automorphism failed to create a file";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;



get_grp_size_matrix_group_mod_action:=function(arg)
    local ListGen, p_val, options, arith, print_info, TmpDir, FileI, FileO, FileE, eProg, U, runtime_str, list_arg, status;
    ListGen:=arg[1];
    p_val:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("LATT_ComputeGroupModAction"), "mpz_class");
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Test.in");
    FileO:=Filename(TmpDir, "Test.out");
    FileE:=Filename(TmpDir, "Test.err");
    WriteListMatrixFile(FileI, ListGen);
    eProg:=GetBinaryFilename("LATT_ComputeGroupModAction");
    list_arg:=[arith, FileI, String(p_val), "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  |ListGen|=", Length(ListGen), " arith=", arith, " p_val=", p_val, " command=LATT_ComputeGroupModAction runtime=", runtime_str, "\n");
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: Nothing returned by LATT_ResolveModAction, likely crash or something";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;



GenerateTspaceDescription_classic:=function(n, only_well_rounded)
    local CacheFile;
    CacheFile:=Concatenation("/tmp/Perfect_classic_", String(n));
    return rec(nature:="classic",
               n:=n,
               only_well_rounded:=only_well_rounded,
               CacheFile:=CacheFile);
end;

GenerateTspaceDescription_imag_quad:=function(n, d, only_well_rounded)
    local info, CacheFile;
    info:=GetFundamentalInfo(d);
    CacheFile:=Concatenation("/tmp/Perfect_imag_quad_", String(n), "_", String(d));
    return rec(nature:="imag_quad",
               info:=info,
               n:=n,
               only_well_rounded:=only_well_rounded,
               CacheFile:=CacheFile);
end;

FORTRAN_logical:=function(test)
    if test=true then
        return "T";
    fi;
    if test=false then
        return "F";
    fi;
    Error("Wrong input to FORTRAN_logical");
end;


write_t_space:=function(output, desc)
    if desc.nature = "classic" then
        AppendTo(output, "&TSPACE\n");
        AppendTo(output, " TypeTspace = \"Classic\"\n");
        AppendTo(output, " FileLinSpa = \"unset.linspa\"\n");
        AppendTo(output, " SuperMatMethod = \"NotNeeded\"\n");
        AppendTo(output, " ListComm = \"Use_realimag\"\n");
        AppendTo(output, " PtGroupMethod = \"Trivial\"\n");
        AppendTo(output, " FileListSubspaces = \"unset\"\n");
        AppendTo(output, " ClassicDim = ", desc.n, "\n");
        AppendTo(output, "/\n");
        AppendTo(output, "\n");
        return;
    fi;
    if desc.nature = "imag_quad" then
        AppendTo(output, "&TSPACE\n");
        AppendTo(output, " TypeTspace = \"", desc.info.type_tspace, "\"\n");
        AppendTo(output, " FileLinSpa = \"unset.linspa\"\n");
        AppendTo(output, " SuperMatMethod = \"NotNeeded\"\n");
        AppendTo(output, " ListComm = \"Use_realimag\"\n");
#        AppendTo(output, " PtGroupMethod = \"Trivial\"\n");
        AppendTo(output, " PtGroupMethod = \"Compute\"\n");
        AppendTo(output, " FileListSubspaces = \"unset\"\n");
        AppendTo(output, " RealImagDim = ", desc.n, "\n");
        AppendTo(output, " RealImagSum = ", desc.info.eSum, "\n");
        AppendTo(output, " RealImagProd = ", desc.info.eProd, "\n");
        AppendTo(output, "/\n");
        AppendTo(output, "\n");
        return;
    fi;
    Print("nature=", desc.nature, "\n");
    Print("Supported types: classic and imag_quad\n");
    Error("Unsupposed type");
end;



__PERFCOMP_Write_t_space:=function(arg)
    local output, desc, options, arithmetic;
    output:=arg[1];
    desc:=arg[2];
    arithmetic:="gmp";
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.arithmetic) then
            arithmetic:=options.arithmetic;
        fi;
    fi;
    AppendTo(output, "&DATA\n");
    AppendTo(output, " arithmetic = \"", arithmetic, "\"\n");
    AppendTo(output, " OnlyWellRounded = ", FORTRAN_logical(desc.only_well_rounded), "\n");
    AppendTo(output, " ComputeBoundary = T\n");
    AppendTo(output, " ComputePartialContractingHomotopy = T\n");
#    AppendTo(output, " CacheFile = \"", desc.CacheFile, "\"\n");
    AppendTo(output, "/\n");
    AppendTo(output, "\n");
    #
    write_t_space(output, desc);
end;

PERFCOMP_general_query:=function(arg)
    local desc, general_query, options, print_info, TmpDir, FileN, FileO, FileE, output, ListGen, binary, runtime_str;
    desc:=arg[1];
    general_query:=arg[2];
    print_info:=false;
    if Length(arg) >= 3 then
        options:=arg[3];
        if IsBound(options.print_info) and options.print_info then
            print_info:=true;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "PerfComp.nml");
    FileO:=Filename(TmpDir, "PerfComp.out");
    FileE:=Filename(TmpDir, "PerfComp.err");
    output:=OutputTextFile(FileN, true);
    SetPrintFormattingStatus(output, false);
    CallFuncList(__PERFCOMP_Write_t_space, Concatenation([output, desc], arg{[3..Length(arg)]}));
    AppendTo(output, "&QUERIES\n");
    AppendTo(output, " ", general_query, " = \"", FileO, "\"\n");
    AppendTo(output, "/\n");
    CloseStream(output);
    #
    binary:=GetBinaryFilename("PERF_SerialPerfectComputation");
    run_binary_checked(binary, [FileN], FileE);
    if print_info then
        runtime_str:=extract_runtime_from_log(FileE);
        Print("  desc.nature=", desc.nature, " command=PERF_SerialPerfectComputation/FileGroupGenerators runtime=", runtime_str, "\n");
    fi;
    #
    ListGen:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListGen;
end;


PERFCOMP_group_generators:=function(arg)
    local desc, general_query;
    desc:=arg[1];
    general_query:="FileGroupGenerators";
    return CallFuncList(PERFCOMP_general_query, Concatenation([desc, general_query], arg{[2..Length(arg)]}));
end;


# The presentation by generators and relators: a record with the finitely
# presented group fp and the matrices ListGen of its generators.
PERFCOMP_group_generator_relation:=function(arg)
    local desc, general_query;
    desc:=arg[1];
    general_query:="FileGroupGeneratorRelation";
    return CallFuncList(PERFCOMP_general_query, Concatenation([desc, general_query], arg{[2..Length(arg)]}));
end;


PERFCOMP_list_number_orbit:=function(arg)
    local desc, general_query;
    desc:=arg[1];
    general_query:="FileListNumberOrbit";
    return CallFuncList(PERFCOMP_general_query, Concatenation([desc, general_query], arg{[2..Length(arg)]}));
end;


get_rec_tspace:=function(arg)
    local desc, options, arith, TmpDir, FileN, FileO, FileE, binary, output, tspace;
    desc:=arg[1];
    arith:=DefaultArithmetic(GetBinaryFilename("TSPACE_FileFormatConversion"), "gmp");
    if Length(arg) >= 2 then
        options:=arg[2];
        if IsBound(options.arith) then
            arith:=options.arith;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "PerfComp.nml");
    FileO:=Filename(TmpDir, "PerfComp.out");
    FileE:=Filename(TmpDir, "PerfComp.err");

    output:=OutputTextFile(FileN, true);
    SetPrintFormattingStatus(output, false);
    write_t_space(output, desc);
    CloseStream(output);

    binary:=GetBinaryFilename("TSPACE_FileFormatConversion");
    run_binary_checked(binary, [arith, FileN, "GAP", FileO], FileE);

    if IsExistingFile(FileO)=false then
        Error("The output file is not existing. That qualifies as a fail");
    fi;

    tspace:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return tspace;
end;







__PERFCOMP_face_query:=function(desc, ListVect, query)
    local TmpDir, FileN, FileI, FileO, FileE, output, binary, ListResult;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "PerfComp.nml");
    FileI:=Filename(TmpDir, "PerfComp.mat");
    FileO:=Filename(TmpDir, "PerfComp.mat.output");
    FileE:=Filename(TmpDir, "PerfComp.err");
    WriteListMatrixFile(FileI, [ListVect]);
    #
    output:=OutputTextFile(FileN, true);
    SetPrintFormattingStatus(output, false);
    __PERFCOMP_Write_t_space(output, desc);
    AppendTo(output, "&QUERIES\n");
    AppendTo(output, " ", query, " = \"", FileI, "\"\n");
    AppendTo(output, "/\n");
    CloseStream(output);
    #
    binary:=GetBinaryFilename("PERF_SerialPerfectComputation");
    run_binary_checked(binary, [FileN], FileE);
    #
    ListResult:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListResult[1];
end;

PERFCOMP_dimension:=function(desc, ListVect)
    return __PERFCOMP_face_query(desc, ListVect, "FileDimensions");
end;


# The Hecke operator of the double coset Gamma x Gamma for x = HeckeMatrix
# (a rational matrix) and Gamma the finite index subgroup of the given
# type ("Full", "Principal", "Gamma0", "Gamma1") and level. The record
# returned has the action on the homology of the quotient by Gamma, level
# by level (well rounded cells only if only_well_rounded_homology is true).
# The optional sixth argument is the method: "Dual" (default, induction
# from the perfect cones in the well rounded complex) or "Vertex"
# (induction from the vertices in the full complex, required when
# only_well_rounded_homology is false).
PERFCOMP_hecke_operators:=function(arg)
    local desc, HeckeMatrix, SubgroupType, SubgroupLevel, only_well_rounded_homology, HeckeMethod, FileCache, HomologyPrime, LevelIdeal, BoundaryMap, TmpDir, FileN, FileM, FileO, FileE, output, binary, status, TheResult;
    desc:=arg[1];
    HeckeMatrix:=arg[2];
    SubgroupType:=arg[3];
    SubgroupLevel:=arg[4];
    only_well_rounded_homology:=arg[5];
    HeckeMethod:="Dual";
    if Length(arg) >= 6 then
        HeckeMethod:=arg[6];
    fi;
    # The cache of step A (the chain map of HeckeMatrix), shared by the
    # runs for several subgroups.
    FileCache:="none";
    if Length(arg) >= 7 then
        FileCache:=arg[7];
    fi;
    # A prime p for the homology modulo p (0 for the rational homology).
    HomologyPrime:=0;
    if Length(arg) >= 8 then
        HomologyPrime:=arg[8];
    fi;
    # For a Hermitian T-space, the level ideal of O_K by generators, as a
    # string "a,b;a,b" (for a + b omega), replacing SubgroupLevel.
    LevelIdeal:="none";
    if Length(arg) >= 9 then
        LevelIdeal:=arg[9];
    fi;
    # Whether the boundary map of the Satake compactification is computed
    # (it needs the full complex, desc.only_well_rounded = false, and a
    # prime p).
    BoundaryMap:=false;
    if Length(arg) >= 10 then
        BoundaryMap:=arg[10];
    fi;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "PerfComp.nml");
    FileM:=Filename(TmpDir, "PerfComp.hecke");
    FileO:=Filename(TmpDir, "PerfComp.out");
    FileE:=Filename(TmpDir, "PerfComp.err");
    WriteMatrixFile(FileM, HeckeMatrix);
    #
    output:=OutputTextFile(FileN, true);
    SetPrintFormattingStatus(output, false);
    __PERFCOMP_Write_t_space(output, desc);
    AppendTo(output, "&HECKE\n");
    AppendTo(output, " FileHeckeMatrix = \"", FileM, "\"\n");
    AppendTo(output, " FileHeckeHomology = \"", FileO, "\"\n");
    AppendTo(output, " SubgroupType = \"", SubgroupType, "\"\n");
    AppendTo(output, " SubgroupLevel = ", SubgroupLevel, "\n");
    AppendTo(output, " OnlyWellRoundedHomology = ", FORTRAN_logical(only_well_rounded_homology), "\n");
    AppendTo(output, " HeckeMethod = \"", HeckeMethod, "\"\n");
    AppendTo(output, " FileHeckeChainMapCache = \"", FileCache, "\"\n");
    AppendTo(output, " HeckeHomologyPrime = ", HomologyPrime, "\n");
    AppendTo(output, " SubgroupLevelIdeal = \"", LevelIdeal, "\"\n");
    AppendTo(output, " HeckeBoundaryMap = ", FORTRAN_logical(BoundaryMap), "\n");
    AppendTo(output, "/\n");
    CloseStream(output);
    #
    binary:=GetBinaryFilename("PERF_SerialPerfectComputation");
    status:=run_binary(binary, [FileN], FileE);
    if IsExistingFile(FileO)=false then
        Error(binary_failure(binary, [FileN], status, FileE));
    fi;
    TheResult:=ReadAsFunction(FileO)();
    # A clean failure (budget exhausted) is a record with
    # status="failure", written before a nonzero exit.
    if status <> 0 and not (IsRecord(TheResult) and IsBound(TheResult.status) and TheResult.status = "failure") then
        Error(binary_failure(binary, [FileN], status, FileE));
    fi;
    RemoveFile(FileN);
    RemoveFile(FileM);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return TheResult;
end;



PERFCOMP_is_face:=function(desc, ListVect)
    return __PERFCOMP_face_query(desc, ListVect, "FileIsFace");
end;


PERFCOMP_is_well_rounded:=function(desc, ListVect)
    return __PERFCOMP_face_query(desc, ListVect, "FileIsWellRounded");
end;


PERFCOMP_face_search:=function(desc, ListVect)
    return __PERFCOMP_face_query(desc, ListVect, "FileFaceSearch");
end;

PERFCOMP_stabilizer:=function(desc, ListVect)
    return __PERFCOMP_face_query(desc, ListVect, "FileStabilizerQueries");
end;

PERFCOMP_lower_boundary_cell:=function(desc, ListVect)
    return __PERFCOMP_face_query(desc, ListVect, "FileCellLowerBoundary");
end;

PERFCOMP_upper_boundary_cell:=function(desc, ListVect)
    return __PERFCOMP_face_query(desc, ListVect, "FileCellUpperBoundary");
end;




PERFCOMP_test_equivalence:=function(desc, ListVect1, ListVect2)
    local TmpDir, FileN, FileI, FileO, FileE, output, binary, ListEquiv;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "PerfComp.nml");
    FileI:=Filename(TmpDir, "PerfComp.mat");
    FileO:=Filename(TmpDir, "PerfComp.mat.output");
    FileE:=Filename(TmpDir, "PerfComp.err");
    WriteListMatrixFile(FileI, [ListVect1, ListVect2]);
    #
    output:=OutputTextFile(FileN, true);
    SetPrintFormattingStatus(output, false);
    __PERFCOMP_Write_t_space(output, desc);
    AppendTo(output, "&QUERIES\n");
    AppendTo(output, " FileEquivalenceQueries = \"", FileI, "\"\n");
    AppendTo(output, "/\n");
    CloseStream(output);
    #
    binary:=GetBinaryFilename("PERF_SerialPerfectComputation");
    run_binary_checked(binary, [FileN], FileE);
    #
    ListEquiv:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListEquiv[1];
end;



PERFCOMP_get_cells:=function(desc, index)
    local TmpDir, FileN, FileI, FileO, FileE, output, binary, ListCells;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "PerfComp.nml");
    FileO:=Filename(TmpDir, "PerfComp.out");
    FileE:=Filename(TmpDir, "PerfComp.err");
    #
    output:=OutputTextFile(FileN, true);
    SetPrintFormattingStatus(output, false);
    __PERFCOMP_Write_t_space(output, desc);
    AppendTo(output, "&QUERIES\n");
    AppendTo(output, " FileCells = \"", FileO, "\"\n");
    AppendTo(output, " IndexCell = ", index, "\n");
    AppendTo(output, "/\n");
    CloseStream(output);
    #
    binary:=GetBinaryFilename("PERF_SerialPerfectComputation");
    run_binary_checked(binary, [FileN], FileE);
    #
    ListCells:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListCells;
end;



PERFCOMP_get_lower_cells:=function(desc, index)
    local TmpDir, FileN, FileI, FileO, FileE, output, binary, ListLower;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "PerfComp.nml");
    FileO:=Filename(TmpDir, "PerfComp.out");
    FileE:=Filename(TmpDir, "PerfComp.err");
    #
    output:=OutputTextFile(FileN, true);
    SetPrintFormattingStatus(output, false);
    __PERFCOMP_Write_t_space(output, desc);
    AppendTo(output, "&QUERIES\n");
    AppendTo(output, " FileListLowerBoundary = \"", FileO, "\"\n");
    AppendTo(output, " IndexLowerBoundary = ", index, "\n");
    AppendTo(output, "/\n");
    CloseStream(output);
    #
    binary:=GetBinaryFilename("PERF_SerialPerfectComputation");
    run_binary_checked(binary, [FileN], FileE);
    #
    ListLower:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListLower;
end;


PERFCOMP_get_upper_cells:=function(desc, index)
    local TmpDir, FileN, FileI, FileO, FileE, output, binary, ListUpper;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "PerfComp.nml");
    FileO:=Filename(TmpDir, "PerfComp.out");
    FileE:=Filename(TmpDir, "PerfComp.err");
    #
    output:=OutputTextFile(FileN, true);
    SetPrintFormattingStatus(output, false);
    __PERFCOMP_Write_t_space(output, desc);
    AppendTo(output, "&QUERIES\n");
    AppendTo(output, " FileListUpperBoundary = \"", FileO, "\"\n");
    AppendTo(output, " IndexUpperBoundary = ", index, "\n");
    AppendTo(output, "/\n");
    CloseStream(output);
    #
    binary:=GetBinaryFilename("PERF_SerialPerfectComputation");
    run_binary_checked(binary, [FileN], FileE);
    #
    ListUpper:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListUpper;
end;















WriteChainStream:=function(output, the_chain)
    local len_chain, entry;
    len_chain:=Length(the_chain);
    AppendTo(output, len_chain, "\n");
    for entry in the_chain
    do
        AppendTo(output, entry.iOrb - 1, "\n");
        AppendTo(output, entry.value, "\n");
        WriteMatrix(output, entry.M);
    od;
end;


__PERFCOMP_chain_query:=function(desc, index, the_chain, query)
    local TmpDir, FileN, FileI, FileO, FileE, output, binary, ListDim;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "PerfComp.nml");
    FileI:=Filename(TmpDir, "PerfComp.chain");
    FileO:=Filename(TmpDir, "PerfComp.chain.output");
    FileE:=Filename(TmpDir, "PerfComp.err");
    output:=OutputTextFile(FileI, true);
    SetPrintFormattingStatus(output, false);
    AppendTo(output, index, "\n");
    AppendTo(output, "1\n");
    WriteChainStream(output, the_chain);
    CloseStream(output);
    #
    output:=OutputTextFile(FileN, true);
    SetPrintFormattingStatus(output, false);
    __PERFCOMP_Write_t_space(output, desc);
    AppendTo(output, "&QUERIES\n");
    AppendTo(output, " ", query, " = \"", FileI, "\"\n");
    AppendTo(output, "/\n");
    CloseStream(output);
    #
    binary:=GetBinaryFilename("PERF_SerialPerfectComputation");
    run_binary_checked(binary, [FileN], FileE);
    #
    ListDim:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListDim[1];
end;






PERFCOMP_chain_partial_contracting_homotopy:=function(desc, index, the_chain)
    return __PERFCOMP_chain_query(desc, index, the_chain, "FileChainPartialContractingHomotopy");
end;

PERFCOMP_chain_boundary:=function(desc, index, the_chain)
    return __PERFCOMP_chain_query(desc, index, the_chain, "FileChainBoundary");
end;

PERFCOMP_chain_simplification:=function(desc, index, the_chain)
    return __PERFCOMP_chain_query(desc, index, the_chain, "FileChainSimplification");
end;

# Runs a task of GENUS_LocalDensity (src_genera) on a list of records, each
# a list of integers, and returns the list of values it computes, one per
# record. arith is "gmp" or "flint".
get_genus_local_density:=function(arith, task, ListRecord)
    local TmpDir, FileI, FileO, FileE, output, eRec, eProg, list_arg, status, ListVal;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "LocalDensity.in");
    FileO:=Filename(TmpDir, "LocalDensity.out");
    FileE:=Filename(TmpDir, "LocalDensity.err");
    output:=OutputTextFile(FileI, true);
    SetPrintFormattingStatus(output, false);
    AppendTo(output, Length(ListRecord), "\n");
    for eRec in ListRecord
    do
        AppendTo(output, JoinStringsWithSeparator(List(eRec, String), " "), "\n");
    od;
    CloseStream(output);
    eProg:=GetBinaryFilename("GENUS_LocalDensity");
    list_arg:=[arith, task, FileI, FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    ListVal:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListVal;
end;

# The theta series of degree 1 or 2 up to the norm N of the lattices of
# Gram matrices ListGram (GENUS_ThetaSeries): for degree 1 a list
# [r(0), ..., r(N)] per lattice, for degree 2 a list of [a, b, c, r] per
# lattice, 0 <= 2 b <= a <= c <= N.
get_genus_theta_series:=function(arith, ListGram, N, degree)
    local TmpDir, FileI, FileO, FileE, eProg, list_arg, status, ListVal;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Theta.in");
    FileO:=Filename(TmpDir, "Theta.out");
    FileE:=Filename(TmpDir, "Theta.err");
    WriteListMatrixFile(FileI, ListGram);
    eProg:=GetBinaryFilename("GENUS_ThetaSeries");
    list_arg:=[Concatenation("arithmetic=", arith), FileI, String(N), String(degree), "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    ListVal:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return ListVal;
end;

# GENUS_DiscriminantForm on the Gram matrices ListGram (written to files),
# for the task and the extra arguments ListArg: the GAP value it returns.
get_genus_discriminant_form:=function(arith, task, ListGram, ListArg)
    local TmpDir, ListFile, FileO, FileE, eProg, list_arg, status, i, eFile, Val;
    TmpDir:=DirectoryTemporary();
    ListFile:=[];
    for i in [1..Length(ListGram)] do
        eFile:=Filename(TmpDir, Concatenation("Disc", String(i), ".in"));
        WriteMatrixFile(eFile, ListGram[i]);
        Add(ListFile, eFile);
    od;
    FileO:=Filename(TmpDir, "Disc.out");
    FileE:=Filename(TmpDir, "Disc.err");
    eProg:=GetBinaryFilename("GENUS_DiscriminantForm");
    list_arg:=Concatenation([Concatenation("arithmetic=", arith), task], ListFile, ListArg, ["GAP", FileO]);
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    Val:=ReadAsFunction(FileO)();
    for eFile in ListFile do
        RemoveFile(eFile);
    od;
    RemoveFile(FileO);
    RemoveFile(FileE);
    return Val;
end;

# The algebraic modular forms over Z (GENUS_MPI_AlgebraicModularForms) of
# the genus whose classes are ListGram (all of them: the mass is checked),
# at the Hecke primes ListPrime, with the level structure at the prime
# level (1 for none). The options: np, the number of MPI processes (1 by
# default, run without mpirun). The result is the record of the program:
# ListAutOrder, ListOrbitSize, mass, ListHecke (prime, n_neighbor and the
# sparse entries [row, column, value] of the matrix on the states).
get_algebraic_modular_forms:=function(arg)
    local ListGram, ListPrime, level, np, options, TmpDir, FileC, FileN, FileO, FileE, eProg, strOut, binary, list_arg, status, U;
    ListGram:=arg[1];
    ListPrime:=arg[2];
    level:=arg[3];
    np:=1;
    if Length(arg) >= 4 then
        options:=arg[4];
        if IsBound(options.np) then
            np:=options.np;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileC:=Filename(TmpDir, "Amf.classes");
    FileN:=Filename(TmpDir, "Amf.nml");
    FileO:=Filename(TmpDir, "Amf.out");
    FileE:=Filename(TmpDir, "Amf.err");
    WriteListMatrixFile(FileC, ListGram);
    strOut:=Concatenation("&DATA\n ClassesFile = \"", FileC, "\"\n",
                          " ListPrime = ", JoinStringsWithSeparator(List(ListPrime, String), ", "), "\n",
                          " level = ", String(level), "\n/\n\n",
                          "&METHOD\n/\n\n",
                          "&SYSTEM\n OutFormat = \"GAP\"\n OutFile = \"", FileO, "\"\n/\n");
    WriteStringFile(FileN, strOut);
    eProg:=GetBinaryFilename("GENUS_MPI_AlgebraicModularForms");
    if np = 1 then
        binary:=eProg;
        list_arg:=[FileN];
    else
        binary:="/usr/bin/env";
        list_arg:=["mpirun", "-np", String(np), "--oversubscribe", eProg, FileN];
    fi;
    status:=run_binary(binary, list_arg, FileE);
    if status <> 0 then
        return binary_failure(binary, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GENUS_MPI_AlgebraicModularForms wrote no output";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileC);
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;


# The programs of src_isotropy that take a matrix and write a GAP record.
# f_args builds the argument list from the input and output file names.
# The files are removed before use, since WriteMatrixFile appends.
run_matrix_program_gap:=function(ProgName, M, f_args)
    local TmpDir, FileI, FileO, FileE, eProg, list_arg, status, U;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "MatProg.in");
    FileO:=Filename(TmpDir, "MatProg.out");
    FileE:=Filename(TmpDir, "MatProg.err");
    RemoveFileIfExist(FileI);
    RemoveFileIfExist(FileO);
    WriteMatrixFile(FileI, M);
    eProg:=GetBinaryFilename(ProgName);
    list_arg:=f_args(FileI, FileO);
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return Concatenation("program failure: ", ProgName, " did not create its output file");
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# Indefinite LLL of Simon: rec(B, Mred) with Mred = B M B^T, and Xisotrop
# when an isotropic vector was met.
indefinite_lll:=function(M)
    return run_matrix_program_gap("LATT_IndefiniteLLL", M,
        function(FileI, FileO) return [DefaultArithmetic(GetBinaryFilename("LATT_IndefiniteLLL"), "gmp"), FileI, "GAP", FileO]; end);
end;

indefinite_reduction:=function(M)
    return run_matrix_program_gap("LATT_IndefiniteReduction", M,
        function(FileI, FileO) return [FileI, "GAP", FileO]; end);
end;

lll_reduce_basis:=function(M)
    return run_matrix_program_gap("LATT_LLLreduceBasis", M,
        function(FileI, FileO) return [FileI, "GAP", FileO]; end);
end;

sublattice_basis_reduction:=function(M)
    return run_matrix_program_gap("LATT_SublatticeBasisReduction", M,
        function(FileI, FileO) return [FileI, "GAP", FileO]; end);
end;

determinant_minimization:=function(M)
    return run_matrix_program_gap("LATT_DetMinimization", M,
        function(FileI, FileO) return [DefaultArithmetic(GetBinaryFilename("LATT_DetMinimization"), "mpq_class"), FileI, "GAP", FileO]; end);
end;

# LATT_AutomorphyReduction writes two records, for M and for the
# primitive integral multiple of its inverse. They are returned as a list.
automorphy_reduction:=function(M)
    local TmpDir, FileI, FileO, FileE, eProg, list_arg, status, eStr, list_rec, ePart;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "AutRed.in");
    FileO:=Filename(TmpDir, "AutRed.out");
    FileE:=Filename(TmpDir, "AutRed.err");
    RemoveFileIfExist(FileI);
    RemoveFileIfExist(FileO);
    WriteMatrixFile(FileI, M);
    eProg:=GetBinaryFilename("LATT_AutomorphyReduction");
    list_arg:=[DefaultArithmetic(eProg, "mpq_class"), FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: LATT_AutomorphyReduction did not create its output file";
    fi;
    eStr:=StringFile(FileO);
    list_rec:=[];
    for ePart in SplitString(eStr, ";") do
        ePart:=NormalizedWhitespace(ePart);
        if Length(ePart) > 0 then
            if starts_with(ePart, "return ")=fail then
                return Concatenation("program failure: unexpected output of LATT_AutomorphyReduction: ", ePart);
            fi;
            Add(list_rec, EvalString(ePart{[8..Length(ePart)]}));
        fi;
    od;
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return list_rec;
end;

# The verdict of CheckPositiveSemiDefinite, which it prints on the
# standard output: "definite", "semidefinite" or "not".
check_positive_semidefinite:=function(M)
    local TmpDir, FileI, FileO, FileE, eProg, status, eStr;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "PSD.in");
    FileO:=Filename(TmpDir, "PSD.out");
    FileE:=Filename(TmpDir, "PSD.err");
    RemoveFileIfExist(FileI);
    WriteMatrixFile(FileI, M);
    eProg:=GetBinaryFilename("CheckPositiveSemiDefinite");
    status:=Process(DirectoryCurrent(), "/bin/sh", InputTextNone(), OutputTextUser(),
        ["-c", "exec \"$1\" \"$2\" > \"$3\" 2> \"$4\"", "sh", eProg, FileI, FileO, FileE]);
    if status <> 0 then
        return binary_failure(eProg, [FileI], status, FileE);
    fi;
    eStr:=StringFile(FileO);
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    if PositionSublist(eStr, "is NOT positive semidefinite") <> fail then
        return "not";
    fi;
    if PositionSublist(eStr, "is positive semidefinite") <> fail then
        return "semidefinite";
    fi;
    if PositionSublist(eStr, "is positive definite") <> fail then
        return "definite";
    fi;
    return Concatenation("program failure: unexpected output of CheckPositiveSemiDefinite: ", eStr);
end;

# Simultaneous Diophantine approximation of the reals given as decimal
# strings: rec(Numerators, Denominator), read from the standard error,
# where LATT_DiophantApprox writes it.
diophantine_approximation:=function(ListStr, epsilon_str)
    local TmpDir, FileI, FileE, eProg, list_arg, status, output, eStr, pos, pos2, L;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Dioph.in");
    FileE:=Filename(TmpDir, "Dioph.err");
    output:=OutputTextFile(FileI, false);
    AppendTo(output, Length(ListStr), "\n", JoinStringsWithSeparator(ListStr, " "), "\n");
    CloseStream(output);
    eProg:=GetBinaryFilename("LATT_DiophantApprox");
    list_arg:=[FileI, epsilon_str];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    eStr:=StringFile(FileE);
    pos:=PositionSublist(eStr, "Proposed solution = ");
    if pos=fail then
        return "program failure: LATT_DiophantApprox printed no solution";
    fi;
    pos2:=Position(eStr, ']', pos);
    # The fractions are parsed as text: evaluated by GAP, p/q would be
    # reduced and the common denominator lost.
    L:=List(SplitString(Filtered(eStr{[pos+20..pos2]}, c -> not c in " []\n"), ","),
            x -> List(SplitString(x, "/"), Int));
    RemoveFile(FileI);
    RemoveFile(FileE);
    return rec(Numerators:=List(L, x -> x[1]), Denominators:=List(L, x -> x[2]));
end;

# The isometry between two Lorentzian lattices computed by the edgewalk of
# Allcock: a matrix U with U LorMat1 U^T = LorMat2, or fail when they are
# not isometric. The optional third argument is a record with field arith.
lorentzian_isomorphism:=function(arg)
    local LorMat1, LorMat2, arith, TmpDir, File1, File2, FileN, FileO, FileE, strOut, eProg, list_arg, status, U;
    LorMat1:=arg[1];
    LorMat2:=arg[2];
    arith:=DefaultArithmetic(GetBinaryFilename("LORENTZ_FundDomain_AllcockEdgewalk_Isomorphism"), "gmp");
    if Length(arg) >= 3 and IsBound(arg[3].arith) then
        arith:=arg[3].arith;
    fi;
    TmpDir:=DirectoryTemporary();
    File1:=Filename(TmpDir, "Isom1.in");
    File2:=Filename(TmpDir, "Isom2.in");
    FileN:=Filename(TmpDir, "Isom.nml");
    FileO:=Filename(TmpDir, "Isom.out");
    FileE:=Filename(TmpDir, "Isom.err");
    RemoveFileIfExist(File1);
    RemoveFileIfExist(File2);
    RemoveFileIfExist(FileO);
    WriteMatrixFile(File1, LorMat1);
    WriteMatrixFile(File2, LorMat2);
    strOut:="&PROC\n";
    strOut:=Concatenation(strOut, " FileLorMat1 = \"", File1, "\"\n");
    strOut:=Concatenation(strOut, " FileLorMat2 = \"", File2, "\"\n");
    strOut:=Concatenation(strOut, " Arithmetic = \"", arith, "\"\n");
    strOut:=Concatenation(strOut, " OutFormat = \"GAP\"\n");
    strOut:=Concatenation(strOut, " FileOut = \"", FileO, "\"\n");
    strOut:=Concatenation(strOut, "/\n");
    WriteStringFile(FileN, strOut);
    eProg:=GetBinaryFilename("LORENTZ_FundDomain_AllcockEdgewalk_Isomorphism");
    list_arg:=[FileN];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: LORENTZ_FundDomain_AllcockEdgewalk_Isomorphism did not create its output file";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(File1);
    RemoveFile(File2);
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The shortest vectors of a positive definite form: rec(min, SHV), one
# vector of each pair +-v.
short_get_shortest_vector:=function(GramMat)
    return run_matrix_program_gap("SHORT_GetShortestVector", GramMat,
        function(FileI, FileO) return [FileI, FileO]; end);
end;

# The integral matrices g with M g = M up to the order and the signs of
# the rows, for a configuration M of vectors given by its rows.
short_automorphism_group:=function(SHV)
    return run_matrix_program_gap("SHORT_AutomorphismGroup", SHV,
        function(FileI, FileO) return [DefaultArithmetic(GetBinaryFilename("SHORT_AutomorphismGroup"), "gmp"), FileI, "GAP", FileO]; end);
end;

# A list of configurations reduced to one canonical representative per
# class under the integral linear group.
short_reduce_vector_family:=function(ListSHV)
    local TmpDir, FileI, FileO, FileE, eProg, list_arg, status, U;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Reduce.in");
    FileO:=Filename(TmpDir, "Reduce.out");
    FileE:=Filename(TmpDir, "Reduce.err");
    RemoveFileIfExist(FileI);
    RemoveFileIfExist(FileO);
    WriteListMatrixFile(FileI, ListSHV);
    eProg:=GetBinaryFilename("SHORT_ReduceVectorFamilyGAP");
    list_arg:=[FileI, FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U.ListReduced;
end;

# The configurations of index i with i mod N = residue, in order.
short_split_vector_family:=function(ListSHV, N, residue)
    local TmpDir, FileI, FileO, FileE, eProg, list_arg, status, U;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Split.in");
    FileO:=Filename(TmpDir, "Split.out");
    FileE:=Filename(TmpDir, "Split.err");
    RemoveFileIfExist(FileI);
    RemoveFileIfExist(FileO);
    WriteListMatrixFile(FileI, ListSHV);
    eProg:=GetBinaryFilename("SHORT_SplitVectorFamily");
    list_arg:=[FileI, String(N), String(residue), FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    U:=ReadListMatrixFile(FileO);
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The classes of a genus of Hermitian lattices over a CM field
# (GENUS_HermitianEnumerate), from its genus symbol. The field is either
# rec(conductor:=n, gens:=[...]) (the abelian field fixed by <gens> in
# (Z/n)^*, the mass then computed exactly) or rec(poly:=[c_0, ..., c_d],
# conj:=[t_0, ..., t_{d-1}]) (theta a root of the polynomial, its conjugate
# on the powers of theta). mass is the mass of the genus, or fail to let the
# program compute it. The result is the record of the program: the field,
# the form of the ambient space, ListBasis, ListAutOrder, mass, complete.
get_hermitian_enumeration:=function(field, symbol, mass)
    local TmpDir, FileN, FileO, FileE, eProg, strOut, list_arg, status, U;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "Herm.nml");
    FileO:=Filename(TmpDir, "Herm.out");
    FileE:=Filename(TmpDir, "Herm.err");
    strOut:="&DATA\n";
    if IsBound(field.conductor) then
        strOut:=Concatenation(strOut, " AbelianConductor = ", String(field.conductor), "\n",
                              " AbelianGenerators = ", JoinStringsWithSeparator(List(field.gens, String), ", "), "\n");
    else
        strOut:=Concatenation(strOut, " FieldPolynomial = ", JoinStringsWithSeparator(List(field.poly, String), ", "), "\n",
                              " FieldConjugate = ", JoinStringsWithSeparator(List(field.conj, x->Concatenation("\"", String(x), "\"")), ", "), "\n");
    fi;
    strOut:=Concatenation(strOut, " GenusSymbol = \"", symbol, "\"\n");
    if mass <> fail then
        strOut:=Concatenation(strOut, " TotalMass = \"", String(mass), "\"\n");
    fi;
    strOut:=Concatenation(strOut, "/\n\n&METHOD\n/\n\n&SYSTEM\n OutFormat = \"GAP\"\n OutFile = \"", FileO, "\"\n/\n");
    WriteStringFile(FileN, strOut);
    eProg:=GetBinaryFilename("GENUS_HermitianEnumerate");
    list_arg:=[FileN];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GENUS_HermitianEnumerate wrote no output";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The genera of Hermitian lattices of a rank and determinant over a CM field
# (GENUS_HermitianGenera), matched with the expected list eCase.genera up to
# the equivalence of the local symbols, a lattice being built in each genus
# (CheckSeed): the list of the genera found, or the failure (exit status 2
# when the two lists differ). eCase has poly, conj (as in the namelist), m
# and det, and possibly min_scale, max_scale and check_seed (false: no
# lattices built).
get_hermitian_genera:=function(eCase)
    local strSeed, TmpDir, FileN, FileC, FileO, FileE, eProg, strOut, list_arg, status, U;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "HermGenera.nml");
    FileC:=Filename(TmpDir, "HermGenera.cmp");
    FileO:=Filename(TmpDir, "HermGenera.out");
    FileE:=Filename(TmpDir, "HermGenera.err");
    WriteStringFile(FileC, Concatenation(List(eCase.genera, x->Concatenation(x, "\n"))));
    strOut:=Concatenation("&DATA\n FieldPolynomial = ", eCase.poly, "\n",
                          " FieldConjugate = ", eCase.conj, "\n",
                          " Rank = ", String(eCase.m), "\n",
                          " Determinant = \"", eCase.det, "\"\n");
    if IsBound(eCase.min_scale) then
        strOut:=Concatenation(strOut, " MinScale = \"", eCase.min_scale, "\"\n");
    fi;
    if IsBound(eCase.max_scale) then
        strOut:=Concatenation(strOut, " MaxScale = \"", eCase.max_scale, "\"\n");
    fi;
    strSeed:="T";
    if IsBound(eCase.check_seed) and eCase.check_seed = false then
        strSeed:="F";
    fi;
    strOut:=Concatenation(strOut, "/\n\n",
                          "&METHOD\n CheckSeed = ", strSeed, "\n CompareFile = \"", FileC, "\"\n/\n\n",
                          "&SYSTEM\n OutFormat = \"GAP\"\n OutFile = \"", FileO, "\"\n/\n");
    WriteStringFile(FileN, strOut);
    eProg:=GetBinaryFilename("GENUS_HermitianGenera");
    list_arg:=[FileN];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GENUS_HermitianGenera wrote no output";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileN);
    RemoveFile(FileC);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The representatives of the classes of the genus of an indefinite
# Hermitian lattice O_E^m over E = Q(sqrt d), d < 0, of form h0 + sqrt(d)
# h1 (h0 symmetric, h1 antisymmetric, integral), by GENUS_HermitianIndefinite:
# the record of the program, with n_class, signature, ListGram (the trace
# forms, the given lattice first), ListSymbol and ListPrime.
get_hermitian_indefinite:=function(d, h0, h1)
    local TmpDir, FileI, FileO, FileE, eProg, strMat, strOut, list_arg, status, U;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "HermIndef.desc");
    FileO:=Filename(TmpDir, "HermIndef.out");
    FileE:=Filename(TmpDir, "HermIndef.err");
    strMat:=function(M)
        return Concatenation(String(Length(M)), " ", String(Length(M[1])), " ",
                             JoinStringsWithSeparator(List(Concatenation(M), String), " "));
    end;
    strOut:=Concatenation("ring NumberField 2 ", String(-d), " 0 1 conj 0 -1\n",
                          "dimension ", String(Length(h0)), "\n",
                          "form ", strMat(h0), " ", strMat(h1), "\n");
    WriteStringFile(FileI, strOut);
    eProg:=GetBinaryFilename("GENUS_HermitianIndefinite");
    list_arg:=[FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GENUS_HermitianIndefinite wrote no output";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The representatives of the classes of the genus of an indefinite lattice
# over Z of rank >= 3 (GENUS_IndefiniteRepresentatives): the record of the
# program, with n_class, signature, ListGram (the given lattice first) and
# ListPrime (the primes of the neighbors used).
get_indefinite_representatives:=function(GramMat)
    local TmpDir, FileI, FileO, FileE, eProg, list_arg, status, U;
    TmpDir:=DirectoryTemporary();
    FileI:=Filename(TmpDir, "Indef.gram");
    FileO:=Filename(TmpDir, "Indef.out");
    FileE:=Filename(TmpDir, "Indef.err");
    WriteMatrixFile(FileI, GramMat);
    eProg:=GetBinaryFilename("GENUS_IndefiniteRepresentatives");
    list_arg:=[FileI, "GAP", FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GENUS_IndefiniteRepresentatives wrote no output";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileI);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The algebraic modular forms of a genus of Hermitian lattices over a CM
# field: the classes by GENUS_HermitianEnumerate (field and symbol as for
# get_hermitian_enumeration, the mass computed by the program), then the
# Hecke matrices by GENUS_MPI_AlgebraicModularForms with Ring = Hermitian, at
# every prime of E above the rational primes of ListPrime, with the level
# structure at the ideal LevelIdeal ("1": none; otherwise a product of the
# primes (ell,k), the k-th above ell, or powers (ell,k)^e). The options are those of get_algebraic_modular_forms
# (np), and level_blocks (true: the field ListBlock, the orbits of the local
# unitary groups on the level lines, and ListBlockIsotropic, whether the
# lines of each block lift to isotropic vectors). The result is the record of the program, whose operators carry the
# ideal and the index of their adjoint.
get_hermitian_algebraic_modular_forms:=function(arg)
    local field, symbol, ListPrime, LevelIdeal, np, blocks, options, TmpDir, FileC, FileN, FileN2, FileO, FileE, eProg, strOut, binary, list_arg, status, U;
    field:=arg[1];
    symbol:=arg[2];
    ListPrime:=arg[3];
    LevelIdeal:=arg[4];
    np:=1;
    blocks:=false;
    if Length(arg) >= 5 then
        options:=arg[5];
        if IsBound(options.np) then
            np:=options.np;
        fi;
        if IsBound(options.level_blocks) then
            blocks:=options.level_blocks;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileC:=Filename(TmpDir, "HermAmf.classes");
    FileN:=Filename(TmpDir, "HermAmf_enum.nml");
    FileN2:=Filename(TmpDir, "HermAmf.nml");
    FileO:=Filename(TmpDir, "HermAmf.out");
    FileE:=Filename(TmpDir, "HermAmf.err");
    strOut:=Concatenation("&DATA\n FieldPolynomial = ", JoinStringsWithSeparator(List(field.poly, String), ", "), "\n",
                          " FieldConjugate = ", JoinStringsWithSeparator(List(field.conj, x->Concatenation("\"", String(x), "\"")), ", "), "\n",
                          " GenusSymbol = \"", symbol, "\"\n/\n\n&METHOD\n/\n\n",
                          "&SYSTEM\n OutFormat = \"CPP\"\n OutFile = \"", FileC, "\"\n/\n");
    WriteStringFile(FileN, strOut);
    eProg:=GetBinaryFilename("GENUS_HermitianEnumerate");
    list_arg:=[FileN];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileC)=false then
        return "program failure: GENUS_HermitianEnumerate wrote no output";
    fi;
    strOut:=Concatenation("&DATA\n Ring = \"Hermitian\"\n ClassesFile = \"", FileC, "\"\n",
                          " ListPrime = ", JoinStringsWithSeparator(List(ListPrime, String), ", "), "\n",
                          " LevelIdeal = \"", LevelIdeal, "\"\n");
    if blocks then
        strOut:=Concatenation(strOut, " LevelBlocks = T\n");
    fi;
    strOut:=Concatenation(strOut, "/\n\n",
                          "&METHOD\n/\n\n",
                          "&SYSTEM\n OutFormat = \"GAP\"\n OutFile = \"", FileO, "\"\n/\n");
    WriteStringFile(FileN2, strOut);
    eProg:=GetBinaryFilename("GENUS_MPI_AlgebraicModularForms");
    if np = 1 then
        binary:=eProg;
        list_arg:=[FileN2];
    else
        binary:="/usr/bin/env";
        list_arg:=["mpirun", "-np", String(np), "--oversubscribe", eProg, FileN2];
    fi;
    status:=run_binary(binary, list_arg, FileE);
    if status <> 0 then
        return binary_failure(binary, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GENUS_MPI_AlgebraicModularForms wrote no output";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileC);
    RemoveFile(FileN);
    RemoveFile(FileN2);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The algebraic modular forms of a genus of quadratic lattices over a
# totally real field K = Q(theta): the classes by GENUS_QuadraticEnumerate
# (poly the minimal polynomial of theta by increasing degree, forms the
# matrices B_0, ..., B_{d-1}, B = sum_k theta^k B_k, the lattice O_K^m, the
# mass from the zeta values of K), then the Hecke matrices by
# GENUS_MPI_AlgebraicModularForms with Ring = Quadratic, at every prime of K
# above the odd rational primes of ListPrime, without a level. The option np
# is that of get_algebraic_modular_forms. The result is the record of the
# program.
get_quadratic_algebraic_modular_forms:=function(arg)
    local poly, forms, ListPrime, np, options, TmpDir, FileF, FileC, FileN, FileN2, FileO, FileE, eProg, strOut, binary, list_arg, status, U, B, i;
    poly:=arg[1];
    forms:=arg[2];
    ListPrime:=arg[3];
    np:=1;
    if Length(arg) >= 4 then
        options:=arg[4];
        if IsBound(options.np) then
            np:=options.np;
        fi;
    fi;
    TmpDir:=DirectoryTemporary();
    FileF:=Filename(TmpDir, "QuadAmf.form");
    FileC:=Filename(TmpDir, "QuadAmf.classes");
    FileN:=Filename(TmpDir, "QuadAmf_enum.nml");
    FileN2:=Filename(TmpDir, "QuadAmf.nml");
    FileO:=Filename(TmpDir, "QuadAmf.out");
    FileE:=Filename(TmpDir, "QuadAmf.err");
    strOut:="";
    for B in forms do
        strOut:=Concatenation(strOut, String(Length(B)), " ", String(Length(B)), "\n");
        for i in [1..Length(B)] do
            strOut:=Concatenation(strOut, JoinStringsWithSeparator(List(B[i], String), " "), "\n");
        od;
    od;
    WriteStringFile(FileF, strOut);
    strOut:=Concatenation("&DATA\n FieldPolynomial = ", JoinStringsWithSeparator(List(poly, String), ", "), "\n",
                          " FormFile = \"", FileF, "\"\n/\n\n&METHOD\n max_prime = 100\n/\n\n",
                          "&SYSTEM\n OutFormat = \"CPP\"\n OutFile = \"", FileC, "\"\n/\n");
    WriteStringFile(FileN, strOut);
    eProg:=GetBinaryFilename("GENUS_QuadraticEnumerate");
    list_arg:=[FileN];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileC)=false then
        return "program failure: GENUS_QuadraticEnumerate wrote no output";
    fi;
    strOut:=Concatenation("&DATA\n Ring = \"Quadratic\"\n ClassesFile = \"", FileC, "\"\n",
                          " ListPrime = ", JoinStringsWithSeparator(List(ListPrime, String), ", "), "\n/\n\n",
                          "&METHOD\n/\n\n",
                          "&SYSTEM\n OutFormat = \"GAP\"\n OutFile = \"", FileO, "\"\n/\n");
    WriteStringFile(FileN2, strOut);
    eProg:=GetBinaryFilename("GENUS_MPI_AlgebraicModularForms");
    if np = 1 then
        binary:=eProg;
        list_arg:=[FileN2];
    else
        binary:="/usr/bin/env";
        list_arg:=["mpirun", "-np", String(np), "--oversubscribe", eProg, FileN2];
    fi;
    status:=run_binary(binary, list_arg, FileE);
    if status <> 0 then
        return binary_failure(binary, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO)=false then
        return "program failure: GENUS_MPI_AlgebraicModularForms wrote no output";
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileF);
    RemoveFile(FileC);
    RemoveFile(FileN);
    RemoveFile(FileN2);
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The algorithms of Section 8 of Allcock on the 2-dimensional Lorentzian
# forms of the file FileCases, in the mode "anisotropic" or "first_next" of
# LORENTZ_TwoDimAnisotropic_Allcock: the list of the result records.
two_dim_lorentzian_cases:=function(Mode, FileCases)
    local TmpDir, FileO, FileE, eProg, list_arg, status, U;
    TmpDir:=DirectoryTemporary();
    FileO:=Filename(TmpDir, "TwoDim.out");
    FileE:=Filename(TmpDir, "TwoDim.err");
    RemoveFileIfExist(FileO);
    eProg:=GetBinaryFilename("LORENTZ_TwoDimAnisotropic_Allcock");
    list_arg:=[Mode, FileCases, FileO];
    status:=run_binary(eProg, list_arg, FileE);
    if status <> 0 then
        return binary_failure(eProg, list_arg, status, FileE);
    fi;
    U:=ReadAsFunction(FileO)();
    RemoveFile(FileO);
    RemoveFile(FileE);
    return U;
end;

# The program prog (a name for GetBinaryFilename) with the arguments
# list_before, then "Summary FileO", then list_after (such as "target=..."),
# killed after tmax seconds: the record of its exit status (status), of the
# lines "key = value" of the summary it wrote in FileO (summary: the key with
# its spaces replaced by "_"; a line of several keys, such as those of the
# genera of pairs, is not read), of these lines (lines) and of the message
# of a failure (error, for a status nonzero).
run_program_summary:=function(prog, list_before, list_after, tmax)
    local TmpDir, FileO, FileE, eProg, list_arg, status, U, lines, line, pos, key, R;
    TmpDir:=DirectoryTemporary();
    FileO:=Filename(TmpDir, "Program.out");
    FileE:=Filename(TmpDir, "Program.err");
    eProg:=GetBinaryFilename(prog);
    list_arg:=Concatenation(["-s", "KILL", String(tmax), eProg], list_before,
                            ["Summary", FileO], list_after);
    status:=run_binary("timeout", list_arg, FileE);
    U:=rec();
    lines:=[];
    if IsExistingFile(FileO) then
        lines:=SplitString(StringFile(FileO), "\n");
        RemoveFile(FileO);
    fi;
    for line in lines do
        pos:=PositionSublist(line, " = ");
        if pos <> fail and PositionSublist(line, " = ", pos) = fail then
            key:=ReplacedString(line{[1..pos-1]}, " ", "_");
            U.(key):=line{[pos+3..Length(line)]};
        fi;
    od;
    R:=rec(status:=status, summary:=U, lines:=lines);
    if status <> 0 then
        R.error:=binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileE) then
        RemoveFile(FileE);
    fi;
    return R;
end;

# The summary of run_program_summary, or the error string of a failure (a
# status nonzero, the time exceeded).
get_program_summary:=function(prog, list_before, list_after, tmax)
    local R;
    R:=run_program_summary(prog, list_before, list_after, tmax);
    if R.status <> 0 then
        return R.error;
    fi;
    return R.summary;
end;

# The summary of GENUS_GlueIsometry (get_program_summary). The environment
# variable MASS_LOCAL_IMAGE (listing or bounds), when set, is the
# local_image of the masses, so that the fallbacks of the image search run
# on all the cases.
get_glue_isometry:=function(list_before, list_after, tmax)
    local env;
    env:=GAPInfo.SystemEnvironment;
    if IsBound(env.MASS_LOCAL_IMAGE) and env.MASS_LOCAL_IMAGE <> "" then
        list_after:=Concatenation(list_after,
                                  [Concatenation("local_image=", env.MASS_LOCAL_IMAGE)]);
    fi;
    return get_program_summary("GENUS_GlueIsometry", list_before, list_after, tmax);
end;

# A line of a summary of get_program_summary, "" when the program did not
# write it.
summary_field:=function(R, key)
    if IsBound(R.(key)) then
        return R.(key);
    fi;
    return "";
end;

# GENUS_GlueIsometry factors on the genus of the lattice of FileGram with the
# factors of FileSpec, with the target total mass target (a string "NUM/DEN",
# or "auto" for the target computed by the program), killed after tmax
# seconds (get_glue_isometry).
get_glue_isometry_factors:=function(FileGram, FileSpec, target, tmax)
    return get_glue_isometry(["factors", FileGram, FileSpec],
                             [Concatenation("target=", target)], tmax);
end;

# The program of path eProg with the arguments list_arg, its standard input
# empty: the record of its exit status (status), of the lines of its
# standard output (lines) and of its standard error (err, a string), and of
# the message of a failure (error, for a status nonzero).
run_program_output:=function(eProg, list_arg)
    local TmpDir, FileO, FileE, status, R;
    TmpDir:=DirectoryTemporary();
    FileO:=Filename(TmpDir, "Program.out");
    FileE:=Filename(TmpDir, "Program.err");
    status:=process_status(Process(DirectoryCurrent(), "/bin/sh", InputTextNone(), OutputTextUser(),
        Concatenation(["-c", "o=\"$1\"; e=\"$2\"; shift 2; exec \"$@\" > \"$o\" 2> \"$e\" < /dev/null",
                       "sh", FileO, FileE, eProg], list_arg)));
    R:=rec(status:=status, lines:=[], err:="");
    if status <> 0 then
        R.error:=binary_failure(eProg, list_arg, status, FileE);
    fi;
    if IsExistingFile(FileO) then
        R.lines:=SplitString(StringFile(FileO), "\n");
        RemoveFile(FileO);
    fi;
    if IsExistingFile(FileE) then
        R.err:=StringFile(FileE);
        RemoveFile(FileE);
    fi;
    return R;
end;

# The standard output of the program prog (a name for GetBinaryFilename)
# with the arguments list_arg, as a list of lines, or the error string of
# a failure.
get_program_output_lines:=function(prog, list_arg)
    local R;
    R:=run_program_output(GetBinaryFilename(prog), list_arg);
    if R.status <> 0 then
        return R.error;
    fi;
    return R.lines;
end;

# The programs of masses GENUS_IsometryMass and GENUS_ComponentMass on the
# namelist written from the key=value strings of list_kv: the keys go to
# their block (DATA, METHOD, SYSTEM) by name, the integer ones unquoted;
# OutFile is stdout unless given (GENUS_IsometryMass only has the SYSTEM
# block). The environment variable MASS_LOCAL_IMAGE (listing or bounds),
# when set, is the local_image of every call of GENUS_IsometryMass that
# does not give one, so that the fallbacks of the image search run on all
# the cases. The result is that of run_program_output.
get_mass_program_output:=function(prog, list_kv)
    local env, data, method, system, kv, pos, k, v, val, TmpDir, FileN, str, R;
    env:=GAPInfo.SystemEnvironment;
    if prog = "GENUS_IsometryMass" and IsBound(env.MASS_LOCAL_IMAGE) and env.MASS_LOCAL_IMAGE <> ""
       and not ForAny(list_kv, x -> StartsWith(x, "local_image=")) then
        list_kv:=Concatenation(list_kv, [Concatenation("local_image=", env.MASS_LOCAL_IMAGE)]);
    fi;
    data:="";
    method:="";
    system:=" OutFile = \"stdout\"\n";
    for kv in list_kv do
        pos:=Position(kv, '=');
        k:=kv{[1..pos-1]};
        v:=kv{[pos+1..Length(kv)]};
        if k in ["n", "rank", "hecke_X", "hecke_prec_bits"] then
            val:=v;
        else
            val:=Concatenation("\"", v, "\"");
        fi;
        if k in ["mode", "check_kind", "lvalue", "local_image", "output", "hecke_X", "hecke_prec_bits"] then
            Append(method, Concatenation(" ", k, " = ", val, "\n"));
        elif k = "OutFile" then
            system:=Concatenation(" OutFile = ", val, "\n");
        else
            Append(data, Concatenation(" ", k, " = ", val, "\n"));
        fi;
    od;
    str:=Concatenation("&DATA\n", data, "/\n\n&METHOD\n", method, "/\n");
    if prog = "GENUS_IsometryMass" then
        Append(str, Concatenation("\n&SYSTEM\n", system, "/\n"));
    fi;
    TmpDir:=DirectoryTemporary();
    FileN:=Filename(TmpDir, "MassProgram.nml");
    WriteStringFile(FileN, str);
    R:=run_program_output(GetBinaryFilename(prog), [FileN]);
    RemoveFile(FileN);
    return R;
end;
