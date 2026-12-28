Read("../common.g");
Read("../access_points.g");
Print("Beginning of TestArithmetic\n");

# The programs of the genera of pairs with every arithmetic compiled in
# (arithmetic=gmp, flint, gmp_boost, multi_boost; the build with
# ENABLE_BOOST_TYPES=1), on the cases of arithmetic_cases.g: the masses must
# be those of gmp (of flint in a build without gmp, DISABLE_GMP_ARITHMETIC),
# and the enumerations must close with the same number of classes. An
# arithmetic that was not compiled is skipped.

# The time after which an enumeration is killed, a failure.
ArithmeticTimeout:=3600;

# Whether the arithmetic was compiled: the dispatch refuses a name that was
# not.
ArithmeticCompiled:=function(arith)
    return get_mass_program_output("GENUS_ComponentMass",
               ["field=cyclotomic", "n=3", "rank=1", Concatenation("arithmetic=", arith)]).status = 0;
end;

# The mass of the output of a mass program, fail when it has none.
ArithmeticMass:=function(R)
    if R.status <> 0 then
        Print(R.error);
        return fail;
    fi;
    return ReadAsFunction(InputTextString(JoinStringsWithSeparator(R.lines, "\n")))().mass;
end;

IsometryMassOf:=function(arith, eCase)
    return ArithmeticMass(get_mass_program_output("GENUS_IsometryMass",
               [Concatenation("GramFile=isom_", eCase.lat, ".txt"),
                Concatenation("GeneratorsFile=isom_", eCase.isom, ".txt"),
                Concatenation("arithmetic=", arith)]));
end;

AbelianMassOf:=function(arith, eCase)
    local output;
    output:="mass";
    if eCase.field = "abelian_real" then
        output:="local_factors";
    fi;
    return ArithmeticMass(get_mass_program_output("GENUS_ComponentMass",
               [Concatenation("field=", eCase.field), Concatenation("output=", output),
                Concatenation("GramFile=", eCase.tag, "_gram.txt"),
                Concatenation("OmegaFile=", eCase.tag, "_omega.txt"),
                Concatenation("n=", eCase.n), Concatenation("H=", eCase.H),
                Concatenation("arithmetic=", arith)]));
end;

FullTest:=function()
    local cases, ref, n_arith, arith, eCase, val, val_ref, R;
    cases:=ReadAsFunction("arithmetic_cases.g")();
    ref:="gmp";
    if not ArithmeticCompiled("gmp") then
        ref:="flint";
    fi;
    Print("reference arithmetic: ", ref, "\n");
    n_arith:=0;
    for arith in ["gmp", "flint", "gmp_boost", "multi_boost"] do
        if not ArithmeticCompiled(arith) then
            Print("arithmetic=", arith, ": not compiled, skipped\n");
            continue;
        fi;
        n_arith:=n_arith + 1;
        Print("arithmetic=", arith, "\n");
        for eCase in cases.mass do
            val_ref:=IsometryMassOf(ref, eCase);
            val:=IsometryMassOf(arith, eCase);
            Print("  mass (", eCase.lat, ", ", eCase.isom, "): ", val, "\n");
            if val_ref = fail or val <> val_ref then
                Print("ERROR: (", eCase.lat, ", ", eCase.isom, ") with ", arith, " gave ", val,
                      ", ", ref, " ", val_ref, "\n");
                return false;
            fi;
        od;
        for eCase in cases.abelian_mass do
            val_ref:=AbelianMassOf(ref, eCase);
            val:=AbelianMassOf(arith, eCase);
            Print("  mass (", eCase.tag, "): ", val, "\n");
            if val_ref = fail or val <> val_ref then
                Print("ERROR: ", eCase.tag, " with ", arith, " gave ", val, ", ", ref, " ", val_ref, "\n");
                return false;
            fi;
        od;
        for eCase in cases.enumeration do
            R:=get_program_summary("GENUS_EnumerateIsometry",
                   [Concatenation("eiso_", eCase.lat, ".txt"), Concatenation("eiso_", eCase.isom, ".txt"),
                    Concatenation("eiso_mass_", eCase.isom, ".txt")],
                   [Concatenation("arithmetic=", arith)], ArithmeticTimeout);
            if is_error(R) then
                return false;
            fi;
            Print("  enumeration (", eCase.lat, ", ", eCase.isom, "): ",
                  summary_field(R, "classes_of_pairs"), " classes, complete = ",
                  summary_field(R, "complete"), "\n");
            if summary_field(R, "classes_of_pairs") <> eCase.classes
               or summary_field(R, "complete") <> "true" then
                return false;
            fi;
        od;
    od;
    if n_arith = 0 then
        Print("ERROR: no arithmetic available\n");
        return false;
    fi;
    return true;
end;

result:=FullTest();
CI_Decision_Reset();
if result<>true then
    Print("Error case\n");
else
    Print("Normal case\n");
    CI_Write_Ok();
fi;
