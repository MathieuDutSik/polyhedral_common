Read("../common.g");
Read("../access_points.g");
Print("Beginning of TestIsometryMass\n");

# The masses of the genus of a lattice with an isometry or a finite group
# (GENUS_IsometryMass), of the components (GENUS_ComponentMass) and the
# maximal orders (GENUS_MaximalOrder), on the cases of
# isometry_mass_cases.g, the family isometry_mass of the tiers.
#
# First, masses known by hand: A1+A1 with the swap (1/4), E8 with -1
# (1/|W(E8)|) and with a root reflection (1/(2 |W(E7)|)), and E8 with
# products of two and three orthogonal reflections, whose glue factors are
# 2 and 6 (the centralizers W(A1^2) x W(D6) extended by the swap, and so
# on).
#
# Then the check mode, independent of the glue computation: on a lattice
# whose genus has one class, the elements of O(L) of the characteristic
# polynomial of g are grouped by the mass of their pair, and for each group
# the count divided by |O(L)| times the mass must be an integer, the number
# of genera of pairs in it. The involutions of A2+A2, D4 and D5 give glue
# factors 2, 3 and 6; the elements of order 3, 4 and 6 of A2, D4 and E6
# have Hermitian components of rank one over Z[zeta_3] or Z[i], of mass
# 1/6 or 1/4, glued to orthogonal ones.
#
# The kinds of the cases:
# - field: the field of the output (a GAP record) has the value; with
#   proved, the mass is proved: no flag raised (no ":=true"), no partial
#   mass (mass_without_local_factors);
# - check: the check mode, every ratio an integer, and with ratio_one
#   every ratio 1 (not for the groups <g, tau>, tau in C_{O(L)}(g), as
#   (g, tau) and (g, g tau) generate the same group);
# - image: the mass, with the image of the local group computed
#   (image_assumed = false);
# - component: the mass of the component over Q(zeta_d);
# - lvalue: a field with a method of the L-values, skipped when the
#   programs are built without flint (lvalue=arb, make
#   ENABLE_FLINT_SUPPORT=1);
# - text: the whole output;
# - open: beyond the bounds of the listing, local_correction_open with the
#   mass without the local factors;
# - maximal_order: the discriminant of the field of the maximal order of
#   Z[x] / (f).

# The GAP object of the output of a program (a "return ..." text).
IsometryMassObject:=function(lines)
    return ReadAsFunction(InputTextString(JoinStringsWithSeparator(lines, "\n")))();
end;

IsometryMassCaseTest:=function(eCase)
    local R, text, obj, comp, w;
    if eCase.kind = "maximal_order" then
        R:=get_program_output_lines("GENUS_MaximalOrder", [eCase.poly]);
        if is_error(R) then
            return false;
        fi;
        R:=Filtered(R, x -> Length(x) > 0);
        w:=SplitString(R[Length(R)], " ", " ");
        Print("  ", R[Length(R)], " (expecting the discriminant ", eCase.disc, ")\n");
        return w[Length(w)] = eCase.disc;
    fi;
    R:=get_mass_program_output(eCase.prog, eCase.kvs);
    if eCase.kind = "lvalue" and PositionSublist(R.err, "built without flint") <> fail then
        Print("  skipped, no flint\n");
        return true;
    fi;
    if R.status <> 0 then
        Print(R.error);
        return false;
    fi;
    text:=JoinStringsWithSeparator(R.lines, "\n");
    if eCase.kind = "check" then
        Print(text, "\n");
        if not "check: every ratio is an integer" in R.lines then
            return false;
        fi;
        return not eCase.ratio_one
               or ForAll(R.lines, x -> not StartsWith(x, "count=")
                                       or PositionSublist(x, " ratio=1 ") <> fail);
    fi;
    if eCase.kind = "text" then
        Print("  ", text, "\n");
        return text = eCase.value;
    fi;
    obj:=IsometryMassObject(R.lines);
    if eCase.kind = "field" or eCase.kind = "lvalue" then
        Print("  ", eCase.field, " = ", obj.(eCase.field), " (expecting ", eCase.value, ")\n");
        if String(obj.(eCase.field)) <> eCase.value then
            return false;
        fi;
        return not IsBound(eCase.proved)
               or (PositionSublist(text, ":=true") = fail
                   and PositionSublist(text, "mass_without_local_factors") = fail);
    fi;
    if eCase.kind = "image" then
        Print("  mass = ", obj.mass, ", image_assumed = ", obj.image_assumed, "\n");
        return String(obj.mass) = eCase.value and obj.image_assumed = false;
    fi;
    if eCase.kind = "component" then
        comp:=First(obj.components, x -> x.d = eCase.d);
        if comp = fail then
            return false;
        fi;
        Print("  mass over Q(zeta_", eCase.d, ") = ", comp.mass, " (expecting ", eCase.value, ")\n");
        return String(comp.mass) = eCase.value;
    fi;
    if eCase.kind = "open" then
        Print("  local_correction_open = ", obj.local_correction_open,
              ", mass_without_local_factors = ", obj.mass_without_local_factors, "\n");
        return obj.local_correction_open = true
               and String(obj.mass_without_local_factors) = eCase.value;
    fi;
    Error("IsometryMassCaseTest: unknown kind ", eCase.kind);
end;

FullTest:=function()
    local ListCase, n_fail, eCase;
    ListCase:=CI_TierCases("isometry_mass", ReadAsFunction("isometry_mass_cases.g")());
    n_fail:=0;
    for eCase in ListCase do
        CI_CaseStart("isometry_mass", eCase.name);
        Print("Case ", eCase.name, "\n");
        if IsometryMassCaseTest(eCase) <> true then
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
