Read("../common.g");
Read("../access_points.g");
Print("Beginning of TestGlueIsometry\n");

# The enumeration of pairs by gluing (GENUS_GlueIsometry) and its data,
# on the cases of glue_cases.g and of hermitian_pieces_compare_ci.txt, the
# family glue of the tiers.
#
# - glue: the sigma-stable primitive extensions of (L_1, g_1) (+) (L_2,
#   g_2), each genus of pairs met enumerated by its mass, all closed:
#   * A1 with -1 and E7 with 1, determinant 1: E8 with a root reflection,
#     one class, centralizer 2 |W(E7)|;
#   * D4 with 1 and D4 with -1, any determinant: the glue orders 1, 2 and
#     4, three genera of one class each, the last one E8 with an involution
#     of type D4 (centralizer 6 |W(D4)|^2);
#   * A1 with -1 and E7+E8 with 1, determinant 1: the genus of II_16 with a
#     root reflection, whose second class (on D16+) the enumeration finds;
#   * A2 with an element of order 3 and E6+E8 with 1, determinant 1: the
#     genus of II_16 with an element of order 3 of an A2, two classes;
#   * D4+D4 with 1 and with -1, determinant 1: glue (Z/2)^4, one class.
# - invol: every genus of pairs (L, sigma), sigma an involution with a
#   +1-eigenspace of rank r and L in a given genus, from the genera of the
#   pieces (even, of ranks r and n - r, d_+ d_- = d 4^a, the odd local
#   symbols adding up to those of L): the total mass must be the sum over
#   the classes Lambda of the genus of #{sigma in O(Lambda) of that type} /
#   |O(Lambda)|, computed in GAP (W(E8) for E8; the two classes A2^4 and its
#   neighbour of determinant 81).
# - herm: the order-d isometries sigma = 1 (+) sigma_2 with characteristic
#   polynomial (x - 1)^r Phi_d^b on a genus: the +1-pieces from the genus
#   symbols, the pieces (L_2, sigma_2) one per hermitian genus over
#   Z[zeta_d], made by HermitianPieces.jl (Hecke.jl): d = 5, 8, 10, 12 over
#   a real centre K_0 != Q, the trace form integral for the scales in the
#   inverse of the absolute different. The expected masses are the sums of
#   1 / |O(Lambda)| over the classes Lambda of the genus and the elements of
#   O(Lambda) of that characteristic polynomial (GAP).
# - genus_symbol_counts: the numbers of genera of even (count) and of odd
#   (countodd) lattices of rank n <= 8 and determinant d <= 64 against
#   SageMath (GENUS_GenusSymbols).
# - genus_symbol_counts_signature: the same for the signatures (n_plus,
#   n_minus) of the files (countsig and countsigodd), definite and
#   indefinite, against SageMath, and for d <= 12 a lattice built for every
#   genus (listsig build).
# - hermitian_genus_counts: the numbers of genera of hermitian lattices over
#   Q(zeta_d) / Q(zeta_d)^+ against hermitian_genera of Hecke.jl
#   (HermitianGenusCounts.jl), d = 4, 8, 16 (a dyadic ramified prime)
#   included (GENUS_HermitianPieces genera).
# - prime_decompositions: the primes of Q(zeta_d)^+ and their type in
#   Q(zeta_d), from the Dirichlet characters (ScalarAbelianField.h), against
#   the table of the explicit formulas (GENUS_HermitianPieces primes).
# - hermitian_pieces: the pieces of GENUS_HermitianPieces
#   (HermitianLattice.h, without Hecke) against those of Hecke.jl: every
#   genus of each file must be found.

# The time after which a run of GENUS_GlueIsometry is killed, a failure.
GlueIsometryTimeout:=3600;

GlueCaseTest:=function(eCase)
    local R, ours, theirs, n, sig, dmax, d, n_built;
    n_built:=0;
    if eCase.kind = "glue" then
        R:=get_glue_isometry(["enumerate", Concatenation("glue_", eCase.l1, ".txt"),
                              Concatenation("glue_", eCase.i1, ".txt"),
                              Concatenation("glue_", eCase.l2, ".txt"),
                              Concatenation("glue_", eCase.i2, ".txt"), eCase.det],
                             [], GlueIsometryTimeout);
        if is_error(R) then
            return false;
        fi;
        Print("  ", summary_field(R, "genera_of_pairs"), " genera, ",
              summary_field(R, "classes_of_pairs"), " classes (expecting ",
              eCase.genera, ", ", eCase.classes, ")\n");
        return summary_field(R, "genera_of_pairs") = eCase.genera
               and summary_field(R, "classes_of_pairs") = eCase.classes
               and summary_field(R, "complete") = "true";
    fi;
    if eCase.kind = "invol" or eCase.kind = "herm" then
        if eCase.kind = "invol" then
            R:=get_glue_isometry(["involutions", Concatenation("invol_", eCase.lat, ".txt"),
                                  eCase.r], [], GlueIsometryTimeout);
        else
            R:=get_glue_isometry(["pieces", Concatenation("invol_", eCase.lat, ".txt"), eCase.r,
                                  Concatenation("herm_", eCase.lat, "_d", eCase.d, "_b",
                                                eCase.b, ".txt")], [], GlueIsometryTimeout);
        fi;
        if is_error(R) then
            return false;
        fi;
        Print("  total mass ", summary_field(R, "total_mass"), " (expecting ", eCase.mass, ")\n");
        return summary_field(R, "total_mass") = eCase.mass
               and summary_field(R, "complete") = "true";
    fi;
    if eCase.kind = "genus_symbol_counts" then
        ours:=[];
        for n in [1..8] do
            R:=get_program_output_lines("GENUS_GenusSymbols", [eCase.mode, String(n), "1", "64"]);
            if is_error(R) then
                return false;
            fi;
            Append(ours, R);
        od;
        theirs:=CI_DataLines(eCase.file);
    elif eCase.kind = "genus_symbol_counts_signature" then
        # one run of GENUS_GenusSymbols per signature, d from 1 to the
        # largest of the file; for d <= 12 a lattice of each genus is built
        # (listsig build: the representative checks its genus under
        # SANITY_CHECK, and its symbol is compared)
        theirs:=CI_DataLines(eCase.file);
        ours:=[];
        for sig in Set(List(theirs, x -> List(SplitString(x, " ", " "){[1, 2]}, Int))) do
            dmax:=Maximum(List(Filtered(theirs, x -> List(SplitString(x, " ", " "){[1, 2]}, Int) = sig),
                               x -> Int(SplitString(x, " ", " ")[3])));
            R:=get_program_output_lines("GENUS_GenusSymbols",
                   [eCase.mode, String(sig[1]), String(sig[2]), "1", String(dmax)]);
            if is_error(R) then
                return false;
            fi;
            Append(ours, R);
            for d in [1..Minimum(12, dmax)] do
                R:=get_program_output_lines("GENUS_GenusSymbols",
                       [eCase.mode_list, String(sig[1]), String(sig[2]), String(d), "build"]);
                if is_error(R) then
                    return false;
                fi;
                if ForAny(R, x -> not EndsWith(x, " built")) then
                    Print("A representative of signature ", sig, " and determinant ", d,
                          " is not in its genus\n");
                    return false;
                fi;
                n_built:=n_built + Length(R);
            od;
        od;
        # compared as sets of lines
        Sort(ours);
        theirs:=ShallowCopy(theirs);
        Sort(theirs);
        Print("  ", n_built, " representatives built\n");
    elif eCase.kind = "hermitian_genus_counts" then
        ours:=get_program_output_lines("GENUS_HermitianPieces", ["genera", eCase.file]);
        if is_error(ours) then
            return false;
        fi;
        theirs:=List(CI_DataLines(eCase.file),
                     x -> JoinStringsWithSeparator(SplitString(x, " ", " "){[1..4]}, " "));
    elif eCase.kind = "prime_decompositions" then
        ours:=get_program_output_lines("GENUS_HermitianPieces", ["primes", "150", "100"]);
        if is_error(ours) then
            return false;
        fi;
        theirs:=CI_DataLines(eCase.file);
    elif eCase.kind = "hermitian_pieces" then
        R:=get_program_output_lines("GENUS_HermitianPieces",
                                    ["compare", eCase.file, eCase.d, eCase.b, eCase.N]);
        if is_error(R) or Length(R) = 0 then
            return false;
        fi;
        Print("  ", R[Length(R)], "\n");
        return EndsWith(R[Length(R)], "missing=0");
    else
        Error("GlueCaseTest: unknown kind ", eCase.kind);
    fi;
    Print("  ", Length(theirs), " lines, ", Length(ours), " computed\n");
    return ours = theirs;
end;

FullTest:=function()
    local ListCase, line, w, n_fail, eCase;
    ListCase:=ReadAsFunction("glue_cases.g")();
    for line in CI_DataLines("hermitian_pieces_compare_ci.txt") do
        w:=SplitString(line, " ", " ");
        Add(ListCase, rec(name:=Concatenation("hermitian_pieces ", w[4]), kind:="hermitian_pieces",
                          d:=w[1], b:=w[2], N:=w[3], file:=w[4]));
    od;
    ListCase:=CI_TierCases("glue", ListCase);
    n_fail:=0;
    for eCase in ListCase do
        CI_CaseStart("glue", eCase.name);
        Print("Case ", eCase.name, "\n");
        if GlueCaseTest(eCase) <> true then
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
