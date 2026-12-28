Read("../common.g");
Read("../access_points.g");
Print("Beginning TestLocalDensity\n");

# The local density code of src_genera (GENUS_LocalDensity) is checked here
# piece by piece, each against something computed independently of it: GAP's
# own Bernoulli numbers, the definition of the generalized Bernoulli numbers
# evaluated in GAP, class numbers, the orders of the orthogonal groups over
# F_p, and reference values computed with Sage (sage/make_density_references.py)
# from Sage's own special values.

ListArith:=AvailableArithmetics("GENUS_LocalDensity");
Print("Testing the arithmetics ", ListArith, "\n");

#
# Independent GAP versions of the quantities.
#

# The Kronecker symbol (a / n) for n > 0.
kronecker_symbol:=function(a, n)
    local res, r;
    res:=1;
    while n mod 2 = 0
    do
        n:=n / 2;
        if a mod 2 = 0 then
            return 0;
        fi;
        r:=a mod 8;
        if r = 3 or r = 5 then
            res:=-res;
        fi;
    od;
    if n = 1 then
        return res;
    fi;
    return res * Jacobi(a, n);
end;

is_fundamental_discriminant:=function(D)
    local d;
    if D = 1 or D = 0 then
        return false;
    fi;
    if D mod 4 = 1 then
        return ForAll(Collected(FactorsInt(AbsInt(D))), x->x[2]=1);
    fi;
    if D mod 4 <> 0 then
        return false;
    fi;
    d:=D / 4;
    if d mod 4 <> 2 and d mod 4 <> 3 then
        return false;
    fi;
    return ForAll(Collected(FactorsInt(AbsInt(d))), x->x[2]=1);
end;

bernoulli_polynomial_value:=function(k, x)
    return Sum([0..k], j->Binomial(k, j) * Bernoulli(j) * x^(k-j));
end;

# B_{k, chi_D} = f^{k-1} sum_{a=1}^{f} chi(a) B_k(a/f), straight from the
# definition.
generalized_bernoulli:=function(k, D)
    local f;
    f:=AbsInt(D);
    return f^(k-1) * Sum([1..f], a->kronecker_symbol(D, a) * bernoulli_polynomial_value(k, a/f));
end;

# |O(V)| for a non-degenerate quadratic space of dimension dim and
# determinant det over F_p, p odd.
orthogonal_group_order:=function(dim, det, p)
    local r, eps;
    if dim = 0 then
        return 1;
    fi;
    r:=QuoInt(dim, 2);
    if dim mod 2 = 1 then
        return 2 * p^(r*r) * Product([1..r], i->p^(2*i)-1);
    fi;
    eps:=Legendre((-1)^r * det, p);
    return 2 * p^(r*(r-1)) * (p^r - eps) * Product([1..r-1], i->p^(2*i)-1);
end;

# The density of the representations of a form S (rank m, det detS) by a
# form T (rank n, det detT) at a prime p not dividing 2 detS detT: by Witt,
# the F_p embeddings are |O(V_T)| / |O(W)|, W the orthogonal complement,
# and Hensel lifts them.
good_prime_density:=function(n, m, detS, detT, p)
    return orthogonal_group_order(n, detT, p) / orthogonal_group_order(n-m, detS*detT, p) / p^(n*m - m*(m+1)/2);
end;

#
# The checks.
#

test_bernoulli:=function(arith)
    local ListK, ListVal, n_error, i;
    ListK:=[0..40];
    ListVal:=get_genus_local_density(arith, "bernoulli", List(ListK, k->[k]));
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListK)]
    do
        if ListVal[i] <> Bernoulli(ListK[i]) then
            Print("  bernoulli k=", ListK[i], ": got ", ListVal[i], " expected ", Bernoulli(ListK[i]), "\n");
            n_error:=n_error + 1;
        fi;
    od;
    return n_error;
end;

test_generalized_bernoulli:=function(arith)
    local ListRec, ListVal, n_error, D, k, i, expected, ListClass;
    ListRec:=[];
    for D in [-200..200]
    do
        if is_fundamental_discriminant(D) then
            for k in [1..6]
            do
                Add(ListRec, [k, D]);
            od;
        fi;
    od;
    ListVal:=get_genus_local_density(arith, "generalized_bernoulli", ListRec);
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListRec)]
    do
        expected:=generalized_bernoulli(ListRec[i][1], ListRec[i][2]);
        if ListVal[i] <> expected then
            Print("  generalized_bernoulli ", ListRec[i], ": got ", ListVal[i], " expected ", expected, "\n");
            n_error:=n_error + 1;
        fi;
    od;
    # B_{1, chi_D} = -2 h(D) / w(D) for D < 0: class numbers as a check
    # that shares nothing with the definition above.
    ListClass:=[[-3, 1, 6], [-4, 1, 4], [-7, 1, 2], [-8, 1, 2], [-15, 2, 2],
                [-23, 3, 2], [-47, 5, 2], [-71, 7, 2], [-104, 6, 2], [-163, 1, 2]];
    ListVal:=get_genus_local_density(arith, "generalized_bernoulli", List(ListClass, x->[1, x[1]]));
    if is_error(ListVal) then
        return n_error + 1;
    fi;
    for i in [1..Length(ListClass)]
    do
        expected:=-2 * ListClass[i][2] / ListClass[i][3];
        if ListVal[i] <> expected then
            Print("  class number check D=", ListClass[i][1], ": got ", ListVal[i], " expected ", expected, "\n");
            n_error:=n_error + 1;
        fi;
    od;
    return n_error;
end;

test_euler_value:=function(arith)
    local ListRec, n, m, detS, detT, p, ListVal, n_error, i, expected;
    ListRec:=[];
    for n in [8, 13, 14, 16]
    do
        for m in [1..n-3]
        do
            for detS in [1, 2, 3, 4, 6]
            do
                for detT in [1, 3, 180, 243, 507]
                do
                    for p in [5, 7, 11, 17, 19, 23]
                    do
                        if (2 * detS * detT) mod p <> 0 then
                            Add(ListRec, [n, m, detS, detT, p]);
                        fi;
                    od;
                od;
            od;
        od;
    od;
    ListVal:=get_genus_local_density(arith, "euler_value", ListRec);
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListRec)]
    do
        expected:=CallFuncList(good_prime_density, ListRec[i]);
        if ListVal[i] <> expected then
            Print("  euler_value ", ListRec[i], ": got ", ListVal[i], " expected ", expected, "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  euler_value: ", Length(ListRec), " cases\n");
    return n_error;
end;

test_generic_part:=function(arith)
    local ListRef, ListVal, n_error, i;
    ListRef:=ReadAsFunction("density_generic_part.g")();
    ListVal:=get_genus_local_density(arith, "generic_part", List(ListRef, x->x{[1..4]}));
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListRef)]
    do
        if ListVal[i] <> ListRef[i][5] then
            Print("  generic_part ", ListRef[i]{[1..4]}, ": got ", ListVal[i], " expected ", ListRef[i][5], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  generic_part: ", Length(ListRef), " cases\n");
    return n_error;
end;


#
# Katsurada's Siegel series and the densities at a unimodular prime.
#

test_siegel_series:=function(arith)
    local ListRef, ListRec, ListVal, n_error, i;
    ListRef:=ReadAsFunction("density_siegel_series.g")();
    ListRec:=List(ListRef, x->Concatenation([x[1], x[2]], x[3]));
    ListVal:=get_genus_local_density(arith, "siegel_series", ListRec);
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListRef)]
    do
        if ListVal[i] <> ListRef[i][4] then
            Print("  siegel_series p=", ListRef[i][1], " S=", ListRef[i][3], ": got ", ListVal[i], " expected ", ListRef[i][4], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  siegel_series: ", Length(ListRef), " cases\n");
    return n_error;
end;

test_alpha_unimodular:=function(arith)
    local ListRef, ListRec, ListVal, n_error, i;
    ListRef:=ReadAsFunction("density_alpha_unimodular.g")();
    ListRec:=List(ListRef, x->Concatenation([x[1], x[2], x[3], x[4]], x[5]));
    ListVal:=get_genus_local_density(arith, "alpha_unimodular", ListRec);
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListRef)]
    do
        if ListVal[i] <> ListRef[i][6] then
            Print("  alpha_unimodular ", ListRef[i]{[1..4]}, " S=", ListRef[i][5], ": got ", ListVal[i], " expected ", ListRef[i][6], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  alpha_unimodular: ", Length(ListRef), " cases\n");
    return n_error;
end;

#
# Representation numbers, counted in GAP, against the whole chain
#     M_S / mass = 2 * (generic part) * prod_{p | 2 det S} alpha_p(S, T)
# for the genus of E8 (one class) and of the even unimodular lattices of
# rank 16 (two classes, E8 + E8 and D16+).
#

cartan_A:=function(n)
    return List([1..n], i->List([1..n], function(j)
        if i=j then return 2; fi;
        if AbsInt(i-j)=1 then return -1; fi;
        return 0; end));
end;

cartan_D:=function(n)
    local M;
    M:=cartan_A(n);
    M[n-1][n]:=0; M[n][n-1]:=0;
    M[n-2][n]:=-1; M[n][n-2]:=-1;
    return M;
end;

# E8 with the Bourbaki labelling: the chain 1-3-4-5-6-7-8 and 2 on 4.
cartan_E8:=function()
    local M, edges, e;
    M:=2 * IdentityMat(8);
    edges:=[[1,3],[3,4],[4,5],[5,6],[6,7],[7,8],[2,4]];
    for e in edges
    do
        M[e[1]][e[2]]:=-1;
        M[e[2]][e[1]]:=-1;
    od;
    return M;
end;

block_diagonal:=function(ListM)
    local n, M, pos, A, i, j;
    n:=Sum(List(ListM, Length));
    M:=NullMat(n, n);
    pos:=0;
    for A in ListM
    do
        for i in [1..Length(A)]
        do
            for j in [1..Length(A)]
            do
                M[pos+i][pos+j]:=A[i][j];
            od;
        od;
        pos:=pos + Length(A);
    od;
    return M;
end;

# The Gram matrix of D16+, from a Z-basis of D16 + Z (1/2, ..., 1/2).
gram_D16plus:=function()
    local gens, i, v, B;
    gens:=[];
    for i in [1..15]
    do
        v:=ListWithIdenticalEntries(16, 0);
        v[i]:=2; v[i+1]:=-2;
        Add(gens, v);
    od;
    v:=ListWithIdenticalEntries(16, 0);
    v[15]:=2; v[16]:=2;
    Add(gens, v);
    Add(gens, ListWithIdenticalEntries(16, 1));
    B:=BaseIntMat(gens) / 2;
    return B * TransposedMat(B) ;
end;

# The roots of G (both signs) and their inner products.
roots_and_products:=function(G)
    local sv, roots;
    sv:=ShortestVectors(G, 2).vectors;
    roots:=Concatenation(sv, -sv);
    return rec(roots:=roots, IP:=List(roots, x->List(roots, y->x * G * y)));
end;

# The number of ordered tuples of roots with Gram matrix S (diagonal 2):
# allowed[l] holds the roots compatible with the choices so far at the
# position l, and the last position is counted without being enumerated.
count_representations:=function(RP, S)
    local m, rec_count;
    m:=Length(S);
    rec_count:=function(k, allowed)
        local total, j, new_allowed;
        if k = m then
            return Length(allowed[m]);
        fi;
        total:=0;
        for j in allowed[k]
        do
            new_allowed:=List([k+1..m], l->Filtered(allowed[l], x->RP.IP[j][x] = S[k][l]));
            if ForAll(new_allowed, x->Length(x) > 0) then
                total:=total + rec_count(k + 1, Concatenation(List([1..k], l->[]), new_allowed));
            fi;
        od;
        return total;
    end;
    return rec_count(1, List([1..m], l->[1..Length(RP.roots)]));
end;

# 2 * (generic part) * prod_{p | 2 det S} alpha_p(S, T), T of rank n = 2k
# and determinant 1, from GENUS_LocalDensity.
predicted_mass_ratio:=function(arith, S, k)
    local m, detS, gp, ListP, ListRec, ListAlpha;
    m:=Length(S);
    detS:=DeterminantMat(S);
    gp:=get_genus_local_density(arith, "generic_part", [[2*k, m, detS, 1]]);
    if is_error(gp) then
        return fail;
    fi;
    ListP:=Set(FactorsInt(2 * detS));
    ListRec:=List(ListP, p->Concatenation([p, k, kronecker_symbol((-1)^k, p), m], Concatenation(S)));
    ListAlpha:=get_genus_local_density(arith, "alpha_unimodular", ListRec);
    if is_error(ListAlpha) then
        return fail;
    fi;
    return 2 * gp[1] * Product(ListAlpha);
end;

test_representation_numbers:=function(arith)
    local n_error, E8, RP8, G16a, G16b, RP16a, RP16b, aut_a, aut_b, mass16, ListS8, ListS16, S, truth, pred;
    n_error:=0;
    E8:=cartan_E8();
    RP8:=roots_and_products(E8);
    ListS8:=[cartan_A(1), cartan_A(2), block_diagonal([cartan_A(1), cartan_A(1)]),
             cartan_A(3), block_diagonal([cartan_A(1), cartan_A(2)]),
             block_diagonal([cartan_A(1), cartan_A(1), cartan_A(1)]),
             cartan_A(4), cartan_D(4), block_diagonal([cartan_A(2), cartan_A(2)])];
    for S in ListS8
    do
        truth:=count_representations(RP8, S);
        pred:=predicted_mass_ratio(arith, S, 4);
        if pred <> truth then
            Print("  E8, S=", S, ": counted ", truth, " predicted ", pred, "\n");
            n_error:=n_error + 1;
        fi;
    od;
    G16a:=block_diagonal([E8, E8]);
    G16b:=gram_D16plus();
    RP16a:=roots_and_products(G16a);
    RP16b:=roots_and_products(G16b);
    aut_a:=2 * 696729600^2;
    aut_b:=2^15 * Factorial(16);
    mass16:=1/aut_a + 1/aut_b;
    ListS16:=[cartan_A(1), cartan_A(2), block_diagonal([cartan_A(1), cartan_A(1)]), cartan_A(3)];
    for S in ListS16
    do
        truth:=(count_representations(RP16a, S) / aut_a + count_representations(RP16b, S) / aut_b) / mass16;
        pred:=predicted_mass_ratio(arith, S, 8);
        if pred <> truth then
            Print("  rank 16, S=", S, ": counted ", truth, " predicted ", pred, "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  representation numbers: ", Length(ListS8), " forms in E8, ", Length(ListS16), " in rank 16\n");
    return n_error;
end;


#
# Densities at the primes where T is not unimodular.
#

# A reference table whose entries are [inputs..., value]; value may be fail,
# and the C++ program must then answer fail as well.
compare_table:=function(arith, task, FileRef, f_record, n_input)
    local ListRef, ListVal, n_error, i, expected;
    ListRef:=ReadAsFunction(FileRef)();
    ListVal:=get_genus_local_density(arith, task, List(ListRef, f_record));
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListRef)]
    do
        expected:=ListRef[i][n_input + 1];
        if ListVal[i] <> expected then
            Print("  ", task, " record ", i, ": got ", ListVal[i], " expected ", expected, "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  ", task, ": ", Length(ListRef), " cases\n");
    return n_error;
end;

test_rank_one_density:=function(arith)
    return compare_table(arith, "rank_one_density", "density_rank_one_density.g",
                         x->Concatenation([x[1], x[2]], x[3], [x[4]]), 4);
end;

test_unit_chain:=function(arith)
    return compare_table(arith, "unit_chain", "density_unit_chain.g",
                         x->Concatenation([x[1], x[2]], x[3], [x[4]], x[5]), 5);
end;

# Certified values M_S / mass of completely enumerated genera: a value the
# program computes must be exact; fail (outside the unit chain) is allowed.
test_certified_mass_ratio:=function(arith)
    local ListRef, ListVal, n_error, n_covered, i;
    ListRef:=ReadAsFunction("density_certified_mass_ratio.g")();
    ListVal:=get_genus_local_density(arith, "mass_ratio",
        List(ListRef, x->Concatenation([x[1]], x[2], [x[3]], x[4])));
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    n_covered:=0;
    for i in [1..Length(ListRef)]
    do
        if ListVal[i] <> fail then
            n_covered:=n_covered + 1;
            if ListVal[i] <> ListRef[i][5] then
                Print("  certified mass ratio ", i, ": got ", ListVal[i], " expected ", ListRef[i][5], "\n");
                n_error:=n_error + 1;
            fi;
        fi;
    od;
    Print("  certified mass ratio: ", Length(ListRef), " cases, ", n_covered, " covered\n");
    if n_covered < Length(ListRef) then
        Print("  certified mass ratio: coverage dropped to ", n_covered, "\n");
        n_error:=n_error + 1;
    fi;
    return n_error;
end;

# The classes of a genus from GENUS_Enumerate, the representations counted in
# GAP class by class: M_S / mass against the densities, for genera that are
# not unimodular at the primes dividing their determinant.
enumerate_genus:=function(name)
    local TmpDir, FileO, FileE, FileNml, strNml, eProg, list_arg;
    TmpDir:=DirectoryTemporary();
    FileO:=Filename(TmpDir, "genus.out");
    FileE:=Filename(TmpDir, "genus.err");
    FileNml:=Filename(TmpDir, "genus.nml");
    eProg:=GetBinaryFilename("GENUS_Enumerate");
    # The DATA and METHOD blocks of the case, and the output in GAP to FileO.
    strNml:=StringFile(Concatenation(name, ".nml"));
    strNml:=Concatenation(strNml, "\n&SYSTEM\n");
    strNml:=Concatenation(strNml, " OutFormat = \"GAP\"\n");
    strNml:=Concatenation(strNml, " OutFile = \"", FileO, "\"\n");
    strNml:=Concatenation(strNml, "/\n");
    WriteStringFile(FileNml, strNml);
    list_arg:=[FileNml];
    run_binary_checked(eProg, list_arg, FileE);
    return ReadAsFunction(FileO)();
end;

test_enumerated_genera:=function(arith)
    local n_error, name, R, ListRP, ListS, S, truth, ListVal, i, n_checked;
    n_error:=0;
    n_checked:=0;
    ListS:=[cartan_A(1), cartan_A(2), block_diagonal([cartan_A(1), cartan_A(1)]),
            cartan_A(3), block_diagonal([cartan_A(1), cartan_A(2)]),
            block_diagonal([cartan_A(1), cartan_A(1), cartan_A(1)]), cartan_D(4),
            cartan_A(4), block_diagonal([cartan_A(2), cartan_A(2)])];
    for name in ["rank8_det9", "rank8_det25", "rank8_det8", "rank8_det12", "rank8_det16a", "rank8_det16b"]
    do
        R:=enumerate_genus(name);
        if R.complete <> true then
            Print("  ", name, ": the enumeration is not complete\n");
            return 1;
        fi;
        ListRP:=List(R.ListGram, roots_and_products);
        ListVal:=get_genus_local_density(arith, "mass_ratio",
            List(ListS, S->Concatenation([8], Concatenation(R.ListGram[1]), [Length(S)], Concatenation(S))));
        if is_error(ListVal) then
            return n_error + 1;
        fi;
        for i in [1..Length(ListS)]
        do
            if ListVal[i] = fail then
                continue;
            fi;
            S:=ListS[i];
            truth:=Sum([1..Length(R.ListGram)], j->count_representations(ListRP[j], S) / R.ListAutOrder[j]) / R.accumulated_mass;
            n_checked:=n_checked + 1;
            if ListVal[i] <> truth then
                Print("  ", name, ", S=", S, ": counted ", truth, " predicted ", ListVal[i], "\n");
                n_error:=n_error + 1;
            fi;
        od;
    od;
    Print("  enumerated genera: ", n_checked, " values checked against counted representations\n");
    return n_error;
end;

# The theta series of degree 1 (up to the norm 8) and 2 (up to 4) of the
# classes of enumerated genera (GENUS_ThetaSeries), two checks:
# - every coefficient of every class against the vectors listed by the
#   ShortestVectors of GAP, with their opposites: r(k) the number of them
#   of norm k, r([[a, b], [b, c]]) the number of the ordered pairs (x, y)
#   of norms a and c with x G y = b;
# - Siegel's theorem: the average of the coefficient over the genus,
#   weighted by 1 / |Aut|, is the mass_ratio of S = [k] or
#   [[a, b], [b, c]] (S even and positive definite, of rank below that of
#   the genus).
theta_series_gap:=function(G, N1, N2)
    local SV, V, ListNorm, r1, i, ListVa, a, b, c, P, r2, pos;
    SV:=ShortestVectors(G, N1);
    V:=Concatenation(SV.vectors, -SV.vectors);
    ListNorm:=Concatenation(SV.norms, SV.norms);
    r1:=ListWithIdenticalEntries(N1 + 1, 0);
    r1[1]:=1;
    for i in [1..Length(V)]
    do
        r1[ListNorm[i] + 1]:=r1[ListNorm[i] + 1] + 1;
    od;
    ListVa:=List([1..N2], k->V{Filtered([1..Length(V)], i->ListNorm[i] = k)});
    r2:=[[0, 0, 0, 1]];
    for c in [1..N2]
    do
        Add(r2, [0, 0, c, r1[c + 1]]);
    od;
    for a in [1..N2]
    do
        for c in [a..N2]
        do
            if Length(ListVa[a]) > 0 and Length(ListVa[c]) > 0 then
                P:=Flat(ListVa[a] * G * TransposedMat(ListVa[c]));
            else
                P:=[];
            fi;
            for b in [0..Int(a / 2)]
            do
                Add(r2, [a, b, c, Number(P, x->x = b)]);
            od;
        od;
    od;
    return rec(deg1:=r1, deg2:=r2);
end;

test_theta_series:=function(arith)
    local n_error, n_checked, N1, N2, name, R, n, Theta1, Theta2, j, ListS, ListVal, i, S, avg, e, gap;
    n_error:=0;
    n_checked:=0;
    N1:=8;
    N2:=4;
    for name in ["rank4_det116", "rank4_det120", "rank4_det129", "rank8_det9", "rank8_det25", "rank8_det8"]
    do
        R:=enumerate_genus(name);
        if R.complete <> true then
            Print("  ", name, ": the enumeration is not complete\n");
            return 1;
        fi;
        n:=Length(R.ListGram[1]);
        Theta1:=get_genus_theta_series(arith, R.ListGram, N1, 1);
        Theta2:=get_genus_theta_series(arith, R.ListGram, N2, 2);
        if is_error(Theta1) or is_error(Theta2) then
            return n_error + 1;
        fi;
        for j in [1..Length(R.ListGram)]
        do
            gap:=theta_series_gap(R.ListGram[j], N1, N2);
            if Theta1[j] <> gap.deg1 or Theta2[j] <> gap.deg2 then
                Print("  ", name, ", class ", j, ": the theta series differs from the count of GAP\n");
                n_error:=n_error + 1;
            fi;
        od;
        # Siegel's formula for the even positive definite S of rank below n
        # (the classes are even, their odd coefficients are 0)
        ListS:=List(Filtered([1..N1], IsEvenInt), k->[[k]]);
        Append(ListS, List(Filtered(Theta2[1], e->e[1] > 0 and IsEvenInt(e[1]) and IsEvenInt(e[3])
                                               and e[1] * e[3] > e[2]^2 and n > 2),
                           e->[[e[1], e[2]], [e[2], e[3]]]));
        ListVal:=get_genus_local_density(arith, "mass_ratio",
            List(ListS, S->Concatenation([n], Concatenation(R.ListGram[1]), [Length(S)], Concatenation(S))));
        if is_error(ListVal) then
            return n_error + 1;
        fi;
        for i in [1..Length(ListS)]
        do
            if ListVal[i] = fail then
                continue;
            fi;
            S:=ListS[i];
            if Length(S) = 1 then
                avg:=Sum([1..Length(R.ListGram)], j->Theta1[j][S[1][1] + 1] / R.ListAutOrder[j]);
            else
                avg:=Sum([1..Length(R.ListGram)],
                         j->First(Theta2[j], e->e{[1..3]} = [S[1][1], S[1][2], S[2][2]])[4] / R.ListAutOrder[j]);
            fi;
            avg:=avg / R.accumulated_mass;
            n_checked:=n_checked + 1;
            if ListVal[i] <> avg then
                Print("  ", name, ", S=", S, ": theta average ", avg, " predicted ", ListVal[i], "\n");
                n_error:=n_error + 1;
            fi;
        od;
    od;
    Print("  theta series: ", n_checked, " averages checked against Siegel's formula\n");
    return n_error;
end;


#
# The reduction formula against counting, two independent computations of
# alpha_p(S, T) at an odd prime with several non-unit entries of S.
#

random_unimodular:=function(rs, n)
    local U, i_op, i, j;
    U:=IdentityMat(n);
    for i_op in [1..3*n]
    do
        i:=Random(rs, [1..n]);
        j:=Random(rs, [1..n]);
        if i <> j then
            U[i]:=U[i] + Random(rs, [-1, 1]) * U[j];
        fi;
    od;
    return U;
end;

# An even form of rank n with Jordan levels 0 and 1 at p.
random_form_at_p:=function(rs, n, p)
    local blocks, rest, kind, E, U;
    blocks:=[];
    rest:=n;
    while rest > 0
    do
        kind:=Random(rs, [1..4]);
        if (kind = 2 or kind = 4) and rest < 2 then
            kind:=1;
        fi;
        if kind = 1 then
            Add(blocks, cartan_A(1)); rest:=rest - 1;
        elif kind = 2 then
            Add(blocks, cartan_A(2)); rest:=rest - 2;
        elif kind = 3 then
            Add(blocks, p * cartan_A(1)); rest:=rest - 1;
        else
            Add(blocks, p * cartan_A(2)); rest:=rest - 2;
        fi;
    od;
    E:=block_diagonal(blocks);
    U:=random_unimodular(rs, n);
    return TransposedMat(U) * E * U;
end;

# The records p n T m S, at least min_cmp of them within the budget of the
# counting.
compare_reduction_counting:=function(arith, ListRec, min_cmp)
    local ListRed, ListCnt, n_cmp, n_error, k;
    ListRed:=get_genus_local_density(arith, "reduction", ListRec);
    ListCnt:=get_genus_local_density(arith, "counting", ListRec);
    if is_error(ListRed) or is_error(ListCnt) then
        return 1;
    fi;
    n_cmp:=0;
    n_error:=0;
    for k in [1..Length(ListRec)]
    do
        if ListCnt[k] <> fail then
            n_cmp:=n_cmp + 1;
            if ListRed[k] <> ListCnt[k] then
                Print("  reduction vs counting, record ", ListRec[k], ": reduction ", ListRed[k], " counting ", ListCnt[k], "\n");
                n_error:=n_error + 1;
            fi;
        fi;
    od;
    Print("  reduction vs counting: ", Length(ListRec), " cases, ", n_cmp, " compared\n");
    if n_cmp < min_cmp then
        Print("  reduction vs counting: too few comparisons\n");
        n_error:=n_error + 1;
    fi;
    return n_error;
end;

reduction_counting_record:=function(p, T, S)
    return Concatenation([p, Length(T)], Concatenation(T), [Length(S)], Concatenation(S));
end;

# The S with two non-unit entries: counting is cheap there; three or more are
# checked through the certified values of test_certified_mass_ratio
two_non_unit_forms:=p->[block_diagonal([p * cartan_A(1), p * cartan_A(1)]),
                        p * cartan_A(2),
                        block_diagonal([p * cartan_A(1), p^2 * cartan_A(1)])];

test_reduction_vs_counting:=function(arith)
    local rs, ListRec, p, i, n, T, S;
    rs:=RandomSource(IsMersenneTwister, 20261029);
    ListRec:=[];
    for p in [3, 5, 7]
    do
        for i in [1..12]
        do
            n:=Random(rs, [5..8]);
            T:=random_form_at_p(rs, n, p);
            for S in two_non_unit_forms(p)
            do
                if n - Length(S) >= 2 then
                    Add(ListRec, reduction_counting_record(p, T, S));
                fi;
            od;
        od;
    od;
    return compare_reduction_counting(arith, ListRec, 20);
end;

# The records of a few seconds, for the tier of the scheduled CI: T unimodular
# at 3 of rank 4, then with one and two entries of valuation 1.
test_reduction_vs_counting_small:=function(arith)
    local A1x4, S1, ListRec;
    A1x4:=List([1..4], i->cartan_A(1));
    S1:=two_non_unit_forms(3)[1];
    ListRec:=List(two_non_unit_forms(3), S->reduction_counting_record(3, block_diagonal(A1x4), S));
    Add(ListRec, reduction_counting_record(3, block_diagonal(Concatenation(A1x4, [3 * cartan_A(1)])), S1));
    Add(ListRec, reduction_counting_record(3, block_diagonal([cartan_A(2), cartan_A(2)]), S1));
    return compare_reduction_counting(arith, ListRec, 5);
end;


#
# The gluing into a unimodular lattice: against exhaustive counting at p = 2,
# against the reduction formula at odd p, against certified values and
# counted representations at even determinants.
#

# A tiny even form with structure at 2.
random_tiny_form_at_2:=function(rs, n)
    local blocks, rest, kind, U;
    blocks:=[];
    rest:=n;
    while rest > 0
    do
        kind:=Random(rs, [1..4]);
        if kind = 2 and rest < 2 then
            kind:=1;
        fi;
        if kind = 1 then
            Add(blocks, cartan_A(1)); rest:=rest - 1;
        elif kind = 2 then
            Add(blocks, cartan_A(2)); rest:=rest - 2;
        elif kind = 3 then
            Add(blocks, 2 * cartan_A(1)); rest:=rest - 1;
        else
            Add(blocks, [[6]]); rest:=rest - 1;
        fi;
    od;
    U:=random_unimodular(rs, n);
    return TransposedMat(U) * block_diagonal(blocks) * U;
end;

test_overlattice_vs_brute_force:=function(arith)
    local rs, ListRecO, ListRecB, ListM, i, n, T, S, k, ListO, ListB, n_cmp, n_error, j;
    rs:=RandomSource(IsMersenneTwister, 20261030);
    ListRecO:=[];
    ListRecB:=[];
    ListM:=[];
    for i in [1..24]
    do
        n:=Random(rs, [3, 4]);
        T:=random_tiny_form_at_2(rs, n);
        if i mod 3 = 0 and n = 4 then
            S:=block_diagonal([cartan_A(1), cartan_A(1)]);
            k:=3;
        elif i mod 3 = 1 then
            S:=cartan_A(1);
            k:=4;
        else
            S:=[[4]];
            k:=4;
        fi;
        Add(ListRecO, Concatenation([2, n], Concatenation(T), [Length(S)], Concatenation(S)));
        Add(ListRecB, Concatenation([2, k, n], Concatenation(T), [Length(S)], Concatenation(S)));
        Add(ListM, Length(S));
    od;
    ListO:=get_genus_local_density(arith, "overlattice", ListRecO);
    ListB:=get_genus_local_density(arith, "brute_force", ListRecB);
    if is_error(ListO) or is_error(ListB) then
        return 1;
    fi;
    n_cmp:=0;
    n_error:=0;
    for j in [1..Length(ListRecO)]
    do
        if ListB[j] <> fail and ListO[j] <> fail then
            n_cmp:=n_cmp + 1;
            # the convention at p = 2: 2^{m-1} times the density of the definition
            if ListO[j] <> 2^(ListM[j] - 1) * ListB[j] then
                Print("  overlattice vs brute force, record ", ListRecO[j], ": overlattice ", ListO[j], " brute force ", ListB[j], "\n");
                n_error:=n_error + 1;
            fi;
        fi;
    od;
    Print("  overlattice vs brute force: ", Length(ListRecO), " cases, ", n_cmp, " compared\n");
    if n_cmp < 12 then
        Print("  overlattice vs brute force: too few comparisons\n");
        n_error:=n_error + 1;
    fi;
    return n_error;
end;


# An even form of rank n at p with at most two non-unimodular blocks, so that
# the overlattices of the negated non-unimodular part stay few.
random_form_at_p_small_tail:=function(rs, n, p)
    local blocks, rest, n_tail, kind, U;
    blocks:=[];
    rest:=n;
    n_tail:=0;
    while rest > 0
    do
        kind:=Random(rs, [1..4]);
        if kind >= 3 and n_tail >= 2 then
            kind:=kind - 2;
        fi;
        if (kind = 2 or kind = 4) and rest < 2 then
            kind:=1;
        fi;
        if kind = 1 then
            Add(blocks, cartan_A(1)); rest:=rest - 1;
        elif kind = 2 then
            Add(blocks, cartan_A(2)); rest:=rest - 2;
        elif kind = 3 then
            Add(blocks, p * cartan_A(1)); rest:=rest - 1; n_tail:=n_tail + 1;
        else
            Add(blocks, p * cartan_A(2)); rest:=rest - 2; n_tail:=n_tail + 1;
        fi;
    od;
    U:=random_unimodular(rs, n);
    return TransposedMat(U) * block_diagonal(blocks) * U;
end;

test_overlattice_vs_reduction:=function(arith)
    local rs, ListRec, p, i, n, T, S, ListO, ListR, n_cmp, n_error, j;
    rs:=RandomSource(IsMersenneTwister, 20261031);
    ListRec:=[];
    for p in [3, 5, 7]
    do
        for i in [1..10]
        do
            n:=Random(rs, [6..10]);
            T:=random_form_at_p_small_tail(rs, n, p);
            for S in [cartan_A(1), cartan_A(2), block_diagonal([p * cartan_A(1), p * cartan_A(1)]),
                      block_diagonal([cartan_A(1), cartan_A(2), p * cartan_A(1)])]
            do
                if n - Length(S) >= 3 then
                    Add(ListRec, Concatenation([p, n], Concatenation(T), [Length(S)], Concatenation(S)));
                fi;
            od;
        od;
    od;
    ListO:=get_genus_local_density(arith, "overlattice", ListRec);
    ListR:=get_genus_local_density(arith, "reduction", ListRec);
    if is_error(ListO) or is_error(ListR) then
        return 1;
    fi;
    n_cmp:=0;
    n_error:=0;
    for j in [1..Length(ListRec)]
    do
        if ListO[j] <> fail then
            n_cmp:=n_cmp + 1;
            if ListO[j] <> ListR[j] then
                Print("  overlattice vs reduction, record ", ListRec[j], ": overlattice ", ListO[j], " reduction ", ListR[j], "\n");
                n_error:=n_error + 1;
            fi;
        fi;
    od;
    Print("  overlattice vs reduction: ", Length(ListRec), " cases, ", n_cmp, " compared\n");
    if n_cmp < 40 then
        Print("  overlattice vs reduction: too few comparisons\n");
        n_error:=n_error + 1;
    fi;
    return n_error;
end;

test_certified_mass_ratio_even:=function(arith)
    local ListRef, ListVal, n_error, i;
    ListRef:=ReadAsFunction("density_certified_mass_ratio_even.g")();
    ListVal:=get_genus_local_density(arith, "mass_ratio",
        List(ListRef, x->Concatenation([x[1]], x[2], [x[3]], x[4])));
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListRef)]
    do
        if ListVal[i] <> ListRef[i][5] then
            Print("  certified mass ratio (even det) ", i, ": got ", ListVal[i], " expected ", ListRef[i][5], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  certified mass ratio (even det): ", Length(ListRef), " cases\n");
    return n_error;
end;


#
# The mass of a genus (Conway-Sloane): against Sage's Genus.mass, and
# against the masses certified by the enumeration of the rank-8 genera; the
# canonical 2-adic symbol it is read from, against Sage's.
#

test_genus_mass:=function(arith)
    local ListRef, ListVal, n_error, i, name, ListName, ListMass, eLatt, n;
    ListRef:=ReadAsFunction("density_genus_mass.g")();
    ListVal:=get_genus_local_density(arith, "genus_mass",
        List(ListRef, x->Concatenation([x[1]], x[2])));
    if is_error(ListVal) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListRef)]
    do
        if ListVal[i] <> ListRef[i][3] then
            Print("  genus mass ", i, ": got ", ListVal[i], " expected ", ListRef[i][3], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    ListName:=["E8", "rank8_det9", "rank8_det25", "rank8_det8", "rank8_det12", "rank8_det16a", "rank8_det16b"];
    ListMass:=List(ListName, name->EvalString(Concatenation("[", ReplacedString(Chomp(StringFile(Concatenation(name, "_mass.txt"))), " ", ","), "]")));
    ListVal:=get_genus_local_density(arith, "genus_mass",
        List(ListName, function(name)
            local G;
            G:=ReadListMatrixFile(Concatenation(name, "_lattice.txt"))[1];
            return Concatenation([Length(G)], Concatenation(G));
        end));
    if is_error(ListVal) then
        return n_error + 1;
    fi;
    for i in [1..Length(ListName)]
    do
        if ListVal[i] <> ListMass[i][1] / ListMass[i][2] then
            Print("  genus mass of ", ListName[i], ": got ", ListVal[i], " expected ", ListMass[i], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    ListVal:=get_genus_local_density(arith, "two_adic_symbol",
        List(ListRef, x->Concatenation([x[1]], x[2])));
    if is_error(ListVal) then
        return n_error + 1;
    fi;
    for i in [1..Length(ListRef)]
    do
        if ListVal[i][2] <> ListRef[i][4] or ListVal[i][3] <> ListRef[i][4] then
            Print("  canonical 2-adic symbol ", i, ": got ", ListVal[i][2], " and ", ListVal[i][3], " (modular) expected ", ListRef[i][4], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  genus mass: ", Length(ListRef), " Sage values and canonical 2-adic symbols, ", Length(ListName), " enumerated genera\n");
    return n_error;
end;

#
# Root lattices of rank n - 2 to n: Siegel's constant is halved at n - m = 1,
# and at m = n the representation mass is a count of overlattices.
#

test_certified_high_rank:=function(arith)
    local R, ListVal, n_error, i;
    R:=ReadAsFunction("density_certified_high_rank.g")();
    n_error:=0;
    ListVal:=get_genus_local_density(arith, "mass_ratio",
        List(R.high, x->Concatenation([x[1]], x[2], [x[3]], x[4])));
    if is_error(ListVal) then
        return 1;
    fi;
    for i in [1..Length(R.high)]
    do
        if ListVal[i] <> R.high[i][5] then
            Print("  certified high rank ", i, ": got ", ListVal[i], " expected ", R.high[i][5], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    ListVal:=get_genus_local_density(arith, "full_rank_mass",
        List(R.full, x->Concatenation([x[1]], x[2], x[3])));
    if is_error(ListVal) then
        return n_error + 1;
    fi;
    for i in [1..Length(R.full)]
    do
        if ListVal[i] <> R.full[i][4] then
            Print("  certified full rank ", i, ": got ", ListVal[i], " expected ", R.full[i][4], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  certified high rank: ", Length(R.high), " mass ratios, ", Length(R.full), " full rank masses\n");
    return n_error;
end;

# The ADE root lattices of rank n with at most max_comp components, as Gram
# matrices.
root_lattices_of_rank:=function(n, max_comp)
    local irreducible, result, rec_build;
    irreducible:=function(r)
        local L;
        L:=[cartan_A(r)];
        if r >= 4 then
            Add(L, cartan_D(r));
        fi;
        if r in [6, 7, 8] then
            Add(L, cartan_E8(){[1..r]}{[1..r]});
        fi;
        return L;
    end;
    result:=[];
    # components of non-increasing rank, to list every type once up to order
    rec_build:=function(chosen, rest, max_rank)
        local r, C;
        if rest = 0 then
            Add(result, block_diagonal(chosen));
            return;
        fi;
        if Length(chosen) = max_comp then
            return;
        fi;
        for r in [1..Minimum(rest, max_rank)]
        do
            for C in irreducible(r)
            do
                rec_build(Concatenation(chosen, [C]), rest - r, r);
            od;
        od;
    end;
    rec_build([], n, n);
    return result;
end;

# the counted masses do not depend on the arithmetic: computed once
full_rank_counted:=rec();

test_full_rank_enumerated:=function(arith)
    local ListS, n_error, n_nonzero, name, R, ListRP, ListVal, truth, i, detT, detS, n_rootS;
    # with many small components the counting of root tuples in GAP is slow
    ListS:=root_lattices_of_rank(8, 3);
    n_error:=0;
    n_nonzero:=0;
    for name in ["rank8_det9", "rank8_det25", "rank8_det8", "rank8_det12", "rank8_det16a", "rank8_det16b"]
    do
        R:=enumerate_genus(name);
        if R.complete <> true then
            Print("  ", name, ": the enumeration is not complete\n");
            return 1;
        fi;
        ListRP:=List(R.ListGram, roots_and_products);
        ListVal:=get_genus_local_density(arith, "full_rank_mass",
            List(ListS, S->Concatenation([8], Concatenation(R.ListGram[1]), Concatenation(S))));
        if is_error(ListVal) then
            return n_error + 1;
        fi;
        detT:=DeterminantMat(R.ListGram[1]);
        if not IsBound(full_rank_counted.(name)) then
            full_rank_counted.(name):=[];
        fi;
        for i in [1..Length(ListS)]
        do
            if not IsBound(full_rank_counted.(name)[i]) then
                # S embeds in L only if L contains S with square index, and
                # then the roots of S are among those of L
                detS:=DeterminantMat(ListS[i]);
                n_rootS:=Length(roots_and_products(ListS[i]).roots);
                if detS mod detT <> 0 or not IsSquareInt(detS / detT) then
                    full_rank_counted.(name)[i]:=0;
                else
                    full_rank_counted.(name)[i]:=Sum(Filtered([1..Length(R.ListGram)], j->Length(ListRP[j].roots) >= n_rootS),
                        j->count_representations(ListRP[j], ListS[i]) / R.ListAutOrder[j]);
                fi;
            fi;
            truth:=full_rank_counted.(name)[i];
            if truth <> 0 then
                n_nonzero:=n_nonzero + 1;
            fi;
            if ListVal[i] <> truth then
                Print("  ", name, ", S=", ListS[i], ": counted ", truth, " predicted ", ListVal[i], "\n");
                n_error:=n_error + 1;
            fi;
        od;
    od;
    Print("  full rank on enumerated genera: ", Length(ListS), " root lattices, ", n_nonzero, " non-zero masses\n");
    if n_nonzero < 6 then
        Print("  full rank on enumerated genera: too few non-zero masses\n");
        n_error:=n_error + 1;
    fi;
    return n_error;
end;

#
# The embedding numbers r(R, T) of root lattices, and the masses x_T of the
# lattices of a genus by type of root system, x_0 that of the root-free ones.
#

ade_type_name:=function(ListComp)
    if Length(ListComp) = 0 then
        return "0";
    fi;
    return JoinStringsWithSeparator(List(ListComp, c->Concatenation(c[1], String(c[2]))), "+");
end;

ade_gram_of_name:=function(name)
    local blocks, comp, letter, r;
    if name = "0" then
        return [];
    fi;
    blocks:=[];
    for comp in SplitString(name, "+")
    do
        letter:=comp{[1]};
        r:=Int(comp{[2..Length(comp)]});
        if letter = "A" then
            Add(blocks, cartan_A(r));
        elif letter = "D" then
            Add(blocks, cartan_D(r));
        else
            Add(blocks, cartan_E8(){[1..r]}{[1..r]});
        fi;
    od;
    return block_diagonal(blocks);
end;

# The ADE type names of rank at most n with at most max_comp components,
# components sorted as in RootEmbeddings.h (letter, then rank).
ade_type_names:=function(n, max_comp)
    local irr, result, rec_build;
    irr:=Concatenation(List([1..n], r->["A", r]), List([4..n], r->["D", r]),
                       List(Filtered([6..8], r->r <= n), r->["E", r]));
    result:=[];
    rec_build:=function(chosen, rest, start)
        local i;
        if Length(chosen) > 0 then
            Add(result, ade_type_name(chosen));
        fi;
        if Length(chosen) = max_comp then
            return;
        fi;
        for i in [start..Length(irr)]
        do
            if irr[i][2] <= rest then
                rec_build(Concatenation(chosen, [irr[i]]), rest - irr[i][2], i);
            fi;
        od;
    end;
    rec_build([], n, 1);
    return result;
end;

test_root_embedding:=function(arith)
    local ListRef, ListVal, n_error, i, ListName, ListPair, R, T, RP, truth, n_nonzero;
    n_error:=0;
    ListRef:=ReadAsFunction("density_root_embedding.g")();
    ListVal:=get_genus_local_density(arith, "root_embedding", List(ListRef, x->[x[1], x[2]]));
    if is_error(ListVal) then
        return 1;
    fi;
    for i in [1..Length(ListRef)]
    do
        if ListVal[i] <> ListRef[i][3] then
            Print("  r(", ListRef[i][1], ", ", ListRef[i][2], "): got ", ListVal[i], " expected ", ListRef[i][3], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    # counted in GAP, as tuples of roots of T with the Gram matrix of R
    ListName:=ade_type_names(5, 3);
    ListPair:=[];
    for T in ListName
    do
        for R in Concatenation(["0"], ListName)
        do
            if Length(ade_gram_of_name(R)) <= Length(ade_gram_of_name(T)) then
                Add(ListPair, [R, T]);
            fi;
        od;
    od;
    ListVal:=get_genus_local_density(arith, "root_embedding", ListPair);
    if is_error(ListVal) then
        return n_error + 1;
    fi;
    n_nonzero:=0;
    for i in [1..Length(ListPair)]
    do
        if ListPair[i][1] = "0" then
            truth:=1;
        else
            RP:=roots_and_products(ade_gram_of_name(ListPair[i][2]));
            truth:=count_representations(RP, ade_gram_of_name(ListPair[i][1]));
        fi;
        if truth <> 0 then
            n_nonzero:=n_nonzero + 1;
        fi;
        if ListVal[i] <> truth then
            Print("  r(", ListPair[i][1], ", ", ListPair[i][2], "): got ", ListVal[i], " counted ", truth, "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  root embedding: ", Length(ListRef), " Julia values, ", Length(ListPair), " counted (", n_nonzero, " non-zero)\n");
    return n_error;
end;

ade_number_roots:=function(name)
    if name = "0" then
        return 0;
    fi;
    return Length(roots_and_products(ade_gram_of_name(name)).roots);
end;

# On the genera ListName, at least min_root_free of them with root-free
# lattices.
root_free_mass_of_genera:=function(arith, ListName, min_root_free)
    local n_error, name, R, ListVal, val, by_roots_truth, by_roots, j, nr, t, n_root_free;
    n_error:=0;
    n_root_free:=0;
    for name in ListName
    do
        if name = "E8" then
            R:=rec(complete:=true, ListGram:=[ReadListMatrixFile("E8_lattice.txt")[1]], ListAutOrder:=[696729600], accumulated_mass:=1/696729600);
        else
            R:=enumerate_genus(name);
        fi;
        if R.complete <> true then
            Print("  ", name, ": the enumeration is not complete\n");
            return 1;
        fi;
        ListVal:=get_genus_local_density(arith, "root_free_mass",
            [Concatenation([Length(R.ListGram[1])], Concatenation(R.ListGram[1]))]);
        if is_error(ListVal) then
            return n_error + 1;
        fi;
        val:=ListVal[1];
        by_roots_truth:=rec();
        for j in [1..Length(R.ListGram)]
        do
            nr:=String(Length(roots_and_products(R.ListGram[j]).roots));
            if not IsBound(by_roots_truth.(nr)) then
                by_roots_truth.(nr):=0;
            fi;
            by_roots_truth.(nr):=by_roots_truth.(nr) + 1 / R.ListAutOrder[j];
        od;
        by_roots:=rec();
        for t in val[3]
        do
            nr:=String(ade_number_roots(t[1]));
            if not IsBound(by_roots.(nr)) then
                by_roots.(nr):=0;
            fi;
            by_roots.(nr):=by_roots.(nr) + t[2];
        od;
        if val[1] <> Sum(R.ListAutOrder, a->1/a) then
            Print("  ", name, ": mass ", val[1], " expected ", Sum(R.ListAutOrder, a->1/a), "\n");
            n_error:=n_error + 1;
        fi;
        if by_roots <> by_roots_truth then
            Print("  ", name, ": masses by number of roots ", by_roots, " expected ", by_roots_truth, "\n");
            n_error:=n_error + 1;
        fi;
        if val[2] <> 0 then
            n_root_free:=n_root_free + 1;
        fi;
    od;
    Print("  root-free mass: ", Length(ListName), " enumerated genera, ", n_root_free, " with root-free lattices\n");
    if n_root_free < min_root_free then
        Print("  root-free mass: the rank-4 genera should have root-free lattices\n");
        n_error:=n_error + 1;
    fi;
    return n_error;
end;

test_root_free_mass:=arith->root_free_mass_of_genera(arith,
    ["E8", "rank8_det9", "rank8_det25", "rank8_det8", "rank8_det12", "rank8_det16a", "rank8_det16b",
     "rank4_det116", "rank4_det120", "rank4_det129"], 3);
# two of them, for the tier of the scheduled CI
test_root_free_mass_small:=arith->root_free_mass_of_genera(arith, ["E8", "rank4_det129"], 1);

#
# Determinants beyond 64 bits. Scaling S and T by c leaves the mass ratio
# unchanged: for T = c E8 and S = (c a) it is 240 sigma_3(a/2), the number of
# vectors of norm a of E8. The mass of the genus of c L is that of L, and the
# number of overlattices c E8 of c E8 is one.
#
test_large_determinants:=function(arith)
    local n_error, E8, ListCA, ListVal, ListC, i, truth;
    n_error:=0;
    E8:=cartan_E8();
    ListCA:=[[1, 2^61], [1, 2^62], [1, 2*3^39], [1, 2^70], [210, 6], [210, 286], [30030, 6], [2^10, 14]];
    ListVal:=get_genus_local_density(arith, "mass_ratio",
        List(ListCA, x->Concatenation([8], Concatenation(x[1] * E8), [1], [x[1] * x[2]])));
    if is_error(ListVal) then
        return 1;
    fi;
    for i in [1..Length(ListCA)]
    do
        truth:=240 * Sum(DivisorsInt(ListCA[i][2] / 2), d->d^3);
        if ListVal[i] <> truth then
            Print("  mass ratio, [c, a]=", ListCA[i], ": got ", ListVal[i], " expected ", truth, "\n");
            n_error:=n_error + 1;
        fi;
    od;
    ListC:=[1, 6, 2^7, 210, 2^10, 30030, 3^30];
    ListVal:=get_genus_local_density(arith, "genus_mass",
        List(ListC, c->Concatenation([8], Concatenation(c * E8))));
    if is_error(ListVal) then
        return n_error + 1;
    fi;
    for i in [1..Length(ListC)]
    do
        if ListVal[i] <> 1 / 696729600 then
            Print("  genus mass, c=", ListC[i], ": got ", ListVal[i], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    ListVal:=get_genus_local_density(arith, "full_rank_mass",
        List(ListC, c->Concatenation([8], Concatenation(c * E8), Concatenation(c * E8))));
    if is_error(ListVal) then
        return n_error + 1;
    fi;
    for i in [1..Length(ListC)]
    do
        if ListVal[i] <> 1 then
            Print("  full rank mass, c=", ListC[i], ": got ", ListVal[i], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  large determinants: ", Length(ListCA) + 2 * Length(ListC), " values\n");
    return n_error;
end;

#
# Densities over a number field K = Q(theta) at an odd prime P
# (field_density, LocalDensityField.h).
#

# A field record: the polynomial f (coefficients c_0, ..., c_d), the prime
# p, the index of P (or the level k), T and S as lists of d matrices.
field_record:=function(f, p, i, ListT, ListS)
    return Concatenation([Length(f) - 1], f, [p, i, Length(ListT[1])],
                         Concatenation(List(ListT, Flat)), [Length(ListS[1])],
                         Concatenation(List(ListS, Flat)));
end;

# Over Q (f = x), the density of the field code and that of the Z code (the
# reduction formula) on the records of density_unit_chain.g.
test_field_over_Q:=function(arith)
    local ListRef, ListZ, ListF, n_error, i;
    ListRef:=ReadAsFunction("density_unit_chain.g")();
    ListZ:=get_genus_local_density(arith, "reduction",
        List(ListRef, x->Concatenation([x[1], x[2]], x[3], [x[4]], x[5])));
    ListF:=get_genus_local_density(arith, "field_density",
        List(ListRef, x->Concatenation([1, 0, 1, x[1], 0, x[2]], x[3], [x[4]], x[5])));
    if is_error(ListZ) or is_error(ListF) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListRef)]
    do
        if ListF[i] <> ListZ[i] then
            Print("  field over Q, record ", i, ": ", ListF[i], " and ", ListZ[i], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    Print("  field_density over Q: ", Length(ListRef), " cases\n");
    return n_error;
end;

# At an inert prime: the density against exhaustive counting modulo p^k,
# over Q(i) at 3 (q = 9, where every unit of Z_3 is a square) and over
# Q(sqrt 2) at 5 (q = 25), T of rank 2 and 3 and S of rank 1, with theta
# in the entries. The counting fails when it does not stabilize at k; at
# least one case of each field must be compared.
test_field_inert:=function(arith)
    local n_error, ListCase, eCase, ListD, ListB, i, n_cmp;
    n_error:=0;
    ListCase:=[
      rec(f:=[1, 0, 1], p:=3, k:=3,
          ListT:=[[[[1,0],[0,3]], [[0,0],[0,0]]],
                  [[[1,0],[0,0]], [[1,0],[0,3]]],
                  [[[2,0],[0,6]], [[0,1],[1,0]]],
                  [[[3,0],[0,1]], [[0,0],[0,3]]]],
          ListS:=[[[[2]], [[0]]], [[[3]], [[0]]], [[[0]], [[1]]],
                  [[[6]], [[0]]], [[[9]], [[0]]], [[[1]], [[1]]],
                  [[[0]], [[3]]]]),
      rec(f:=[1, 0, 1], p:=3, k:=2,
          ListT:=[[[[1,0,0],[0,1,0],[0,0,3]], [[0,0,0],[0,0,0],[0,0,0]]],
                  [[[1,0,0],[0,0,0],[0,0,1]], [[0,0,0],[0,1,0],[0,0,1]]]],
          ListS:=[[[[1]], [[0]]], [[[0]], [[1]]], [[[3]], [[0]]]]),
      rec(f:=[-2, 0, 1], p:=5, k:=2,
          ListT:=[[[[1,0],[0,0]], [[0,0],[0,1]]],
                  [[[1,0],[0,5]], [[0,0],[0,0]]],
                  [[[2,0],[0,0]], [[0,1],[1,0]]]],
          ListS:=[[[[1]], [[0]]], [[[0]], [[1]]], [[[5]], [[0]]],
                  [[[3]], [[0]]]])];
    for eCase in ListCase
    do
        ListD:=[];
        ListB:=[];
        for i in Cartesian(eCase.ListT, eCase.ListS)
        do
            Add(ListD, field_record(eCase.f, eCase.p, 0, i[1], i[2]));
            Add(ListB, field_record(eCase.f, eCase.p, eCase.k, i[1], i[2]));
        od;
        ListD:=get_genus_local_density(arith, "field_density", ListD);
        ListB:=get_genus_local_density(arith, "field_brute_force", ListB);
        if is_error(ListD) or is_error(ListB) then
            return 1;
        fi;
        n_cmp:=0;
        for i in [1..Length(ListD)]
        do
            if ListB[i] <> fail then
                n_cmp:=n_cmp + 1;
                if ListB[i] <> ListD[i] then
                    Print("  inert prime ", eCase.p, " of ", eCase.f, ", record ", i,
                          ": density ", ListD[i], " counting ", ListB[i], "\n");
                    n_error:=n_error + 1;
                fi;
            fi;
        od;
        Print("  inert prime ", eCase.p, " of ", eCase.f, ": ", n_cmp, " of ",
              Length(ListD), " cases counted\n");
        if n_cmp = 0 then
            n_error:=n_error + 1;
        fi;
    od;
    return n_error;
end;

# At a split prime p of a quadratic field, K_P = Q_p with theta -> r, r a
# root of f modulo p^N: the densities at the two primes over p are those of
# the Z code on T and S with theta replaced by the two roots (as a set, the
# order of the primes being that of the factors modulo p). And a prime where
# Z_p[theta] is not maximal gives fail.
test_field_split:=function(arith)
    local n_error, ListCase, eCase, N, pN, roots, subst, ListF, ListZ, eT, eS,
          i, j, val;
    n_error:=0;
    N:=8;
    ListCase:=[
      rec(f:=[1, 0, 1], p:=5, a:=-1,
          ListT:=[[[[1,0],[0,5]], [[0,1],[1,0]]],
                  [[[1,0,0],[0,5,0],[0,0,25]], [[0,0,0],[0,1,0],[0,0,0]]]],
          ListS:=[[[[5]], [[0]]], [[[1]], [[1]]], [[[2,0],[0,0]], [[0,0],[0,5]]]]),
      rec(f:=[1, 0, 1], p:=13, a:=-1,
          ListT:=[[[[1,0,0],[0,13,0],[0,0,1]], [[0,0,0],[0,0,0],[0,0,1]]]],
          ListS:=[[[[13]], [[0]]], [[[0]], [[13]]]]),
      rec(f:=[-7, 0, 1], p:=3, a:=7,
          ListT:=[[[[1,0],[0,3]], [[0,0],[0,1]]]],
          ListS:=[[[[3]], [[0]]], [[[0]], [[1]]], [[[1]], [[0]]]])];
    for eCase in ListCase
    do
        pN:=eCase.p^N;
        roots:=RootsMod(eCase.a, 2, pN);
        subst:=function(L, r)
            return List(L[1] + r * L[2], row->List(row, x->x mod pN));
        end;
        for eT in eCase.ListT
        do
            for eS in eCase.ListS
            do
                if Length(eS[1]) > Length(eT[1]) then
                    continue;
                fi;
                ListF:=get_genus_local_density(arith, "field_density",
                    List([0, 1], i->field_record(eCase.f, eCase.p, i, eT, eS)));
                ListZ:=get_genus_local_density(arith, "reduction",
                    List(roots, r->Concatenation([eCase.p, Length(eT[1])],
                        Flat(subst(eT, r)), [Length(eS[1])], Flat(subst(eS, r)))));
                if is_error(ListF) or is_error(ListZ) then
                    return 1;
                fi;
                if SortedList(ListF) <> SortedList(ListZ) then
                    Print("  split prime ", eCase.p, " of ", eCase.f, ", T=", eT,
                          " S=", eS, ": ", ListF, " and ", ListZ, "\n");
                    n_error:=n_error + 1;
                fi;
            od;
        od;
    od;
    # theta = 3 sqrt 2: Z_3[theta] is not maximal at 3
    val:=get_genus_local_density(arith, "field_density",
        [field_record([-18, 0, 1], 3, 0, [[[1]], [[0]]], [[[1]], [[0]]])]);
    if is_error(val) or val <> [fail] then
        Print("  the non maximal Z_3[3 sqrt 2] gave ", val, "\n");
        n_error:=n_error + 1;
    fi;
    Print("  split primes and a non maximal order: done\n");
    return n_error;
end;

# At a dyadic prime, and at an odd ramified prime: field_density (by the
# formula at an odd prime, by counting at a dyadic one), field_counting
# and field_brute_force, which counts in O_K / p^k = (Z / p^k)[x] / (f) at a
# prime alone over p (independent of the Hensel factor and of the Jordan
# splitting). The dyadic primes: (1 + i) of Q(i) and (sqrt 2) of Q(sqrt 2),
# ramified, and 2 inert in Q(sqrt 5) (q = 4); T and S even. The odd
# ramified primes: (sqrt 3) of Q(sqrt 3) and (sqrt 5) of Q(sqrt 5). A value
# that is not fail must agree with the others, and at least one case of
# each field must be compared.
# The comparison on a list of cases.
compare_field_cases:=function(arith, ListCase)
    local n_error, eCase, ListD, ListC, ListB, i, n_cmp;
    n_error:=0;
    for eCase in ListCase
    do
        ListD:=[];
        ListB:=[];
        for i in Cartesian(eCase.ListT, eCase.ListS)
        do
            Add(ListD, field_record(eCase.f, eCase.p, 0, i[1], i[2]));
            Add(ListB, field_record(eCase.f, eCase.p, eCase.k, i[1], i[2]));
        od;
        # at p = 2 field_density is the counting itself
        if eCase.p = 2 then
            ListC:=List(ListD, x->fail);
        else
            ListC:=get_genus_local_density(arith, "field_counting", ListD);
        fi;
        ListD:=get_genus_local_density(arith, "field_density", ListD);
        ListB:=get_genus_local_density(arith, "field_brute_force", ListB);
        if is_error(ListD) or is_error(ListC) or is_error(ListB) then
            return 1;
        fi;
        n_cmp:=0;
        for i in [1..Length(ListD)]
        do
            if ListD[i] <> fail and ListC[i] <> fail and ListD[i] <> ListC[i] then
                Print("  prime ", eCase.p, " of ", eCase.f, ", record ", i,
                      ": density ", ListD[i], " counting ", ListC[i], "\n");
                n_error:=n_error + 1;
            fi;
            if ListB[i] <> fail and ListD[i] <> fail then
                n_cmp:=n_cmp + 1;
                if ListB[i] <> ListD[i] then
                    Print("  prime ", eCase.p, " of ", eCase.f, ", record ", i,
                          ": density ", ListD[i], " brute force ", ListB[i], "\n");
                    n_error:=n_error + 1;
                fi;
            fi;
        od;
        Print("  prime ", eCase.p, " of ", eCase.f, ": ", n_cmp, " of ",
              Length(ListD), " cases against the brute force\n");
        if n_cmp = 0 then
            n_error:=n_error + 1;
        fi;
    od;
    return n_error;
end;

# The dyadic and odd ramified cases, all of them (the benchmark).
test_field_ramified_dyadic:=function(arith)
    return compare_field_cases(arith, [
      rec(f:=[1, 0, 1], p:=2, k:=5,
          ListT:=[[[[2,1],[1,2]], [[0,0],[0,0]]],
                  [[[2,0],[0,0]], [[0,0],[0,2]]],
                  [[[2,1],[1,2]], [[0,1],[1,0]]]],
          ListS:=[[[[2]], [[0]]], [[[0]], [[2]]], [[[2]], [[2]]], [[[6]], [[0]]]]),
      rec(f:=[-2, 0, 1], p:=2, k:=5,
          ListT:=[[[[2,1],[1,2]], [[0,0],[0,0]]],
                  [[[2,0],[0,0]], [[0,0],[0,2]]]],
          ListS:=[[[[2]], [[0]]], [[[0]], [[2]]], [[[4]], [[0]]]]),
      rec(f:=[-1, -1, 1], p:=2, k:=5,
          ListT:=[[[[2,1],[1,2]], [[0,0],[0,0]]],
                  [[[2,0],[0,0]], [[0,0],[0,2]]]],
          ListS:=[[[[2]], [[0]]], [[[0]], [[2]]], [[[2]], [[2]]]]),
      rec(f:=[-3, 0, 1], p:=3, k:=3,
          ListT:=[[[[1,0],[0,0]], [[0,0],[0,1]]],
                  [[[1,0],[0,1]], [[0,1],[1,0]]],
                  [[[0,0],[0,3]], [[1,0],[0,0]]]],
          ListS:=[[[[1]], [[0]]], [[[0]], [[1]]], [[[3]], [[0]]], [[[2]], [[1]]]]),
      rec(f:=[-1, -1, 1], p:=5, k:=2,
          ListT:=[[[[1,0],[0,0]], [[0,0],[0,1]]],
                  [[[2,0],[0,5]], [[0,1],[1,0]]]],
          ListS:=[[[[1]], [[0]]], [[[0]], [[1]]], [[[5]], [[0]]], [[[2]], [[1]]]])]);
end;

# A few of them, a dyadic case of each field and the odd ramified primes
# (the correctness suite).
test_field_ramified_small:=function(arith)
    return compare_field_cases(arith, [
      rec(f:=[1, 0, 1], p:=2, k:=5,
          ListT:=[[[[2,1],[1,2]], [[0,1],[1,0]]]],
          ListS:=[[[[0]], [[2]]]]),
      rec(f:=[-2, 0, 1], p:=2, k:=5,
          ListT:=[[[[2,0],[0,0]], [[0,0],[0,2]]]],
          ListS:=[[[[2]], [[0]]]]),
      rec(f:=[-1, -1, 1], p:=2, k:=5,
          ListT:=[[[[2,1],[1,2]], [[0,0],[0,0]]]],
          ListS:=[[[[2]], [[2]]]]),
      rec(f:=[-3, 0, 1], p:=3, k:=3,
          ListT:=[[[[1,0],[0,1]], [[0,1],[1,0]]]],
          ListS:=[[[[1]], [[0]]], [[[3]], [[0]]]]),
      rec(f:=[-1, -1, 1], p:=5, k:=2,
          ListT:=[[[[1,0],[0,0]], [[0,0],[0,1]]]],
          ListS:=[[[[0]], [[1]]], [[[5]], [[0]]]])]);
end;

# Over Q at p = 2, the counting against the rank one densities of Sage
# (density_rank_one_density.g, alpha_2(a, T) = alpha_2(2 a, T) with S = (2 a)),
# one record in ten; a value that is not fail must be the reference.
test_field_dyadic_over_Q:=function(arith)
    local ListRef, ListF, n_error, n_cmp, i;
    ListRef:=Filtered(ReadAsFunction("density_rank_one_density.g")(), x->x[1] = 2);
    ListRef:=ListRef{Filtered([1..Length(ListRef)], i->i mod 10 = 1)};
    ListF:=get_genus_local_density(arith, "field_density",
        List(ListRef, x->Concatenation([1, 0, 1, 2, 0, x[2]], x[3], [1, 2 * x[4]])));
    if is_error(ListF) then
        return 1;
    fi;
    n_error:=0;
    n_cmp:=0;
    for i in [1..Length(ListRef)]
    do
        if ListF[i] <> fail then
            n_cmp:=n_cmp + 1;
            if ListF[i] <> ListRef[i][5] then
                Print("  dyadic over Q, record ", i, ": ", ListF[i], " expected ",
                      ListRef[i][5], "\n");
                n_error:=n_error + 1;
            fi;
        fi;
    od;
    Print("  field_density at 2 over Q: ", n_cmp, " of ", Length(ListRef), " cases\n");
    if n_cmp = 0 then
        n_error:=n_error + 1;
    fi;
    return n_error;
end;

# The start level of field_counting: S with unit entries and a large
# elementary divisor, [[2, 1], [1, (1 + 3^e) / 2]] of determinant 3^e at p = 3,
# T = 2 I_4 over Q. Started at the largest valuation of an entry (0), the
# counting saw two equal levels before the density was stable and gave 88/81
# for e = 6, the density being 848/729; started at the largest Jordan scale
# of S, it is beyond the budget. A value that is not fail must be that of
# field_density, and field_density that of the reduction formula.
test_field_counting_start:=function(arith)
    local T2, ListS, ListD, ListC, ListZ, n_error, i;
    T2:=2 * IdentityMat(4);
    ListS:=List([1, 2, 6], e->[[2, 1], [1, (1 + 3^e) / 2]]);
    ListD:=List(ListS, S->field_record([0, 1], 3, 0, [T2], [S]));
    ListC:=get_genus_local_density(arith, "field_counting", ListD);
    ListD:=get_genus_local_density(arith, "field_density", ListD);
    ListZ:=get_genus_local_density(arith, "reduction",
        List(ListS, S->Concatenation([3, 4], Flat(T2), [2], Flat(S))));
    if is_error(ListC) or is_error(ListD) or is_error(ListZ) then
        return 1;
    fi;
    n_error:=0;
    for i in [1..Length(ListS)]
    do
        if ListD[i] <> ListZ[i] or (ListC[i] <> fail and ListC[i] <> ListD[i]) then
            Print("  counting start, S=", ListS[i], ": counting ", ListC[i],
                  " density ", ListD[i], " reduction ", ListZ[i], "\n");
            n_error:=n_error + 1;
        fi;
    od;
    return n_error;
end;

# The input checks of the field tasks. The polynomial must be irreducible
# over Q (IsIrreducibleOverQ of PrimeDecomposition.h, Zassenhaus): the
# irreducible ones include x^4 + 1 and x^4 - 10 x^2 + 1, reducible modulo
# every prime, and the reducible ones x^4 + 4 = (x^2 + 2 x + 2) (x^2 - 2 x +
# 2) and x^3, not squarefree. The Gram matrices must be integral at P, and
# even at a dyadic P. An accepted record gives a value, a rejected one an
# error of the program.
test_field_input_checks:=function(arith)
    local one_gram, ListIrr, ListRed, ListBad, n_error, f, eRec, val, failed;
    failed:=x->IsString(x) and starts_with(x, "program failure") <> fail;
    # the Gram matrix (1) over K of degree d, as d matrices
    one_gram:=d->Concatenation([[[1]]], List([2..d], i->[[0]]));
    ListIrr:=[[1, 0, 1], [1, 1, 1], [1, 0, 0, 0, 1], [1, 0, -10, 0, 1],
              [-2, 0, 0, 0, 0, 0, 1], [1, 0, 0, 0, 0, 0, 0, 0, 1],
              [16, 0, 0, 0, 0, 0, 0, 0, 1]];
    ListRed:=[[-1, 0, 1], [2, 0, 3, 0, 1], [0, 0, 0, 1], [6, 0, -5, 0, 1],
              [4, 0, 0, 0, 1]];
    n_error:=0;
    val:=get_genus_local_density(arith, "field_density",
        List(ListIrr, f->field_record(f, 3, 0, one_gram(Length(f) - 1),
                                      one_gram(Length(f) - 1))));
    if is_error(val) then
        return 1;
    fi;
    for f in ListRed
    do
        val:=get_genus_local_density(arith, "field_density",
            [field_record(f, 3, 0, one_gram(Length(f) - 1), one_gram(Length(f) - 1))]);
        if not failed(val) then
            Print("  the reducible ", f, " is accepted\n");
            n_error:=n_error + 1;
        fi;
    od;
    # T or S not integral at 3, not even at 2 over Q or at 1 + i of Q(i)
    ListBad:=[["field_density", field_record([0, 1], 3, 0, [[[1/3]]], [[[2]]])],
              ["field_density", field_record([0, 1], 3, 0, [[[2]]], [[[2/3]]])],
              ["field_brute_force", field_record([0, 1], 3, 2, [[[1/3]]], [[[2]]])],
              ["field_density", field_record([0, 1], 2, 0, [[[1]]], [[[2]]])],
              ["field_density", field_record([0, 1], 2, 0, [[[2]]], [[[1]]])],
              ["field_density", field_record([1, 0, 1], 2, 0, [[[1]], [[1]]], [[[2]], [[0]]])]];
    for eRec in ListBad
    do
        val:=get_genus_local_density(arith, eRec[1], [eRec[2]]);
        if not failed(val) then
            Print("  the record ", eRec, " is accepted\n");
            n_error:=n_error + 1;
        fi;
    od;
    return n_error;
end;

# The cases: a test with an arithmetic, named "test arith", of the family
# local_density (CI_TierCases of ../common.g).
ListTest:=[["bernoulli", test_bernoulli],
          ["generalized_bernoulli", test_generalized_bernoulli],
          ["euler_value", test_euler_value],
          ["generic_part", test_generic_part],
          ["siegel_series", test_siegel_series],
          ["alpha_unimodular", test_alpha_unimodular],
          ["representation_numbers", test_representation_numbers],
          ["rank_one_density", test_rank_one_density],
          ["unit_chain", test_unit_chain],
          ["certified_mass_ratio", test_certified_mass_ratio],
          ["enumerated_genera", test_enumerated_genera],
          ["theta_series", test_theta_series],
          ["reduction_vs_counting", test_reduction_vs_counting],
          ["reduction_vs_counting_small", test_reduction_vs_counting_small],
          ["overlattice_vs_brute_force", test_overlattice_vs_brute_force],
          ["overlattice_vs_reduction", test_overlattice_vs_reduction],
          ["certified_mass_ratio_even", test_certified_mass_ratio_even],
          ["genus_mass", test_genus_mass],
          ["certified_high_rank", test_certified_high_rank],
          ["full_rank_enumerated", test_full_rank_enumerated],
          ["root_embedding", test_root_embedding],
          ["root_free_mass", test_root_free_mass],
          ["root_free_mass_small", test_root_free_mass_small],
          ["large_determinants", test_large_determinants],
          ["field_over_Q", test_field_over_Q],
          ["field_inert", test_field_inert],
          ["field_split", test_field_split],
          ["field_ramified_small", test_field_ramified_small],
          ["field_ramified_dyadic", test_field_ramified_dyadic],
          ["field_dyadic_over_Q", test_field_dyadic_over_Q],
          ["field_counting_start", test_field_counting_start],
          ["field_input_checks", test_field_input_checks]];

FullTest:=function()
    local n_error, ListCase, arith, eTest, eCase, n_err;
    n_error:=0;
    ListCase:=[];
    for arith in ListArith
    do
        for eTest in ListTest
        do
            Add(ListCase, rec(name:=Concatenation(eTest[1], " ", arith),
                              test:=eTest[2], arith:=arith));
        od;
    od;
    for eCase in CI_TierCases("local_density", ListCase)
    do
        CI_CaseStart("local_density", eCase.name);
        n_err:=eCase.test(eCase.arith);
        Print("arith=", eCase.arith, " test=", eCase.name, " n_error=", n_err, "\n");
        n_error:=n_error + n_err;
    od;
    CI_CaseEnd();
    return n_error;
end;

n_error:=FullTest();
Print("n_error=", n_error, "\n");
CI_Decision_Reset();
if n_error > 0 then
    # Error case
    Print("Error case\n");
else
    # No error case
    Print("Normal case\n");
    CI_Write_Ok();
fi;
