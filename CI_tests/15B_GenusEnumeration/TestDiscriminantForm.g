Read("../common.g");
Read("../access_points.g");
Print("Beginning TestDiscriminantForm\n");

# GENUS_DiscriminantForm on the cases of discriminant_cases.g, each against
# something computed independently of it:
# - form: the orders against the Smith normal form of GAP, the generators
#   in L^#, of these orders, spanning L^# with L, and their matrix g_i G g_j^T;
# - isometric: the answer of SageMath and, for |D| <= 1000, a search in GAP
#   of an isometry of the discriminant forms computed by GAP (the images of
#   the generators);
# - overlattices: every overlattice contains L, is even or integral, of
#   the Gram matrix and the index given, all are distinct, and when D is
#   elementary abelian their number is that of the isotropic subspaces of
#   GF(p)^r (GAP's Subspaces);
# - embeddings: the existence of the primitive embedding into an even
#   unimodular lattice according to SageMath, the complement K, definite
#   or not, of the expected signature, with q_K isometric to -q_S by the
#   search in GAP, and the certificate (GapCheckCertificate);
# - genus_embeddings: the genera of the complements of the primitive
#   embeddings of S into the genus of a definite M against those of all the
#   embeddings of S into the classes of that genus (of SageMath), listed in
#   GAP by the short vectors, and the certificates.

arith:="gmp";

IsIntegralVector:=v -> ForAll(v, IsInt);

# The discriminant form computed by GAP: the rows rowtrans[i] / s_i of the
# Smith normal form rowtrans G coltrans = diag(s), s_i > 1.
GapDiscriminantForm:=function(G)
    local snf, gens, orders, i, s;
    snf:=SmithNormalFormIntegerMatTransforms(G);
    gens:=[];
    orders:=[];
    for i in [1..Length(G)] do
        s:=AbsInt(snf.normal[i][i]);
        if s > 1 then
            Add(orders, s);
            Add(gens, snf.rowtrans[i] / s);
        fi;
    od;
    return rec(orders:=orders, gens:=gens, G:=G);
end;

GapElements:=function(D)
    local n, ListElt, x;
    n:=Length(D.G);
    if Length(D.orders) = 0 then
        return [ListWithIdenticalEntries(n, 0)];
    fi;
    ListElt:=[];
    for x in Cartesian(List(D.orders, s -> [0..s-1])) do
        Add(ListElt, x * D.gens);
    od;
    return ListElt;
end;

# An isometry of the quadratic discriminant forms of two even lattices, by
# the images y_i of the generators g_i: s_i y_i in L_2, q(y_i) = q(g_i) mod 2,
# b(y_i, y_j) = b(g_i, g_j) mod 1. Such a map is a homomorphism preserving the
# nondegenerate b, so injective, and bijective when |D_1| = |D_2|.
GapIsometricForms:=function(D1, D2)
    local r, ListElt2, ListCand, i, Rec;
    if Product(D1.orders) <> Product(D2.orders) then
        return false;
    fi;
    r:=Length(D1.orders);
    ListElt2:=GapElements(D2);
    ListCand:=[];
    for i in [1..r] do
        Add(ListCand, Filtered(ListElt2, y -> IsIntegralVector(D1.orders[i] * y)
            and IsInt((y * D2.G * y - D1.gens[i] * D1.G * D1.gens[i]) / 2)));
    od;
    Rec:=function(ListImg)
        local k, y;
        k:=Length(ListImg) + 1;
        if k > r then
            return true;
        fi;
        for y in ListCand[k] do
            if ForAll([1..k-1], j -> IsInt(y * D2.G * ListImg[j] - D1.gens[k] * D1.G * D1.gens[j])) then
                if Rec(Concatenation(ListImg, [y])) then
                    return true;
                fi;
            fi;
        od;
        return false;
    end;
    return Rec([]);
end;

# The number of the even (or integral) overlattices when D is elementary
# abelian, by the subspaces of GF(p)^r; fail otherwise.
GapCountOverlattices:=function(D, even)
    local p, r, count, W, vecs, ok;
    r:=Length(D.orders);
    if r = 0 then
        return 1;
    fi;
    p:=D.orders[1];
    if not IsPrimeInt(p) or ForAny(D.orders, s -> s <> p) then
        return fail;
    fi;
    count:=0;
    for W in Subspaces(GF(p)^r) do
        vecs:=List(BasisVectors(Basis(W)), b -> List(b, IntFFE) * D.gens);
        ok:=ForAll(vecs, v -> (even and IsInt(v * D.G * v / 2)) or (not even and IsInt(v * D.G * v)))
            and ForAll(vecs, v -> ForAll(vecs, w -> IsInt(v * D.G * w)));
        if ok then
            count:=count + 1;
        fi;
    od;
    return count;
end;

# The signature [n_plus, n_minus] of a nondegenerate symmetric matrix, by a
# congruence diagonalization over Q.
GapSignature:=function(G)
    local M, n, n_plus, n_minus, k, i, j, r, piv, pair, c, AddTo, Swap;
    M:=List(G, ShallowCopy);
    n:=Length(M);
    # e_a -> e_a + c e_b, and the swap of e_a and e_b, on rows and columns
    AddTo:=function(a, b, c)
        local r;
        M[a]:=M[a] + c * M[b];
        for r in [1..n] do
            M[r][a]:=M[r][a] + c * M[r][b];
        od;
    end;
    Swap:=function(a, b)
        local r;
        M{[a, b]}:=M{[b, a]};
        for r in [1..n] do
            M[r]{[a, b]}:=M[r]{[b, a]};
        od;
    end;
    n_plus:=0;
    n_minus:=0;
    for k in [1..n] do
        piv:=First([k..n], i -> M[i][i] <> 0);
        if piv = fail then
            # all a_ii = 0: some a_ij <> 0, and e_i + e_j has norm 2 a_ij
            pair:=First(Cartesian([k..n], [k..n]), x -> M[x[1]][x[2]] <> 0);
            AddTo(pair[1], pair[2], 1);
            piv:=pair[1];
        fi;
        if piv <> k then
            Swap(k, piv);
        fi;
        if M[k][k] > 0 then
            n_plus:=n_plus + 1;
        else
            n_minus:=n_minus + 1;
        fi;
        for i in [k+1..n] do
            AddTo(i, k, -M[i][k] / M[k][k]);
        od;
    od;
    return [n_plus, n_minus];
end;

test_form:=function(eCase)
    local G, n, R, D, i, g, M, H, den;
    G:=eCase.gram;
    n:=Length(G);
    R:=get_genus_discriminant_form(arith, "form", [G], []);
    if is_error(R) then
        return false;
    fi;
    D:=GapDiscriminantForm(G);
    if R.orders <> D.orders then
        Print("The orders ", R.orders, " are not those of GAP, ", D.orders, "\n");
        return false;
    fi;
    for i in [1..Length(R.orders)] do
        g:=R.gens[i];
        if not IsIntegralVector(g * G) or not IsIntegralVector(R.orders[i] * g)
           or ForAny(DivisorsInt(R.orders[i]), d -> d < R.orders[i] and IsIntegralVector(d * g)) then
            Print("The generator ", i, " is not in L^# or not of order ", R.orders[i], "\n");
            return false;
        fi;
    od;
    if Length(R.orders) > 0 then
        if R.bmat <> R.gens * G * TransposedMat(R.gens) then
            Print("The matrix of b is not g_i G g_j^T\n");
            return false;
        fi;
        den:=Product(R.orders);
        M:=den * Concatenation(IdentityMat(n), R.gens);
        H:=Filtered(HermiteNormalFormIntegerMat(M), r -> not IsZero(r));
        if AbsInt(DeterminantMat(H)) * AbsInt(DeterminantMat(G)) <> den^n then
            Print("The generators do not span L^# with L\n");
            return false;
        fi;
    fi;
    if R.even <> ForAll([1..n], i -> IsEvenInt(G[i][i])) then
        Print("The parity is ", R.even, ", not that of the lattice\n");
        return false;
    fi;
    return true;
end;

test_overlattices:=function(eCase)
    local G, n, kind, R, M, ListHNF, den, D, count, i;
    G:=eCase.gram;
    n:=Length(G);
    if eCase.even then
        kind:="even";
    else
        kind:="integral";
    fi;
    R:=get_genus_discriminant_form(arith, "overlattices", [G], [kind, "100000"]);
    if is_error(R) then
        return false;
    fi;
    D:=GapDiscriminantForm(G);
    den:=Maximum(1, Product(D.orders));
    ListHNF:=[];
    for M in R do
        if M.basis * G * TransposedMat(M.basis) <> M.gram or not ForAll(M.gram, IsIntegralVector)
           or (eCase.even and ForAny([1..n], i -> not IsEvenInt(M.gram[i][i]))) then
            Print("An overlattice has a wrong Gram matrix, or is not integral or even\n");
            return false;
        fi;
        if ForAny(IdentityMat(n), e -> not IsIntegralVector(SolutionMat(M.basis, e))) then
            Print("An overlattice does not contain L\n");
            return false;
        fi;
        if AbsInt(DeterminantMat(G)) <> M.index^2 * AbsInt(DeterminantMat(M.gram)) then
            Print("An overlattice is not of the index given\n");
            return false;
        fi;
        Add(ListHNF, HermiteNormalFormIntegerMat(den * M.basis));
    od;
    if Length(Set(ListHNF)) <> Length(R) or R[1].index <> 1 then
        Print("The overlattices are not distinct, or the first is not L\n");
        return false;
    fi;
    count:=GapCountOverlattices(D, eCase.even);
    if count <> fail and count <> Length(R) then
        Print(Length(R), " overlattices instead of ", count, "\n");
        return false;
    fi;
    Print("  ", Length(R), " overlattices");
    if count <> fail then
        Print(", the count of GAP");
    fi;
    Print("\n");
    return true;
end;

test_isometric:=function(eCase)
    local R, D1, D2;
    R:=get_genus_discriminant_form(arith, "isometric", [eCase.gram1, eCase.gram2], []);
    if is_error(R) then
        return false;
    fi;
    if R <> eCase.isometric then
        Print("isometric=", R, " instead of ", eCase.isometric, "\n");
        return false;
    fi;
    D1:=GapDiscriminantForm(eCase.gram1);
    D2:=GapDiscriminantForm(eCase.gram2);
    if Product(D1.orders) <= 1000 and GapIsometricForms(D1, D2) <> R then
        Print("isometric=", R, " but the search of GAP finds the contrary\n");
        return false;
    fi;
    return true;
end;

# The direct sum of the Gram matrices A and B.
GapBlockSum:=function(A, B)
    local a, b, M, i, j;
    a:=Length(A);
    b:=Length(B);
    M:=NullMat(a + b, a + b);
    for i in [1..a] do
        for j in [1..a] do
            M[i][j]:=A[i][j];
        od;
    od;
    for i in [1..b] do
        for j in [1..b] do
            M[a+i][a+j]:=B[i][j];
        od;
    od;
    return M;
end;

# Whether the sublattice of the overlattice of basis Bas (rows, in the
# coordinates of a lattice of rank n) on the coordinates cols is that of Z^n:
# the x of Z^rank with x Bas zero off cols have x Bas integral on cols.
GapIsPrimitivePart:=function(Bas, cols)
    local n, others, den, A, x;
    n:=Length(Bas[1]);
    others:=Difference([1..n], cols);
    if Length(others) = 0 then
        return true;
    fi;
    den:=Lcm(List(Flat(Bas), DenominatorRat));
    A:=List(Bas, r -> den * r{others});
    for x in NullspaceIntMat(A) do
        if not IsIntegralVector((x * Bas){cols}) then
            return false;
        fi;
    od;
    return true;
end;

# The certificate e of an embedding of S into the genus of the even lattice
# Mtarget (of signature sig and |det| det_t, its discriminant form Dt when
# |det_t| <= 1000, fail otherwise): the lattice e.lattice of basis e.basis
# in S (+) K contains S (+) K, is even of the signature and determinant of
# the target with the same discriminant form (so in its genus, Nikulin
# 1.9.4), and S and K are primitive in it.
GapCheckCertificate:=function(Sm, e, sig, det_t, Dt)
    local K, P, s, k, Bas, L;
    K:=e.complement;
    P:=GapBlockSum(Sm, K);
    s:=Length(Sm);
    k:=Length(K);
    Bas:=e.basis;
    L:=e.lattice;
    if Bas * P * TransposedMat(Bas) <> L or ForAny([1..s+k], i -> not IsEvenInt(L[i][i]))
       or not ForAll(L, IsIntegralVector) then
        Print("The lattice of the certificate is not even, or not of its basis\n");
        return false;
    fi;
    if ForAny(IdentityMat(s + k), x -> not IsIntegralVector(SolutionMat(Bas, x))) then
        Print("The lattice of the certificate does not contain S (+) K\n");
        return false;
    fi;
    if not GapIsPrimitivePart(Bas, [1..s]) or not GapIsPrimitivePart(Bas, [s+1..s+k]) then
        Print("S or K is not primitive in the lattice of the certificate\n");
        return false;
    fi;
    if GapSignature(L) <> sig or AbsInt(DeterminantMat(L)) <> det_t then
        Print("The lattice of the certificate has not the signature or the determinant of the target\n");
        return false;
    fi;
    if Dt <> fail and not GapIsometricForms(GapDiscriminantForm(L), Dt) then
        Print("The lattice of the certificate has not the discriminant form of the target\n");
        return false;
    fi;
    return true;
end;

test_embedding:=function(eCase)
    local G, R, e, K, sig_S, D1, D2, k_plus, k_minus;
    G:=eCase.gram;
    R:=get_genus_discriminant_form(arith, "unimodular_embedding", [G],
                                   [String(eCase.l_plus), String(eCase.l_minus), "100000"]);
    if is_error(R) then
        return false;
    fi;
    if (Length(R) > 0) <> eCase.exists or Length(R) > 1 then
        Print(Length(R), " complement genera, the embedding exists=", eCase.exists, "\n");
        return false;
    fi;
    sig_S:=GapSignature(G);
    k_plus:=eCase.l_plus - sig_S[1];
    k_minus:=eCase.l_minus - sig_S[2];
    for e in R do
        K:=e.complement;
        if Length(K) > 0 then
            if GapSignature(K) <> [k_plus, k_minus] or ForAny([1..Length(K)], i -> not IsEvenInt(K[i][i]))
               or AbsInt(DeterminantMat(K)) <> AbsInt(DeterminantMat(G)) then
                Print("The complement is not even of signature ", [k_plus, k_minus],
                      " and determinant +-", DeterminantMat(G), "\n");
                return false;
            fi;
            D1:=GapDiscriminantForm(K);
            D2:=GapDiscriminantForm(-G);
            if Product(D1.orders) <= 1000 and not GapIsometricForms(D1, D2) then
                Print("The discriminant form of the complement is not -q_S\n");
                return false;
            fi;
        fi;
        if not GapCheckCertificate(G, e, [eCase.l_plus, eCase.l_minus], 1, fail) then
            return false;
        fi;
    od;
    return true;
end;

# The genera of the orthogonal complements of all the primitive embeddings
# of S into the positive definite lattice C, by the vectors of C: the
# images of the basis of S with its Gram matrix, primitive when the
# elementary divisors are all 1, the complement the integral kernel of
# x -> x C E^T. One Gram matrix per genus, the genera (positive definite, of
# one rank) told apart by their determinants and discriminant forms.
GapEmbeddingComplements:=function(Sm, C, ListK)
    local s, n, maxnorm, SV, ListV, Cand, Rec, AddComplement;
    s:=Length(Sm);
    n:=Length(C);
    maxnorm:=Maximum(List([1..s], i -> Sm[i][i]));
    SV:=ShortestVectors(C, maxnorm).vectors;
    ListV:=Concatenation(SV, -SV);
    Cand:=List([1..s], i -> Filtered(ListV, v -> v * C * v = Sm[i][i]));
    AddComplement:=function(E)
        local Kb, K, DK;
        # primitive: the s elementary divisors are 1 (GAP pads the list of
        # a matrix with more columns than rows with zeros)
        if ForAny(ElementaryDivisorsMat(E){[1..Length(E)]}, x -> x <> 1) then
            return;
        fi;
        Kb:=NullspaceIntMat(C * TransposedMat(E));
        K:=Kb * C * TransposedMat(Kb);
        DK:=GapDiscriminantForm(K);
        if ForAll(ListK, R -> AbsInt(DeterminantMat(R.K)) <> AbsInt(DeterminantMat(K))
                  or not GapIsometricForms(R.D, DK)) then
            Add(ListK, rec(K:=K, D:=DK));
        fi;
    end;
    Rec:=function(E)
        local k, v;
        k:=Length(E) + 1;
        if k > s then
            AddComplement(E);
            return;
        fi;
        for v in Cand[k] do
            if ForAll([1..k-1], j -> v * C * E[j] = Sm[k][j]) then
                Rec(Concatenation(E, [v]));
            fi;
        od;
    end;
    Rec([]);
end;

test_genus_embedding:=function(eCase)
    local R, ListK, C, e, DM, M, ok;
    M:=eCase.gram_m;
    R:=get_genus_discriminant_form(arith, "embedding", [eCase.gram_s, M], ["100000"]);
    if is_error(R) then
        return false;
    fi;
    ListK:=[];
    for C in eCase.classes do
        GapEmbeddingComplements(eCase.gram_s, C, ListK);
    od;
    if Length(R) <> Length(ListK) then
        Print(Length(R), " complement genera instead of ", Length(ListK), "\n");
        return false;
    fi;
    DM:=GapDiscriminantForm(M);
    for e in R do
        ok:=ForAny(ListK, X -> AbsInt(DeterminantMat(X.K)) = AbsInt(DeterminantMat(e.complement))
                   and GapIsometricForms(X.D, GapDiscriminantForm(e.complement)));
        if not ok or GapSignature(e.complement) <> [Length(M) - Length(eCase.gram_s), 0] then
            Print("A complement genus is not one of those of the embeddings listed by GAP\n");
            return false;
        fi;
        if not GapCheckCertificate(eCase.gram_s, e, [Length(M), 0], AbsInt(DeterminantMat(M)), DM) then
            return false;
        fi;
    od;
    Print("  ", Length(R), " complement genera\n");
    return true;
end;

FullTest:=function()
    local Data, ListCase, eCase, ok;
    Data:=ReadAsFunction("discriminant_cases.g")();
    ListCase:=[];
    for eCase in Data.forms do
        Add(ListCase, rec(name:=Concatenation("form ", eCase.name), f:=test_form, c:=eCase));
        Add(ListCase, rec(name:=Concatenation("overlattices ", eCase.name), f:=test_overlattices, c:=eCase));
    od;
    for eCase in Data.isometric do
        Add(ListCase, rec(name:=Concatenation("isometric ", eCase.name1, " ", eCase.name2), f:=test_isometric, c:=eCase));
    od;
    for eCase in Data.embeddings do
        Add(ListCase, rec(name:=Concatenation("embedding ", eCase.name, " (", String(eCase.l_plus), ",",
                                              String(eCase.l_minus), ")"), f:=test_embedding, c:=eCase));
    od;
    for eCase in Data.genus_embeddings do
        Add(ListCase, rec(name:=Concatenation("embedding ", eCase.name), f:=test_genus_embedding, c:=eCase));
    od;
    ListCase:=CI_TierCases("discriminant", ListCase);
    for eCase in ListCase do
        CI_CaseStart("discriminant", eCase.name);
        Print("Case ", eCase.name, "\n");
        ok:=eCase.f(eCase.c);
        if ok <> true then
            Print("Failure for ", eCase.name, "\n");
            return false;
        fi;
    od;
    return true;
end;

result:=FullTest();
CI_CaseEnd();
CI_Decision_Reset();
if result<>true then
    # Error case
    Print("Error case\n");
else
    # No error case
    Print("Normal case\n");
    CI_Write_Ok();
fi;
