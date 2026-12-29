# Generate CPCases.g: matrices whose complete positivity is settled by the
# combinatorial reductions of src_copos/CompletePositivityReduction.h.
#
# The expected answers are known by construction, independently of
# polyhedral_common:
#
#  - Trees and bipartite graphs. A symmetric matrix with non-negative
#    entries on the edges of a bipartite graph and a diagonal that dominates
#    its row (A(i,i) >= sum_j A(i,j)) is PSD, hence doubly non-negative, and
#    so completely positive (a DNN matrix with a bipartite graph is). The
#    dominance is exact in the "Sing" cases, so the matrix is singular.
#  - The same matrices with one diagonal entry lowered by 1 below exact
#    dominance. They are not PSD (checked here by an exact elimination), so
#    not completely positive.
#  - Pendant trees attached to a 5-cycle. A pendant vertex i of a matrix B
#    with neighbour j, B(i,i) = a and B(i,j) = b, can be removed by lowering
#    B(j,j) by b^2 / a, without changing the complete positivity. The cases
#    are built in reverse: from the 5-cycle matrix of Berman (Example 2.22,
#    completely positive) or of Nie (Example 6.2, DNN but not completely
#    positive), each new vertex k gets a random parent p, B(k,k) = a,
#    B(k,p) = b and B(p,p) is raised by b^2 / a; the matrix is then scaled
#    to be integral.
#  - Block diagonal sums of these 5-cycle matrices, completely positive if
#    and only if every block is.
#  - Matrices with a negative entry (not completely positive) and with a
#    zero row.
#
# Run with: gap -q generate_cp_cases.g

rs:=RandomSource(IsMersenneTwister, 7);
ListCases:=[];

AddCase:=function(name, A, reply)
  Add(ListCases, rec(name:=name, eMat:=A, reply:=reply));
end;

# A random tree on 1..n: the vertex i > 1 is joined to a vertex before it.
RandomTree:=function(n)
  return List([2..n], i->[Random(rs, [1..i-1]), i]);
end;

# The matrix of positive weights on the edges, with the diagonal equal to
# the sum of the row plus slack(i).
DominantMatrix:=function(n, edges, slack)
  local A, e, w, i;
  A:=NullMat(n, n);
  for e in edges do
    w:=Random(rs, [1..5]);
    A[e[1]][e[2]]:=w;
    A[e[2]][e[1]]:=w;
  od;
  for i in [1..n] do
    A[i][i]:=Sum(A[i]) + slack(i);
  od;
  return A;
end;

# Exact test of positive semidefiniteness by elimination.
IsPSD:=function(A)
  local M, act, k, piv, i, j;
  M:=StructuralCopy(A);
  act:=[1..Length(M)];
  while Length(act) > 0 do
    if ForAny(act, i->M[i][i] < 0) then
      return false;
    fi;
    piv:=Filtered(act, i->M[i][i] > 0);
    if Length(piv) = 0 then
      return ForAll(act, i->ForAll(act, j->M[i][j] = 0));
    fi;
    k:=piv[1];
    act:=Difference(act, [k]);
    for i in act do
      for j in act do
        M[i][j]:=M[i][j] - M[i][k] * M[k][j] / M[k][k];
      od;
    od;
  od;
  return true;
end;

# Attach m pendant vertices to core, in reverse of the pendant reduction.
AttachPendants:=function(core, m)
  local n0, n, A, k, p, a, b;
  n0:=Length(core);
  n:=n0 + m;
  A:=NullMat(n, n);
  A{[1..n0]}{[1..n0]}:=core;
  for k in [n0+1..n] do
    p:=Random(rs, [1..k-1]);
    a:=Random(rs, [1..3]);
    b:=Random(rs, [1..3]);
    A[k][k]:=A[k][k] + a;
    A[k][p]:=b;
    A[p][k]:=b;
    A[p][p]:=A[p][p] + b^2 / a;
  od;
  return A * Lcm(List(Concatenation(A), DenominatorRat));
end;

BlockSum:=function(B1, B2)
  local n1, n2, A;
  n1:=Length(B1);
  n2:=Length(B2);
  A:=NullMat(n1 + n2, n1 + n2);
  A{[1..n1]}{[1..n1]}:=B1;
  A{[n1+1..n1+n2]}{[n1+1..n1+n2]}:=B2;
  return A;
end;

GenerateCPCases:=function()
  local n, ListEdges, a, A, d, nie, ber, m;
  for n in [4, 6, 8, 10, 12, 16, 20] do
    ListEdges:=RandomTree(n);
    AddCase(Concatenation("Tree", String(n)),
            DominantMatrix(n, ListEdges, i->Random(rs, [0..2])), true);
    AddCase(Concatenation("TreeSing", String(n)),
            DominantMatrix(n, ListEdges, i->0), true);
  od;
  for n in [6, 8, 10, 12, 16] do
    a:=n / 2;
    ListEdges:=Filtered(Cartesian([1..a], [a+1..n]), e->Random(rs, [1..10]) <= 6);
    AddCase(Concatenation("Bip", String(n)),
            DominantMatrix(n, ListEdges, i->Random(rs, [0..1])), true);
    A:=DominantMatrix(n, ListEdges, i->0);
    d:=Filtered([1..n], i->A[i][i] > 0);
    A[d[1]][d[1]]:=A[d[1]][d[1]] - 1;
    if IsPSD(A) then
      Error("BipNotPSD", n, " is PSD");
    fi;
    AddCase(Concatenation("BipNotPSD", String(n)), A, false);
  od;
  nie:=[[1, 1, 0, 0, 1], [1, 2, 1, 0, 0], [0, 1, 2, 1, 0], [0, 0, 1, 2, 1],
        [1, 0, 0, 1, 6]];
  ber:=[[2, 1, 0, 0, 1], [1, 2, 1, 0, 0], [0, 1, 2, 1, 0], [0, 0, 1, 2, 1],
        [1, 0, 0, 1, 2]];
  for m in [1, 3, 6, 10] do
    AddCase(Concatenation("BermanPendant", String(m)), AttachPendants(ber, m),
            true);
  od;
  AddCase("NiePendant1", AttachPendants(nie, 1), false);
  AddCase("NieBerman", BlockSum(nie, ber), false);
  AddCase("BermanBerman", BlockSum(ber, ber), true);
  AddCase("NegativeEntry", [[2, -1, 0], [-1, 2, 1], [0, 1, 2]], false);
  AddCase("NegativeDiagonal", [[2, 1, 0], [1, -1, 1], [0, 1, 2]], false);
  AddCase("ZeroRow", [[6, 5, 3, 0], [5, 11, 4, 0], [3, 4, 2, 0], [0, 0, 0, 0]],
          true);
end;

GenerateCPCases();

output:=OutputTextFile("CPCases.g", false);
SetPrintFormattingStatus(output, false);
AppendTo(output, "# Generated by generate_cp_cases.g, do not edit.\n");
AppendTo(output, "# Matrices settled by the reductions of the complete positivity test, see the script.\n");
AppendTo(output, "ListCPCases:=[];;\n");
for eCase in ListCases do
  AppendTo(output, "Add(ListCPCases, rec(name:=\"", eCase.name, "\", eMat:=",
           eCase.eMat, ", reply:=", eCase.reply, "));;\n");
od;
CloseStream(output);
Print(Length(ListCases), " cases written to CPCases.g\n");
QUIT;
