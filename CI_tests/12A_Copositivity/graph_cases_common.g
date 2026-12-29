# The graphs of the stability cases, shared by generate_stability_cases.g and
# generate_zero_cases.g. A graph is rec(n:=n, edges:=E), with E the set of
# the edges {i, j} (as sets) on the vertices 1..n.

GraphFromPairs:=function(n, L)
  return rec(n:=n, edges:=Set(L, e->Set(e)));
end;

CycleGraph:=function(n)
  return GraphFromPairs(n, List([1..n], i->[i, (i mod n) + 1]));
end;

ComplementGraph:=function(g)
  return rec(n:=g.n, edges:=Difference(Combinations([1..g.n], 2), g.edges));
end;

# The wheel: the vertex 1 joined to the cycle 2..k+1.
WheelGraph:=function(k)
  local L;
  L:=List(CycleGraph(k).edges, e->e + 1);
  Append(L, List([1..k], i->[1, i + 1]));
  return GraphFromPairs(k + 1, L);
end;

MobiusLadderGraph:=function(n)
  local L;
  L:=ShallowCopy(CycleGraph(n).edges);
  Append(L, List([1..n/2], i->[i, i + n/2]));
  return GraphFromPairs(n, L);
end;

PaleyPrimeGraph:=function(q)
  local squares;
  squares:=Set([1..q-1], x->x^2 mod q);
  return GraphFromPairs(q, Filtered(Combinations([1..q], 2),
                                    p->(p[1] - p[2]) mod q in squares));
end;

# The Paley graph of F_9: the 3 x 3 rook graph.
Rook3x3Graph:=function()
  return GraphFromPairs(9, Filtered(Combinations([0..8], 2),
    p->QuoInt(p[1], 3) = QuoInt(p[2], 3) or p[1] mod 3 = p[2] mod 3) + 1);
end;

PetersenGraph:=function()
  local L, i;
  L:=[];
  for i in [0..4] do
    Add(L, [i, (i + 1) mod 5]);
    Add(L, [5 + i, 5 + ((i + 2) mod 5)]);
    Add(L, [i, 5 + i]);
  od;
  return GraphFromPairs(10, L + 1);
end;

# Vertex 0, upper ring 1..5, lower ring 6..10, vertex 11 (shifted by 1).
IcosahedronGraph:=function()
  local L, i, a, b, c, d;
  L:=[];
  for i in [0..4] do
    a:=1 + i;
    b:=1 + ((i + 1) mod 5);
    c:=6 + i;
    d:=6 + ((i + 1) mod 5);
    Append(L, [[0, a], [a, b], [c, d], [11, c], [a, c], [b, c]]);
  od;
  return GraphFromPairs(12, L + 1);
end;

# The folded 5-cube: F_2^4, adjacent when differing in 1 or 4 coordinates.
ClebschGraph:=function()
  local NbDiff;
  NbDiff:=function(a, b)
    return Number([0..3], k->QuoInt(a, 2^k) mod 2 <> QuoInt(b, 2^k) mod 2);
  end;
  return GraphFromPairs(16, Filtered(Combinations([0..15], 2),
                                     p->NbDiff(p[1], p[2]) in [1, 4]) + 1);
end;

ListStabilityGraphs:=[
  ["C5", CycleGraph(5)],
  ["W6", WheelGraph(5)],
  ["C7", CycleGraph(7)],
  ["C7bar", ComplementGraph(CycleGraph(7))],
  ["Mobius8", MobiusLadderGraph(8)],
  ["C9", CycleGraph(9)],
  ["Paley9", Rook3x3Graph()],
  ["Petersen", PetersenGraph()],
  ["C11", CycleGraph(11)],
  ["Icosahedron", IcosahedronGraph()],
  ["Paley13", PaleyPrimeGraph(13)],
  ["C13", CycleGraph(13)],
  ["Clebsch", ClebschGraph()],
  ["Paley17", PaleyPrimeGraph(17)]];

IsStableSet:=function(g, S)
  return ForAll(Combinations(S, 2), p->not p in g.edges);
end;

# The stability number and the maximum stable sets, by brute force.
MaximumStableSets:=function(g)
  local k, found;
  for k in [g.n, g.n-1..1] do
    found:=Filtered(Combinations([1..g.n], k), S->IsStableSet(g, S));
    if Length(found) > 0 then
      return rec(alpha:=k, sets:=found);
    fi;
  od;
  return rec(alpha:=0, sets:=[[]]);
end;

# p (I + A_Gamma) - q J.
GraphMatrix:=function(g, p, q)
  return List([1..g.n], i->List([1..g.n], function(j)
    if i = j or Set([i, j]) in g.edges then
      return p - q;
    fi;
    return -q;
  end));
end;

# Writes the line Add(ListName, rec(field1:=value1, ...));; to output, the
# values being printed by GAP (strings with their quotes).
WriteCaseLine:=function(output, ListName, l_field)
  local i, f;
  AppendTo(output, "Add(", ListName, ", rec(");
  for i in [1..Length(l_field)] do
    f:=l_field[i];
    if i > 1 then
      AppendTo(output, ", ");
    fi;
    if IsStringRep(f[2]) then
      AppendTo(output, f[1], ":=\"", f[2], "\"");
    else
      AppendTo(output, f[1], ":=", f[2]);
    fi;
  od;
  AppendTo(output, "));;\n");
end;

OpenCaseFile:=function(FileName)
  local output;
  output:=OutputTextFile(FileName, false);
  SetPrintFormattingStatus(output, false);
  return output;
end;
