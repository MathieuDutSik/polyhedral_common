# Generate ZeroCases.g: copositive matrices with known minimal zeros.
#
# A zero of a copositive A is an x >= 0, x != 0 with A[x] = 0, minimal if no
# other zero has a smaller support. The cases, with their expected answers
# computed here independently of polyhedral_common:
#
#  - The graph matrices t (I + A_Gamma) - J of generate_stability_cases.g:
#    at t = alpha the minimal zeros are the indicators of the maximum stable
#    sets (de Klerk and Pasechnik), at t = alpha + 1 there is none (strictly
#    copositive), and at t = alpha - 1/2 the matrix is not copositive.
#  - The Horn matrix, whose minimal zeros are the e_i + e_{i+1}.
#  - Random matrices B with entries in {-1, 0, 1} and unit diagonal. By the
#    criterion of Hoffman and Pereira, B is copositive if and only if
#    B(i,k) = 1 for every path i - j - k of entries -1; the minimal zeros are
#    then the e_i + e_j with B(i,j) = -1. The copositive ones are built from
#    a random triangle-free graph of entries -1, with entries 1 at distance 2
#    and random entries 0 or 1 elsewhere; a non-copositive one is obtained by
#    setting one entry at distance 2 to 0.
#  - Their rescalings D B D for a positive integral diagonal D, which keep
#    copositivity, with the minimal zeros (d_j e_i + d_i e_j) / gcd. They
#    are not of the form c B, so they test the flat pairs instead of the
#    recognition of the {-1, 0, 1} matrices.
#  - The disjoint unions of m triangles (the Moon-Moser graphs, with 3^m
#    maximal stable sets) in the graph matrices: at t = alpha = m the 3^m
#    indicators of the transversals are the minimal zeros.
#  - The weighted Motzkin-Straus matrices t Q - J of Gibbons, Hearn,
#    Pardalos and Ramana: for vertex weights w > 0, Q(i,i) = 1 / w_i,
#    Q(i,j) >= (Q(i,i) + Q(j,j)) / 2 on the edges and 0 elsewhere, the
#    minimum of x^T Q x on the simplex is 1 / alpha_w with alpha_w the
#    maximum weight of a stable set, reached at the w_S / w(S) for the
#    stable sets S of maximum weight. So t Q - J is copositive if and only
#    if t >= alpha_w, and at t = alpha_w its minimal zeros are the w_S. They
#    are rescaled as D (t Q - J) D for a positive integral diagonal D, the
#    zeros becoming the D^{-1} w_S, and multiplied by a common denominator.
#
# Run with: gap -q generate_zero_cases.g

Read("graph_cases_common.g");

rs:=RandomSource(IsMersenneTwister, 20261228);

# A random element of the list L.
RandomElt:=function(L)
  return L[Random(rs, [1..Length(L)])];
end;

# True with probability density (a rational).
RandomBool:=function(density)
  return Random(rs, [1..1000]) <= density * 1000;
end;

RandomShuffle:=function(L)
  local M, i, j, tmp;
  M:=ShallowCopy(L);
  for i in [Length(M), Length(M)-1..2] do
    j:=Random(rs, [1..i]);
    tmp:=M[i];
    M[i]:=M[j];
    M[j]:=tmp;
  od;
  return M;
end;

HornMatrix:=function()
  return List([1..5], i->List([1..5], function(j)
    if i = j then
      return 1;
    fi;
    if (i - j) mod 5 in [1, 4] then
      return -1;
    fi;
    return 1;
  end));
end;

UnitPair:=function(n, i, j, ci, cj)
  local v;
  v:=ListWithIdenticalEntries(n, 0);
  v[i]:=ci;
  v[j]:=cj;
  return v;
end;

# A copositive {-1, 0, 1} matrix with unit diagonal, its -1 pairs and its
# pairs at distance 2.
RandomHoffmanPereira:=function(n, density)
  local neg, adj, pair, i, j, k, mat, distance_two, value, l_adj;
  neg:=[];
  adj:=List([1..n], i->[]);
  for pair in RandomShuffle(Combinations([1..n], 2)) do
    i:=pair[1];
    j:=pair[2];
    if RandomBool(density) and Length(Intersection(adj[i], adj[j])) = 0 then
      Add(neg, [i, j]);
      AddSet(adj[i], j);
      AddSet(adj[j], i);
    fi;
  od;
  mat:=IdentityMat(n);
  distance_two:=[];
  for j in [1..n] do
    l_adj:=adj[j];
    for pair in Combinations(l_adj, 2) do
      AddSet(distance_two, pair);
    od;
  od;
  for pair in Combinations([1..n], 2) do
    i:=pair[1];
    k:=pair[2];
    if pair in neg then
      value:=-1;
    elif pair in distance_two then
      value:=1;
    else
      value:=RandomElt([0, 1]);
    fi;
    mat[i][k]:=value;
    mat[k][i]:=value;
  od;
  return rec(mat:=mat, neg:=Set(neg), distance_two:=distance_two);
end;

DisjointTriangles:=function(m)
  local L, t;
  L:=[];
  for t in [0..m-1] do
    Append(L, Combinations([3*t+1..3*t+3], 2));
  od;
  return GraphFromPairs(3 * m, L);
end;

# The maximum weight of a stable set and all the stable sets of that weight,
# by enumeration of the stable sets.
MaximumWeightStableSets:=function(g, weight)
  local n, best, best_sets, Recurse;
  n:=g.n;
  best:=fail;
  best_sets:=[];
  Recurse:=function(v, chosen, total)
    if v > n then
      if best = fail or total > best then
        best:=total;
        best_sets:=[];
      fi;
      if total = best then
        Add(best_sets, ShallowCopy(chosen));
      fi;
      return;
    fi;
    if ForAll(chosen, u->not Set([u, v]) in g.edges) then
      Recurse(v + 1, Concatenation(chosen, [v]), total + weight[v]);
    fi;
    Recurse(v + 1, chosen, total);
  end;
  Recurse(1, [], 0);
  return rec(alpha_w:=best, sets:=best_sets);
end;

# The primitive integral vector of the direction of vec.
PrimitiveVector:=function(vec)
  local ints;
  ints:=vec * Lcm(List(vec, DenominatorRat));
  return ints / Gcd(ints);
end;

ScaleToIntegralMatrix:=function(mat)
  return mat * Lcm(List(Concatenation(mat), DenominatorRat));
end;

MotzkinStrausMatrix:=function(g, weight, bonus, scale, t)
  local n;
  n:=g.n;
  return ScaleToIntegralMatrix(List([1..n], i->List([1..n], function(j)
    local q;
    if i = j then
      q:=1 / weight[i];
    elif Set([i, j]) in g.edges then
      q:=(1 / weight[i] + 1 / weight[j]) / 2
         + bonus[Position(g.edges, Set([i, j]))];
    else
      q:=0;
    fi;
    return scale[i] * (t * q - 1) * scale[j];
  end)));
end;

RandomGraphDensity:=function(n, density)
  return GraphFromPairs(n, Filtered(Combinations([1..n], 2),
                                    p->RandomBool(density)));
end;

output:=OpenCaseFile("ZeroCases.g");

Emit:=function(name, mat, is_copositive, zeros)
  WriteCaseLine(output, "ListZeroCases",
    [["name", name], ["eMat", mat], ["isCopositive", is_copositive],
     ["ListZero", zeros]]);
end;

EmitMotzkinStraus:=function(name, g)
  local n, weight, bonus, scale, mw, zeros, S, vec;
  n:=g.n;
  weight:=List([1..n], i->RandomElt([1, 2, 3]));
  bonus:=List(g.edges, e->RandomElt([0, 0, 1/2]));
  scale:=List([1..n], i->RandomElt([1, 1, 2, 3]));
  mw:=MaximumWeightStableSets(g, weight);
  zeros:=[];
  for S in mw.sets do
    vec:=List([1..n], function(i)
      if i in S then
        return weight[i] / scale[i];
      fi;
      return 0;
    end);
    Add(zeros, PrimitiveVector(vec));
  od;
  Emit(Concatenation(name, "_eq"),
       MotzkinStrausMatrix(g, weight, bonus, scale, mw.alpha_w), true, zeros);
  Emit(Concatenation(name, "_above"),
       MotzkinStrausMatrix(g, weight, bonus, scale, mw.alpha_w + 1/2),
       true, []);
  Emit(Concatenation(name, "_below"),
       MotzkinStrausMatrix(g, weight, bonus, scale, mw.alpha_w - 1/2),
       false, []);
end;

GenerateZeroCases:=function()
  local eGraph, name, g, mss, alpha, zeros, eTest, n, hp, scale, scaled,
        scaled_zeros, pair, broken, m;
  AppendTo(output, "# Generated by generate_zero_cases.g, do not edit.\n");
  AppendTo(output, "# Copositive matrices with known minimal zeros, see the script.\n");
  AppendTo(output, "ListZeroCases:=[];;\n");
  for eGraph in ListStabilityGraphs do
    name:=eGraph[1];
    g:=eGraph[2];
    mss:=MaximumStableSets(g);
    alpha:=mss.alpha;
    zeros:=List(mss.sets, S->List([1..g.n], function(v)
      if v in S then
        return 1;
      fi;
      return 0;
    end));
    Emit(Concatenation(name, "_eq"), GraphMatrix(g, alpha, 1), true, zeros);
    Emit(Concatenation(name, "_above"), GraphMatrix(g, alpha + 1, 1), true, []);
    Emit(Concatenation(name, "_below"), GraphMatrix(g, 2 * alpha - 1, 2),
         false, []);
  od;
  Emit("Horn", HornMatrix(), true,
       List([1..5], i->UnitPair(5, i, (i mod 5) + 1, 1, 1)));
  for eTest in [[8, 3/10], [10, 1/4], [12, 1/5], [14, 1/5], [16, 3/20],
                [20, 3/25], [24, 1/10], [30, 2/25]] do
    n:=eTest[1];
    hp:=RandomHoffmanPereira(n, eTest[2]);
    zeros:=List(hp.neg, p->UnitPair(n, p[1], p[2], 1, 1));
    Emit(Concatenation("HoffmanPereira", String(n)), hp.mat, true, zeros);
    scale:=List([1..n], i->RandomElt([1, 2, 3]));
    scaled:=List([1..n], i->List([1..n], j->scale[i] * hp.mat[i][j] * scale[j]));
    scaled_zeros:=List(hp.neg, function(p)
      local gg;
      gg:=Gcd(scale[p[1]], scale[p[2]]);
      return UnitPair(n, p[1], p[2], scale[p[2]] / gg, scale[p[1]] / gg);
    end);
    Emit(Concatenation("HoffmanPereira", String(n), "_scaled"), scaled, true,
         scaled_zeros);
    if Length(hp.distance_two) > 0 then
      pair:=RandomElt(hp.distance_two);
      broken:=StructuralCopy(hp.mat);
      broken[pair[1]][pair[2]]:=0;
      broken[pair[2]][pair[1]]:=0;
      Emit(Concatenation("HoffmanPereira", String(n), "_broken"), broken, false,
           []);
    fi;
  od;
  for m in [2, 4, 6] do
    g:=DisjointTriangles(m);
    zeros:=List(Cartesian(List([0..m-1], t->[3*t+1..3*t+3])), S->
      List([1..3*m], function(v)
        if v in S then
          return 1;
        fi;
        return 0;
      end));
    Emit(Concatenation("Triangles", String(m), "_eq"), GraphMatrix(g, m, 1),
         true, zeros);
  od;
  # Copositivity only: 3^10 maximal stable sets.
  g:=DisjointTriangles(10);
  Emit("Triangles10_above", GraphMatrix(g, 11, 1), true, []);
  Emit("Triangles10_below", GraphMatrix(g, 19, 2), false, []);
  for eGraph in ListStabilityGraphs do
    EmitMotzkinStraus(Concatenation("MotzkinStraus_", eGraph[1]), eGraph[2]);
  od;
  for eTest in [[8, 2/5], [12, 3/10], [16, 1/4], [20, 1/5]] do
    EmitMotzkinStraus(Concatenation("MotzkinStraus_random", String(eTest[1])),
                      RandomGraphDensity(eTest[1], eTest[2]));
  od;
  CloseStream(output);
end;

GenerateZeroCases();
QUIT;
