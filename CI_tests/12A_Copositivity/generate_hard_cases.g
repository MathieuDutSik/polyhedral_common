# Generate HardCases.g: hard instances of the copositivity test, from the
# literature, whose answer is known by construction, independently of
# polyhedral_common: a witness vector x >= 0 with x^T A x < 0, checked
# exactly here, or a sum of a copositive and a non-negative matrix.
#
# Run with: gap -q generate_hard_cases.g
# With HardCasesAll:=true; set before, every instance of known answer is
# written, to HardCasesAll.g, for the benchmark of the hard cases; otherwise
# only the instances of SelectedHardCases, that the CI decides in a few
# seconds, are written to HardCases.g.
#
# Families:
#  clique_*  The Motzkin-Straus matrices k (I + A_Gbar) - E of a graph G with
#            clique number omega (Anstreicher, Linear Algebra Appl. 609
#            (2021), DIMACS graphs and random graphs). Copositive if and
#            only if k >= omega. "eq" (k = omega) and "below" (k = omega-1)
#            are graph matrices, settled by the reductions of the test.
#            "noisy" adds R > 0 of small random entries, which defeats the
#            graph recognition: M_omega + R is (strictly) copositive, and
#            M_{omega-1/2} + R is not, the indicator x of a maximum clique
#            giving x^T M x = -omega/2 while x^T R x <= omega/4.
#  spn_*_hi  The perturbed SPN family of Anstreicher: A of unit diagonal and
#            B of zero diagonal, of off-diagonal entries in {0, 1/10, ..., 1},
#            and A - alpha B with alpha just above min x^T A x / x^T B x
#            over x >= 0, found by a local search in floating point; the
#            point found, rounded, is the witness.
#  hild_*    The extreme rays T(psi) of COP5 of Hildebrand (Linear Algebra
#            Appl. 437 (2012)) with angles psi_i of rational cosine and
#            sine, so that T(psi) is rational: copositive with the zero u of
#            support {1,2,3}; "minus" lowers T(1,2), not copositive by u;
#            "plusI" adds I/1000; "lift" is P^T T P with P = [I_5 | R],
#            R >= 0, copositive since P maps the orthant into itself, and
#            "lift_minus" the same from the "minus" matrix, with the witness
#            (u, 0).

# The selection: the instances decided in at most about 3 seconds by the
# normal build (the other ones are in HardCasesAll.g, for the benchmark).
SelectedHardCases:=[
  "clique_hamming6-2_eq", "clique_hamming6-2_below",
  "clique_johnson8-4-4_eq", "clique_johnson8-4-4_below",
  "clique_hamming4-2_noisy_eq", "clique_hamming5-4_noisy_eq",
  "clique_johnson6-2-4_noisy_eq", "clique_rand20p5_noisy_eq",
  "clique_hamming6-2_noisy_below", "clique_hamming6-4_noisy_below",
  "clique_johnson7-3-4_noisy_below", "clique_johnson8-2-4_noisy_below",
  "clique_rand30p7_noisy_below", "clique_rand40p7_noisy_below",
  "spn_10_hi", "spn_15_hi", "spn_20_hi", "spn_30_hi",
  "hild_a", "hild_a_minus", "hild_a_plusI", "hild_b", "hild_b_minus",
  "hild_c", "hild_c_minus", "hild_c_lift12", "hild_a_lift_minus10",
  "hild_b_lift_minus12", "hild_c_lift_minus15"];

if not IsBound(HardCasesAll) then
  HardCasesAll:=false;
fi;

rs:=RandomSource(IsMersenneTwister, 20261229);
ListAllCases:=[];

QForm:=function(M, x)
  return x * M * x;
end;

AddCase:=function(name, M, reply)
  if M <> TransposedMat(M) then
    Error("The matrix ", name, " is not symmetric");
  fi;
  Add(ListAllCases, rec(name:=name, eMat:=M, reply:=reply));
end;

################################################################ graphs

# Branch and bound with greedy colouring (Tomita and Seki).
MaxClique:=function(adj)
  local n, best, ColourSort, Expand;
  n:=Length(adj);
  best:=[];
  ColourSort:=function(P)
    local colours, v, placed, c, order, bounds, k;
    colours:=[];
    for v in P do
      placed:=false;
      for c in colours do
        if ForAll(c, u->not adj[v][u]) then
          Add(c, v);
          placed:=true;
          break;
        fi;
      od;
      if not placed then
        Add(colours, [v]);
      fi;
    od;
    order:=[];
    bounds:=[];
    for k in [1..Length(colours)] do
      for v in colours[k] do
        Add(order, v);
        Add(bounds, k);
      od;
    od;
    return rec(order:=order, bounds:=bounds);
  end;
  Expand:=function(R, P)
    local cs, idx, v, R2, P2;
    cs:=ColourSort(P);
    for idx in [Length(cs.order), Length(cs.order)-1..1] do
      if Length(R) + cs.bounds[idx] <= Length(best) then
        return;
      fi;
      v:=cs.order[idx];
      R2:=Concatenation(R, [v]);
      P2:=Filtered(cs.order{[1..idx-1]}, u->adj[v][u]);
      if Length(P2) > 0 then
        Expand(R2, P2);
      elif Length(R2) > Length(best) then
        best:=R2;
      fi;
    od;
  end;
  Expand([], [1..n]);
  return best;
end;

HammingGraph:=function(m, d)
  local V;
  V:=Tuples([0,1], m);
  return List(V, a->List(V, b->a <> b and
                          Number([1..m], i->a[i] <> b[i]) >= d));
end;

JohnsonGraph:=function(m, w, d)
  local V;
  V:=Combinations([1..m], w);
  return List(V, a->List(V, b->a <> b and
             Length(Difference(Union(a, b), Intersection(a, b))) >= d));
end;

RandomGraph:=function(n, p)
  local adj, i, j;
  adj:=List([1..n], i->List([1..n], j->false));
  for i in [1..n] do
    for j in [i+1..n] do
      if Random(rs, [1..100]) <= p then
        adj[i][j]:=true;
        adj[j][i]:=true;
      fi;
    od;
  od;
  return adj;
end;

# k (I + A_Gbar) - E: diagonal k-1, edges of G -1, non-edges k-1.
CliqueMatrix:=function(adj, k)
  local n;
  n:=Length(adj);
  return List([1..n], i->List([1..n], function(j)
    if i <> j and adj[i][j] then
      return -1;
    fi;
    return k - 1;
  end));
end;

CliqueFamily:=function(gname, adj, omega)
  local n, clique, w, x, Mb, delta, R, i, j, Meq, Mh, Mn;
  n:=Length(adj);
  clique:=MaxClique(adj);
  w:=Length(clique);
  if omega <> fail and w <> omega then
    Error("Wrong clique number for ", gname);
  fi;
  x:=List([1..n], i->0);
  x{clique}:=List(clique, i->1);
  AddCase(Concatenation("clique_", gname, "_eq"), CliqueMatrix(adj, w), true);
  Mb:=CliqueMatrix(adj, w - 1);
  if QForm(Mb, x) >= 0 then
    Error("No witness for ", gname, "_below");
  fi;
  AddCase(Concatenation("clique_", gname, "_below"), Mb, false);
  delta:=1 / (4 * w);
  R:=NullMat(n, n);
  for i in [1..n] do
    for j in [i..n] do
      R[i][j]:=delta * Random(rs, [1..4]) / 4;
      R[j][i]:=R[i][j];
    od;
  od;
  Meq:=CliqueMatrix(adj, w);
  AddCase(Concatenation("clique_", gname, "_noisy_eq"), Meq + R, true);
  Mh:=CliqueMatrix(adj, (2 * w - 1) / 2);
  Mn:=Mh + R;
  if QForm(Mn, x) >= 0 then
    Error("No witness for ", gname, "_noisy_below");
  fi;
  AddCase(Concatenation("clique_", gname, "_noisy_below"), Mn, false);
end;

####################################################### Anstreicher SPN

# Local minimum of x^T A x / x^T B x on the simplex, by the exponentiated
# gradient with a multi-start, in floating point.
RatioLocalMin:=function(A, B, n_start, n_iter)
  local n, best_val, best_x, i_start, x, s, eta, iter, Ax, Bx, qa, qb, f, g,
        y, fy;
  n:=Length(A);
  best_val:=fail;
  best_x:=fail;
  for i_start in [1..n_start] do
    x:=List([1..n], i->Float(Random(rs, [1..10^6])));
    s:=Sum(x);
    x:=x / s;
    eta:=1.0;
    for iter in [1..n_iter] do
      Ax:=A * x;
      Bx:=B * x;
      qa:=Ax * x;
      qb:=Bx * x;
      f:=qa / qb;
      g:=List([1..n], i->2.0 * (Ax[i] - f * Bx[i]) / qb);
      while true do
        y:=List([1..n], i->x[i] * Exp(-eta * g[i]));
        y:=y / Sum(y);
        fy:=((A * y) * y) / ((B * y) * y);
        if fy < f or eta < 1.0e-8 then
          break;
        fi;
        eta:=eta / 2.0;
      od;
      x:=y;
      eta:=eta * 1.5;
    od;
    f:=((A * x) * x) / ((B * x) * x);
    if best_val = fail or f < best_val then
      best_val:=f;
      best_x:=x;
    fi;
  od;
  return best_x;
end;

SpnFamily:=function(n)
  local A, B, i, j, Af, Bf, x, xr, alpha_w, a_hi, M;
  A:=IdentityMat(n);
  B:=NullMat(n, n);
  for i in [1..n] do
    for j in [i+1..n] do
      A[i][j]:=Random(rs, [0..10]) / 10;
      A[j][i]:=A[i][j];
      B[i][j]:=Random(rs, [0..10]) / 10;
      B[j][i]:=B[i][j];
    od;
  od;
  Af:=List(A, r->List(r, Float));
  Bf:=List(B, r->List(r, Float));
  x:=RatioLocalMin(Af, Bf, 20, 300);
  xr:=List(x, v->Int(Round(v * 1.0e6)));
  alpha_w:=QForm(A, xr) / QForm(B, xr);
  # alpha_w (1 + 1/1000) rounded up to a multiple of 1/10^4.
  a_hi:=(Int(alpha_w * (1 + 1/1000) * 10^4) + 1) / 10^4;
  M:=A - a_hi * B;
  if QForm(M, xr) >= 0 then
    Error("No witness for spn_", n, "_hi");
  fi;
  AddCase(Concatenation("spn_", String(n), "_hi"), M, false);
end;

#################################################### Hildebrand T(psi)

# The (cos, sin) of the angle theta with tan(theta/2) = k/m.
Pyth:=function(m, k)
  local d;
  d:=m^2 + k^2;
  return [(m^2 - k^2) / d, 2 * m * k / d];
end;

AngAdd:=function(a, b)
  return [a[1] * b[1] - a[2] * b[2], a[2] * b[1] + a[1] * b[2]];
end;

HildebrandT:=function(psi)
  local c, c2;
  c:=List(psi, p->p[1]);
  c2:=function(i, j)
    return AngAdd(psi[i], psi[j])[1];
  end;
  return [[1, -c[4], c2(4, 5), c2(2, 3), -c[3]],
          [-c[4], 1, -c[5], c2(5, 1), c2(3, 4)],
          [c2(4, 5), -c[5], 1, -c[1], c2(1, 2)],
          [c2(2, 3), c2(5, 1), -c[1], 1, -c[2]],
          [-c[3], c2(3, 4), c2(1, 2), -c[2], 1]];
end;

HildebrandFamily:=function(tag, mk, lifts)
  local psi, total, T, u, eps, Tm, m, R, P, M, Mm, uu, pre;
  psi:=List(mk, p->Pyth(p[1], p[2]));
  total:=Sum(psi, p->Atan2(Float(p[2]), Float(p[1])));
  if total >= FLOAT.PI or ForAny(psi, p->p[2] <= 0) then
    Error("The angles of hild_", tag, " are not in the domain");
  fi;
  T:=HildebrandT(psi);
  # The zero of support {1,2,3}: (sin psi5, sin(psi4+psi5), sin psi4).
  u:=[psi[5][2], AngAdd(psi[4], psi[5])[2], psi[4][2], 0, 0];
  if QForm(T, u) <> 0 then
    Error("u is not a zero of hild_", tag);
  fi;
  eps:=1/1000;
  Tm:=StructuralCopy(T);
  Tm[1][2]:=Tm[1][2] - eps;
  Tm[2][1]:=Tm[2][1] - eps;
  if QForm(Tm, u) >= 0 then
    Error("No witness for hild_", tag, "_minus");
  fi;
  pre:=Concatenation("hild_", tag);
  AddCase(pre, T, true);
  AddCase(Concatenation(pre, "_minus"), Tm, false);
  AddCase(Concatenation(pre, "_plusI"), T + eps * IdentityMat(5), true);
  for m in lifts do
    R:=List([1..5], i->List([1..m-5], j->Random(rs, [0..2])));
    P:=List([1..5], i->Concatenation(IdentityMat(5)[i], R[i]));
    M:=TransposedMat(P) * T * P;
    Mm:=TransposedMat(P) * Tm * P;
    uu:=Concatenation(u, List([1..m-5], j->0));
    if QForm(Mm, uu) >= 0 then
      Error("No witness for ", pre, "_lift_minus", m);
    fi;
    AddCase(Concatenation(pre, "_lift", String(m)), M, true);
    AddCase(Concatenation(pre, "_lift_minus", String(m)), Mm, false);
  od;
end;

###################################################################### main

for g in [["hamming4-2", HammingGraph(4, 2), 8],
          ["hamming5-4", HammingGraph(5, 4), 2],
          ["hamming6-4", HammingGraph(6, 4), 4],
          ["hamming6-2", HammingGraph(6, 2), 32],
          ["johnson6-2-4", JohnsonGraph(6, 2, 4), 3],
          ["johnson8-2-4", JohnsonGraph(8, 2, 4), 4],
          ["johnson7-3-4", JohnsonGraph(7, 3, 4), 7],
          ["johnson8-4-4", JohnsonGraph(8, 4, 4), 14]] do
  CliqueFamily(g[1], g[2], g[3]);
od;
for n in [12, 16, 20, 25, 30, 40] do
  for p in [50, 70] do
    CliqueFamily(Concatenation("rand", String(n), "p", String(p / 10)),
                 RandomGraph(n, p), fail);
  od;
od;
for n in [6, 8, 10, 12, 15, 20, 25, 30] do
  SpnFamily(n);
od;
HildebrandFamily("a", [[3,1], [4,1], [5,1], [6,1], [7,1]], [8, 10, 12, 15]);
HildebrandFamily("b", [[5,2], [7,1], [9,2], [4,1], [8,1]], [8, 10, 12, 15]);
HildebrandFamily("c", [[9,1], [2,1], [11,1], [13,1], [12,1]], [8, 10, 12, 15]);

if HardCasesAll then
  FileOut:="HardCasesAll.g";
  ListCases:=ListAllCases;
else
  FileOut:="HardCases.g";
  ListCases:=Filtered(ListAllCases, x->x.name in SelectedHardCases);
  if Length(ListCases) <> Length(SelectedHardCases) then
    Error("Some selected cases are not generated");
  fi;
fi;
output:=OutputTextFile(FileOut, false);
SetPrintFormattingStatus(output, false);
AppendTo(output, "# Generated by generate_hard_cases.g, do not edit.\n");
AppendTo(output, "# Hard copositivity instances with known answers, see the script.\n");
AppendTo(output, "ListHardCases:=[];;\n");
for eCase in ListCases do
  AppendTo(output, "Add(ListHardCases, rec(name:=\"", eCase.name, "\", eMat:=",
           eCase.eMat, ", reply:=", eCase.reply, "));;\n");
od;
CloseStream(output);
Print(Length(ListCases), " cases written to ", FileOut, "\n");
QUIT;
