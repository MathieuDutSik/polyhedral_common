/* The Hecke characters chi_{E/K} of the quadratic lattices of rank 2 over a
   totally real field K, for hecke_characters_pari.txt: from the directory
   CI_tests/15B_GenusEnumeration,
     gp -q sage/HeckeCharacters.gp > hecke_characters_pari.txt
   The Gram matrix of the trace form B(x, y) = Tr_{K/Q} h(x, y) and the
   action of a basis of O_K (quadm_*.txt) give h on a K-basis,
   E = K(sqrt(-det h)), and L(s, chi) = zeta_E(s) / zeta_K(s). */
ListCase = [["s5m2", "5", "1"], ["s2m2", "8", "7"], ["s3m2", "12", "11"], ["z7pm2", "7", "1"], ["s5abm2", "5", "1"], ["s13nabm2", "13", "4"]];
X = 30;
\\ the numbers of a file
numbers(f) = my(L = List(), s = readstr(f)); for (i = 1, #s, my(v = strsplit(s[i], " ")); for (j = 1, #v, if (#v[j] > 0, listput(L, eval(v[j]))))); Vec(L);
readmat(v, pos) = matrix(v[pos], v[pos+1], i, j, v[pos + 1 + (i-1) * v[pos+1] + j]);
\\ h(x, y) in K = Q[t], W the action of t on the rows of B = Tr(h): from the
\\ traces Tr(t^k h(x, y)) = B(x W^k, y), G the traces of t^(i+j)
hval(x, y, W, B, t, G, c) = my(r = vector(c, k, x * W^(k-1) * B * y~), s = matsolve(G, r~)); sum(k = 1, c, s[k] * t^(k-1));
\\ W is a random small combination of the basis of O_K that generates K; E =
\\ K(sqrt(d)), d = -det h on two rows independent over K
{
print("# tag|n|H|a_1 ... a_", X, " of L(s, chi)|L(0, chi): the Hecke characters by PARI/GP (sage/HeckeCharacters.gp)");
for (ic = 1, #ListCase,
  tag = ListCase[ic][1];
  B = readmat(numbers(Str("quadm_", tag, "_gram.txt")), 1);
  v = numbers(Str("quadm_", tag, "_omega.txt"));
  c = v[1]; N = matsize(B)[1];
  Om = vector(c, k, readmat(v, 2 + (k-1) * (N*N + 2)));
  f = 0; until (poldegree(f) == c && polisirreducible(f),
    W = sum(k = 1, c, random([-3, 3]) * Om[k]); f = minpoly(W, 'y));
  t = Mod('y, f);
  G = matrix(c, c, i, j, trace(t^(i+j-2)));
  h = ((x, y) -> hval(x, y, W, B, t, G, c));
  e = matid(N);
  x1 = e[1,];
  span1 = matconcat(vector(c, k, (x1 * W^(k-1))~));
  j2 = 2; while (matrank(matconcat([span1, e[j2,]~])) == c, j2++);
  x2 = e[j2,];
  if (h(x1, x2) != h(x2, x1), error("not symmetric"));
  d = lift(-(h(x1, x1) * h(x2, x2) - h(x1, x2)^2));
  P = rnfequation(f, 'x^2 - d);
  zE = dirzetak(nfinit(P), X); zK = dirzetak(nfinit(f), X);
  a = dirdiv(zE, zK);
  L0 = lfun(lfundiv(lfuncreate(polredabs(P)), lfuncreate(polredabs(f))), 0);
  s = Str(tag, "|", ListCase[ic][2], "|", ListCase[ic][3], "|");
  for (i = 1, X, s = Str(s, if (i > 1, " ", ""), a[i]));
  print(s, "|", strprintf("%.20f", real(L0)));
);
}
quit
