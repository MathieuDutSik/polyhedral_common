#!/usr/bin/env python3
"""Generate ZeroCases.g: copositive matrices with known minimal zeros.

A zero of a copositive A is an x >= 0, x != 0 with A[x] = 0, minimal if no
other zero has a smaller support. The cases, with their expected answers
computed here independently of polyhedral_common:

  - The graph matrices t (I + A_Gamma) - J of generate_stability_cases.py:
    at t = alpha the minimal zeros are the indicators of the maximum stable
    sets (de Klerk and Pasechnik), at t = alpha + 1 there is none (strictly
    copositive), and at t = alpha - 1/2 the matrix is not copositive.
  - The Horn matrix, whose minimal zeros are the e_i + e_{i+1}.
  - Random matrices B with entries in {-1, 0, 1} and unit diagonal. By the
    criterion of Hoffman and Pereira, B is copositive if and only if
    B(i,k) = 1 for every path i - j - k of entries -1; the minimal zeros are
    then the e_i + e_j with B(i,j) = -1. The copositive ones are built from a
    random triangle-free graph of entries -1, with entries 1 at distance 2
    and random entries 0 or 1 elsewhere; a non-copositive one is obtained by
    setting one entry at distance 2 to 0.
  - Their rescalings D B D for a positive integral diagonal D, which keep
    copositivity, with the minimal zeros (d_j e_i + d_i e_j) / gcd. They are
    not of the form c B, so they test the flat pairs instead of the
    recognition of the {-1, 0, 1} matrices.
  - The disjoint unions of m triangles (the Moon-Moser graphs, with 3^m
    maximal stable sets) in the graph matrices: at t = alpha = m the 3^m
    indicators of the transversals are the minimal zeros.
  - The weighted Motzkin-Straus matrices t Q - J of Gibbons, Hearn, Pardalos
    and Ramana: for vertex weights w > 0, Q(i,i) = 1 / w_i, Q(i,j) >=
    (Q(i,i) + Q(j,j)) / 2 on the edges and 0 elsewhere, the minimum of x^T Q x
    on the simplex is 1 / alpha_w with alpha_w the maximum weight of a stable
    set, reached at the w_S / w(S) for the stable sets S of maximum weight.
    So t Q - J is copositive if and only if t >= alpha_w, and at t = alpha_w
    its minimal zeros are the w_S. They are rescaled as D (t Q - J) D for a
    positive integral diagonal D, the zeros becoming the D^{-1} w_S, and
    multiplied by a common denominator.

Usage: python3 generate_zero_cases.py > ZeroCases.g
"""

import itertools
import math
import random
from fractions import Fraction

from generate_stability_cases import (GRAPHS, gap_bool, gap_matrix, matrix,
                                      maximum_stable_sets)


def gap_list(vectors):
    return "[ " + ", ".join("[ " + ", ".join(map(str, v)) + " ]"
                            for v in vectors) + " ]"


def horn():
    n = 5
    return [[1 if i == j else (-1 if (i - j) % n in (1, n - 1) else 1)
             for j in range(n)] for i in range(n)]


def random_hoffman_pereira(n, density, rng):
    """A copositive {-1, 0, 1} matrix with unit diagonal, and its -1 pairs."""
    neg = set()
    adj = [set() for _ in range(n)]
    pairs = list(itertools.combinations(range(n), 2))
    rng.shuffle(pairs)
    for i, j in pairs:
        if rng.random() < density and not (adj[i] & adj[j]):
            neg.add((i, j))
            adj[i].add(j)
            adj[j].add(i)
    mat = [[0] * n for _ in range(n)]
    for i in range(n):
        mat[i][i] = 1
    distance_two = set()
    for j in range(n):
        for i, k in itertools.combinations(sorted(adj[j]), 2):
            distance_two.add((i, k))
    for i, j in itertools.combinations(range(n), 2):
        if (i, j) in neg:
            value = -1
        elif (i, j) in distance_two:
            value = 1
        else:
            value = rng.choice([0, 1])
        mat[i][j] = value
        mat[j][i] = value
    return mat, sorted(neg), sorted(distance_two)


def unit_pair(n, i, j, ci, cj):
    v = [0] * n
    v[i] = ci
    v[j] = cj
    return v


def disjoint_triangles(m):
    edges = set()
    for t in range(m):
        for a, b in itertools.combinations(range(3 * t, 3 * t + 3), 2):
            edges.add(frozenset((a, b)))
    return 3 * m, edges


def maximum_weight_stable_sets(graph, weight):
    """The maximum weight of a stable set and all the stable sets of that
    weight, by enumeration of the stable sets."""
    n, edges = graph
    adj = [0] * n
    for e in edges:
        a, b = tuple(e)
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    best = [None, []]

    def rec(v, chosen, forbidden, total):
        if v == n:
            if best[0] is None or total > best[0]:
                best[0] = total
                best[1] = []
            if total == best[0]:
                best[1].append(list(chosen))
            return
        if not forbidden >> v & 1:
            chosen.append(v)
            rec(v + 1, chosen, forbidden | adj[v], total + weight[v])
            chosen.pop()
        rec(v + 1, chosen, forbidden, total)

    rec(0, [], 0, 0)
    return best[0], best[1]


def primitive(vec):
    den = 1
    for x in vec:
        den = den * Fraction(x).denominator // math.gcd(den, Fraction(x).denominator)
    ints = [int(Fraction(x) * den) for x in vec]
    g = 0
    for x in ints:
        g = math.gcd(g, x)
    return [x // g for x in ints]


def integral_matrix(mat):
    den = 1
    for row in mat:
        for x in row:
            d = Fraction(x).denominator
            den = den * d // math.gcd(den, d)
    return [[int(Fraction(x) * den) for x in row] for row in mat]


def motzkin_straus(graph, weight, bonus, scale, t):
    n, edges = graph
    mat = []
    for i in range(n):
        row = []
        for j in range(n):
            if i == j:
                q = Fraction(1, weight[i])
            elif frozenset((i, j)) in edges:
                q = (Fraction(1, weight[i]) + Fraction(1, weight[j])) / 2 \
                    + bonus[frozenset((i, j))]
            else:
                q = Fraction(0)
            row.append(scale[i] * (t * q - 1) * scale[j])
        mat.append(row)
    return integral_matrix(mat)


def random_graph(n, density, rng):
    return n, {frozenset(p) for p in itertools.combinations(range(n), 2)
               if rng.random() < density}


def emit_motzkin_straus(name, graph, rng):
    n, edges = graph
    weight = [rng.choice([1, 2, 3]) for _ in range(n)]
    bonus = {e: rng.choice([Fraction(0), Fraction(0), Fraction(1, 2)])
             for e in edges}
    scale = [rng.choice([1, 1, 2, 3]) for _ in range(n)]
    alpha_w, l_set = maximum_weight_stable_sets(graph, weight)
    zeros = []
    for S in l_set:
        vec = [Fraction(weight[i], scale[i]) if i in S else Fraction(0)
               for i in range(n)]
        zeros.append(primitive(vec))
    emit(f"{name}_eq", motzkin_straus(graph, weight, bonus, scale, alpha_w),
         True, zeros)
    emit(f"{name}_above",
         motzkin_straus(graph, weight, bonus, scale, alpha_w + Fraction(1, 2)),
         True, [])
    emit(f"{name}_below",
         motzkin_straus(graph, weight, bonus, scale, alpha_w - Fraction(1, 2)),
         False, [])


def emit(name, mat, is_copositive, zeros):
    print(f"Add(ListZeroCases, rec(name:=\"{name}\", eMat:={gap_matrix(mat)}, "
          f"isCopositive:={gap_bool(is_copositive)}, "
          f"ListZero:={gap_list(zeros)}));;")


def main():
    print("# Generated by generate_zero_cases.py, do not edit.")
    print("# Copositive matrices with known minimal zeros, see the script.")
    print("ListZeroCases:=[];;")
    for name, graph in GRAPHS:
        n = graph[0]
        alpha, mss = maximum_stable_sets(graph)
        zeros = [[1 if v in s else 0 for v in range(n)] for s in mss]
        emit(f"{name}_eq", matrix(graph, alpha, 1), True, zeros)
        emit(f"{name}_above", matrix(graph, alpha + 1, 1), True, [])
        emit(f"{name}_below", matrix(graph, 2 * alpha - 1, 2), False, [])
    emit("Horn", horn(), True,
         [unit_pair(5, i, (i + 1) % 5, 1, 1) for i in range(5)])
    rng = random.Random(20261228)
    for n, density in [(8, 0.3), (10, 0.25), (12, 0.2), (14, 0.2), (16, 0.15),
                       (20, 0.12), (24, 0.1), (30, 0.08)]:
        mat, neg, distance_two = random_hoffman_pereira(n, density, rng)
        zeros = [unit_pair(n, i, j, 1, 1) for i, j in neg]
        emit(f"HoffmanPereira{n}", mat, True, zeros)
        scale = [rng.choice([1, 2, 3]) for _ in range(n)]
        scaled = [[scale[i] * mat[i][j] * scale[j] for j in range(n)]
                  for i in range(n)]
        scaled_zeros = []
        for i, j in neg:
            g = math.gcd(scale[i], scale[j])
            scaled_zeros.append(unit_pair(n, i, j, scale[j] // g,
                                          scale[i] // g))
        emit(f"HoffmanPereira{n}_scaled", scaled, True, scaled_zeros)
        if distance_two:
            i, k = rng.choice(distance_two)
            broken = [row[:] for row in mat]
            broken[i][k] = 0
            broken[k][i] = 0
            emit(f"HoffmanPereira{n}_broken", broken, False, [])
    for m in [2, 4, 6]:
        graph = disjoint_triangles(m)
        zeros = [[1 if v in s else 0 for v in range(3 * m)]
                 for s in itertools.product(*[range(3 * t, 3 * t + 3)
                                              for t in range(m)])]
        emit(f"Triangles{m}_eq", matrix(graph, m, 1), True, zeros)
    # Copositivity only: 3^10 maximal stable sets.
    graph = disjoint_triangles(10)
    emit("Triangles10_above", matrix(graph, 11, 1), True, [])
    emit("Triangles10_below", matrix(graph, 19, 2), False, [])
    for name, graph in GRAPHS:
        emit_motzkin_straus(f"MotzkinStraus_{name}", graph, rng)
    for n, density in [(8, 0.4), (12, 0.3), (16, 0.25), (20, 0.2)]:
        emit_motzkin_straus(f"MotzkinStraus_random{n}",
                            random_graph(n, density, rng), rng)


if __name__ == "__main__":
    main()
