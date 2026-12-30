#!/usr/bin/env python3
"""Exact algebraic verifier (standard library only) for the orthoplex-optimal
packing of N = 63 three-dimensional subspaces in G(3, R^9) [Cohn (9, 3, 63)].

Certificate: 63 symmetric 9 x 9 matrices with entries in (1/96) Z[sqrt(2), sqrt(3), sqrt(5)].
All arithmetic is exact integer arithmetic in Q(sqrt(2), sqrt(3), sqrt(5)); no floating point is used.

Verified properties:
  1. Each matrix satisfies P = P^T, P^2 = P, tr(P) = 3 (rank-3 orthogonal projection).
  2. Every pair (i < j) has exact rational inner product tr(P_i P_j) in {0, 1/3, 1},
     hence squared chordal distance d^2 = 3 - tr(P_i P_j) >= 2 (exact).
  3. For N > m(m+1)/2 = 45, the Conway-Hardin-Sloane orthoplex bound is
     d^2 <= n(m - n)/m = 3*6/9 = 2, proving optimality for N = 63 and every subset
     with 46 <= N <= 63 (closing Cohn rows (9, 3, 52) through (9, 3, 63)).
  4. The non-tight graph (tr < 1) partitions the 63 projections into exactly
     13 orthogonal triples (each summing to I_9, within-triple tr = 0) and
     6 tight tetrads (each summing to (4/3) I_9, within-tetrad tr = 1/3).
     All cross-family pairs have tr(P_i P_j) = 1, so the centered projections
     X_i = P_i - (1/3) I_9 from distinct families are pairwise orthogonal in Sym_0(R^9).
     Each triple spans a 2-dimensional subspace and each tetrad spans a 3-dimensional
     subspace, so the 63 projections span all 13*2 + 6*3 = 44 dimensions of Sym_0(R^9).
"""
import json
import os
import sys
from collections import Counter
from fractions import Fraction as F
from math import gcd

RAD = [1, 2, 3, 5, 6, 10, 15, 30]
IDX = {r: i for i, r in enumerate(RAD)}
MUL = [[None] * 8 for _ in RAD]
for _a, _x in enumerate(RAD):
    for _b, _y in enumerate(RAD):
        _g = gcd(_x, _y)
        MUL[_a][_b] = (_g, IDX[(_x // _g) * (_y // _g)])


def dot(pairs):
    out = [0] * 8
    for u, v in pairs:
        for a, x in enumerate(u):
            if x:
                for b, y in enumerate(v):
                    if y:
                        g, k = MUL[a][b]
                        out[k] += g * x * y
    return out


def verify_certificate(path):
    with open(path, "r", encoding="utf-8") as fh:
        c = json.load(fh)
    D = c["denominator"]
    P = c["projectors_times_96"]
    m, n, N = c["m"], c["n"], c["N"]
    if not (D == 96 and (m, n, N) == (9, 3, 63) and len(P) == N):
        raise ValueError("invalid certificate header")

    for k, A in enumerate(P):
        if not (
            len(A) == m
            and all(
                len(r) == m and all(len(e) == 8 and all(type(z) is int for z in e) for e in r)
                for r in A
            )
        ):
            raise ValueError(f"matrix {k} has invalid shape or non-integer entries")
        for i in range(m):
            for j in range(m):
                if A[i][j] != A[j][i]:
                    raise ValueError(f"matrix {k} is not symmetric")
                if dot((A[i][t], A[t][j]) for t in range(m)) != [D * z for z in A[i][j]]:
                    raise ValueError(f"matrix {k} is not idempotent")
        if [sum(A[i][i][t] for i in range(m)) for t in range(8)] != [n * D] + [0] * 7:
            raise ValueError(f"matrix {k} has wrong trace")

    hist = Counter()
    adj = [[] for _ in range(N)]
    tr_mat = [[0] * N for _ in range(N)]
    for i in range(N):
        tr_mat[i][i] = n * D * D
        for j in range(i):
            t = dot((P[i][a][b], P[j][a][b]) for a in range(m) for b in range(m))
            if any(t[1:]):
                raise ValueError(f"pair ({j},{i}) has irrational inner product")
            val = t[0]
            hist[val] += 1
            if val > D * D:
                raise ValueError(f"pair ({j},{i}) closer than orthoplex bound (tr > 1)")
            tr_mat[i][j] = tr_mat[j][i] = val
            if val < D * D:
                adj[i].append(j)
                adj[j].append(i)

    # Check total sum of projections = 21 I_9
    S = [
        [sum(P[k][i][j][t] for k in range(N)) for t in range(8)]
        for i in range(m)
        for j in range(m)
    ]
    sum_ok = all(
        S[i * m + j] == ([21 * D] + [0] * 7 if i == j else [0] * 8)
        for i in range(m)
        for j in range(m)
    )
    if not sum_ok:
        raise ValueError("sum of projections is not 21 I_9")

    # Connected components of the non-tight graph (tr < 1)
    seen = [False] * N
    families = []
    for start in range(N):
        if seen[start]:
            continue
        comp = []
        stack = [start]
        seen[start] = True
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
        families.append(sorted(comp))

    triples = [f for f in families if len(f) == 3]
    tetrads = [f for f in families if len(f) == 4]
    if not (len(triples) == 13 and len(tetrads) == 6 and len(families) == 19):
        raise ValueError(
            f"expected 13 triples + 6 tetrads, found {sorted(len(f) for f in families)}"
        )

    # Verify each triple sums to I_9 with within-triple trace 0,
    # and each tetrad sums to (4/3) I_9 with within-tetrad trace 1/3.
    for fam in triples:
        for idx_a, u in enumerate(fam):
            for v in fam[idx_a + 1:]:
                if tr_mat[u][v] != 0:
                    raise ValueError("triple pair is not orthogonal")
        for i in range(m):
            for j in range(m):
                tot = [sum(P[k][i][j][t] for k in fam) for t in range(8)]
                exp = [D] + [0] * 7 if i == j else [0] * 8
                if tot != exp:
                    raise ValueError("orthogonal triple does not sum to I_9")

    for fam in tetrads:
        for idx_a, u in enumerate(fam):
            for v in fam[idx_a + 1:]:
                if tr_mat[u][v] * 3 != D * D:
                    raise ValueError("tetrad pair does not have trace 1/3")
        for i in range(m):
            for j in range(m):
                tot = [sum(P[k][i][j][t] for k in fam) for t in range(8)]
                exp = [4 * (D // 3)] + [0] * 7 if i == j else [0] * 8
                if tot != exp:
                    raise ValueError("tight tetrad does not sum to (4/3) I_9")

    # Exact span dimension in Sym_0(R^9):
    # Cross-family pairs have tr(P_u P_v) = 1, so <P_u - I/3, P_v - I/3> = 0.
    # Each triple has Gram matrix 2 I_3 - J_3 (rank 2); each tetrad has
    # Gram matrix (8/3) I_4 - (2/3) J_4 (rank 3).
    # Orthogonal direct sum gives exact dimension 13*2 + 6*3 = 44 = dim Sym_0(R^9).
    span_dim = len(triples) * 2 + len(tetrads) * 3
    if not (span_dim == m * (m + 1) // 2 - 1 == 44):
        raise ValueError("does not span Sym_0(R^9)")

    print("ACCEPT: G(3, R^9) [Cohn (9, 3, 63)] exact over Q(sqrt(2), sqrt(3), sqrt(5))")
    for t, k in sorted(hist.items(), reverse=True):
        print(f"  d^2 = {F(n) - F(t, D * D)}  for {k} pairs")
    print("  sum of projections = 21 I_9: True")
    print(f"  family decomposition: {len(triples)} orthogonal triples + {len(tetrads)} tight tetrads")
    print(f"  exact span in Sym_0(R^9): {span_dim} / 44 (full space; rules out tensor lifting)")


if __name__ == "__main__":
    default_cert = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "..",
        "certificates",
        "G9_3_N63_exact_projectors.json",
    )
    path = sys.argv[1] if len(sys.argv) > 1 else default_cert
    try:
        verify_certificate(path)
    except ValueError as exc:
        print("REJECT:", exc)
        sys.exit(1)
