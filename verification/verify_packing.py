#!/usr/bin/env python3
"""Standalone exact rational verifier (standard library only) for real Grassmannian
packings in G(n, R^m) [Cohn (m, n, N)].

File layout (Cohn / Sloane format):
  N blocks of n lines, each line containing m comma-separated decimal numbers spanning
  one n-dimensional subspace of R^m. Decimals are parsed as exact rational numbers
  (fractions.Fraction). Orthogonal projections P = A^T (A A^T)^{-1} A and squared
  chordal distances d^2(i, j) = n - tr(P_i P_j) are evaluated in exact rational
  arithmetic with zero floating-point rounding.

Usage:
  python3 verify_packing.py m n N file [claimed_lower_bound]
Exit status: 0 = ACCEPT / VALUE, 1 = REJECT.
"""
import sys
from fractions import Fraction as F
from math import lcm


def gram(A, B):
    return [[sum(x * y for x, y in zip(r, s)) for s in B] for r in A]


def adjugate_det(G):
    """Exact integer adjugate and determinant by cofactor expansion (n <= 6)."""
    n = len(G)

    def det(M):
        if not M:
            return 1
        if len(M) == 1:
            return M[0][0]
        return sum(
            (-1) ** c * M[0][c] * det([r[:c] + r[c + 1:] for r in M[1:]])
            for c in range(len(M))
            if M[0][c]
        )

    adj = [
        [
            (-1) ** (a + b)
            * det(
                [
                    [G[r][c] for c in range(n) if c != a]
                    for r in range(n)
                    if r != b
                ]
            )
            for b in range(n)
        ]
        for a in range(n)
    ]
    return adj, det(G)


def matmul(A, B):
    return [
        [sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
        for i in range(len(A))
    ]


def verify(m, n, N, path):
    with open(path, "r", encoding="utf-8") as fh:
        rows = [[F(t.strip()) for t in line.split(",")] for line in fh if line.strip()]
    if len(rows) != n * N:
        raise ValueError(f"expected {n * N} rows, found {len(rows)}")
    if any(len(r) != m for r in rows):
        raise ValueError("row of wrong length")
    if not 1 <= n < m:
        raise ValueError("invalid subspace dimension n")

    # Scaling a basis vector preserves its span: clear denominators row by row.
    ints = []
    for r in rows:
        L = lcm(*[x.denominator for x in r])
        ints.append([int(x * L) for x in r])

    sub = [ints[i * n:(i + 1) * n] for i in range(N)]
    inv = []
    for i, A in enumerate(sub):
        adj, d = adjugate_det(gram(A, A))
        if d <= 0:
            raise ValueError(f"subspace {i} is rank deficient")
        inv.append((adj, d))

    best = None
    pairs = 0
    for i in range(N):
        for j in range(i):
            C = gram(sub[i], sub[j])
            Ct = [list(c) for c in zip(*C)]
            X = matmul(matmul(inv[i][0], C), matmul(inv[j][0], Ct))
            d2 = n - F(sum(X[a][a] for a in range(n)), inv[i][1] * inv[j][1])
            if not 0 <= d2 <= n:
                raise ValueError("distance out of range [0, n]")
            pairs += 1
            if best is None or d2 < best[0]:
                best = (d2, i, j)

    if pairs != N * (N - 1) // 2:
        raise ValueError(f"pair count mismatch: {pairs} != {N * (N - 1) // 2}")
    return best


def floor_dec(x, k):
    q = (x.numerator * (10 ** k)) // x.denominator
    s = str(q).rjust(k + 1, "0")
    return s[:-k] + "." + s[-k:]


if __name__ == "__main__":
    m, n, N = map(int, sys.argv[1:4])
    try:
        d2, i, j = verify(m, n, N, sys.argv[4])
    except (ValueError, ZeroDivisionError) as exc:
        print("REJECT", exc)
        sys.exit(1)
    msg = f"m={m} n={n} N={N} exact min d^2 = {floor_dec(d2, 14)} (rounded down), pair ({j},{i})"
    if len(sys.argv) > 5:
        ok = d2 > F(sys.argv[5])
        print("ACCEPT" if ok else "REJECT", msg, "claimed >", sys.argv[5])
        sys.exit(0 if ok else 1)
    print("VALUE", msg)
