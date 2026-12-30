#!/usr/bin/env python3
"""Computer-assisted proof verifier (standard library only) for the orthoplex-optimal
packing of N = 40 three-dimensional subspaces in G(3, R^8) [Cohn (8, 3, 40)].

Minimal squared chordal distance is proved to be exactly 15/8, meeting the
Conway-Hardin-Sloane orthoplex bound n(m - n)/m = 3*5/8 = 15/8 for N > m(m+1)/2 = 36.

Step 1 (exact arithmetic in Q(sqrt(2), sqrt(3), sqrt(5))):
  16 core projections in four families of four given by closed algebraic formulas.
  tr(P Q) = 9/8 between distinct families, 1/2 inside a family, and each family
  sums to (3/2) I_8.
Step 2 (Newton-Kantorovich / Banach contraction in 200-bit outward-rounded rational
  interval arithmetic): for each of the 24 remaining approximate subspaces A, there
  exists a true rank-3 subspace U(z) = A + sum_{j=1}^{12} z_j K_j with |z_j| <= r
  such that tr(P C_i) = 9/8 for 12 of the 16 core projections (three per family).
  The fourth trace in each family equals 9/2 - 3*(9/8) = 9/8 automatically by Step 1.
Step 3 (uniform interval bound over all 24 boxes):
  For all z in the boxes, tr(P_i P_j) < 9/8 for all 276 unordered pairs among the 24.
Hence d^2 = 3 - tr(P Q) >= 15/8 for all 780 pairs, with equality on at least 480 pairs.
"""
import json
import os
import sys
from fractions import Fraction as F
from math import gcd, isqrt

# ---------- exact field Q(sqrt(2), sqrt(3), sqrt(5)) ----------
RAD = [1, 2, 3, 5, 6, 10, 15, 30]
IDX = {r: i for i, r in enumerate(RAD)}
MUL = [[(gcd(x, y), IDX[x * y // gcd(x, y) ** 2]) for y in RAD] for x in RAD]


def el(**kw):
    v = [F(0)] * 8
    for r, c in kw.items():
        v[IDX[int(r[1:])]] = F(c)
    return tuple(v)


def fadd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def fsc(a, q):
    return tuple(x * q for x in a)


def fmul(a, b):
    o = [F(0)] * 8
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    g, k = MUL[i][j]
                    o[k] += g * x * y
    return tuple(o)


Z0, ONE = el(), el(r1=1)


def cmul(a, b):
    return (
        fadd(fmul(a[0], b[0]), fsc(fmul(a[1], b[1]), F(-1))),
        fadd(fmul(a[0], b[1]), fmul(a[1], b[0])),
    )


def rot(a, b):
    return cmul(a, b)


def core(h):
    ct, st = (1 - h * h) / (1 + h * h), 2 * h / (1 + h * h)
    t = (el(r1=ct), el(r1=st))
    d0 = (el(r6=F(1, 4)), el(r10=F(1, 4)))  # cos^2(d0) = 3/8
    zero = (ONE, Z0)
    out = []
    for (c, s), sign in ((zero, 1), (d0, 1), (t, -1), (rot(t, d0), -1)):
        e = (fsc(c, F(sign)), fsc(s, F(-sign)))
        v = [
            cmul(e, (fsc(c, F(1, 4)), fsc(s, F(-3, 4)))),
            cmul(e, (fsc(s, F(1, 4)), fsc(c, F(3, 4)))),
        ]
        w = [
            (ONE, Z0),
            (el(r1=F(-1, 2)), el(r3=F(-1, 2))),
            (el(r1=F(-1, 2)), el(r3=F(1, 2))),
        ]
        r3 = el(r3=F(1, 3))
        z = []
        for b in range(2):
            for k in range(3):
                q = cmul(v[b], w[k])
                z.append((fmul(q[0], r3), fmul(q[1], r3)))
        z += [(el(r3=F(1, 4)), Z0), (Z0, el(r3=F(-1, 4)))]
        u = [fmul(c, r3)] * 3 + [fmul(s, r3)] * 3 + [Z0, Z0]
        P = [
            [
                fadd(
                    fmul(u[a], u[b]),
                    fsc(fadd(fmul(z[a][0], z[b][0]), fmul(z[a][1], z[b][1])), F(2)),
                )
                for b in range(8)
            ]
            for a in range(8)
        ]
        for g in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
            D = list(g) + list(g) + [1, 1]
            out.append(
                [[fsc(P[a][b], F(D[a] * D[b])) for b in range(8)] for a in range(8)]
            )
    return out


def ftr(A, B):
    s = Z0
    for x, y in zip(A, B):
        for p, q in zip(x, y):
            s = fadd(s, fmul(p, q))
    return s


# ---------- 200-bit outward-rounded interval arithmetic ----------
S = 200
U1 = 1 << S


def iv(q):
    q = F(q)
    n = q.numerator * U1
    return (n // q.denominator, -((-n) // q.denominator))


def ia(a, b):
    return (a[0] + b[0], a[1] + b[1])


def isub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def im(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p) >> S, -((-max(p)) >> S))


def idiv(a, b):
    if not (b[0] > 0):
        raise ValueError("interval denominator is not strictly positive")
    p = [F(x, y) * U1 for x in a for y in b]
    lo, hi = min(p), max(p)
    return (lo.numerator // lo.denominator, -((-hi.numerator) // hi.denominator))


SQ = []
for _r in RAD:
    _k = isqrt(_r << (2 * S))
    SQ.append((_k, _k if _k * _k == _r << (2 * S) else _k + 1))


def fiv(e):
    s = (0, 0)
    for c, q in zip(e, SQ):
        if c:
            s = ia(s, im(iv(c), q))
    return s


def mm(A, B):
    Bt = list(zip(*B))
    o = []
    for r in A:
        row = []
        for c in Bt:
            lo = hi = 0
            for x, y in zip(r, c):
                t = im(x, y)
                lo += t[0]
                hi += t[1]
            row.append((lo, hi))
        o.append(row)
    return o


def tp(A):
    return [list(r) for r in zip(*A)]


def inv3(G):
    def cof(i, j):
        return isub(
            im(G[(i + 1) % 3][(j + 1) % 3], G[(i + 2) % 3][(j + 2) % 3]),
            im(G[(i + 1) % 3][(j + 2) % 3], G[(i + 2) % 3][(j + 1) % 3]),
        )

    det = ia(ia(im(G[0][0], cof(0, 0)), im(G[0][1], cof(0, 1))), im(G[0][2], cof(0, 2)))
    return [[idiv(cof(j, i), det) for j in range(3)] for i in range(3)]


def verify_certificate(path):
    with open(path, "r", encoding="utf-8") as fh:
        d = json.load(fh)
    if not ((d["m"], d["n"], d["N"]) == (8, 3, 40) and len(d["subspaces"]) == 24):
        raise ValueError("invalid certificate header or subspace count")
    C = core(F(d["tan_half_t"]))
    I8 = [[ONE if a == b else Z0 for b in range(8)] for a in range(8)]
    for P in C:
        for a in range(8):
            for b in range(8):
                if P[a][b] != P[b][a]:
                    raise ValueError("core matrix is not symmetric")
                s = Z0
                for k in range(8):
                    s = fadd(s, fmul(P[a][k], P[k][b]))
                if s != P[a][b]:
                    raise ValueError("core matrix is not idempotent")
        if ftr(P, I8) != el(r1=3):
            raise ValueError("core matrix has wrong trace")
    for i in range(16):
        for j in range(i):
            exp = el(r1=F(1, 2) if i // 4 == j // 4 else F(9, 8))
            if ftr(C[i], C[j]) != exp:
                raise ValueError("unexpected core inner product")
    for f in range(4):
        for a in range(8):
            for b in range(8):
                s = Z0
                for k in range(4):
                    s = fadd(s, C[4 * f + k][a][b])
                if s != (el(r1=F(3, 2)) if a == b else Z0):
                    raise ValueError("core family not tight")
    print("step 1 ok: 16 exact projections, 96 pairs at tr = 9/8, 24 pairs at tr = 1/2, families tight")

    sel = [[[fiv(x) for x in r] for r in C[4 * f + k]] for f in range(4) for k in range(3)]
    r = F(1, 10 ** 11)
    box = (iv(-r)[0], iv(r)[1])
    PI = []
    worst = (F(0), F(0))
    for idx, s in enumerate(d["subspaces"]):
        A = [[iv(x) for x in row] for row in s["A"]]
        K = [[[iv(x) for x in row] for row in k] for k in s["K"]]
        if not (len(A) == 8 and len(K) == 12 and all(len(x) == 3 for x in A)):
            raise ValueError(f"invalid subspace frame shape for subspace {idx}")
        Gi = inv3(mm(tp(A), A))
        Pi0 = mm(mm(A, Gi), tp(A))
        eps = 0
        for Ci in sel:
            t = (0, 0)
            for x, y in zip(Pi0, Ci):
                for p, q in zip(x, y):
                    t = ia(t, im(p, q))
            t = isub(t, iv(F(9, 8)))
            eps = max(eps, abs(t[0]), abs(t[1]))
        B = [[A[a][b] for b in range(3)] for a in range(8)]
        for k in K:
            B = [[ia(B[a][b], im(box, k[a][b])) for b in range(3)] for a in range(8)]
        Gi = inv3(mm(tp(B), B))
        BG = mm(B, Gi)
        Pi = mm(BG, tp(B))
        L = 0
        IP = [[isub(iv(int(a == b)), Pi[a][b]) for b in range(8)] for a in range(8)]
        for i, Ci in enumerate(sel):
            M = mm(IP, mm(Ci, BG))
            row_sum = 0
            for j, k in enumerate(K):
                t = (0, 0)
                for x, y in zip(k, M):
                    for p, q in zip(x, y):
                        t = ia(t, im(p, q))
                t = isub(iv(int(i == j)), (2 * t[0], 2 * t[1]))
                row_sum += max(abs(t[0]), abs(t[1]))
            L = max(L, row_sum)
        e, l = F(eps, U1), F(L, U1)
        if not (l < 1 and e + l * r <= r):
            raise ValueError(f"Newton-Kantorovich test fails for subspace {idx}")
        worst = (max(worst[0], e), max(worst[1], l))
        PI.append(Pi)
    print(
        "step 2 ok: 24 true subspaces exist; largest residual %.2e, largest contraction constant %.2e, radius %.0e"
        % (worst[0], worst[1], r)
    )

    hi = 0
    for i in range(24):
        for j in range(i):
            t = (0, 0)
            for x, y in zip(PI[i], PI[j]):
                for p, q in zip(x, y):
                    t = ia(t, im(p, q))
            hi = max(hi, t[1])
    if not (F(hi, U1) < F(9, 8)):
        raise ValueError("pair inside the 24-family too close")
    print("step 3 ok: inside the 24-family d^2 >= %.9f > 15/8 = 1.875" % (3 - F(hi, U1)))
    print("ACCEPT: G(3, R^8) [Cohn (8, 3, 40)] minimal d^2 = 15/8 exact (orthoplex bound, optimal)")


if __name__ == "__main__":
    default_cert = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "..",
        "certificates",
        "G8_3_N40_certificate.json",
    )
    path = sys.argv[1] if len(sys.argv) > 1 else default_cert
    try:
        verify_certificate(path)
    except ValueError as exc:
        print("REJECT:", exc)
        sys.exit(1)
