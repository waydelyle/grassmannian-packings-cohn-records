#!/usr/bin/env python3
"""Exact + outward-rounded interval proof verifier (standard library only) for
N = 84 planes in G(2, R^12) [Cohn (12, 2, 84)] with minimal squared chordal
distance exactly 59/36.

Model:
  R^12 is realized as real-valued functions on Z_13 with sum zero, in the orthonormal
  Fourier basis e_f(x) = c cos(2 pi f x / 13), o_f(x) = c sin(2 pi f x / 13),
  f in (1, 3, 9 | 5, 2, 6), c = sqrt(2 / 13). Here {1, 3, 9} is the unique subgroup
  of order 3 in Z_13^*, and T is the cyclic translation group on Z_13.

Construction:
  Let w = exp(2 pi i / 3). Six base planes (all of fixed parity):
    A1 (even): span{(1, 1, 1, 0, 0, 0), (0, 0, 0, 1, 1, 1)}
    A4 (odd):  same coefficients in the odd sine basis
    A2 (even): Re/Im of (1, w, w^2 |  i,  i w,  i w^2)
    A3 (even): Re/Im of (1, w, w^2 | -i, -i w, -i w^2)
    B1 (odd):  Re/Im of (1, w, w^2 |  q,  q w,  q w^2)
    B2 (odd):  Re/Im of (1, w, w^2 | q', q' w, q' w^2)
  with rational unit-circle phases q = (-187 + 84 i)/205, q' = (187 + 84 i)/205.
  The 13 translations of these 6 base planes give 78 planes; adding the 6 T-invariant
  coordinate frequency planes span{e_f, o_f} yields N = 84 planes.

Verification (zero uncertified tolerances):
  1. Every pairwise trace is computed symbolically in Q(sqrt(3))[cos(2 pi / 13)] using
     the exact cyclotomic relation 1 = -2 sum_{m=1}^6 cos(2 pi m / 13).
  2. All 2,184 tight pairs (tr = 13/36) and all coordinate-plane pairs (tr = 1/3 or 0)
     are verified by exact symbolic coefficient equality.
  3. All remaining strict inequalities tr < 13/36 are certified using 200-bit
     outward-rounded integer interval arithmetic (matching verify_proof_G8_3_N40.py):
       - sqrt(3) is bracketed exactly via isqrt(3 * 2^400).
       - pi is bracketed via Machin's identity 16 arctan(1/5) - 4 arctan(1/239) using
         alternating-series partial sums (strict lower and upper bounds).
       - cos(2 pi m / 13) is bracketed via Taylor polynomial evaluation in interval
         arithmetic plus the exact Lagrange remainder bound |x|^{2L} / (2L)!.
  Every single one of the C(84, 2) = 3,486 unordered pairs is accounted for with
  zero floating-point trust and zero uncertified error allowances.
"""
import sys
from fractions import Fraction as F
from math import factorial, isqrt

# ---------- exact arithmetic in Q(sqrt(3)) ----------
def qa(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qm(x, y):
    return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def q(a, b=0):
    return (F(a), F(b))


O, I1 = q(0), q(1)
W = [
    (q(1), O),
    (q(F(-1, 2)), q(0, F(1, 2))),
    (q(F(-1, 2)), q(0, F(-1, 2))),
]  # 1, w, w^2 as (re, im)
FREQ = [1, 3, 9, 5, 2, 6]


def cm(x, y):
    n = qm(x[1], y[1])
    return (
        qa(qm(x[0], y[0]), (-n[0], -n[1])),
        qa(qm(x[0], y[1]), qm(x[1], y[0])),
    )


def plane(c):
    z = W + [cm(c, x) for x in W]
    return [[x[0] for x in z], [x[1] for x in z]]


RAT = [[I1] * 3 + [O] * 3, [O] * 3 + [I1] * 3]


def check_frame(U):
    for a in range(2):
        for b in range(2):
            s = O
            for x, y in zip(U[a], U[b]):
                s = qa(s, qm(x, y))
            if s != (q(3) if a == b else O):
                raise ValueError("base frame is not orthogonal of norm^2 = 3")


def trace(X, Y, t):
    """Exact symbolic tr(P_X g^t P_Y g^-t) in the basis {cos(2 pi m / 13) : m = 1..6}."""
    (px, U), (py, V) = X, Y
    sg = 1 if px == py else -1
    co = [O] * 7
    for u in U:
        for v in V:
            w = [qm(a, b) for a, b in zip(u, v)]
            for i in range(6):
                for j in range(6):
                    p = qm(w[i], w[j])
                    p = (p[0] / 18, p[1] / 18)  # 1/2 from product-to-sum, 1/9 from norms
                    d = (FREQ[i] - FREQ[j]) * t % 13
                    s = (FREQ[i] + FREQ[j]) * t % 13
                    d = min(d, 13 - d)
                    s = min(s, 13 - s)
                    co[d] = qa(co[d], p)
                    co[s] = qa(co[s], (sg * p[0], sg * p[1]))
    c0 = co[0]
    return tuple((x[0] - 2 * c0[0], x[1] - 2 * c0[1]) for x in co[1:])


def const(r):
    return tuple((-2 * F(r), F(0)) for _ in range(6))


# ---------- 200-bit outward-rounded rational interval arithmetic ----------
S = 200
U1 = 1 << S


def iv_from_frac(val):
    val = F(val)
    n = val.numerator * U1
    return (n // val.denominator, -((-n) // val.denominator))


def iv_from_range(lo_f, hi_f):
    lo_f, hi_f = F(lo_f), F(hi_f)
    if not (lo_f <= hi_f):
        raise ValueError("inverted interval endpoints")
    n_lo = lo_f.numerator * U1
    n_hi = hi_f.numerator * U1
    return (n_lo // lo_f.denominator, -((-n_hi) // hi_f.denominator))


def ia(a, b):
    return (a[0] + b[0], a[1] + b[1])


def isub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def im(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p) >> S, -((-max(p)) >> S))


def iscale(a, k):
    if type(k) is not int:
        raise ValueError("scale factor must be an integer")
    return (a[0] * k, a[1] * k) if k >= 0 else (a[1] * k, a[0] * k)


def _atan_inv_iv(n, pairs=36):
    """Strict enclosure of arctan(1/n) for integer n >= 2 via alternating series.
    Because terms alternate in sign and strictly decrease in magnitude,
    partial sum ending at k = 2*pairs - 1 is a strict lower bound and
    partial sum ending at k = 2*pairs is a strict upper bound.
    """
    s = F(0)
    for k in range(2 * pairs):
        term = F((-1) ** k, (2 * k + 1) * (n ** (2 * k + 1)))
        s += term
    lo = s
    hi = s + F(1, (4 * pairs + 1) * (n ** (4 * pairs + 1)))
    if not (lo < hi):
        raise ValueError("invalid arctan enclosure endpoints")
    return iv_from_range(lo, hi)


def _build_certified_constants():
    # sqrt(3) bracketed strictly via integer square root
    k3 = isqrt(3 << (2 * S))
    if not (k3 * k3 < (3 << (2 * S)) < (k3 + 1) * (k3 + 1)):
        raise ValueError("sqrt(3) enclosure failed")
    r3_iv = (k3, k3 + 1)

    # pi = 16 arctan(1/5) - 4 arctan(1/239)
    pi_iv = isub(iscale(_atan_inv_iv(5, 50), 16), iscale(_atan_inv_iv(239, 25), 4))
    if not (iv_from_frac(F(314159265, 10 ** 8))[0] <= pi_iv[0]):
        raise ValueError("pi lower bound sanity check failed")
    if not (pi_iv[1] <= iv_from_frac(F(314159266, 10 ** 8))[1]):
        raise ValueError("pi upper bound sanity check failed")

    # cos(2 pi m / 13) for m = 1..6 via Taylor sum of degree 2*(L-1) + exact Lagrange bound
    L = 45  # remainder term has degree 2L = 90; (4^90)/90! < 1e-83 << 2^-200
    cos_ivs = []
    for m in range(1, 7):
        x_iv = im(pi_iv, iv_from_frac(F(2 * m, 13)))
        if not (x_iv[0] > 0):
            raise ValueError("non-positive angle enclosure")
        x2_iv = im(x_iv, x_iv)
        # Evaluate sum_{k=0}^{L-1} (-1)^k x^{2k} / (2k)!
        acc = (U1, U1)
        x2k = (U1, U1)
        for k in range(1, L):
            x2k = im(x2k, x2_iv)
            coeff = iv_from_frac(F((-1) ** k, factorial(2 * k)))
            acc = ia(acc, im(coeff, x2k))
        # Exact Lagrange remainder: |R_{2L}(x)| <= x_hi^{2L} / (2L)!
        x_hi = F(x_iv[1], U1)
        rem = (x_hi ** (2 * L)) / factorial(2 * L)
        rem_hi = -((-rem.numerator * U1) // rem.denominator)
        c_iv = (acc[0] - rem_hi, acc[1] + rem_hi)
        cos_ivs.append(c_iv)

    # Exact cyclotomic sanity check: sum_{m=1}^6 cos(2 pi m / 13) = -1/2
    s_all = (0, 0)
    for c_iv in cos_ivs:
        s_all = ia(s_all, c_iv)
    neg_half = iv_from_frac(F(-1, 2))
    if not (s_all[0] <= neg_half[0] and neg_half[1] <= s_all[1]):
        raise ValueError("cyclotomic sum enclosure failed")
    return r3_iv, cos_ivs


R3_IV, COS_IVS = _build_certified_constants()


def eval_interval(e):
    """Return certified outward-rounded enclosure (lo, hi) scaled by 2^S of element e."""
    acc = (0, 0)
    for (a, b), c_iv in zip(e, COS_IVS):
        coef = ia(iv_from_frac(a), im(iv_from_frac(b), R3_IV))
        acc = ia(acc, im(coef, c_iv))
    return acc


def base(q1, q2):
    for c in (q1, q2):
        if c[0] ** 2 + c[1] ** 2 != 1:
            raise ValueError("phase not on the unit circle")
    ph = lambda c: (q(c[0]), q(c[1]))
    return {
        "A1": ("e", RAT),
        "A2": ("e", plane((O, I1))),
        "A3": ("e", plane((O, q(-1)))),
        "A4": ("o", RAT),
        "B1": ("o", plane(ph(q1))),
        "B2": ("o", plane(ph(q2))),
    }


Q1 = (F(-187, 205), F(84, 205))
Q2 = (F(187, 205), F(84, 205))


def verify_construction(q1=Q1, q2=Q2):
    P = base(q1, q2)
    names = list(P)
    M = F(13, 36)
    tight = 0
    strict = 0
    zero = 0
    max_other_hi = F(0)

    for _, U in P.values():
        check_frame(U)

    for i, a in enumerate(names):
        for b in names[i:]:
            for t in range(13):
                if a == b and t == 0:
                    continue
                if a == b and t > 6:
                    continue  # pair {x, x+t} counted once
                e = trace(P[a], P[b], t)
                if e == const(M):
                    tight += 13
                    continue
                if e == const(2):
                    raise ValueError(f"duplicate plane detected for ({a},{b}, shift {t})")
                lo_s, hi_s = eval_interval(e)
                hi_f = F(hi_s, U1)
                if not (hi_f < M):
                    raise ValueError(
                        f"pair {a},{b}, shift {t}: certified upper bound {float(hi_f):.6f} >= 13/36"
                    )
                strict += 13
                if hi_f > max_other_hi:
                    max_other_hi = hi_f
                if e == const(0):
                    zero += 13

    # Coordinate planes span{e_f, o_f}: trace with every translate of a base plane is 1/3 < 13/36
    for a in names:
        for f in range(6):
            s = O
            for u in P[a][1]:
                s = qa(s, qm(u[f], u[f]))
            if s != q(1):
                raise ValueError("coordinate plane inner product failed")
    # 6 coordinate planes x 78 translated planes (tr = 1/3) + C(6, 2) = 15 orthogonal coordinate pairs (tr = 0)
    strict += 6 * 78 + 15
    zero += 15

    if not (tight + strict == 84 * 83 // 2 == 3486):
        raise ValueError("pair count mismatch")
    max_strict = max(max_other_hi, F(1, 3))
    print(
        f"pairs with tr = 13/36 exactly: {tight}; strictly smaller: {strict} "
        f"(including {zero} orthogonal); certified upper bound on other traces <= {float(max_strict):.12f}"
    )
    print(
        "ACCEPT: G(2, R^12) [Cohn (12, 2, 84)] minimal d^2 = 2 - 13/36 = 59/36 "
        f"= {59 / 36:.12f} exact (zero uncertified tolerances)"
    )


if __name__ == "__main__":
    try:
        verify_construction()
    except ValueError as exc:
        print("REJECT:", exc)
        sys.exit(1)
