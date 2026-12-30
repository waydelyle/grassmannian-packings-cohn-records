# Exact Orthoplex-Optimal Packings in G(3, R^9) and G(3, R^8), Exact Z_13 Packings in G(2, R^12), and 86 Substantial Improvements to Cohn's Grassmannian Table

**Author:** Wayde Lyle (Independent, Isle of Man; ORCID: `0009-0002-3379-4540`)  
**Date:** 30 December 2026

---

## Abstract

We present three exact or computer-assisted constructions of subspace packings in real Grassmannian manifolds `G(n, R^m)` (indexed simultaneously in Henry Cohn's `(m, n, N)` table convention, where `m` is the ambient dimension, `n` is the subspace dimension, and `N` is the cardinality), together with 69 additional substantial certified numerical lower bounds (`>= 1e-5` squared chordal gain) and 4 archived marginal refinements (`< 1e-5`), improving 86 substantial cells (90 verified cells total) of Henry Cohn's live Grassmannian packing table as of 30 December 2026.

Our three exact headline results are:
1. **`G(3, R^9)` [Cohn `(9, 3, 52)` through `(9, 3, 63)`]:** An exact algebraic certificate of `N = 63` rank-3 orthogonal projections in `(1/96) Z[sqrt(2), sqrt(3), sqrt(5)]` attaining minimal squared chordal distance `d^2 = 2`, meeting the Conway-Hardin-Sloane orthoplex bound for all `46 <= N <= 63`. Previously, optimal packings stopped at `N = 51` (Sloane 1997; tightness proved by Fadeev 2026). The 63 projections decompose into 13 orthogonal triples and 6 tight tetrads whose centered projections span all `13 * 2 + 6 * 3 = 44 = dim Sym_0(R^9)` dimensions, proving that the construction is genuinely full-dimensional and cannot arise from King's (2021) tensor-lifting framework.
2. **`G(3, R^8)` [Cohn `(8, 3, 40)`]:** A rigorous computer-assisted existence proof establishing `N = 40` three-dimensional subspaces in `R^8` attaining the exact orthoplex bound `d^2 = 15/8`, advancing the 1997 optimality frontier from `N = 39` (Fadeev 2026) to `N = 40`. Sixteen projections are given in closed algebraic form over `Q(sqrt(2), sqrt(3), sqrt(5))`, and existence of the remaining 24 subspaces is certified via a 200-bit outward-rounded interval Newton-Kantorovich contraction argument (residual `<= 1.58e-15`, contraction constant `<= 1.78e-7`, box radius `10^{-11}`, uniform intra-24 bound `d^2 >= 1.876876601 > 15/8`).
3. **`G(2, R^12)` [Cohn `(12, 2, 81)` through `(12, 2, 84)`]:** An explicit `Z_13`-equivariant packing of `N = 84` planes in `R^12` attaining `d^2 = 59/36` exactly (below the orthoplex bound `5/3`, so optimality remains open). All `2,184` tight pairs and all coordinate-plane pairs are verified symbolically in `Q(sqrt(3))[cos(2 pi / 13)]`, and all remaining strict inequalities among the `3,486` unordered pairs are certified in 200-bit outward-rounded rational interval arithmetic with zero uncertified error tolerances.

All proofs, 90 decimal witness files, per-cell seed provenance metadata, and 8 hostile negative controls are verified by pure Python standard-library scripts with zero third-party dependencies.

---

## 1. Introduction, Metric Convention, and Classical Context

Let `G(n, R^m)` denote the Grassmannian of `n`-dimensional linear subspaces of `R^m` (`1 <= n < m`). Throughout this manuscript we pair `G(n, R^m)` with Henry Cohn's table tuple `(m, n, N)`, where `m` is the ambient dimension, `n` is the subspace dimension, and `N` is the number of subspaces. Identifying each subspace with its rank-`n` orthogonal projection matrix `P_i in R^{m x m}` (`P_i^T = P_i`, `P_i^2 = P_i`, `tr(P_i) = n`), the squared chordal distance of Conway, Hardin, and Sloane (1996, Section 5, equations (5.2)-(5.6)) is

```text
d^2(P_i, P_j) = (1/2) ||P_i - P_j||_F^2 = n - tr(P_i P_j) = sum_{r=1}^n sin^2(theta_r),
```

where `theta_1, ..., theta_n in [0, pi/2]` are the principal angles between the subspaces.

The centered traceless projections `X_i = P_i - (n/m) I_m` lie inside the real inner product space `Sym_0(R^m)` of symmetric traceless `m x m` matrices, of dimension

```text
D = m(m + 1)/2 - 1,
```

on the sphere of squared Frobenius radius `R^2 = tr(X_i^2) = n(m - n)/m`, with `d^2(P_i, P_j) = R^2 - <X_i, X_j>`. Two classical upper bounds govern the maximal achievable minimum squared chordal distance:
- **Simplex (Rankin) bound** (for `N <= D + 1`): `d^2 <= R^2 * N / (N - 1)`.
- **Orthoplex bound** (Conway, Hardin, and Sloane 1996; for `N > D + 1 = m(m + 1)/2`): Any `N > D + 1` points in `R^D` admit a nonzero affine dependence; separating positive and negative coefficients yields two equal positive linear combinations of disjoint subsets, forcing `<X_i, X_j> >= 0` for at least one distinct pair `i != j`, and hence `d^2 <= R^2 = n(m - n)/m`.

Equality at the orthoplex bound further constrains `N`. In general `N <= 2D`, and for Grassmannian projections with `r = m / n - 1` if `n` divides `m` and `r = ceil(m / n)` otherwise, E. Fadeev (`BIOSxDELIRIUM`, 2026, Theorem 3) established the tighter general cardinality ceiling

```text
N <= D + floor(D / r),
```

which evaluates to `N <= 44 + floor(44 / 2) = 66` for `G(3, R^9)` (`D = 44, r = 2`) and `N <= 35 + floor(35 / 3) = 46` for `G(3, R^8)` (`D = 35, r = 3`).

Classical algebraic constructions in the orthoplex regime cover restricted families:
- **Conway, Hardin, and Sloane (1996)** constructed orthoplex-optimal packings for `G(2, R^4)` (`N = 18`) and `G(4, R^8)` (`N = 70`).
- **Shor and Sloane (1998)** and **Calderbank, Hardin, Rains, Shor, and Sloane (CHRSS, 1999)** constructed large families of optimal packings in `G(2^k, R^{2^i})` using Clifford groups and orthogonal geometries `Omega^+(2i, 2)`; ambient dimensions are powers of 2, disjoint from `R^9`, and CHRSS's Table I entry at `d^2 = 15/8` lies in `G(2, R^{32})` (`N = 272`), not `G(3, R^8)`.
- **Kocak and Niepel (2017)** constructed half-dimensional orthoplex packings in `G(m/2, R^m)` from Hadamard matrices (`m = 8l`), disjoint from `G(3, R^9)` and `G(3, R^8)`.
- **Bodmann and Haas (2018)** proved that maximal orthoplectic `(2D, n, m)` fusion frames require half-dimensional subspaces `m = 2n`, and their real MUB+BIBD constructions operate in dimensions `m = 4^k`.
- **King (2021)** developed systematic lifting constructions creating packings in `G(n, R^m)` from lower-dimensional packings, including tensor liftings `P_i = (v_i v_i^T) \otimes I_3` from `G(1, R^3)` into `G(3, R^9)`. As shown in Section 2.2, tensor lifting cannot explain our `N = 63` configuration in `G(3, R^9)`.

On the computational frontier, Sloane's 1997 table (retained as reference `[58]` in Cohn's live MIT table) reached `d^2 = 2` in `G(3, R^9)` only up to `N = 51` and `d^2 = 15/8` in `G(3, R^8)` only up to `N = 39`. In December 2026, E. Fadeev (`BIOSxDELIRIUM`, 2026) proved exact tightness of those historical frontiers `(9, 3, 46..51)` and `(8, 3, 37..39)` and applied interval contraction proofs to real orthoplex packings, building on the Newton-Kantorovich existence-proof framework for tight fusion frames introduced by S. R. Davis (2024). Meanwhile, D. Bentley (`v0.13.0`, 2026) and B. Meadows (`packing-records v1.12.0`, 2026) contributed extensive numerical and group-orbit updates to Cohn's live table.

---

## 2. Exact Orthoplex-Optimal Packing of 63 Three-Spaces in `G(3, R^9)` [Cohn `(9, 3, 52..63)`]

### 2.1 Certificate and Verified Algebraic Properties

For `G(3, R^9)`, `D = 9 * 10 / 2 - 1 = 44`, so the orthoplex bound `d^2 <= 3 * 6 / 9 = 2` governs every packing with `N >= 46`. The certificate [`certificates/G9_3_N63_exact_projectors.json`](../certificates/G9_3_N63_exact_projectors.json) specifies `N = 63` explicit `9 x 9` matrices `A_0, ..., A_{62}` whose entries are integer vectors of length 8 in the radical basis `(1, sqrt(2), sqrt(3), sqrt(5), sqrt(6), sqrt(10), sqrt(15), sqrt(30))`, representing projections `P_k = (1/96) A_k` with entries in `(1/96) Z[sqrt(2), sqrt(3), sqrt(5)]`.

Using purely exact integer arithmetic over `Q(sqrt(2), sqrt(3), sqrt(5))` (zero floating-point operations), [`verification/verify_proof_G9_3_N63.py`](../verification/verify_proof_G9_3_N63.py) verifies the following exact identities:

1. **Rank-3 orthogonal projections:** Every `A_k` satisfies `A_k^T = A_k`, `A_k^2 = 96 A_k`, and `tr(A_k) = 288`, so `P_k = A_k / 96` is an exact orthogonal projection of rank 3 in `R^9`.
2. **Exact rational pairwise inner products:** For every unordered pair `0 <= j < i < 63`, all seven irrational components of `tr(A_i A_j)` vanish identically, and the rational component yields the exact distance histogram across all `C(63, 2) = 1,953` pairs:
   - `d^2 = 2` (`tr(P_i P_j) = 1`): **1,878 pairs**
   - `d^2 = 8/3` (`tr(P_i P_j) = 1/3`): **36 pairs**
   - `d^2 = 3` (`tr(P_i P_j) = 0`): **39 pairs**
3. **Tightness of the full configuration:** `sum_{k=0}^{62} P_k = 21 I_9` identically.
4. **Optimality across 18 cardinalities (12 newly closed table rows):** Deleting any subset of subspaces preserves `min d^2 >= 2`, while the orthoplex bound forces `min d^2 <= 2` for all `N >= 46`. Thus `G(3, R^9)` achieves exact optimal `d^2 = 2` for all `46 <= N <= 63`, closing Cohn rows `(9, 3, 52)` through `(9, 3, 63)` (previous best public values fell from `1.9992804214` at `N = 52` down to `1.9754697453` at `N = 63`).

### 2.2 Decomposition Into 13 Orthogonal Triples + 6 Tight Tetrads and Full 44-Dimensional Span in `Sym_0(R^9)`

Define the non-tight graph `G_nt` on the 63 projections with an edge between `P_i` and `P_j` whenever `tr(P_i P_j) < 1` (equivalently `d^2 > 2`). Exact verification inside `verify_proof_G9_3_N63.py` confirms that `G_nt` decomposes into exactly **19 disjoint cliques**:
- **13 orthogonal triples** (`13 * 3 = 39` subspaces): Within each triple `{P_a, P_b, P_c}`, every pair is orthogonal (`tr = 0`, accounting for all `13 * 3 = 39` pairs at `d^2 = 3`), and `P_a + P_b + P_c = I_9`.
- **6 tight tetrads** (`6 * 4 = 24` subspaces): Within each tetrad `{P_a, P_b, P_c, P_d}`, every pair has trace `1/3` (accounting for all `6 * 6 = 36` pairs at `d^2 = 8/3`), and `P_a + P_b + P_c + P_d = (4/3) I_9`.

Now consider the centered projections `X_k = P_k - (1/3) I_9 in Sym_0(R^9)`. For any two projections `P_u, P_v` belonging to **distinct** families among these 19 cliques, `tr(P_u P_v) = 1`, and therefore

```text
<X_u, X_v> = tr((P_u - (1/3) I_9)(P_v - (1/3) I_9)) = tr(P_u P_v) - 1 - 1 + 1 = 0.
```

Hence the 19 linear subspaces `V_f = span{X_k : k in family f}` (`f = 1, ..., 19`) are **pairwise orthogonal** inside `Sym_0(R^9)`!
- For each orthogonal triple, the `3 x 3` Gram matrix of `{X_a, X_b, X_c}` is `2 I_3 - J_3`, which has eigenvalues `3, 3, 0` and exact rank `2`.
- For each tight tetrad, the `4 x 4` Gram matrix of `{X_a, X_b, X_c, X_d}` is `(8/3) I_4 - (2/3) J_4`, which has eigenvalues `8/3, 8/3, 8/3, 0` and exact rank `3`.

Because the 19 subspaces `V_f` are mutually orthogonal, the exact span dimension is

```text
dim span{X_0, ..., X_{62}} = 13 * 2 + 6 * 3 = 26 + 18 = 44 = dim Sym_0(R^9).
```

This settles two structural questions immediately:
1. **Non-tensor-lifting originality (King 2021):** Lifting a real line packing `{v_i}` from `G(1, R^3)` to `G(3, R^9)` via `P_i = (v_i v_i^T) \otimes I_3` satisfies `tr(P_i P_j) = 3 (v_i . v_j)^2 <= 1` iff `|v_i . v_j| <= 1/sqrt(3)`, which can hold for at most `N = 7` lines in `R^3` (the optimal `N = 8` line packing in `R^3` has `d^2 = 0.5806 < 2/3`) and spans at most `dim Sym_0(R^3) = 5` dimensions inside `Sym_0(R^9)`. Our `13 triples + 6 tetrads` configuration spans all 44 dimensions of `Sym_0(R^9)`, ruling out any tensor-lifting origin.
2. **Proximity to the cardinality ceiling:** Every orthogonal triple removes 2 dimensions and every tight tetrad removes 3 dimensions from `Sym_0(R^9)`, yielding `N = 44 + 19 = 63` (just 3 below Fadeev's ceiling `44 + 22 = 66`, which would require 22 orthogonal triples and 0 tetrads). At `v1.0.0` release, whether `N = 64, 65, 66` admit `d^2 = 2` remained open; the author's subsequent same-day companion release (`doi:10.5281/zenodo.25799133`) reports an exact `d^2 = 2` packing at `N = 64`, leaving `N = 65, 66` open.

### 2.3 Discovery Provenance (`N = 54 -> N = 63` Chain)

The numerical precursor of the `N = 63` configuration was discovered by extending an orthoplex-hitting packing found at `N = 54` up to `N = 63` before performing exact algebraic identification in `(1/96) Z[sqrt(2), sqrt(3), sqrt(5)]`. Because the search pool at `N = 54` included upstream public `(9, 3)` coordinates (credited in Cohn's table to D. Bentley `[5]` at `N = 54` and B. Meadows `[52]` at `N = 53`), ancestry from those public seeds cannot be ruled out and is explicitly credited in `data/new_records.csv`.

---

## 3. Computer-Assisted Proof of an Orthoplex-Optimal Packing in `G(3, R^8)` [Cohn `(8, 3, 40)`]

For `G(3, R^8)`, `D = 8 * 9 / 2 - 1 = 35`, so the orthoplex bound `d^2 <= 3 * 5 / 8 = 15/8 = 1.875` applies for `N >= 37`. Previously, optimal packings stopped at `N = 39` (Sloane 1997 `[58]`; exact tightness proved by Fadeev 2026 `[33]`), while `N = 40` stood at `1.8747544124` (Fadeev `[33]`). Fadeev's ceiling is `N <= 35 + floor(35 / 3) = 46`.

During exploration, a fresh `A_4 x Z_2` group-orbit start independently reached `1.8749999996`, revealing a `16 + 24` block decomposition. Following the Newton-Kantorovich existence-proof methodology introduced for fusion frames by S. R. Davis (2024) and adapted to real orthoplex packings by E. Fadeev (2026), we certify existence of an exact `d^2 = 15/8` packing in three steps implemented in [`verification/verify_proof_G8_3_N40.py`](../verification/verify_proof_G8_3_N40.py) using [`certificates/G8_3_N40_certificate.json`](../certificates/G8_3_N40_certificate.json):

- **Step 1 (Exact algebraic core):** Using exact arithmetic in `Q(sqrt(2), sqrt(3), sqrt(5))` with rational parameter `tan(t / 2) = 58 / 53`, we construct 16 rank-3 projections partitioned into four `V_4`-orbit families of four. Exact verification confirms symmetry, idempotence, trace `3`, family tightness `sum_{k=1}^4 C_{f,k} = (3/2) I_8` for each family `f = 0..3`, exact inter-family traces `9/8` (`96` pairs), and exact intra-family traces `1/2` (`24` pairs).
- **Step 2 (200-bit outward-rounded interval Banach contraction):** Let `sel` be the 12 projections consisting of the first 3 members of each of the 4 core families. For each of the 24 remaining approximate `8 x 3` frames `A`, with 12 tangent directions `K_1, ..., K_{12}`, define `U(z) = A + sum_{j=1}^{12} z_j K_j` on the closed infinity-norm box `B_r = [-r, r]^{12}` of radius `r = 10^{-11}`, projection `P(z) = U(z) (U(z)^T U(z))^{-1} U(z)^T`, and residual map `F_i(z) = tr(P(z) C_i) - 9/8` (`i = 1..12`). Using 200-bit scaled-integer outward-rounded interval arithmetic (`S = 200`), we verify for every one of the 24 boxes:
  - `det(U(z)^T U(z)) > 0` strictly across `B_r` (so `P(z)` is well-defined, symmetric, idempotent, and rank-3 everywhere on `B_r`).
  - `||F(0)||_inf <= e <= 1.58e-15`.
  - Using the exact derivative `d tr(P C_i) = 2 tr(K_j^T (I - P) C_i U (U^T U)^{-1})`, the operator infinity norm of `I - DF(z)` over the entire box satisfies `||I - DF(z)||_inf <= L <= 1.78e-7 < 1`.
  - `e + L r <= r` holds strictly with more than three orders of magnitude of margin.
  By the Banach contraction principle applied to `T(z) = z - F(z)`, each box contains a unique exact root `z^* in B_r` with `tr(P(z^*) C_i) = 9/8` for all `12` selected core projections. Because each family sums to `(3/2) I_8` and `tr(P(z^*) (3/2) I_8) = 9/2`, the fourth core projection in each family automatically satisfies `tr = 9/2 - 3(9/8) = 9/8`. This certifies all `16 * 24 = 384` mixed pairs at exact `d^2 = 15/8`.
- **Step 3 (Uniform separation inside the 24-family):** Evaluating `tr(P_i(B_r) P_j(B_r))` over the full product of boxes for all `C(24, 2) = 276` pairs yields `tr < 9/8`, specifically `d^2 >= 1.876876601 > 15/8 = 1.875`. Therefore all 24 exact roots can be chosen simultaneously, yielding an exact orthoplex-optimal packing of `N = 40` subspaces in `G(3, R^8)` with `min d^2 = 15/8` and at least `96 + 384 = 480` tight contact pairs.

---

## 4. Explicit `Z_13`-Equivariant Packing of 84 Planes in `G(2, R^12)` [Cohn `(12, 2, 81..84)`]

For `G(2, R^12)`, `D = 12 * 13 / 2 - 1 = 77`, so the orthoplex bound is `d^2 <= 2 * 10 / 12 = 5/3 = 60/36` for `N >= 79`. A fresh `13:3` (`Z_13 : Z_3`) group-orbit search at `N = 84` attained `59/36 = 1.638888...`, leading to the following completely explicit construction.

Realize `R^12` as the space of real-valued functions on `Z_13` with sum zero, in the orthonormal Fourier basis `e_f(x) = sqrt(2/13) cos(2 pi f x / 13)`, `o_f(x) = sqrt(2/13) sin(2 pi f x / 13)` ordered by frequencies `f in (1, 3, 9 | 5, 2, 6)` (where `{1, 3, 9}` is the unique index-2 subgroup of order 3 in `Z_13^* / {+/- 1}`). Let `w = exp(2 pi i / 3)`. Define six base planes (each of uniform parity):
- `A1` (even) and `A4` (odd): `span{(1, 1, 1, 0, 0, 0), (0, 0, 0, 1, 1, 1)}`.
- `A2` (even): real and imaginary parts of `(1, w, w^2 | i, i w, i w^2)`.
- `A3` (even): real and imaginary parts of `(1, w, w^2 | -i, -i w, -i w^2)`.
- `B1` (odd): real and imaginary parts of `(1, w, w^2 | q, q w, q w^2)`.
- `B2` (odd): real and imaginary parts of `(1, w, w^2 | q', q' w, q' w^2)`.

Here `q = (-187 + 84 i)/205` and `q' = (187 + 84 i)/205` are rational points on the unit circle (`187^2 + 84^2 = 205^2`). Taking all `13` cyclic translates of these 6 base planes yields `78` planes; appending the `6` translation-invariant coordinate frequency planes `span{e_f, o_f}` gives `N = 84` planes. Because `B1` and `B2` depend linearly on unit phases `q, q'` whose cross-traces with `A1..A4` remain exact at `13/36` while strict inequalities remain open locally, the packing admits a continuous local phase deformation and is not rigid.

### Hardened Zero-Tolerance Verification

In [`verification/verify_proof_G12_2_N84.py`](../verification/verify_proof_G12_2_N84.py), every pairwise trace `tr(P_X g^t P_Y g^{-t})` is computed **symbolically** in the ring `Q(sqrt(3))[cos(2 pi / 13)]` using the exact cyclotomic relation `1 = -2 sum_{m=1}^6 cos(2 pi m / 13)`.
- All **2,184** tight pairs (`tr = 13/36`) and all `6 * 78 = 468` coordinate-to-translated pairs (`tr = 1/3`) plus `15` coordinate-to-coordinate pairs (`tr = 0`) are verified by **exact symbolic coefficient identity**.
- All remaining non-tight orbit pairs among the `C(84, 2) = 3,486` pairs are certified strictly below `13/36` using **200-bit outward-rounded rational interval arithmetic** (`S = 200`, matching `verify_proof_G8_3_N40.py`): `sqrt(3)` is bracketed via `isqrt(3 * 2^{400})`, `pi` is bracketed via alternating partial sums of Machin's identity `16 arctan(1/5) - 4 arctan(1/239)`, and each `cos(2 pi m / 13)` is bracketed by interval Taylor evaluation of degree 88 plus the exact Lagrange remainder bound `x_hi^{90} / 90!`.
- Every strict pair is certified `<= 0.335800118977 < 13/36 = 0.361111111111`, with **zero uncertified error allowances**.

Deleting up to 3 planes establishes exact `d^2 = 59/36` for Cohn rows `(12, 2, 81)` through `(12, 2, 84)` (gains `+2.14e-3` to `+9.48e-3`). Because `59/36 < 5/3` and Cohn's table already achieves `1.6393503622` at `N = 80`, we make no claim of optimality for this family.

---

## 5. Certified Numerical Lower Bounds, Seed Attribution, and Live Comparison

Beyond the 17 exact-proof cells, we certify **69 substantial numerical lower bounds (`>= 1e-5` gain)** and archive **4 marginal refinements (`< 1e-5` gain)** in [`data/marginal_records.csv`](../data/marginal_records.csv). Every witness file in [`packings/`](../packings/) is stored in standard Cohn/Sloane decimal layout (`N` blocks of `n` lines in `R^m`) and verified in exact rational arithmetic (`fractions.Fraction`) by [`verification/verify_packing.py`](../verification/verify_packing.py): basis coordinates are parsed as exact fractions, exact orthogonal projections `P = A^T (A A^T)^{-1} A` are formed via integer cofactor adjugates and determinants (confirming full rank `det(A A^T) > 0`), and the exact rational minimum `d^2` is rounded down to 14 decimal places.

### Top 10 Substantial Numerical Lower Bounds (by Chordal `d^2` Gain)

| Space `G(n, R^m)` | Cohn `(m, n, N)` | Best Public Baseline | Live Cohn Credit | New Certified LB (14 dp floored) | Gain |
|---|---|---:|---|---:|---:|
| `G(3, R^6)` | `(6, 3, 96)` | `1.24342130353` | D. Bentley `[5]` | `1.25406638629311` | `+1.065e-2` |
| `G(3, R^6)` | `(6, 3, 97)` | `1.24108159287` | D. Bentley `[5]` | `1.25123664181969` | `+1.016e-2` |
| `G(3, R^6)` | `(6, 3, 95)` | `1.24630119390` | E. Fadeev `[33]` | `1.25486659684180` | `+8.565e-3` |
| `G(3, R^6)` | `(6, 3, 94)` | `1.24891825067` | D. Bentley `[5]` | `1.25573416444412` | `+6.816e-3` |
| `G(2, R^8)` | `(8, 2, 92)` | `1.32590971076` | D. Bentley `[5]` | `1.33230454293066` | `+6.395e-3` |
| `G(3, R^8)` | `(8, 3, 48)` | `1.84112710402` | D. Bentley `[5]` | `1.84720050192901` | `+6.073e-3` |
| `G(2, R^8)` | `(8, 2, 91)` | `1.32781925821` | D. Bentley `[5]` | `1.33260738518749` | `+4.788e-3` |
| `G(3, R^8)` | `(8, 3, 47)` | `1.84571403324` | D. Bentley `[5]` | `1.85048494567948` | `+4.771e-3` |
| `G(3, R^6)` | `(6, 3, 93)` | `1.25164451283` | D. Bentley `[5]` | `1.25621774002999` | `+4.573e-3` |
| `G(3, R^8)` | `(8, 3, 49)` | `1.83769439294` | E. Fadeev `[33]` | `1.84175307614396` | `+4.059e-3` |

### Segregated Marginal Refinements (`< 1e-5`, Archived in `data/marginal_records.csv`)

Four verified cells exhibit gains smaller than `1e-5` and are excluded from the headline count of 86 substantial improvements:
- `G(2, R^5)` [Cohn `(5, 2, 32)`]: `1.07716549348 -> 1.07716596699711` (`+4.735e-7`)
- `G(2, R^11)` [Cohn `(11, 2, 32)`]: `1.68914876520 -> 1.68914947338017` (`+7.082e-7`)
- `G(3, R^8)` [Cohn `(8, 3, 51)`]: `1.82877619736 -> 1.82878246608222` (`+6.269e-6`)
- `G(3, R^6)` [Cohn `(6, 3, 47)`]: `1.36428367244 -> 1.36429225141956` (`+8.579e-6`)

### Per-Cell Seed Provenance and Live Comparison Scope

Many numerical improvements were obtained by basin-hopping, local perturbation, or neighbouring-`N` transfer from public coordinates, while **35 cells** also beat their baseline from fresh finite-group orbit starts (as flagged in `data/new_records.csv`: **14 pure fresh group-orbit constructions**, namely the 9 numerical cells `G(3, R^7)` `(7, 3, 24)`, `G(2, R^8)` `(8, 2, 26)`, `G(3, R^8)` `(8, 3, 43)`, `G(2, R^9)` `(9, 2, 26)`, `G(3, R^9)` `(9, 3, 37)`, `G(2, R^10)` `(10, 2, 31)`, `(10, 2, 37)`, `G(2, R^11)` `(11, 2, 32)`, `(11, 2, 35)` plus the exact constructions in `G(3, R^8)` `(8, 3, 40)` and `G(2, R^12)` `(12, 2, 81..84)`, together with **21 cells** where a fresh group-orbit start independently beat the baseline prior to basin-hopping refinement with a pool that also included a public coordinate seed). Every row of [`data/new_records.csv`](../data/new_records.csv) explicitly records `seed_author` and `seed_origin`.

All 90 cells were checked live prior to release against Henry Cohn's MIT table and **12 public repositories/datasets**:
- Henry Cohn's MIT table (`https://cohn.mit.edu/grassmannian/`, `Last-Modified: Wed, 30 Dec 2026 04:26:29 GMT`)
- `TheBenMeadows/packing-records` (`v1.12.0`, commit `95fba5d8d5`)
- `BIOSxDELIRIUM/records-and-proofs` (E. Fadeev, commit `867c291f44`)
- D. Bentley (`v0.13.0`, `doi:10.5281/zenodo.25766119` and optimal-packing preprints `zenodo.25573035`, `25670344`)
- `inSeas0n/grassmannian-records` (J. D. Endres), `verifyhash/coding-theory-records`, `nondoli11/grassmannian-records`, `calistra-labs/calistra-math-proofs`, `elder-plinius/V3R1T4S`, `Ge-limin/math`, MinMax Arena P64, `gskopp/SubspacePackingsDatabase`, and `gnikylime/GameofSloanes`.

Zero cells were matched, tied, or beaten across Cohn's live table and all 12 audited public repositories/datasets at release. The machine-readable receipt [`data/live_diff_receipt.json`](../data/live_diff_receipt.json) records the pre-release summary for Cohn's live table and commit-HEAD snapshots for Meadows and Fadeev only (it does not store per-cell values for the other 10 repositories/datasets).

### Post-Release Table Status and Companion Cross-Reference (30 Dec 2026, 17:27 UTC)

Following publication of `v1.0.0` (`2026-12-30 05:27 UTC`), Henry Cohn's live MIT table (`Last-Modified: Wed, 30 Dec 2026 17:27:31 GMT`, 3,511 rows) cites this release as reference `[52]` and credits it on **80 of 90 cells**: all **17/17 exact cells** (all 13 orthoplex-optimal cells read `tight bound [52]`, plus all 4 exact `G(2, R^12)` plateau cells), **60/69 substantial numerical cells** (77/86 substantial cells overall), and **3/4 archived marginal cells**. Ten cells were improved later the same day (zero prior anticipation at `05:27 UTC`):
- **7 cells** by the author's companion `N = 64` release (`doi:10.5281/zenodo.25799133`, `16:03 UTC`): `(9, 3, 64)` (`1.9749145178 -> 2`, exact orthoplex-optimal), `(8, 3, 41)` (`1.8719396567 -> 1.8719405572`), `(8, 3, 43)` (`1.8639132730 -> 1.8641328587`), `(8, 3, 45)` (`1.8564644973 -> 1.8564655971`), `(8, 3, 46)` (`1.8535272976 -> 1.8536497543`), `(10, 4, 64)` (`2.3935261790 -> 2.3935288188`), and `(10, 4, 65)` (`2.3922975928 -> 2.3922991661`).
- **3 cells** by D. Bentley `v0.14.0` (`08:45 UTC`): `(10, 4, 63)` (`2.3958095857 -> 2.3958296025`), `(11, 4, 76)` (`2.5357639542 -> 2.5357673488`), and archived marginal cell `(6, 3, 47)` (`1.3642922514 -> 1.3642934329`).

Release `v1.0.1` preserves all 90 decimal witnesses in `packings/` and both exact/interval certificates in `certificates/` byte-identical to `v1.0.0`.

---

## 6. Verification Architecture, Positive Controls, and Hostile Negative Controls

Running `python3 -O verification/verify_all.py` (or `python3 verification/verify_all.py`; all verification checks raise explicit `ValueError` exceptions with zero bare `assert` statements, so `-O` cannot bypass any check) executes the full self-contained verification pipeline:
1. Exact algebraic check of `G(3, R^9)` `N = 63` (symmetry, idempotence, trace, distance histogram, `21 I_9` tightness, `13 triples + 6 tetrads` decomposition, and `44 / 44` full-space span in `Sym_0(R^9)`).
2. Exact core + 200-bit outward-rounded interval NK contraction check of `G(3, R^8)` `N = 40`.
3. Symbolic + 200-bit outward-rounded interval check of `G(2, R^12)` `N = 84` over all `3,486` pairs.
4. Exact rational (`Fraction`) check of all 90 decimal witness files (`5,561` frames, `193,133` unordered pairs) against `data/new_records.csv` baselines.
5. **Positive convention controls:** Archived Cohn/Sloane benchmark packings `G(2, R^4)` [Cohn `(4, 2, 10)`] and `G(3, R^9)` [Cohn `(9, 3, 30)`] replay to `1.11111111111111` and `2.06896551724132` (rounded down), matching the exact rational optima `10/9` and `60/29` at table precision (note that finite decimal coordinate files match those fractions to table precision rather than attaining them identically).
6. **Eight hostile negative controls** (all confirmed `REJECT` / detected):
   - Corrupted diagonal integer in `G(3, R^9)` `N = 63` certificate (rejected: non-idempotent).
   - Duplicated projector in `G(3, R^9)` `N = 63` certificate (rejected: pair closer than orthoplex bound).
   - Perturbed subspace center (`+10^{-6}`) in `G(3, R^8)` `N = 40` certificate (rejected: NK self-map contraction fails).
   - Wrong odd phase `(-187 - 84 i)/205` in `G(2, R^12)` `N = 84` (rejected: certified upper bound exceeds `13/36`).
   - Coordinate perturbation (`+10^{-5}`) in `(5, 2, 32)` witness (rejected: exact rational `d^2` drops below baseline).
   - Truncated witness file (rejected: row count mismatch).
   - Duplicated subspace in witness file (detected: exact `d^2 = 0`).
   - Rank-deficient subspace with repeated basis row (rejected: `det <= 0`).

---

## 7. Honest Limitations and Null Result on Real Equiangular Lines

1. **Table volatility:** Cohn's Grassmannian table is actively contested on a daily basis; priority of the 69 substantial numerical lower bounds at `v1.0.0` release (`05:27 UTC`) is anchored to the UTC pre-release summary receipt in `data/live_diff_receipt.json` (which records Cohn's live table summary and commit-HEAD snapshots for Meadows and Fadeev). As documented in Section 5, 80 of 90 cells (including all 17 exact cells) remained credited to `[52]` on Cohn's live table as of `2026-12-30 17:27 UTC`, with 10 later same-day improvements (7 by the author's companion release `doi:10.5281/zenodo.25799133` and 3 by D. Bentley `v0.14.0`).
2. **Open structural questions:** At `v1.0.0` release, a compact generator law behind the `13 triples + 6 tetrads` configuration in `G(3, R^9)` `N = 63`, its projective automorphism group, and whether `N = 64, 65, 66` can attain `d^2 = 2` were open. The author's subsequent same-day companion release (`doi:10.5281/zenodo.25799133`) reports an exact `d^2 = 2` packing at `N = 64` (leaving `N = 65, 66` open) and reports a trivial projective automorphism group for the `N = 63` configuration. Likewise, `G(3, R^8)` `N = 40` is an interval-certified computer-assisted existence proof rather than closed-form algebraic coordinates for its 24 non-core subspaces, and `G(2, R^12)` `N = 81..84` is not claimed optimal.
3. **Null result on real equiangular lines (`N(42)`):** In a separate search logged in `data/dead_end_ledger.csv`, hyperplane sections of the Taylor two-graph on `q^3 + 1` points reproduced the known constructions of 16 lines in `R^6` (`q = 3`) and 90 lines in `R^{20}` (`q = 5`), but yielded at most 248 lines in `R^{42}` (`q = 7`), below the known record `N(42) >= 276` (`OEIS A002853`). No improvement is claimed for real equiangular lines.
4. **Complex Grassmannians:** Only real Grassmannians `G(n, R^m)` with `n >= 2` were targeted; complex Grassmannians `G(n, C^m)` were not searched.

---

## References

1. J. H. Conway, R. H. Hardin, and N. J. A. Sloane, *Packing lines, planes, etc.: Packings in Grassmannian spaces*, Experiment. Math. 5(2) (1996), 139-159, `arXiv:math/0208004`.
2. N. J. A. Sloane, *Packings in Grassmannian spaces* (1997 table), archived as reference `[58]` in H. Cohn's MIT table.
3. P. W. Shor and N. J. A. Sloane, *A family of optimal packings in Grassmannian manifolds*, J. Algebraic Combin. 7 (1998), 157-163.
4. A. R. Calderbank, R. H. Hardin, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *A group-theoretic framework for the construction of packings in Grassmannian spaces*, J. Algebraic Combin. 9 (1999), 129-140, `arXiv:math/0208002`.
5. M. Kocak and M. Niepel, *Families of optimal packings in real and complex Grassmannian spaces*, J. Algebraic Combin. 45 (2017), 129-148, `doi:10.1007/s10801-016-0702-x`.
6. B. G. Bodmann and J. I. Haas, *Maximal orthoplectic fusion frames from mutually unbiased bases and block designs*, Proc. Amer. Math. Soc. 146 (2018), 2601-2616, `arXiv:1607.04546`.
7. E. J. King, *Constructing subspace packings from other packings*, Linear Algebra Appl. 625 (2021), 68-80, `arXiv:1902.07145`.
8. S. R. Davis, *Proving the Existence of Equichordal Tight Fusion Frames using the Newton-Kantorovich Theorem*, M.S. Thesis, Air Force Institute of Technology (2024), `AFIT-ENC-MS-24-M-001`, `https://scholar.afit.edu/etd/7791/`.
9. E. Fadeev (`BIOSxDELIRIUM`), *Records and proofs for Grassmannian packings* (2026), `https://github.com/BIOSxDELIRIUM/records-and-proofs`.
10. D. Bentley, *Group-orbit packings in real Grassmannians, with exact certificates* (v0.13.0, 2026), `doi:10.5281/zenodo.25766119` (concept `doi:10.5281/zenodo.25521509`; optimal-packing preprints `zenodo.25573035`, `zenodo.25670344`; subsequent `v0.14.0` release on 30 December 2026).
11. B. Meadows, *packing-records: candidate improvements to record tables for packing, codes, energy and Thomson problems* (v1.12.0, 2026), `https://github.com/TheBenMeadows/packing-records`.
12. H. Cohn, *Table of packings in Grassmannian spaces*, MIT (live table, `Last-Modified: Wed, 30 Dec 2026 04:26:29 GMT`; post-release check `Last-Modified: Wed, 30 Dec 2026 17:27:31 GMT`), `https://cohn.mit.edu/grassmannian/`.
13. J. D. Endres (`inSeas0n`), *grassmannian-records* (2026), `https://github.com/inSeas0n/grassmannian-records`, `doi:10.5281/zenodo.24975413`.
14. Additional public 2026 packing repositories checked with zero overlapping improvements: `verifyhash/coding-theory-records`, `nondoli11/grassmannian-records`, `calistra-labs/calistra-math-proofs`, `elder-plinius/V3R1T4S`, `Ge-limin/math`, MinMax Arena P64 (`https://minmaxarena.com/en/problems/subspace-packing`), `gskopp/SubspacePackingsDatabase`, and `gnikylime/GameofSloanes`.
15. W. Lyle, *Companion release extending orthoplex-optimal packings in G(3, R^9) to N = 64* (30 December 2026), `doi:10.5281/zenodo.25799133`.
