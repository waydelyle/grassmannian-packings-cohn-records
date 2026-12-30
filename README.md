# Exact Orthoplex-Optimal Grassmannian Packings in G(3, R^9) and G(3, R^8), Exact Z_13 Packings in G(2, R^12), and 86 Substantial Improvements to Cohn's Table

**Author:** Wayde Lyle (ORCID: [0009-0002-3379-4540](https://orcid.org/0009-0002-3379-4540))  
**License:** MIT

## Notation and Metric Convention

Every packing in this repository is indexed using **both** geometric notation `G(n, R^m)` (the real Grassmannian of `n`-dimensional linear subspaces of `R^m`) and Henry Cohn's table convention `(m, n, N)` (`m` = ambient dimension, `n` = subspace dimension, `N` = number of subspaces; `1 <= n < m`).

For orthogonal projection matrices `P_i, P_j` of rank `n` on `R^m`, the squared chordal distance follows Conway, Hardin, and Sloane (1996, Section 5) and Cohn's live table:

```text
d^2(P_i, P_j) = (1/2) ||P_i - P_j||_F^2 = n - tr(P_i P_j) = sum_{r=1}^n sin^2(theta_r)
```

where `theta_1, ..., theta_n` are the principal angles between the two subspaces. The centered traceless projections `X_i = P_i - (n/m) I_m` lie on a sphere of squared radius `R^2 = n(m - n)/m` inside `Sym_0(R^m)`, which has dimension `D = m(m + 1)/2 - 1`. By the Conway-Hardin-Sloane orthoplex bound, whenever `N > D + 1 = m(m + 1)/2`, every packing satisfies `d^2 <= n(m - n)/m`. Moreover, as proved by Fadeev (2026, Theorem 3), equality at the orthoplex bound requires `N <= D + floor(D / r)`, where `r = m / n - 1` if `n` divides `m` and `r = ceil(m / n)` otherwise, giving cardinality ceilings `N <= 66` for `G(3, R^9)` (`D = 44, r = 2`) and `N <= 46` for `G(3, R^8)` (`D = 35, r = 3`).

## Headline Summary

This release establishes **86 substantial improvements (`>= 1e-5` squared chordal distance gain)** over the maximum of Henry Cohn's live Grassmannian packing table (`https://cohn.mit.edu/grassmannian/`, `Last-Modified: 2026-12-30 04:26:29 GMT`) and all audited public 2026 packing repositories (verified live immediately prior to release with **0 cells beaten or tied**). Four additional numerical refinements with gains below `1e-5` are archived separately in [`data/marginal_records.csv`](data/marginal_records.csv) and flagged `tier = marginal_lt_1e-5` in [`data/new_records.csv`](data/new_records.csv), giving **90 verified table cells in total** (86 headline substantial improvements + 4 archived marginal refinements).

**Post-release status (30 Dec 2026, 17:27 UTC):** Henry Cohn's live MIT table (`Last-Modified: Wed, 30 Dec 2026 17:27:31 GMT`, 3,511 rows) cites `v1.0.0` (published `05:27 UTC`) as reference `[52]` and credits it on **80 of 90 cells**, including **all 17 exact-proof cells** (all 13 orthoplex-optimal cells read `tight bound [52]`). Ten numerical/marginal cells were updated later the same day: **7 cells** by the author's companion `N = 64` release (`doi:10.5281/zenodo.25799133`, published `16:03 UTC`) and **3 cells** by D. Bentley `v0.14.0` (`08:45 UTC`). See the full post-release ledger below. Release `v1.0.1` keeps all 90 packing witnesses (`packings/`) and both exact/interval certificates (`certificates/`) byte-identical to `v1.0.0`.

The 86 substantial improvements consist of **17 exact-proof cells** derived from **3 explicit constructions** (including **2 globally orthoplex-optimal constructions**) plus **69 substantial certified numerical lower bounds** (`>= 1e-5`, led by `G(3, R^6)` [Cohn `(6, 3, 96)`] at `+1.065e-2`).

| Space `G(n, R^m)` | Cohn `(m, n, N)` | Best Public Baseline (30 Dec 2026) | Proved Value | Gain Range | Optimality Status | Verifier |
|---|---|---|---|---|---|---|
| `G(3, R^9)` | `(9, 3, 52)` to `(9, 3, 63)` | `1.9992804214` (`N=52`) down to `1.9754697453` (`N=63`) | **Exact `2`** | `+7.20e-4` to `+2.45e-2` | **Orthoplex-optimal** (12 rows closed; ceiling `N <= 66`) | [`verification/verify_proof_G9_3_N63.py`](verification/verify_proof_G9_3_N63.py) |
| `G(3, R^8)` | `(8, 3, 40)` | `1.8747544124` (E. Fadeev `[33]`) | **Exact `15/8`** (`1.875`) | `+2.46e-4` | **Orthoplex-optimal** (1 row closed; ceiling `N <= 46`) | [`verification/verify_proof_G8_3_N40.py`](verification/verify_proof_G8_3_N40.py) |
| `G(2, R^12)` | `(12, 2, 81)` to `(12, 2, 84)` | `1.6367522103` (`N=81`) down to `1.6294097459` (`N=84`) | **Exact `59/36`** (`1.638888...`) | `+2.14e-3` to `+9.48e-3` | Exact lower-bound plateau (optimality open below `5/3`) | [`verification/verify_proof_G12_2_N84.py`](verification/verify_proof_G12_2_N84.py) |

![Exact Algebraic and Computer-Assisted Packings in Real Grassmannians](figures/fig1_exact_constructions.png)

### 1. Exact Orthoplex-Optimal Packing in `G(3, R^9)` [Cohn `(9, 3, 52..63)`]

- **Result:** 63 rank-3 orthogonal projections in `R^9` with entries in `(1/96) Z[sqrt(2), sqrt(3), sqrt(5)]` achieving exact minimal squared chordal distance `d^2 = 2` (the orthoplex bound for `N > 45`). Previously, known packings reaching `d^2 = 2` stopped at `N = 51` (Sloane 1997 `[58]`; exactness proved by Fadeev 2026 `[33]`). Deleting subspaces yields exact optimal packings for all `46 <= N <= 63`, closing 12 open rows `(9, 3, 52)` through `(9, 3, 63)` simultaneously and reaching within 3 of Fadeev's general orthoplex ceiling `N <= 44 + floor(44/2) = 66`. The author's subsequent same-day companion release (`doi:10.5281/zenodo.25799133`) extends this exact `d^2 = 2` frontier to `N = 64` (leaving `N = 65, 66` open).
- **Exact Pairwise Distance Spectrum and Full-Space Span (`13 triples + 6 tetrads`):** Across all `C(63, 2) = 1,953` unordered pairs, exactly `1,878` pairs have `d^2 = 2` (`tr = 1`), `36` pairs have `d^2 = 8/3` (`tr = 1/3`), and `39` pairs have `d^2 = 3` (`tr = 0`), with `sum_{k=1}^{63} P_k = 21 I_9`. The non-tight graph (`tr < 1`) partitions the 63 projections into **13 orthogonal triples** (each summing to `I_9`, pairwise trace `0`) and **6 tight tetrads** (each summing to `(4/3) I_9`, pairwise trace `1/3`). Because every cross-family pair satisfies `tr(P_a P_b) = 1`, the centered projections `X_k = P_k - (1/3) I_9` from distinct families are pairwise orthogonal in `Sym_0(R^9)`. Each triple spans a 2-dimensional subspace (`rank(2 I_3 - J_3) = 2`) and each tetrad spans a 3-dimensional subspace (`rank((8/3) I_4 - (2/3) J_4) = 3`), so the 63 projections span all `13 * 2 + 6 * 3 = 44 = dim Sym_0(R^9)` dimensions.
- **Why This Is Not a Tensor Lifting (King 2021):** Under King's (2021) tensor-lifting construction `P_i = (v_i v_i^T) \otimes I_3` from `G(1, R^3)` into `G(3, R^9)`, meeting `d^2 = 2` requires `|v_i . v_j| <= 1/sqrt(3)`, which holds for at most `N = 7` lines in `R^3` and spans at most dimension `5 = dim Sym_0(R^3)` inside `Sym_0(R^9)`. Our `13 triples + 6 tetrads` configuration spans the full 44-dimensional ambient traceless space `Sym_0(R^9)` and cannot arise from tensor lifting.
- **Provenance:** Discovered via an `N = 54 -> N = 63` extension chain where ancestry from upstream public `(9, 3)` table coordinates (credited to D. Bentley `[5]` at `N = 54` and B. Meadows `[52]` at `N = 53`) cannot be ruled out, followed by exact algebraic reconstruction in `(1/96) Z[sqrt(2), sqrt(3), sqrt(5)]`.

### 2. Computer-Assisted Orthoplex-Optimal Packing in `G(3, R^8)` [Cohn `(8, 3, 40)`]

- **Result:** 40 rank-3 orthogonal projections in `R^8` achieving exact minimal squared chordal distance `d^2 = 15/8 = 1.875`, meeting the orthoplex bound for `N > 36`. Previously, optimal packings stopped at `N = 39` (Sloane 1997 `[58]`; exactness proved by Fadeev 2026 `[33]`), while `N = 40` stood at `1.8747544124` (Fadeev `[33]`). Fadeev's general cardinality ceiling is `N <= 35 + floor(35/3) = 46`.
- **Proof Architecture:** Following the Newton-Kantorovich computer-assisted existence framework introduced for fusion frames by S. R. Davis (2024) and applied to real orthoplex Grassmannian packings by E. Fadeev (2026), the proof proceeds in three rigorous stages inside [`verification/verify_proof_G8_3_N40.py`](verification/verify_proof_G8_3_N40.py):
  1. **Exact 16-subspace core:** 16 rank-3 projections in four tight families of four over `Q(sqrt(2), sqrt(3), sqrt(5))` (with `tan(t/2) = 58/53`), each family summing to `(3/2) I_8`, with exact traces `9/8` between families (`96` pairs) and `1/2` within families (`24` pairs).
  2. **200-bit outward-rounded interval Banach contraction:** For each of the remaining 24 subspaces, outward-rounded integer interval arithmetic (`2^{-200}` grid) proves existence of an exact rank-3 subspace inside an infinity-norm box of radius `r = 10^{-11}` satisfying `tr(P C_i) = 9/8` against 12 core projections (3 per family), with worst residual `<= 1.58e-15` and worst contraction constant `L <= 1.78e-7 < 1`. The fourth trace in each family equals `9/2 - 3(9/8) = 9/8` identically.
  3. **Uniform intra-24 separation:** Across the full product of all 24 boxes, every unordered pair among the 24 subspaces satisfies `d^2 >= 1.876876601 > 15/8 = 1.875`.

### 3. Explicit `Z_13`-Equivariant Packing in `G(2, R^12)` [Cohn `(12, 2, 81..84)`]

- **Result:** 84 planes in `R^12` (modeled as sum-zero real functions on `Z_13`) formed by 13 cyclic translates of 6 explicit base planes (with rational unit-circle phases `q = (-187 + 84 i)/205` and `q' = (187 + 84 i)/205` on the two odd free-phase orbits) plus 6 `Z_13`-invariant coordinate frequency planes. Across all `C(84, 2) = 3,486` unordered pairs, exactly `2,184` pairs achieve `tr(P_i P_j) = 13/36` (`d^2 = 59/36 = 1.638888...`), and the remaining `1,302` pairs (including `197` orthogonal pairs) satisfy `tr <= 0.335800118977 < 13/36`.
- **Hardened Verification (Zero Uncertified Tolerances):** [`verification/verify_proof_G12_2_N84.py`](verification/verify_proof_G12_2_N84.py) checks all `2,184` tight pairs and all coordinate-plane pairs symbolically in `Q(sqrt(3))[cos(2 pi / 13)]`, and certifies all remaining strict inequalities using **200-bit outward-rounded rational interval arithmetic** (`isqrt` enclosure of `sqrt(3)`, alternating Machin-series enclosure of `pi`, and interval Taylor + exact Lagrange remainder enclosure of `cos(2 pi m / 13)`). No floating-point trust or uncertified tolerance is used anywhere.
- **Honest Optimality Scope:** The orthoplex bound for `G(2, R^12)` (`N > 78`) is `5/3 = 60/36`, and Cohn's table already holds `1.6393503622` at `N = 80`. This packing is therefore a proved exact lower-bound plateau for `N = 81..84`, not claimed optimal.

### 4. Certified Numerical Lower Bounds (69 Substantial + 4 Archived Marginal)

All 90 decimal witness files in [`packings/`](packings/) are certified in exact rational (`fractions.Fraction`) arithmetic without floating-point rounding. Sixty-nine numerical cells gain at least `1e-5` (53 total cells gain `> 1e-3`, 74 gain `> 1e-4`), led by `G(3, R^6)` [Cohn `(6, 3, 96)`] (`1.2434213035 -> 1.2540663863`, `+1.065e-2`), `(6, 3, 97)` (`+1.016e-2`), `(6, 3, 95)` (`+8.565e-3`), `(6, 3, 94)` (`+6.816e-3`), `(8, 2, 92)` (`+6.395e-3`), and `(8, 3, 48)` (`+6.073e-3`). Four numerical refinements below `1e-5` (`(5, 2, 32)` `+4.74e-7`, `(11, 2, 32)` `+7.08e-7`, `(8, 3, 51)` `+6.27e-6`, `(6, 3, 47)` `+8.58e-6`) are segregated in [`data/marginal_records.csv`](data/marginal_records.csv). Every row in [`data/new_records.csv`](data/new_records.csv) includes explicit `seed_author` and `seed_origin` attribution; across all 90 cells, 35 cells involve fresh group-orbit constructions (14 pure fresh: 9 numerical and 5 exact; 21 hybrid: 17 Bentley, 3 Meadows, and 1 Fadeev seed pools), matching [`paper/MANUSCRIPT.md`](paper/MANUSCRIPT.md) and [`data/new_records.csv`](data/new_records.csv).

![Chordal Distance Gains Across 86 Substantial Improvements](figures/fig2_record_gains.png)

## Quickstart Verification (Pure Python Standard Library)

All verification scripts use the Python 3 standard library only (`json`, `csv`, `fractions`, `math`) and require **zero third-party packages**. All verification checks raise explicit `ValueError` exceptions (zero bare `assert` statements), so every check remains enforced even under `python3 -O`:

```bash
# Run the complete verification suite (all 3 exact/interval proofs, all 90 decimal
# witnesses in exact rational arithmetic, and all 8 hostile negative controls):
python3 -O verification/verify_all.py

# Or run individual verifiers:
python3 verification/verify_proof_G9_3_N63.py
python3 verification/verify_proof_G8_3_N40.py
python3 verification/verify_proof_G12_2_N84.py
python3 verification/verify_packing.py 6 3 96 packings/6-3-96.txt 1.24342130353

# Verify SHA-256 integrity of every file in the repository:
shasum -a 256 -c SHA256SUMS
```

## Live Pre-Release Comparison Audit

Prior to publication, all 90 cells were checked live against Henry Cohn's table (`https://cohn.mit.edu/grassmannian/`, HTTP `Last-Modified: Wed, 30 Dec 2026 04:26:29 GMT`) and 12 public repositories/datasets: `TheBenMeadows/packing-records` (`v1.12.0`, commit `95fba5d8d5`), `BIOSxDELIRIUM/records-and-proofs` (E. Fadeev, commit `867c291f44`), D. Bentley (`v0.13.0`, `doi:10.5281/zenodo.25766119`), `inSeas0n/grassmannian-records` (J. D. Endres), `verifyhash/coding-theory-records`, `nondoli11/grassmannian-records`, `calistra-labs/calistra-math-proofs`, `elder-plinius/V3R1T4S`, `Ge-limin/math`, MinMax Arena P64, `gskopp/SubspacePackingsDatabase`, and `gnikylime/GameofSloanes`. Across all 90 cells, **0 cells were matched, tied, or beaten** at release. A machine-readable pre-release summary receipt covering Cohn's live table summary and the checked commit SHAs for Meadows and Fadeev only (without per-cell values for the other 10 repositories/datasets) is stored in [`data/live_diff_receipt.json`](data/live_diff_receipt.json).

## Post-Release Status and Companion Release (30 Dec 2026, 17:27 UTC)

Following publication of `v1.0.0` (`2026-12-30 05:27 UTC`), Henry Cohn's live MIT table (`Last-Modified: Wed, 30 Dec 2026 17:27:31 GMT`, 3,511 rows) cites this release as reference `[52]` and credits it on **80 of 90 cells**:
- **Exact constructions:** 17/17 still current (all 13 orthoplex-optimal cells read `tight bound [52]`, plus all 4 exact `G(2, R^12)` plateau cells).
- **Substantial numerical lower bounds:** 60/69 still current (77/86 substantial cells overall).
- **Archived marginal refinements:** 3/4 still current.

Ten cells were improved later the same day (zero prior anticipation at `05:27 UTC`): **7 cells** by the author's companion `N = 64` release (`doi:10.5281/zenodo.25799133`, `16:03 UTC`) and **3 cells** by D. Bentley `v0.14.0` (`08:45 UTC`):

| Cohn `(m, n, N)` | This Release (`v1.0.0` / `v1.0.1`) | Live Table (`17:27 UTC`) | Post-Release Update |
|---|---:|---:|---|
| `(9, 3, 64)` | `1.9749145178` | `2` (tight bound) | Author companion (`doi:10.5281/zenodo.25799133`) |
| `(8, 3, 41)` | `1.8719396567` | `1.8719405572` | Author companion (`doi:10.5281/zenodo.25799133`) |
| `(8, 3, 43)` | `1.8639132730` | `1.8641328587` | Author companion (`doi:10.5281/zenodo.25799133`) |
| `(8, 3, 45)` | `1.8564644973` | `1.8564655971` | Author companion (`doi:10.5281/zenodo.25799133`) |
| `(8, 3, 46)` | `1.8535272976` | `1.8536497543` | Author companion (`doi:10.5281/zenodo.25799133`) |
| `(10, 4, 64)` | `2.3935261790` | `2.3935288188` | Author companion (`doi:10.5281/zenodo.25799133`) |
| `(10, 4, 65)` | `2.3922975928` | `2.3922991661` | Author companion (`doi:10.5281/zenodo.25799133`) |
| `(10, 4, 63)` | `2.3958095857` | `2.3958296025` | D. Bentley `v0.14.0` |
| `(11, 4, 76)` | `2.5357639542` | `2.5357673488` | D. Bentley `v0.14.0` |
| `(6, 3, 47)` (marginal) | `1.3642922514` | `1.3642934329` | D. Bentley `v0.14.0` |

## Repository Layout

- [`paper/MANUSCRIPT.md`](paper/MANUSCRIPT.md): Full standalone technical manuscript, proofs, seed provenance, controls, and bibliography.
- [`certificates/`](certificates/): Exact projector certificate `G9_3_N63_exact_projectors.json` and interval NK certificate `G8_3_N40_certificate.json`.
- [`packings/`](packings/): All 90 decimal witness files (`m-n-N.txt`) in Cohn/Sloane layout (`N` blocks of `n` rows in `R^m`).
- [`data/substantial_records.csv`](data/substantial_records.csv): Headline table of 86 substantial improvements (`>= 1e-5`), with `seed_author` and `seed_origin`.
- [`data/marginal_records.csv`](data/marginal_records.csv): Segregated archive of the 4 marginal refinements (`< 1e-5`).
- [`data/new_records.csv`](data/new_records.csv): Unified 90-cell table with `tier`, `seed_author`, `seed_origin`, `live_table_credit`, and `witness_path`.
- [`data/dead_end_ledger.csv`](data/dead_end_ledger.csv): Full search log across 1,285 open real Grassmannian cells plus the null real equiangular-line experiment in `R^42`.
- [`data/live_diff_receipt.json`](data/live_diff_receipt.json): Timestamped pre-release summary receipt for Cohn's live table and commit-HEAD snapshots of Meadows and Fadeev (no per-cell values for the other 10 repositories/datasets).
- [`verification/`](verification/): Pure-stdlib exact/interval proof verifiers, rational witness verifier, and end-to-end test suite with 8 hostile negative controls.
- [`figures/`](figures/): Publication figures and reproducible generator script [`figures/generate_figures.py`](figures/generate_figures.py).
- [`SHA256SUMS`](SHA256SUMS): Complete SHA-256 checksum manifest.

## Key References

1. J. H. Conway, R. H. Hardin, and N. J. A. Sloane, *Packing lines, planes, etc.: Packings in Grassmannian spaces*, Experiment. Math. 5(2) (1996), 139-159, `arXiv:math/0208004`.
2. P. W. Shor and N. J. A. Sloane, *A family of optimal packings in Grassmannian manifolds*, J. Algebraic Combin. 7 (1998), 157-163.
3. A. R. Calderbank, R. H. Hardin, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *A group-theoretic framework for the construction of packings in Grassmannian spaces*, J. Algebraic Combin. 9 (1999), 129-140, `arXiv:math/0208002`.
4. M. Kocak and M. Niepel, *Families of optimal packings in real and complex Grassmannian spaces*, J. Algebraic Combin. 45 (2017), 129-148, `doi:10.1007/s10801-016-0702-x`.
5. B. G. Bodmann and J. I. Haas, *Maximal orthoplectic fusion frames from mutually unbiased bases and block designs*, Proc. Amer. Math. Soc. 146 (2018), 2601-2616, `arXiv:1607.04546`.
6. E. J. King, *Constructing subspace packings from other packings*, Linear Algebra Appl. 625 (2021), 68-80, `arXiv:1902.07145`.
7. S. R. Davis, *Proving the Existence of Equichordal Tight Fusion Frames using the Newton-Kantorovich Theorem*, M.S. Thesis, Air Force Institute of Technology (2024), `AFIT-ENC-MS-24-M-001`, `https://scholar.afit.edu/etd/7791/`.
8. E. Fadeev (`BIOSxDELIRIUM`), *Records and proofs for Grassmannian packings* (2026), `https://github.com/BIOSxDELIRIUM/records-and-proofs`.
9. D. Bentley, *Group-orbit packings in real Grassmannians, with exact certificates* (v0.13.0, 2026), `doi:10.5281/zenodo.25766119` (concept `doi:10.5281/zenodo.25521509`; optimal-packing preprints `zenodo.25573035`, `zenodo.25670344`; subsequent `v0.14.0` release on 30 December 2026).
10. B. Meadows, *packing-records: candidate improvements to record tables for packing, codes, energy and Thomson problems* (v1.12.0, 2026), `https://github.com/TheBenMeadows/packing-records`.
11. H. Cohn, *Table of packings in Grassmannian spaces*, MIT (live table, updated 30 December 2026), `https://cohn.mit.edu/grassmannian/`.
12. W. Lyle, *Companion release extending orthoplex-optimal packings in G(3, R^9) to N = 64* (30 December 2026), `doi:10.5281/zenodo.25799133`.
