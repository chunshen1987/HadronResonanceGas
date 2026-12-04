# A better grid for the 4D HRG EoS tables (iSS EOS_to_use = 20)

**Date:** 2026-12-04
**Question:** where do the nodes of the current HRG4D tables fall in (e, nB, nQ, nS)? Is there a grid that spreads them evenly over the region iSS actually looks up, so that a smaller table interpolates more accurately?
**Method:**
- **Solver:** a scratch C++ tool linked against `src/obj/*.o` (`HRGInverter`, `HRGThermo`) inverts arbitrary (e, n) points.
- **Lookup:** Python builds tables on candidate grids and looks them up with 4D multilinear interpolation, clamped to the table edges as in iSS's `EOS_4D::FourDLInterp`. Values are stored as float32.
- **Particle list:** UrQMD (`EOS/pdg-urqmd_v3.3+.dat`), 10 cores.
- **Not changed:** nothing in this repository or in `../iSS`.
- **Scripts:** kept outside the repository, in `/private/tmp/claude-503/s/931333239645/scratchpad/grid/` (`hrgtool.cpp`, `schemes.py`, `t*.py`).

## 1. How the current tilde grid is spread

iSS's grid is uniform in T̃ = (12e/(19π²))^{1/4} and μ̃ = M·n/T̃², with M = [[5,−1,2],[−1,2,−1],[2,−1,2]]. M was designed for a massless quark gas, where μ̃ ≈ μ. In a hadron gas this mapping wastes most of the nodes, for three reasons.

**(a) The reachable μ̃ range grows with e, but the box is the same at every e.** A hadron gas has roughly |nB| < e/m_N, so the largest reachable μ̃B grows like e/T̃² ∝ T̃². Grid A of `doc/2026-12-03-eos4d-inversion.md` (T̃ ∈ [0.06, 0.16], μ̃B ±0.6, μ̃Q ±0.1, μ̃S ±0.3) has these reachable fractions per T̃ slice:

| e [GeV/fm³] | 0.026 | 0.05 | 0.10 | 0.20 | 0.30 | 0.50 | 1.0 | 1.33 |
|---|---|---|---|---|---|---|---|---|
| reachable nodes | 8% | 15% | 32% | 55% | 68% | 82% | 96% | 99% |

At freeze-out energy densities (0.1 to 0.5 GeV/fm³), a third to two thirds of each slice cannot be reached. Overall, 40% of the nodes hold clamped values.

At the top of the e range the box is too small instead. On the physical line (nQ = 0.4 nB, nS = 0) at e = 1 GeV/fm³, μ̃B = 0.6 corresponds to only μB ≈ 0.36 GeV. Reaching μB = 0.7 GeV would need μ̃B ≈ 1.0. At e = 0.05, μ̃B = 0.6 is far past the reachable edge, μ̃B ≈ 0.34.

**(b) The physical sheet runs diagonally through the box.** In a hydro cell nS ≈ 0 and nQ ≈ (Z/A)·nB ≈ 0.4 nB, apart from diffusion and fluctuations. In tilde variables that line is μ̃S ≈ 0.35 μ̃B and μ̃Q ≈ −0.04 μ̃B, so it crosses the (μ̃B, μ̃S) box diagonally. Covering it with a box fills mostly off-line corners, many of them unreachable.

**(c) T and μ are strongly curved functions of (T̃, μ̃).** T(T̃) at μ = 0 is concave. Near the reachable edge T drops steeply, and that edge sits at a different μ̃ in every T̃ slice. Section 3 shows this is where the large errors come from (up to 3.6 MeV median at high μB and low e).

## 2. The proposed variables

The scheme uses these coordinates, with e in GeV/fm³ and n in fm⁻³:

```
x  = ln(e / 1 GeV fm^-3)
yB = m_N nB / e
yQ = m_N (nQ − r nB) / e        r = Z/A of the beam (0.4 for Au/Pb)
yS = m_N nS / e                 m_N = 0.938 GeV
```

The grid is uniform in each coordinate. The y variables are dimensionless, so iSS's lookup transform stays as cheap as it is now.

Why these variables work:

- **The reachable region barely depends on e.** On the physical line the reachable edge is at yB ≈ 0.97 for e = 0.02 GeV/fm³, 0.91 for 0.2, 0.78 for 1.0 and 0.67 for 3.0. In μ̃B, the same edge moves by a factor of about 4.
- **yB is almost μB in GeV.** At yB = 0.1, 0.3, 0.5 and 0.7, μB is 0.12, 0.33, 0.53 and 0.73 GeV at e = 0.3 GeV/fm³, and almost the same at other e values. μB is therefore close to linear in yB at every e, and T(yB) is smooth up to yB ≈ 0.7.
- **The physical sheet lies along an axis.** The yQ and yS axes measure only the deviations from it, so they need few points.
- **T is almost linear in ln e.** At μ = 0, dT/d ln e grows only from 0.0185 to 0.0222 GeV between e = 0.05 and 1 GeV/fm³. T(T̃) curves much more.

A cheap extra: tabulate **P/e instead of P**, and have iSS multiply by e. On a ln e grid P ≈ c·e is exponential in x, and linear interpolation of P has a 0.1–0.5% error. P/e is almost flat.

## 3. Comparison at equal node count

**Physical test set:** 3000 points with e log-uniform in [0.05, 1] GeV/fm³, yB uniform in [−0.05, 0.7], and yQ, yS uniform in ±0.05. Each point's exact (T, μ, P) comes from a direct inversion.

- *e err* is |e(T_lookup, μ_lookup)/e − 1|, the measure used in the 2026-12-03 report.
- *inside* is the fraction of test points inside the table, as opposed to clamped to its edge.
- Each cell gives the median / 95th percentile / maximum.

| Grid | Nodes | Reachable | Inside | ΔT [MeV] | ΔμB [MeV] | e err | P err (P) | P err (P/e) |
|---|---|---|---|---|---|---|---|---|
| current grid A (tilde) | 114,576 | 60% | 88% | 0.76 / 3.8 / 11 | 1.9 / 17 / 44 | 3.4% / 13% / 31% | 0.37% / 3.8% / 9.6% | — |
| tilde, box fitted to test set | 100,000 | 48% | 100% | 1.2 / 5.7 / 15 | 2.9 / 26 / 63 | 4.5% / 19% / 37% | 0.81% / 6.1% / 14% | — |
| tilde with the rotated charge basis, n/T̃² | 100,000 | 70% | 100% | 0.053 / 0.21 / 0.55 | 0.12 / 1.1 / 5.1 | 0.26% / 1.0% / 2.0% | 0.09% / 0.27% / 0.79% | — |
| y variables, T̃ axis | 100,000 | 100% | 100% | 0.015 / 0.027 / 0.046 | 0.023 / 0.081 / 0.29 | 0.068% / 0.12% / 0.19% | 0.08% / 0.22% / 0.29% | — |
| **y variables, ln e axis** (25×40×10×10) | 100,000 | 100% | 100% | **0.0073 / 0.023 / 0.049** | 0.028 / 0.084 / 0.35 | **0.033% / 0.079% / 0.16%** | 0.12% / 0.18% / 0.19% | **0.003% / 0.017% / 0.05%** |

The two changes help separately:

- Rotating the charge basis onto (nB, nQ − r nB, nS) gains about 20× in ΔT.
- Scaling the densities by e, so the reachable region is the same at every e, gains another 4–7×. It also makes every node reachable.
- The ln e axis halves the error again compared with T̃.

With the same number of nodes, the error falls about 100× against the current grid. In the current grid the error peaks at low e and large μB (median ΔT of 3.6 MeV for e < 0.15 GeV/fm³ and yB > 0.55). In the y grid it is flat at 0.01–0.02 MeV across all (e, yB) bins.

**Node allocation for the y grid** (ln e axis, same test set):

| N (x, yB, yQ, yS) | Nodes | ΔT [MeV] | e err | P err (P/e) |
|---|---|---|---|---|
| 13×20×3×3 | 2,340 | 0.058 / 0.19 / 0.47 | 0.27% / 0.58% / 1.2% | 0.028% / 0.12% / 0.25% |
| 13×20×5×5 | 6,500 | 0.032 / 0.10 / 0.20 | 0.15% / 0.35% / 0.69% | 0.013% / 0.07% / 0.2% |
| 20×40×5×5 | 20,000 | 0.013 / 0.049 / 0.10 | 0.057% / 0.13% / 0.25% | 0.006% / 0.03% / 0.06% |
| 40×40×5×5 | 40,000 | 0.015 / 0.046 / 0.099 | 0.074% / 0.15% / 0.26% | 0.008% / 0.03% / 0.06% |
| 25×80×5×5 | 50,000 | 0.0086 / 0.039 / 0.094 | 0.035% / 0.094% / 0.18% | 0.004% / 0.02% / 0.06% |
| 25×40×10×10 | 100,000 | 0.0073 / 0.023 / 0.049 | 0.033% / 0.079% / 0.16% | 0.003% / 0.017% / 0.05% |

- **Even a 2,340-node table beats the current 114k-node grid by an order of magnitude.**
- With 20–40 points in x and in yB, the error is limited by the yQ and yS spacing. Adding points in x then does nothing (40×40×5×5 is no better than 20×40×5×5), so extra nodes should go to yQ and yS.
- Grid B from the 2026-12-03 report, 1.6M tilde nodes and 6.5 MB per file, had a median e error of 0.62%. The 6,500-node y table gets 0.15%.

**General-purpose test set:** 3000 points, e ∈ [0.02, 2] GeV/fm³, yB ∈ [−0.3, 0.65], yQ and yS in ±0.15.

| Grid | Nodes | Reachable | ΔT [MeV] | e err | P err (P/e) |
|---|---|---|---|---|---|
| tilde, box fitted to the test set | 211,200 | 29% | 3.1 / 20 / 40 | 12% / 70% / 90% | 2.4% / 29% / 50% |
| y, ln e axis, 33×64×10×10 | 211,200 | 100% | 0.015 / 0.049 / 0.14 | 0.07% / 0.16% / 0.35% | 0.007% / 0.034% / 0.09% |
| y, ln e axis, 25×40×7×7 | 49,000 | 100% | 0.037 / 0.11 / 0.33 | 0.17% / 0.38% / 0.75% | 0.017% / 0.074% / 0.19% |

Over a wide region the tilde box cannot work: 71% of its nodes are unreachable. The y grid stays at the 0.1% level. The 49k-node y table is 0.2 MB per file, against 6.5 MB for grid B.

## 4. Recommendation

**Table format (HRG4D v2).**

- Coordinates: (x, yB, yQ, yS) as defined in Section 2, uniform on each axis.
- Suggested default ranges:
  - x = ln e from ln 0.02 to ln 2 (e from 0.02 to 2 GeV/fm³)
  - yB ∈ [−0.3, 0.65], or [0, 0.65] if the CP symmetry below is used
  - yQ, yS ∈ ±0.15
  - about 25×40×7×7 nodes, rising to 25×40×11×11 if cells can stray farther from the physical sheet
- Stored values: T, μB, μQ, μS and **P/e**.
- Header: a new header carrying a format version, m_N, r and an e-axis flag, followed by origin, spacing and count for each axis.
  - Old readers must fail loudly on a v2 file. The simplest way is a new directory name, for example `HRG4D_v2/`, or a header slot at an index where the old reader checks N ≥ 2.
  - The δf coefficient files (`NEoS4D_*_deltafCoeff.bin`) share this grid and need the same header.

**Optional: use the CP symmetry.** P(T, −μ) = P(T, μ), so iSS can look up (e, |nB|, s·nQ, s·nS) with s = sign(nB), then flip the signs of the μ values. That halves the yB range. The r·nB shift flips with nB, so this works unchanged in y.

**iSS changes (`src/eos_4D.{h,cpp}`):**

- `get_tilde_variables` becomes the y map: one log and three multiply-adds per lookup, about the cost of the current version. Lookup speed does not limit iSS anyway, since there is one lookup per surface cell.
- `initialize_grid` reads the new header, and the pressure path multiplies by e.
- `FourDLInterp` and `FourDLInterpMany` stay as they are. The derivative block in `FourDLInterp` (`compute_derivatives`) hard-codes the tilde chain rule, but nothing in iSS calls it with `true`. It can be deleted, or rewritten for the new variables.

**This repository:**

- Add a grid-scheme option to `invertSystemEOS4D`, or write a sibling driver. Its inner loop only changes how a node maps to (e, n). Inversion is also faster, because no node is unreachable: 100k nodes took 20 s, against 110–230 s for the tilde grids.
- `writeDeltafCoefficients4D` reads the 12-float header (`src/particleList.cpp:1586`) and needs the new one.

**Possible refinement, not tested:** the yB edge moves from about 0.97 to 0.67 between e = 0.02 and 3 GeV/fm³. A boundary-fitted coordinate s = yB / yB_max(e), using a small fitted or tabulated yB_max(e), would let the table reach that edge at every e. At e ≤ 2 GeV/fm³ the plain yB ≤ 0.65 range is already entirely reachable, so this only matters if the table has to go up to the edge, at very large μB and low T.

## Caveats

- The "physical" test region (yQ, yS in ±0.05 or ±0.15 around the nQ = 0.4 nB, nS = 0 sheet) is an assumption. Real freeze-out surfaces with charge diffusion, or other Z/A, should be checked. Measuring the actual (yQ, yS) spread on a few MUSIC BQS surfaces would fix the ranges. Points outside the table are clamped, as now.
- The errors are for T, μ and P only. The δf coefficients (c² and ζ̂ especially) were not tested on the new grid. They are smooth in (T, μ/T), so similar gains are likely.
- Only the UrQMD list was used. The scaling argument depends only on m_N and the lightest carriers, so SMASH and JAM should behave the same.

## 5. Implementation (same day)

The recommendation was implemented here and in `../iSS`. iSS's `doc/hrg4d_v2_tables.md` describes the format, the reader and the end-to-end checks.

**Here:**

- **`invertSystemEOS4D(e, yB, yQ, yS, outputFile, rQ, muMargin)`** (`src/particleList.cpp`) writes one file in the HRG4D format version 2.
  - The 16-float header is `{2, m_N, r, number of blocks, x0, yB0, yQ0, yS0, dx, dyB, dyQ, dyS, Nx, NyB, NyQ, NyS}`.
  - It is followed by the blocks T, P/e, μB, μQ and μS, with yB fastest and x slowest.
  - The nodes are computed from the float header, exactly as iSS reads it.
  - e = {min, max, n} is spaced logarithmically.
  - The defaults are the shipped grid: e ∈ [0.01, 3] GeV/fm³ (33 points), yB ∈ [−0.2, 0.7] (37), yQ, yS ∈ ±0.15 (7 each), r = 0.4.
  - The old tilde-grid writer is replaced.
- **`writeDeltafCoefficients4D(eosFile, ceFile, mom22File)`** reads that file and writes `HRG4D_{CE,22mom}_deltafCoeff.bin` with the same header and 3 or 6 blocks.

**Tables generated** (EoS and δf for UrQMD, SMASH, JAM and s95pv1; iSS uses s95pv1 for both with PDG decays):

| | Value |
|---|---|
| Time per list, 10 cores | about 15 s |
| Unreachable nodes | 0.49–0.55% |
| Largest P difference, converged δf series vs table | 0.24% |

Read back with an independent Python lookup on the physical test set, the UrQMD table gives:

| Quantity | Median | 95th percentile | Max |
|---|---|---|---|
| ΔT [MeV] | 0.043 | 0.15 | 0.41 |
| e error | 0.19% | 0.45% | 0.89% |
| P error | 0.02% | 0.10% | 0.24% |

**iSS end-to-end** (cell e = 0.3005 GeV/fm³, nB = 0.1 fm⁻³):
- Sampled T⁰⁰ is within +0.02% to +0.08% of the surface for UrQMD, SMASH and JAM, with and without the 22-moment δf. The old 1.6M-node table gave −0.48% and −0.19%.
- All runs pass `TestOutputFiles.py`.
- nB is 0.12–0.16% high in all of them. The table lookup alone gives −0.07%, so this offset comes from the sampler, not the table.

**Not changed:** `calculateSystemEOS4D` and the lower-dimensional drivers. `main.cpp` only has its commented examples updated.

**Other Z/A.** The r = 0.4 in yQ only centres that axis. Matter with nQ = (Z/A)·nB sits at yQ = (Z/A − 0.4)·yB, at most 0.07 for Z/A ≤ 0.5. A lookup test on the shipped UrQMD table (2000 points per Z/A, ±0.05 deviations) gives the same accuracy at Z/A = 0.4, 0.46 and 0.5: median ΔT 0.04 MeV, median e error 0.19–0.20%, and no points outside the grid.

## 6. Wide table covering a chemical-potential box (format version 3)

**Request.** Local cells can have finite nQ with nB ≈ 0, which the narrow table (yQ, yS within ±0.15 of nQ = 0.4 nB, nS = 0) clamps. So the table should cover |μB| ≤ 0.8, |μQ| ≤ 0.12, |μS| ≤ 0.4 GeV at every e in [0.01, 3] GeV/fm³. iSS reads only this table for EoS 20, and the tables are distributed outside iSS's git repository.

### The μ box in density space

- **Valid part of the box.** About 95% of the box is a valid ideal hadron gas (|μ_i| ≤ m_i − 10 MeV for every species). The invalid corners are:
  - Ξ and Ω, with large |μB| and opposite-sign μS (about 3.5%)
  - Λ and Σ (under 1%)
  - K⁺ with μQ + μS > m_K (0.7%)
- **Test sets.** e is sampled log-uniform in [0.01, 3] GeV/fm³ and μ uniform in the box. T is solved from e(T, μ) = e by bisection, so the reference values are exact.
  - The range set has 95,042 valid points and the test set 3,796.
  - T reaches 0.02 GeV, at e = 0.01 GeV/fm³ and |μB| ≈ 0.8.
- **Needed ranges in y = m_N n/e.** |yB| ≤ 0.96, |yQ| ≤ 2.2 and |yS| ≤ 1.7. The yQ edge shrinks with e, roughly as e^{−0.22}: from ±2.2 at e ≈ 0.02 to ±0.8 at e ≈ 2.

### Candidate grids, 265,625 nodes each (25 × 25 × 25 × 17), linear interpolation

| Grid | Reachable nodes | Median / 95th percentile ΔT [MeV] | Median / 95th percentile e error |
|---|---|---|---|
| A: box in y = m_N n/e | 14% | 0.74 / 3.7 | 3.9% / 14% |
| B: box in m_N n/e^p, p = (0.93, 0.78, 0.98) | 22% | 0.57 / 2.7 | 3.1% / 11% |
| W: box in z = y·G(x) | 40% | 0.45 / 2.9 | 2.3% / 11% |

**Why A wastes nodes.** At fixed e the image of the μ box is a twisted cube: carriers hold several charges at once, so each pair of y values fills its square, but the joint region fills only 37% of the bounding box.

**What W does.** A per-e linear map straightens the image.
- At each e, fit y ≈ μ·A by least squares over the box, take w = y·A⁻¹ ≈ μ, and scale it to [−1, 1].
- The fit reproduces μ to an RMS of 0.06 GeV (μB), 0.015 GeV (μQ) and 0.05 GeV (μS).
- The image volume is 1.1–1.35 times that of the box.

**Resolution, not wasted nodes, limits accuracy.**
- **Not localized:** W's error is spread over the box. At T > 0.1 GeV the median e error is still 1.9%.
- **Storing other quantities doesn't help:** interpolating ln T, 1/T or μ/T instead of T and μ makes no improvement.
- **Per-axis contributions:** second differences of the stored T give the median contributions (h²/8)|∂²T| as x 0.063, zB 0.18, zQ 0.023 and zS 0.31 MeV. The resolution should go to zB and zS.

**Node allocation.** Checked by building both grids:

| W grid | Nodes | Reachable | Median / 95th percentile ΔT [MeV] | Median / 95th percentile e error |
|---|---|---|---|---|
| 25 × 25 × 25 × 17 | 265,625 | 40% | 0.45 / 2.9 | 2.3% / 11% |
| 30 × 45 × 17 × 37 | 849,150 | 41% | 0.15 / 1.3 | 0.70% / 5.0% |

Balancing the four contributions at about 0.03 MeV each would need about 36 × 62 × 22 × 54 ≈ 2.7M nodes, for an estimated median ΔT ≈ 0.07 MeV. The user chose the 0.85M grid.

**Cubic interpolation.** The table is unchanged; only the lookup differs. Local cubic (Catmull-Rom) interpolation, using a 4⁴ = 256-node stencil per lookup, is much more accurate at the same size:

| W grid | Interpolation | Median / 95th percentile ΔT [MeV] | Median / 95th percentile e error | e error, T > 0.08 GeV |
|---|---|---|---|---|
| 265k | linear | 0.45 / 2.9 | 2.3% / 11% | 2.1% / 5.1% |
| 265k | cubic | 0.059 / 1.9 | 0.17% / 4.5% | 0.11% / 1.8% |
| 850k | linear | 0.15 / 1.3 | 0.70% / 5.0% | 0.60% / 1.7% |
| 850k | cubic | 0.029 / 0.99 | 0.02% / 2.4% | 0.01% / 0.61% |

- **Size versus accuracy:** a 265k cubic table beats the 850k linear one, and the 850k cubic table beats the estimated 2.7M linear one by far.
- **The tails improve less.** Near the reachable edge, the wider stencil includes clamped unreachable nodes.

### Implementation

**Here:**
- `invertSystemEOS4D(e, nB, nQ, nS, muMax, outputFile, muMargin, pad)` replaces the version 2 writer.
  - `fitChargeMap` fits G at each e node from a 9 × 7 × 9 regular sample of the box, each point solved for T by bisection, and pads the range by 2%.
  - The file holds the 16-value header `{3, m_N, Nx, blocks, x0, zB0, zQ0, zS0, dx, dzB, dzQ, dzS, Nx, NzB, NzQ, NzS}`, then Nx row-major G matrices, then the blocks T, P/e, μB, μQ and μS.
  - The nodes are computed from the float header and float G, as iSS reads them.
- `writeDeltafCoefficients4D` reads and writes the same layout.

**Generated tables** (30 × 45 × 17 × 37, 849,150 nodes):

| List | Unreachable nodes | Time |
|---|---|---|
| UrQMD | 54.3% | 22 min |
| SMASH | 54.3% | 27 min |
| JAM | 53.8% | 23 min |
| s95pv1 | 53.9% | 22 min |

- **Sizes:** the EoS file is 17 MB, the CE coefficients 10 MB and the 22-moment coefficients 20 MB.
- **δf versus EoS pressure:** the converged δf series differs from the table's P by at most 1%, at nodes near boson condensation.
- **Read-back:** an independent Python reader of the UrQMD file gives a median ΔT of 0.135 MeV and a median e error of 0.65% (95th percentile 4.4%). The e error is 0.56% at T > 0.08 GeV and 8.6% below 0.05 GeV. All test points lie inside the grid.

**iSS end-to-end**, UrQMD, 2000 samplings; all runs pass `TestOutputFiles.py`:
- **Cell e = 0.3005 GeV/fm³, nB = 0.1 fm⁻³, with nQ = 0 or 0.4 nB, δf off or 22-moment:**
  - T⁰⁰ is 0.39–0.43% low and nB about 0.27% low.
  - This is the linear-interpolation error of this grid. The narrow table gave +0.02% to +0.08%.
- **Cell nB = 0, nQ = 0.08 fm⁻³, nS = 0** (μQ ≈ 0.068 GeV): sampled nQ is 4004.9 ± 2.3 against 4000, with nB and nS consistent with 0, and T⁰⁰ is 0.36% low.

## 7. Final tables: e ≤ 1 GeV/fm³, a box clear of condensation, cubic lookup, 20 series terms

**Changes from section 6, at the user's request:**
- e is capped at 1 GeV/fm³, which a hadron gas never exceeds, keeping 30 points in e.
- The μ ranges were chosen to waste fewer nodes and to stay clear of Bose condensation in Q and S.

### μ box

The box was chosen on a 12 × 17 × 9 × 13 test grid with e ∈ [0.01, 1] GeV/fm³ and linear lookup:

| Box (μB, μQ, μS) [GeV] | Invalid part of the box | Reachable nodes | Median ΔT | Median / 95th e error |
|---|---|---|---|---|
| 0.8, 0.12, 0.40 | 4.7% | 32% | 1.13 MeV | 6.0% / 26% |
| 0.8, 0.10, 0.35 | 2.0% | 44% | 0.89 MeV | 4.7% / 21% |
| **0.8, 0.10, 0.30** | 0.6% | 47% | 0.77 MeV | 4.1% / 18% |
| 0.8, 0.09, 0.30 | 0.6% | 53% | 0.72 MeV | 3.9% / 17% |
| 0.8, 0.08, 0.30 | 0.6% | 59% | 0.69 MeV | 3.7% / 16% |
| 0.7, 0.10, 0.30 | 0.1% | 53% | 0.63 MeV | 3.4% / 11% |
| 0.8, 0.10, 0.25 | 0.1% | 50% | 0.69 MeV | 3.7% / 16% |

The chosen box (0.8, 0.10, 0.30) keeps μB as requested. It holds μQ 40 MeV below the π⁺ mass and μQ + μS 94 MeV below the K⁺ mass. The remaining invalid 0.6% are Ξ/Ω corners at large |μB|, not boson condensation.

**Node allocation.** The allocation 45 × 17 × 37 stays. Second differences of the stored T estimate the per-axis error contributions at full size as x 0.008, zB 0.066, zQ 0.051 and zS 0.047 MeV. That is balanced across the three charge axes within the gain available from moving nodes, about 4%.

**Physical-region grid.** A grid fitted to the physical region (nested bounds) was studied as an alternative and not adopted; see `2026-12-04-hrg4d-fibered-grid-and-series.md`.

### Cubic lookup in iSS

- `EOS_4D` interpolates with Catmull-Rom cubics on 4⁴ nodes, using one-sided cubics in edge cells.
- A limiter falls back to multilinear interpolation in a cell where any EoS quantity leaves the range of the cell's 16 corners. Without it, μS overshot the K⁰ mass by 8 MeV for unreachable densities. With it, every boson stays at least 7 MeV below its mass.
- Read back through iSS's reader, the UrQMD table gives a median ΔT of 0.004 MeV and a median e error of 0.009% (95th percentile 0.74%). Linear lookup gives 0.094 MeV and 0.50%.

### Quantum-statistics series

`HRGThermo` now sums `kHRGSeriesTerms = 20` terms (was 5), stopping a species early once its terms are below 1e-16 of its first. iSS's yields sum the same 20 terms (section 2 of `2026-12-04-hrg4d-fibered-grid-and-series.md`).
- **EoS accuracy:** the C++ EoS now agrees with the converged series to 1.4e-4 in e and in m_N n/e.
- **δf pressure:** the δf writer's largest P difference to the EoS fell from 0.85% to 0.02%.
- **Cost:** generation takes about twice as long.

### iSS end-to-end checks (UrQMD)

These use the 20-term table, 20-term iSS yields and cubic lookup. T⁰⁰ is within +0.02% to +0.08% on the e = 0.3005 GeV/fm³ cells.

| Cell | nB sampled / target | nQ sampled / target |
|---|---|---|
| nB = 0.1 fm⁻³, nQ = 0 or 0.04 fm⁻³, δf off or 22-moment | 4999.4–5000.7 ± 1.6 / 5000 | target within ±1.5σ |
| nB = 0, nQ = 0.08 fm⁻³ | — | 4006.4 ± 2.3 / 4000 |

A cold cell (T = 80 MeV, μB = 0.75 GeV) reproduces the densities of the table's (T, μ) exactly. The remaining 0.2–10% differences there come from the lookup (μS off by 2.5 MeV), relative to a small net strangeness.

### Generated tables

Grid 30 × 45 × 17 × 37 = 849,150 nodes; e ∈ [0.01, 1] GeV/fm³; box (0.8, 0.10, 0.30) GeV; 20 series terms.

| List | Unreachable nodes | Time (10 cores) | Largest P difference, δf series vs EoS |
|---|---|---|---|
| UrQMD | 32.4% | 32 min | 0.019% |
| SMASH | 32.6% | 37 min | 0.019% |
| JAM | 32.2% | 29 min | 0.021% |
| s95pv1 | 32.4% | 29 min | 0.021% |

**Sizes:** each EoS file is 17 MB, the CE coefficients 10 MB and the 22-moment coefficients 20 MB.

**iSS sampling check.** Each afterburner samples the nB = 0.1, nQ = 0.04 fm⁻³ cell with the 22-moment δf, using its own list (s95pv1 for PDG decays):
- T⁰⁰ is within +0.03% to +0.07%.
- nB and nQ are within 1.5σ of their targets.
