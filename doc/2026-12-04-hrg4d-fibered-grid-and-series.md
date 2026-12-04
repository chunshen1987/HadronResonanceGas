# HRG4D: fitting the grid to the physical region, and convergence of the quantum-statistics series

**Date:** 2026-12-04

This report covers two prototype studies, both run with Python and the C++ EoS through `hrgtool`, on the UrQMD particle list:
1. A table grid fitted to the physical (nB, nQ, nS) region at each e, so that no node is unreachable.
2. How many terms of the Bose/Fermi series the EoS needs.

The scripts are in the session scratchpad: `fib/fib.py`, `fib/table2.py`, `fib/table3.py`, `conv/conv.py`. Photons are not part of the HRG. The C++ loader drops them (321 species for UrQMD), and the prototypes do the same.

## 1. A grid fitted to the physical region

### The physical region

**The μ polytope.** At fixed e, the physical states are the μ = (μB, μQ, μS) with q_i·μ ≤ m_i − δ for every charged species i (its antiparticle gives the opposite sign):
- δ = 30 MeV for bosons, which keeps the table clear of π and K condensation
- δ = 10 MeV for fermions

Fermions have no condensation, so they need no larger margin. For μ > m the Bessel series diverges, and the EoS would need the Fermi-Dirac integral. Fermions reach μ ≈ m mainly as nucleons at μB ≈ 0.92 GeV and low T, near the nuclear liquid-gas transition, where an ideal HRG is not a good model.

For UrQMD the polytope has 30 vertices and spans |μB| ≤ 0.928, |μQ| ≤ 0.108 and |μS| ≤ 0.464 GeV. Its image at fixed e is the region the table should cover.

**Nested bounds.** The grid is uniform in fractions ξ ∈ [0, 1]³ between bounds stored one variable at a time:
- yB ∈ [yB_min(e), yB_max(e)]
- yQ ∈ [yQ_min(e, yB), yQ_max(e, yB)]
- yS ∈ [yS_min(e, yB, yQ), yS_max(e, yB, yQ)]

**How the bounds are computed.**
- Triangulate the polytope's surface (56 hull triangles, each subdivided).
- Solve T on every surface vertex at the e node. Since n(μ) is one-to-one at fixed e, the image of the surface is the boundary of the region.
- Intersect that surface with planes and lines to get the bounds.

### Results

**Fibers are single intervals.** At e = 0.01, 0.1 and 1 GeV/fm³ every fiber is a single interval. A few lines appeared to cross the surface 4 times, but that was the mesh: every point along those fibers solves inside the polytope.

**Accuracy.** The prototype grid is 12 × 17 × 9 × 13 = 23,868 nodes, with e ∈ [0.01, 1] GeV/fm³. The test set is 5000 points with μ uniform in the polytope and e log-uniform; T runs from 8 to 179 MeV. "G map" is the current scheme (version 3), refitted to the polytope.

| Scheme | Nodes solved exactly | Linear: median / 95th e error | Cubic: median / 95th e error | Cubic, T > 80 MeV: median / 95th e error |
|---|---|---|---|---|
| G map | 29% | 7.3% / 31% | 1.24% / 18.5% | 0.61% / 5.7% |
| Nested bounds in y = m_N n/e | 99% | 5.6% / 30% | 1.08% / 17.3% | 0.75% / 5.8% |
| Nested bounds in z = y·G | 99.6% | 4.7% / 32% | 1.08% / 20.3% | 0.58% / 12.2% |

- **Bounds need a finer sub-grid.** In the y and z variants the bounds are stored on a sub-grid 4 times finer in ξB and ξQ than the nodes.
- **Why:** with bounds only at the nodes, each bound is a chord of the convex boundary and lies inside it. 7.7% of the test points then fell outside the interpolated bounds and were clamped, with a median e error of 18%. The finer sub-grid cuts that to 1.3%.

**Nearly every node is used, but accuracy barely improves.**

- **Errors sit at the region's edge, at low T and near the zQ faces.**
  - Points within half a cell of a face (17%) have a cubic median e error of 6.7%. Points more than 2 cells inside have 0.56%.
  - At T < 50 MeV the median is 14–33%.
  - The worst 5% at T > 80 MeV lie half a cell from the zQ faces (the pion limit), where the curvature of T along zQ is 4.4 times that in the middle.
  - At δ = 30 MeV the pion density, and with it T and μ, changes sharply with nQ. The earlier box (|μQ| ≤ 0.10 GeV, a 38 MeV margin) mostly stayed out of this layer.
- **The EoS is smooth in μ, not in density.** Nodes spaced evenly in y crowd into the near-condensation layer and leave the interior coarse. Spacing them evenly in z ≈ μ helps (nested bounds in z have the best medians), but the bounds then carry kinks wherever the limiting species changes (π, K, Ξ, Ω, …). That is consistent with the longer cubic tail.
- **Every point where the EoS changes fast is now in the table.** The G map clamps much of this layer away. Covering the whole region therefore makes the errors larger at the edge, even as fewer nodes are wasted.

### Implications

Over the same physical region, nested bounds gain about 20–35% in median error over the G map, not the factor of 2–5 that the node count suggests. Accuracy is set by the steep edge of the region. Options, roughly in order of expected payoff:
1. A wider boson margin (δ ≈ 40 MeV), which removes most of the steep pion layer.
2. Nodes clustered toward the faces, e.g. Chebyshev-like spacing in ξ. It stays a direct lookup, because the spacing has an analytic inverse.
3. Nested bounds in z with smoothed bound functions.

## 2. Convergence of the quantum-statistics series

The test compares the EoS series Σ_k (∓1)^{k−1} λ^k K_ν(k m/T)/k^a, truncated, against the converged sum. Each species is summed until its terms fall below 10⁻¹⁷, which takes up to 179 terms on the box set and 271 on the polytope set. Two test sets:
- **Box:** |μB| ≤ 0.8, |μQ| ≤ 0.10, |μS| ≤ 0.30 GeV, e ∈ [0.01, 1] GeV/fm³
- **Polytope:** as in section 1

The Python 5-term sum reproduces the C++ EoS to 4 × 10⁻¹⁵.

Relative errors against the converged sum; the n columns use points where |m_N n/e| > 0.05:

| Terms | e: median / max | P: max | nB: max | nQ: median / max |
|---|---|---|---|---|
| 1 (Boltzmann) | 1.5% / 13% | 7% | 14% | 6% / 72% |
| **5 (the table's EoS)** | 3e−5 / 0.54% | 0.09% | 0.55% | 0.04% / 3.7% |
| 10 | 1e−7 / 0.06% | 0.006% | 0.06% | 3e−6 / 0.40% |
| 20 | 1e−11 / 2e−5 | 1e−6 | 2e−5 | 2e−10 / 1e−4 |
| 50 | 0 / 4e−9 | 1e−10 | 4e−9 | 0 / 4e−8 |
| iSS (10 below 0.7 GeV, 1 above) | 0.07% / 13% | 7% | 14% | 0.1% / 16% |

The table is for the box set. On the polytope set:
- 5 terms: e max 1.1%, nQ max 5.2%
- 20 terms: nQ max 3e−4
- iSS rule: nB max 20%, nQ max 23%

**Findings:**
- **5 terms (the table's EoS).** Errors are small at the median but reach 3.7% in nQ (5.2% on the polytope set). 1.4% of box points (3.6% on the polytope) are off by more than 1%. These are near the pion limit (|μQ| ≈ 0.09–0.10 GeV) at T ≈ 120–160 MeV, where the Bose series converges slowly.
  - This is the +0.4% nQ excess seen when iSS samples the cubic-interpolated table at nQ = 0.08 fm⁻³, nB = 0: iSS sums 10 terms for pions.
- **20 terms** are converged to 10⁻⁴ everywhere tested. Going from 5 terms to 20 costs about 4 times as much per species evaluation in the generator; the actual increase in generation time has not been measured.
- **iSS's yield rule** (10 terms below 0.7 GeV, Boltzmann above) is the largest inconsistency. It treats every baryon as a Boltzmann particle, so at large |μB| and low T it overstates the baryon yields:
  - nB by up to 14% (20% on the polytope set)
  - more than 1% at 20–28% of the test points (median T ≈ 70–80 MeV, |μB| ≈ 0.7 GeV)

  This is in iSS (`emissionfunction.cpp`, `truncate_order`), not in the tables. EOS 14 is affected the same way.
