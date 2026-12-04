# 4D EoS inversion for iSS (EOS_to_use = 20)

**Date:** 2026-12-03
**What:** `particleList::invertSystemEOS4D` writes the HRG4D tables that iSS's `EOS_4D` class reads. The solver lives in `src/HRGThermo.{h,cpp}`. This report records the table format it follows, how it was validated, and how accuracy depends on the grid.
**Method:** all runs used the UrQMD particle list (`EOS/pdg-urqmd_v3.3+.dat`) on 10 cores. A Python script imitated iSS's lookup (tilde mapping and 4D linear interpolation, copied from `../iSS/src/eos_4D.cpp`). The test programs were kept outside the repository.

## Table format

The format follows the current iSS reader, `../iSS/src/eos_4D.cpp`.

- **Files:** `HRG_{t,p,mub,muq,mus}_b.dat`, in native-endian float32. iSS reads them from `iSS_tables/EOS_tables/HRG4D/`.
- **Header:** 12 floats, `{μ̃B₀, μ̃Q₀, μ̃S₀, T̃₀, dμ̃B, dμ̃Q, dμ̃S, dT̃, N_μB, N_μQ, N_μS, N_T}`.
  - The N values are point counts. MUSIC's `neos4d` tables store N − 1 instead, and iSS dropped that convention in commit `36bcd16`.
  - iSS requires N ≥ 2, a positive spacing, the same header in all five files, and a payload of exactly ∏N floats.
- **Values:** index = ((iT·N_μS + iS)·N_μQ + iQ)·N_μB + iB, so μ̃B varies fastest and T̃ slowest. T and μ are in GeV and P is in GeV/fm³. iSS uses these values directly as `Tdec`, `muB` and `Pdec`.
- **Grid variables:** with e and n in natural units (e·ħc³ in GeV⁴, n·ħc³ in GeV³):
  - T̃ = (12e/(19π²))^{1/4}
  - (μ̃B, μ̃Q, μ̃S) = M·(nB, nQ, nS)/T̃², with M = [[5,−1,2],[−1,2,−1],[2,−1,2]]
  - At a grid node, the target densities are e = (19π²/12)·T̃⁴ and n = T̃²·M⁻¹·μ̃, with M⁻¹ = [[1,0,−1],[0,2,1],[−1,1,3]]/3.

## Solver

- **The thermodynamics.** `HRGThermo` computes the same series as `particle.cpp` (5 terms, with the same Boltzmann fallback). It is thread-safe and caches the Bessel functions per T.
  - It agrees with `particleList` to about 1e-12 relative, for both the UrQMD and SMASH lists, at 200 random points.
  - Its analytic susceptibilities ∂n_a/∂μ_b match finite differences to about 1e-7.
- **Solving for μ at fixed T.** μ minimizes the convex function P(μ) − μ·n, whose Hessian is the susceptibility matrix. The solver uses Newton's method with a backtracking line search.
  - Every hadron is kept at |μ_i| ≤ m_i − 10 MeV, where the series converges and no boson condenses.
  - A warm start that gets stuck on the edge of that region is retried from μ = 0. Before this retry was added, 67 of 3240 nodes in a small test grid were wrongly reported as unreachable.
- **Solving for T.** T comes from Brent's method on e(T) at fixed n, over 0.005 ≤ T ≤ 0.5 GeV.
- **Unreachable nodes.** Some nodes have densities that no hadron gas reaches inside that region; the typical case is large |n| at small e, since roughly e ≥ m_N·|nB|. These nodes get the closest allowed solution, and their number is printed.
  - Every node either reproduces its (e, n) to within float32 precision (≤ 2e-4) or ends within about 45 MeV of the μ limit.

## Checks

- **Header and payload.** All five files have identical headers, the expected payload size, and finite values.
- **Reference point (e = 0.3 GeV/fm³, n = 0).** The new table gives T = 0.1549 GeV and P = 0.0506 GeV/fm³. iSS's `doc/EoS4D_validation.md` reports T = 0.1530 GeV and P = 0.04976 GeV/fm³ for the downloaded UrQMD HRG4D table. Evaluated directly with the UrQMD list, T = 0.1530 gives e = 0.273 GeV/fm³ (9% low) and T = 0.1549 gives e = 0.299 GeV/fm³. So the downloaded table does not match this particle list. That fits the open issue in iSS's notes, where sampled T⁰⁰ came out 3.6–5.9% below the surface value.
- **Round trip at physical points.** 2000 random points were drawn with:
  - T between 0.10 and 0.165 GeV
  - |μB| ≤ 0.5 GeV
  - μS ≈ μB/3 ± 0.05 GeV
  - |μQ| ≤ 0.05 GeV, with sign opposite to μB

  For each point: compute (e, n), look it up the way iSS does, then recompute (e, n) from the (T, μ) the lookup returns.

## Accuracy versus grid spacing

Both grids cover T̃ ∈ [0.06, 0.16], μ̃B ∈ [−0.6, 0.6], μ̃Q ∈ [−0.1, 0.1] and μ̃S ∈ [−0.3, 0.3] GeV, which is e from 0.026 to 1.33 GeV/fm³. Grid B halves every step of grid A. About 39% of the nodes are unreachable in both. Of the 2000 random points, 1780 fall inside the grids.

| Grid | Steps (T̃, μ̃B, μ̃Q, μ̃S) [GeV] | Nodes | Wall time | Size per file |
|---|---|---|---|---|
| A | 0.005, 0.04, 0.02, 0.04 | 114,576 | 31 s | 0.46 MB |
| B | 0.0025, 0.02, 0.01, 0.02 | 1,628,151 | 462 s | 6.5 MB |

Errors for lookups where all 16 surrounding nodes are reachable (about two thirds of the points). The T error is the median |T_lookup − T|; the e error is |e(lookup)/e − 1|.

| Grid | Median T error | Median e error | 95th percentile e error | Mean signed e error |
|---|---|---|---|---|
| A | 0.52 MeV | 2.5% | 11% | — |
| B | 0.13 MeV | 0.62% | 3.0% | −0.97% |

Errors for lookups with some unreachable corners, which are clamped values:

| Grid | Median T error | Median e error | 95th percentile e error |
|---|---|---|---|
| A | 1.25 MeV | 7.9% | 28% |
| B | 0.32 MeV | 2.1% | 6.4% |

The error falls about fourfold when the spacing halves, as expected for linear interpolation. It is large in e because near freeze-out e grows roughly like T¹⁰, so a T error of 0.1 MeV becomes about 0.6% in e. Linear interpolation of the concave T(T̃, μ̃) biases T, and therefore e, low.

Halving the grid once more (about 13 million nodes, about 1 hour, about 52 MB per file) should bring the median e error to about 0.15%.

## Notes

- The μ̃ ranges decide how much of the grid is unreachable. A wide grid (T̃ from 0.02, μ̃B ±0.8, μ̃Q ±0.2, μ̃S ±0.4) left 71% of its nodes unreachable.
  - For a typical cell (nQ ≈ 0.4 nB, nS ≈ 0), μ̃S ≈ 0.35 μ̃B and μ̃Q ≈ −0.04 μ̃B.
- `Stopwatch.h` uses `clock()`, so it reports CPU time summed over all OpenMP threads, not wall time. This includes the "Program totally finished" line in `main.cpp`.
- Not yet done: an end-to-end iSS run with `EOS_to_use = 20` and a generated table. The case from iSS's `doc/EoS4D_validation.md` is the obvious one: it would show whether the sampled T⁰⁰ and nB now match the surface.
