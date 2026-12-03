# Code review: potential bugs and issues

**Date:** 2026-12-03
**Scope:** all C++ sources in `src/` and the scripts in `utilities/`, at commit `100e8a7` (branch `dev`).
**Method:** static reading only. Nothing was built or run.

The core formulas for the yield, pressure and energy density match the Boltzmann–Bessel expansion. The boson/fermion sign handling and the GeV → fm unit conversions are also correct. The problems below are in edge cases and in the solvers.

## Most serious

### 1. A fermion is permanently cut off once |μ| > m
`src/particle.cpp:94`

`calculateChemicalpotential` sets `trunOrder_ = 1` and never sets it back. From then on:

- The yield loops (`for (int n = 1; n < trunOrder_; n++)`, lines 113 and 132) run zero times. The species contributes **zero** to nB, nS, nQ and the μ·n term of the entropy.
- The energy and pressure loops (`j = 0; j < trunOrder_`) still run one term. The species **still contributes** to e and P.

This leaves the tables inconsistent. The effect carries over silently to every later grid point and to every bisection step in `findMuS…`, even after μ drops back below m. The check uses `abs(mu_)`, so antibaryons at negative μB trigger it too.

The fixed 1D/2D/3D grids mostly stay below the thresholds. For the proton, μ reaches 0.93 GeV at μB = 0.8 and μQ = 0.13, against m = 0.938. The `calculateSystemEOSfromTable` path, which `main` currently uses with Latin-hypercube points, can easily cross the thresholds.

For bosons with |μ| > m, the code only prints a message. The series then diverges and the results are unphysical, also without any error.

### 2. Infinite loop if the PDG file can't be opened
`src/particleList.cpp:29`

There is no `is_open()` check, and the read loop ends only on `eof()`. If the file fails to open, the stream sits in a fail state where `eof()` is never true. The loop then keeps pushing particles built from uninitialized values until memory runs out.

Running the binary from `src/`, where it's built, instead of from the repo root triggers exactly this.

The `while(!filein.eof())` read loop in `src/main.cpp:46` hangs the same way if the input has a malformed line.

### 3. The solvers can hang or abort long runs
`src/particleList.cpp`

- `findMuSMuQFromNSNQ` (line 526) stops only when |nQ/nB − target| ≤ 1e-4 and has no iteration cap. If bisection can't reach that tolerance, it loops forever and prints once per iteration after the 1000th. This is likely at small μB, where nQ/nB is badly conditioned.
- `findMuSFromNS` calls `exit(1)` when no solution exists (line 440). That throws away a whole 181×801 2D run, possibly hours of work, with nothing written to disk.

## Correctness, smaller effect

### 4. The series is truncated at different orders
`src/particle.cpp:113, 132, 144`

The yields sum 4 terms (`n = 1..4`). Energy and pressure sum 5 terms (`j = 0..4`, i.e. n = 1..5). The resulting thermodynamic inconsistency is tiny, about 1e-4 relative for pions at T = 0.19 GeV, but it is a real mismatch.

### 5. The 2D inversion searches past the end of the table
`utilities/mapEOS_TmuB_to_enB.py:55, 84`

The search runs up to T_max = 0.20, but the C++ grid stops at 0.19. Above 0.19, `RectBivariateSpline` extrapolates.

### 6. The inversion scripts clamp out-of-range points without warning
`utilities/*.py`

- If a requested e or nB lies outside the table, the binary searches return the edge value. The output then has rows where e changes but T and P stay frozen. This matters if e(T = 0.19) is below the 2 GeV/fm³ upper limit of the 1D and 2D e-grids. That hasn't been checked.
- `Newton3D` in `mapEOS_TmuBmuQ_to_enBnQ.py` has no bounds. `RegularGridInterpolator(fill_value=None)` extrapolates linearly, so Newton can "converge" to points outside the grid, even to negative T, and report success.

### 7. Undefined behaviour in the mass sort
`src/particleList.cpp:109`

In `while (partList[k]->getMass() < partList[j]->getMass() && j >= 0)` the bounds check comes after the access, so `partList[-1]` gets read when an element moves to index 0. This is latent today, because no particle is lighter than the pions that come first. Swapping the two conditions fixes it.

## Dead or legacy code

### 8. The μ-derivative helpers are wrong but unused
`src/particle.cpp:182–237`

- `calculate_dndmu` uses `mass` where `mass²` is needed and is missing the `/ħc³` factor.
- `calculate_deoverTdmu` is missing a 1/T² factor.
- `calculate_dsdmu` adds quantities with mismatched units.
- `getbulkvisCoefficients` is declared in `particle.h` but never defined.

None of these is called today. Fix or delete them before anyone uses them.

## Nits

- The output headers of `calculateSystemEOS2D`, `2DNS`, `2DNSNQ` and `3DNS` say `P/T^3`, but the value written is P/T⁴.
- The `findMuSFromNS` error message says `muS=0.40GeV`, but the actual bound is 0.35.
- All three Python scripts start with `#/usr/bin/env python3` instead of `#!/usr/bin/env python3`.
- Particle objects are never deleted, including the gamma that is erased from the list. This is harmless in a program that runs once and exits.

## Suggested next steps

The fixes for items 1, 2, 3, 4 and 7 are small and contained:

1. Reset the truncation order per call, and handle |μ| > m explicitly with a warning or error.
2. Check `is_open()` on input files, and loop on the result of the stream read instead of on `eof()`.
3. Add an iteration cap or an interval-width exit to `findMuSMuQFromNSNQ`. Have the solvers return a status instead of calling `exit()`.
4. Use the same number of series terms for n, e and P.
5. Put `j >= 0` first in the sort condition.

## Status

Items 1–7 were fixed on 2026-12-03 on branch `dev`, as listed below. Item 8 and the nits are still open, apart from the Python shebangs, which are fixed.

- **1 and 4:** `nTerms_` is now recomputed on every call. A fermion with |μ| > m falls back to the Boltzmann term, consistently in n, e and P. The yield cache always holds all `trunOrder_` terms. Verified by computing the points μB = 0.5, 1.0, 0.5 at T = 0.15 GeV. In the old code, the second μB = 0.5 point came out with nB/T³ = 0.783 instead of 1.061. With the fix, both μB = 0.5 points are identical. The change to 5 yield terms shifts nB by about 1e-7 relative.
- **2:** the reader now checks that the PDG file opened and that each record and decay line parsed, and `main` checks its input reads the same way. Without the table, the program now exits with an error instead of hanging.
- **3:** the solvers return `bool` and cap their iterations. On failure they warn and use the closest bound. The drivers count the failed points and report the total.
- **7:** the sort now checks `j >= 0` before indexing.
- **5:** all three scripts now read T, μB and μQ (dimensions and ranges) from the table instead of hard-coding them. The searches use the table's own T range, so the 2D script no longer goes to 0.20.
- **6:**
  - **e-grid cap:** the e-grids now stop at the largest e the table covers. That is 1.465 GeV/fm³ at T = 0.19 GeV, μB = 0 for the 1D and 2D scripts. The 3D grid keeps 0.6 GeV/fm³, which is inside the table's 0.612. The 1D and 2D grids keep their number of points, so their spacing changes. With the old 1D script, 535 of the 2000 rows were frozen at T_max.
  - **Clamp reporting:** the binary searches now report when a target lies outside the table, beyond the search tolerance. Each script prints the total number of such points.
  - **Newton bounds:** `Newton3D` now gives up as soon as a step leaves the table, and binary search takes over. From the default starting guess, the built-in check point (e = 0.6, nB = 0.4, nQ = 0) used to "converge" to an extrapolated point where e = 46.
  - **2D maximum nB:** the 2D script now computes its maximum nB with the same spline the solver uses.

### Found while fixing 5 and 6

- **The original 2D script crashed** with the installed numpy. `f_p(...)[0]` returns arrays, so `np.savetxt` got a ragged list. It now uses scalar `.ev()` calls.
- **The 3D (e, nB, nQ) grid contains points the table can't reach.** These points are now reported but still set to the boundary. In a coarse test (6 × 5 × 5 points), 42 of 150 were affected. They are of two kinds:
  - **nB = 0 with nQ ≠ 0:** reaching these needs μB < 0, and the table starts at μB = 0.
  - **The top nB row:** `nBmax` is the maximum over all μQ, so at most μQ values that nB can't be reached and μB is clamped at 0.8. The nB error there reaches about 2%.

  Fixing this needs a design decision: either a non-rectangular (nB, nQ) grid, or C++ 3D tables that extend to negative μB.
