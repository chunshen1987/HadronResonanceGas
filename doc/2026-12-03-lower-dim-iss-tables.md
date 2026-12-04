# Lower-dimensional iSS EoS tables from the C++ inverter

**Date:** 2026-12-03

**What:** four drivers write iSS's HRG tables directly with `HRGInverter`. They replace the old pipeline (a C++ T-grid table, then a Python script):

| Driver | Table | Constraints |
|---|---|---|
| `invertSystemEOS_PST` | `HRGEOS_PST` | μ = 0 |
| `invertSystemEOS_NEoS2D(0)` | `HRGNEOS_B` | μQ = μS = 0 |
| `invertSystemEOS_NEoS2D(2)` | `HRGNEOS_BQS` | nS = 0, nQ = 0.4 nB |
| `invertSystemEOS3D_StrangeNeutral` | `NEOS3D_StrangNeutral` | nS = 0 |

This report records the formats, a solver bug found on the way, and the checks.

## Formats

The formats follow iSS's `read_FOdata::read_in_HRG_EOS`, `read_in_HRG_EOS_binary`, `getValuesFromHRGEOS` and `getValuesFromHRGEOS3D`, and the shipped tables.

- **`HRGEOS_PST`.** Text with columns e, P, s, T, cs². There are 2000 e values in [0.001, 2] GeV/fm³. iSS reads the first four columns.
- **`HRGNEOS_B` and `HRGNEOS_BQS`.** Text with columns e, nB, P, T, μB, μS, μQ.
  - There are 200 e values in [0.01, 2] GeV/fm³. At each e there are 200 nB values, uniform from 0 to nBmax(e), where nBmax is the nB at μB = 0.8 GeV.
  - iSS checks that the grid is uniform (to 1e-5) and that each block has exactly 200 rows.
  - For EoS 12, iSS reads 5 columns.
- **`NEOS3D_StrangNeutral`.** float32 records {e, nB, nQ, P, T, μB, μS, μQ}, with e varying slowest and nQ fastest. The grid is 60 e values in [0.01, 0.6] GeV/fm³ × 40 nB × 40 nQ.
  - At each e, nBmax is the largest nB at μB = 0.8 GeV over μQ ∈ {−μQmax, 0, μQmax}.
  - At each (e, nB), the nQ grid is uniform between the values of nQ at μQ = ∓μQmax.
  - The shipped table used μQmax = 0.13 GeV, which is above m_π − 0.01 = 0.128 GeV (UrQMD m_π = 0.138), where the solver stops. The default here is 0.12 GeV.
  - iSS does not call this reader at present.

## Solver changes

- **`setFreeCharges`.** `HRGInverter::setFreeCharges(B, Q, S)` holds the chemical potentials that aren't free at their `mu_guess` values. It is used for μQ = μS = 0 (NEoS-B), for μ = 0 (PST), and for the fixed-μ nBmax and nQ-range solves in the 3D table.
- **False roots in the T search.**
  - The 3D table first left 558 of 96,000 points unreproduced, even though their nQ endpoints had just been solved with μQ fixed.
  - The cause: Brent's search on e(T) at fixed n evaluated temperatures where n is out of reach. There the μ solve stops at the pion limit, and the e it returns is meaningless. Brent then locked onto a false sign change.
  - The fix: `solve` now runs the plain search first and accepts its result if it converges. Otherwise it retries from the T it found, treating temperatures where n is out of reach as "e too low". This is valid because the reachable densities grow with T. If the retry doesn't converge either, the plain result is kept, which matches e with μ at its limit, as before.
  - The 3D table now reproduces every point. In the 4D grid A (114,576 nodes), 245 nodes that had been reported unreachable are now solved.
  - Cost: the retry runs only for points that fail. It is cut short once the bracket around the reachability edge is narrower than 1e-7 GeV.
  - The 4D grid A now takes 62 s instead of 31 s, because about 40% of its nodes are truly unreachable and each gets the retry. The low-dimensional tables are almost unaffected.

## Checks

All tables were generated for the UrQMD, SMASH (3.4.2, `EOS/pdg-SMASH.dat`) and s95pv1 lists. Each list takes about 3 minutes on 10 cores: under 1 s for PST, about 10 s each for B and BQS, and about 20 s for 3D.

- **Round trip.** The (T, μ) in each row were fed back through the forward calculation.
  - For the text tables, e, nB and P come back to within 4e-6, which is the precision of the 6-digit text.
  - For the 3D table, e comes back to within 1.4e-6, and nB and nQ to within 2.4e-7 fm⁻³.
  - The constraints hold: |nS| ≤ 3e-7 fm⁻³ and |nQ − 0.4 nB| ≤ 1.1e-6 fm⁻³. In the B table, μQ = μS = 0 exactly.
- **Against the shipped UrQMD tables.**
  - `PST` matches to the printed digits up to e ≈ 1.46 GeV/fm³. Above that, the shipped table is stuck at T = 0.190 GeV, the top of the T grid it was converted from; this is the clamping problem fixed earlier in the Python scripts. The new table reaches T = 0.198 GeV at e = 2. Of the 2000 rows, 2973 B rows and 2948 BQS rows (out of 40,000) sit at that cap in the shipped tables.
  - Elsewhere, the B and BQS tables agree to within 0.07 MeV in T, 0.4 MeV in μB and 3e-4 in P. These values are dominated by the linear interpolation used in the comparison.
  - nBmax agrees to within 5e-4.
  - The 3D nQ range is narrower because μQmax is 0.12 instead of 0.13 GeV.
- **iSS sampling tests.** All eight CI tests were run (`RunAutoTest{Ideal,Viscous}{1..4}`), in a scratch copy of iSS built with CMake, once with the shipped tables and once with the new ones. The residual is the mean |ΔT^{μν}| that `tests/TestOutputFiles.py` requires to be below 1e-3.

  | Test | EoS, list | Residual, shipped | Residual, new | T⁰⁰ sampled / cell, new |
  |---|---|---|---|---|
  | Ideal1 | 91, UrQMD | 2.0e-5 | 2.8e-5 | 0.30062 / 0.30050 |
  | Ideal2 | 9, UrQMD | 6.8e-5 | 1.9e-5 | 0.40245 / 0.40235 |
  | Ideal3 | 12, UrQMD | 3.1e-5 | 4.0e-5 | 0.30077 / 0.30050 |
  | Ideal4 | 14, UrQMD | 4.7e-5 | 4.0e-5 | 0.30079 / 0.30050 |
  | Viscous1 | 91, SMASH | 1.7e-4 | **2.9e-5** | 0.30073 / 0.30050 |
  | Viscous2 | 9, SMASH | 1.7e-4 | **1.1e-5** | 0.30054 / 0.30050 |
  | Viscous3 | 14, UrQMD | 5.1e-5 | 4.7e-5 | 0.30081 / 0.30050 |
  | Viscous4 | 14, UrQMD | 1.2e-4 | 1.2e-4 | 0.30094 / 0.30050 |

  Every run passes with both sets of tables. The two SMASH tests improve about sixfold. With the shipped `HRGEOS_PST-SMASH.dat`, sampled T⁰⁰ was 0.7% above the cell; with the new table it is within 0.1%. The shipped SMASH table predates the SMASH 3.4.2 list that iSS now samples. The UrQMD tests are unchanged within sampling noise, as expected, since the tables agree inside the cells' range.

## Not done

- The new tables have not been copied into `../iSS`. They are in the scratchpad, and the README explains how to regenerate them.
