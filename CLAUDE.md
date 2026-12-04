# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

Computes the equation of state (EoS) of a non-interacting hadron resonance gas (HRG) from a PDG-style particle/decay table. A C++ driver produces EoS tables over (T, μB, μQ, μS); Python scripts in `utilities/` invert those tables to (e, nB, nQ) grids for use in hydrodynamics codes.

## Build & run

The build uses `src/GNUmakefile` (requires GSL via `gsl-config` and an OpenMP-capable GNU g++). The makefile uses the newest versioned `g++-N` on the PATH, falling back to plain `g++`; override it with `make CC=<compiler>`. On macOS, plain `g++` is Apple clang, which has no OpenMP, so install GCC, e.g. via Homebrew.

```bash
cd src && make            # builds src/HadronResonanceGas.e (objects in src/obj/)
cd src && make install    # also copies the binary to the repo root (INSTPATH = ../)
cd src && make distclean  # remove binary and obj/
```

The makefile does not track header dependencies. After changing a `.h` file, run `make distclean` before `make`.

**Run from the repo root.** Input paths are relative (`EOS/pdg-*.dat`), and output files (`EOS_*.dat`, `EOS_table.dat`, …) are written to the current directory. `*.dat` and `*.e` are git-ignored, except for the tracked `EOS/pdg-*.dat` tables.

There is no CLI or config file. You choose what to compute by editing `src/main.cpp`: the particle table (`pdg-urqmd_v3.3+.dat`, `pdg-s95pv1.dat`, `pdg-SMASH.dat`, `pdg-JAM.dat`) and which `particleList::calculateSystemEOS*` driver to call. Several drivers are left commented out there. The current `main` reads `Latin_HPC_points4D.txt` (columns `T muB muQ muS`, in GeV; the file is not in the repo) and calls `calculateSystemEOSfromTable`.

There are no tests or linters.

## Architecture

- **`particle`** (`src/particle.{h,cpp}`) holds one hadron species. It computes thermal density, e, P and s with the Boltzmann-Bessel series Σₙ (∓1)ⁿ⁻¹/n · λⁿ · Kᵥ(n m/T), truncated at `trunOrder_` (5). Particles with `baryon == 0` are bosons and all others are fermions (`sign`). μ = B·μB + S·μS + Q·μQ. `calculateParticleYield` caches the μ-independent Bessel terms in `yieldCached`, so `calculateParticleYieldFugacity` can be reused when only μ changes at fixed T (the inversion/root-finding paths rely on this). Each series term is computed as e^{n(μ−m)/T} times a scaled Bessel function (`gsl_sf_bessel_Kn_scaled`), not as λⁿ·Kᵥ(nm/T); the separate factors overflow to inf·0 = NaN at low T and large μ. Each call to `calculateChemicalpotential` sets `nTerms_`, the number of terms used at the current μ. It drops to 1 (the Boltzmann term) for a fermion with |μ| > m, because the series only converges for |μ| < m. The yield, e and P all use the same `nTerms_`.
- **`particleList`** (`src/particleList.{h,cpp}`) owns all species and does most of the work:
  - It reads the PDG table. Each particle line is followed by its decay-channel lines. **Antibaryons are generated automatically** (monval → −monval, with conjugated quantum numbers), so the tables list only particles.
  - System quantities (e, P, s, nB, nS, nQ) are OpenMP reductions over species, in physical units (GeV/fm³, 1/fm³) with ħc = 0.19733.
  - `invertSystemEOS4D` writes the 4D table that iSS reads for `EOS_to_use = 20` (`iSS_tables/EOS_tables/HRG4D-<list>.bin`, iSS `src/eos_4D.cpp`). The tables are not in iSS's git repository; they are downloaded separately. `doc/2026-12-04-hrg4d-grid-scheme.md` explains the choice of grid.
    - **Grid.** The grid is uniform in x = ln(e/(GeV/fm³)) and in charge coordinates z_b = Σ_a y_a·G_ab(x), with y = m_N·(nB, nQ, nS)/e and m_N = 0.938 GeV.
      - At each e node, `fitChargeMap` fits the 3×3 matrix G. It samples the chemical-potential box (default |μB| ≤ 0.8, |μQ| ≤ 0.10, |μS| ≤ 0.30 GeV, which keeps μQ and μQ + μS clear of π⁺ and K⁺ condensation) at that e, fits the least-squares linear map from μ to y, inverts it, and scales it so the box spans about [−1, 1]³.
      - G is linear in x between the nodes.
      - Charge carriers hold several charges at once, so a box in y would be mostly unreachable. G straightens the image of the μ box.
    - **Format (version 3).** All values are float32:
      - a 16-value header, `{3, m_N, Nx, number of blocks, x0, zB0, zQ0, zS0, dx, dzB, dzQ, dzS, Nx, NzB, NzQ, NzS}`
      - Nx row-major 3×3 matrices G
      - the blocks, with zB fastest and x slowest

      The EoS file holds the blocks T, P/e, μB, μQ and μS, with T and μ in GeV. iSS multiplies P/e by e.
    - **Defaults.** The iSS grid is e ∈ [0.01, 1] GeV/fm³ with 30 log-spaced points, and 45 × 17 × 37 points in (zB, zQ, zS), 849,150 nodes in all.
      - About 33% of the nodes lie outside what a hadron gas can reach, and are filled with the closest allowed solution.
      - A run takes about 32 min on 10 cores.
      - iSS interpolates with local cubics. Its median T error is 0.004 MeV and its median e error 0.009% (95th percentile 0.74%). Linear interpolation gives 0.09 MeV and 0.5%. Errors are larger below T ≈ 0.05 GeV, where the box reaches low e and |μB| ≈ 0.8.
    - The solver lives in `HRGThermo.{h,cpp}`. `HRGThermo` is a thread-safe version of the `particle` series, built from `getHadronSpecies()`.
      - It sums `kHRGSeriesTerms` (20) terms, not `particle`'s 5. A species stops early once its terms fall below 1e-16 of its first.
      - 20 terms are converged to 1e-4 in every density over the iSS tables' range. 5 terms are off by up to 4–5% in nQ near the pion limit (`doc/2026-12-04-hrg4d-fibered-grid-and-series.md`).
      - iSS sums the same number of terms for its particle yields (`iSS_data::QUANTUM_SERIES_TERMS`). Change both together.
      - The lower-dimensional drivers below use the same solver, so tables regenerated with them also use 20 terms. `HRGInverter` solves for μ at fixed T by Newton's method on the convex P(μ) − μ·n, then for T by Brent's method on e, keeping every |μ_i| ≤ m_i − margin. Nodes no hadron gas can reach get the closest allowed solution and are counted.
  - Four more drivers write the lower-dimensional iSS tables in `iSS_tables/EOS_tables/` directly from the same solver, so the Python conversion scripts aren't needed for them:
    - `invertSystemEOS_PST` writes `HRGEOS_PST`, at μ = 0.
    - `invertSystemEOS_NEoS2D(mode, …)` writes `HRGNEOS_B` (mode 0) and `HRGNEOS_BQS` (mode 2).
    - `invertSystemEOS3D_StrangeNeutral` writes `NEOS3D_StrangNeutral`. iSS has a reader for it but never calls it.

    The defaults reproduce iSS's grids. iSS checks that the e and nB grids are uniform and that nB starts at 0 in each e block, and it hard-codes 200 nB points (2D) and 40 × 40 (3D).

    - `writeDeltafCoefficients2D` and `writeDeltafCoefficients4D` read a `HRGNEOS_*` text table or an `HRG4D-<list>.bin` table and write iSS's δf coefficient tables at the stored (T, μ): `deltaf_tables/<afterburner>/NEoSBQS_{CE,22mom}_deltafCoeff.dat`, and `HRG4D_{CE,22mom}_deltafCoeff.bin` with the EoS table's header and charge maps, and 3 or 6 blocks. The physics is in `DeltafCoefficients.{h,cpp}`, a port of ThermoCoeff_HIC (`../ThermoCoeff_HIC`):
      - Chapman-Enskog: ĉ² = J31/J30, ζ̂ and η̂.
      - 22 moments: ε_shear = 1/(2 J42) and the bulk coefficients from a 5×5 moment matrix.
      - The CE integrals use tabulated S_k(x) = ∫ sinh^k χ / cosh χ · e^{−x cosh χ} dχ (k = 2, 6) instead of ThermoCoeff_HIC's Ktilde table. That table is zero for x ≳ 33, so ThermoCoeff_HIC's ζ̂ is wrong at low T and large μ.
      - The quantum-statistics series is summed to convergence (up to 1000 terms), not to the EoS's 5 terms. Near μ = m for a boson, P can therefore differ from the EoS table; the drivers print the largest difference.

    `HRGInverter::setFreeCharges` holds the chosen chemical potentials fixed at their `mu_guess` values. `solve` first runs a plain Brent search on e(T). If that fails, it retries with temperatures where n is out of reach counted as too low, because the plain search can lock onto a false sign change there.
  - `findMuSFromNS` and `findMuSMuQFromNSNQ` need `calculate_particle_yield` to have been called at the same T first, because they use the cached fugacity path. They return `false` on failure instead of exiting, and the drivers report how many grid points failed.
  - The `calculateSystemEOS*` drivers cover different grids and constraints, and each writes its own file. 1D T scans run at fixed μ. `2D` covers (T, μB). `2DNS` imposes nS = 0 via `findMuSFromNS`. `2DNSNQ` imposes nS and nQ/nB via `findMuSMuQFromNSNQ`. `3DNS` covers (T, μB, μQ) with nS fixed. `4D` covers a full (T, μB, μQ, μS) grid, passed as `GridAxis{min, max, n}` arguments, and writes its rows as it goes. `fromTable` takes arbitrary points. The default grid is T ∈ [0.01, 0.19] GeV with 181 points. Most multi-D outputs are dimensionless (e/T⁴, n/T³, …), so check the header line each driver writes.
  - The decay-probability and partial-chemical-equilibrium code paths (`calculate_particle_chemical_potential`, `Chemical_potential`, `Table2D`) are legacy. They read `EOS/EOS_particletable.dat` and chemical-potential tables that are not in the repo.
- **`Arsenal`** contains generic numerical helpers (interpolation, Simpson and Gauss quadrature, table inversion, binary search, string parsing). **`Stopwatch.h`** is used for timing.
- **`utilities/*.py`** (numpy/scipy, plus joblib for the 3D one) post-process the C++ output tables:
  - `mapEOS_T_to_e.py` maps a 1D T-table to an e-table.
  - `mapEOS_TmuB_to_enB.py <file> <mode>` handles the 2D case, with mode 0/1/2 = NEoS-B/BS/BQS.
  - `filter_pdg.py <in> <out> [chosen_particles]` rebuilds `EOS/pdg-SMASH.dat` and `EOS/pdg-JAM.dat` from iSS's full tables (`iSS_tables/pdg-{SMASH,JAM}.dat`).
    - It keeps the photon and the light-flavor hadrons, and drops leptons, charm and bottom states, and K_L/K_S. JAM lists K_L and K_S next to K⁰ and K̄⁰, so keeping them would count the neutral kaons twice.
    - In the decays it keeps, it rewrites each K_L/K_S pair as K⁰ K̄⁰. It drops dilepton channels and rescales the other branching ratios to keep their total.
    - Pass iSS's `chosen_particles_*.dat` as the third argument to check that the species match.
    - Using a full table directly is wrong, because the loader includes every entry and treats all non-baryons as bosons.
  - `mapEOS_TmuBmuQ_to_enBnQ.py` does the 3D inversion with Newton's method, falling back to binary search. It writes `NEOS3D.bin` as float32 records.

  These scripts read the grid dimensions and ranges from the table, but they **hard-code the column order** of the C++ output, so update the matching script if you change a driver's output columns. Each e-grid is capped at the largest e the table covers, and every script prints a warning with the number of points that fell outside the table and were set to its boundary.
