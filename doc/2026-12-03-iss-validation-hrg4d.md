# iSS end-to-end check of the generated HRG4D table

**Date:** 2026-12-03
**What:** this repeats the EoS 20 sampling test from iSS's `doc/EoS4D_validation.md` (cases E and F), using the table made by `invertSystemEOS4D` in place of the downloaded HRG4D table.
**Setup:**
- **iSS copy:** iSS was copied to the scratchpad and built there with CMake (Release). `../iSS` was not modified.
- **Table:** grid B from `doc/2026-12-03-eos4d-inversion.md`, built from `pdg-urqmd_v3.3+.dat`:
  - T̃ ∈ [0.06, 0.16] GeV, 41 points
  - μ̃B ∈ [−0.6, 0.6] GeV, 61 points
  - μ̃Q ∈ [−0.1, 0.1] GeV, 21 points
  - μ̃S ∈ [−0.3, 0.3] GeV, 31 points
- **Run:** the cell is `tests/testViscousOneFluidCell3.dat`, with nQ and nS columns appended because EoS 20 text surfaces need them. `music_input` is `tests/music_input_14` with `EOS_to_use 20`. Parameters are `tests/iSS_parameters.dat` with `include_deltaf_shear=0 include_deltaf_bulk=0`, as in case E.
- **Cell values:** e = 0.3005 GeV/fm³ and nB = 0.1 fm⁻³. The table point is T̃ = 0.110 and μ̃B ≈ 0.32 GeV, well inside the grid.

## Result

| Run | T⁰⁰ sampled / surface | nB sampled / surface | nQ sampled / surface | nS sampled |
|---|---|---|---|---|
| EoS 14 (CI test Viscous3, from iSS notes) | 0.3009 / 0.3005 (+0.1%) | 5012 / 5000 (+0.2%) | — | — |
| EoS 20, downloaded table, case E (iSS notes) | 0.2897 / 0.3005 (−3.6%) | 4914 / 5000 (−1.7%) | — | — |
| **EoS 20, generated table, case E** (nQ = 0) | 0.2990 / 0.3005 (**−0.48%**) | 4988.5 ± 1.6 / 5000 (**−0.23%**) | −7.1 ± 2.2 / 0 | −3.0 ± 1.5 |
| EoS 20, downloaded table, case F (iSS notes) | 0.2828 / 0.3005 (−5.9%) | 4796 / 5000 (−4.1%) | 1901 / 2000 (−4.9%) | — |
| **EoS 20, generated table, case F** (nQ = 0.4 nB) | 0.2999 / 0.3005 (**−0.19%**) | 4996.9 ± 1.6 / 5000 (**−0.06%**) | 1999.7 ± 2.2 / 2000 | −0.3 ± 1.5 |

Both runs pass `tests/TestOutputFiles.py`, whose mean |ΔT^{μν}| must be below 1e-3. The δf-free cases in iSS's notes passed this test as well, so passing it does not separate the two tables.

## Interpretation

- **The mismatch is gone.** The generated table reproduces the cell's energy density and charges to within 0.5%. The remaining gap is about what grid B's interpolation error predicts. Direct inversion of the cell gives T = 0.14381 GeV (μB = 0.363, μQ = −0.042, μS = 0.092 GeV) for nQ = 0. A median T error of about 0.13 MeV corresponds to an e error of about 0.6%. Linear interpolation biases e low, which matches the sign of the gap.
- **The cause was the table.** The 3.6–5.9% shortfall with the downloaded table came from the table itself and not from iSS's lookup code. The mapping to the tilde variables and the 4D interpolation are consistent with the generated table, so the last possible cause listed in the iSS notes is ruled out. The downloaded table was most likely made from a different particle list or with a different calculation: at zero density it gives T = 0.1530 GeV, where the UrQMD list needs T = 0.1549 GeV.
- **Spatial diagonal.** T^{xx} sampled is 0.0435 against 0.0417 on the surface. This is expected without δf. The surface value is P + Π, with Π = −0.01 fm⁻⁴ = −0.0020 GeV/fm³, and the sampled ideal gas carries only P = 0.0437 GeV/fm³.
- **Small nQ and nS offsets in case E.** These are about 3σ and 2σ of the statistical error, and below 0.15% of nB. They fit the interpolation error in μQ and μS.

## Not checked

- The δf cases (A–C, F with δf) were not rerun. They need `NEoS4D_{22mom,CE}_deltafCoeff.bin`, which are on the grid of the downloaded table. iSS reads those coefficients with the header of `HRG_t_b.dat`, so a new HRG4D table requires δf coefficient files made on the same grid.
- The SMASH list was not checked; iSS's EoS 20 path supports only UrQMD.
