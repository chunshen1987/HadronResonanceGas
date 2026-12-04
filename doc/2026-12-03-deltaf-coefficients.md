# δf coefficients (Chapman-Enskog and 22 moments) from ThermoCoeff_HIC

**Date:** 2026-12-03
**What:** a review of `../ThermoCoeff_HIC` and a port of its Chapman-Enskog (CE) and 22-moment δf coefficients into this code. Two new drivers write iSS's coefficient tables on the grid of the EoS tables made here, so the separate code and its Python conversion step are no longer needed.

## What ThermoCoeff_HIC computes

For each (T, μB, μS, μQ), `ThermoCoeff::make` sums over species the series Σ_l (∓1)^{l−1} e^{lμ/T} I(l m/T). The terms use the moments J_nq = Σ g/(2π²) ∫ f0(1 ± f0) …, with charge weights {1, B, S, Q, BB, BS, BQ, SS, SQ, QQ}.

- **CE** (`bulk_deltaf_kind` 21 in iSS):
  - ĉ² = J31/J30.
  - η̂ = (4P + Σ Z1shear)/5, with Z1shear = m⁴ K̃₄(x)/3.
  - ζ̂ = Σ [m⁴ K̃(x)/9 − (1/3 − ĉ²) m⁴ K₂(x)/3].
  - K̃(x) = x ∫ tanh χ sinh χ e^{−x cosh χ} dχ and K̃₄ = K₁/x − K₀ + K̃ come from a table (`DataTAB/ThermoTable/func_Ktilde.tab`).
- **22 moments** (`bulk_deltaf_kind` 20):
  - ε_shear = 1/(2 J42).
  - The bulk coefficients are the second column of the inverse of the symmetric 5×5 matrix [[J40, −J41, J30_B, J30_S, J30_Q], [·, 5J42/3, −J31_B, −J31_S, −J31_Q], [·, ·, J20_BB, J20_BS, J20_BQ], [·, ·, ·, J20_SS, J20_SQ], [·, ·, ·, ·, J20_QQ]]:
    - ε_Π,uu = −A⁻¹₀₁
    - ε_Π,tr = −A⁻¹₁₁/3
    - ε_Π,B/S/Q = −A⁻¹₂₁, −A⁻¹₃₁, −A⁻¹₄₁
- **Drivers:**
  - `make_type1` reads `HRGNEOS_BQS-<list>.dat` and writes the two text tables iSS reads from `deltaf_tables/<afterburner>/`.
  - `make_type2` reads `HRG4D/HRG_*_b.dat` and writes text, which `convertToBinary.py` turns into `NEoS4D_*_deltafCoeff.bin`.

Not ported:

- the 14-moment coefficients, which iSS doesn't read;
- the transverse 4×4 matrix, which is computed but never written;
- mass sampling over spectral functions (`mode_mass_sample` = 2); pole masses are used, as in iSS's tables.

### Problems found in ThermoCoeff_HIC

1. **ζ̂ (and slightly η̂) is wrong at low T and large μ.** `ThermoFunction::get_Ktilde` returns 0 whenever the interpolated value is below 1e-16, which happens for x ≳ 33. `get_Ktilde4` returns 0 for x ≥ 100. At large μ the factor e^{lμ/T} makes those terms matter, but they are dropped while the K₂ term they cancel against is kept. Checked against direct quadrature with scipy:

   | T, μB, μQ, μS (GeV) | ζ̂ by quadrature | this code | ThermoCoeff_HIC |
   |---|---|---|---|
   | 0.080, 0.80, −0.05, 0.20 | 5.3820e-3 | 5.3820e-3 | 5.5747e-3 (+3.6%) |
   | 0.016, −0.90, −0.024, 0.18 | 2.9989e-4 | 2.9989e-4 | −2.24e-1 |
   | 0.054, 0.74, −0.030, 0.48 | 2.7921e-3 | 2.7921e-3 | −1.39e-2 |
   | 0.049, −0.82, 0.030, 0.23 | 1.2776e-2 | 1.2776e-2 | 3.09e-1 |

   The last three are nodes of the 4D table. The 4D coefficient files iSS downloads were made this way.
2. **The series is cut short.** Each J sum stops when the relative change falls below 1e-4, or after 20 terms. That costs about 1e-4 in general. Near μ = m for a boson it costs much more: for a kaon at μ = m − 0.01 GeV and T = 0.07 GeV, ζ̂ is 1.7% off after 20 terms.
3. **ħc** is 0.197327053, against 0.19733 here: a 4.5e-5 difference in the GeV/fm³ quantities.
4. Its `pdUrQMD3.3.dat` is not quite our `pdg-urqmd_v3.3+.dat`. It has f₁(1420) and φ(1900), which ours lacks, and ours has φ₃(1850), which it lacks. The a₀/f₀(980) carry different PDG ids. This changes the coefficients by about 1e-3 at T = 0.15 GeV.

## The port

`src/DeltafCoefficients.{h,cpp}` holds `DeltafCoefficientCalculator`, built from `particleList::getHadronSpecies()`. It is const and thread-safe.

- **Bessel terms** use scaled Bessel functions, as `HRGThermo` does: each term is e^{l(μ−m)/T} times a scaled Kₙ. Low T and large μ therefore neither overflow nor underflow.
- **The CE integrals** use S_k(x) = ∫₀^∞ sinh^k χ / cosh χ · e^{−x cosh χ} dχ, with:
  - K̃ = x S₂;
  - (4K₂/x² + K̃₄/3)/5 = x S₆/15, checked to 1e-14. S₆ has a positive integrand, so it avoids K̃₄'s cancellation.

  The table stores G_k = e^x x^{(k+1)/2} S_k, which is smooth and O(1), as a cubic spline in ln x over x ∈ [1e-4, 1e5]. It is built once, using GSL `qagiu` at 1e-12. Above that range the asymptotic form takes over.
- **Series length.** The series runs until e^{l(μ−m)/T} drops below 1e-15 of the first term (cap 1000), so the coefficients are for exact Bose/Fermi statistics. A fermion with |μ| > m gets one term, as in the EoS. A boson with |μ| ≥ m stops the program.
- **The 5×5 system** is solved by Gaussian elimination with pivoting. Eigen isn't needed.

New `particleList` drivers:

- **`writeDeltafCoefficients2D(eosTable, ceFile, mom22File)`** reads a NEoS text table (e nB P T μB μS μQ) and writes:
  - `NEoSBQS_CE_deltafCoeff.dat`: e, nB, ĉ², ζ̂, η̂
  - `NEoSBQS_22mom_deltafCoeff.dat`: e, nB, ε_shear, ε_Π,uu, ε_Π,tr, ε_Π,B, ε_Π,S, ε_Π,Q

  The headers and columns match iSS's files.
- **`writeDeltafCoefficients4D(eosDir, ceFile, mom22File)`** reads `HRG_{t,mub,muq,mus,p}_b.dat` and checks that their headers and sizes agree. It writes float32 records, with no header, in the node order of `HRG_t_b.dat`:
  - `NEoS4D_CE_deltafCoeff.bin`: 3 per node
  - `NEoS4D_22mom_deltafCoeff.bin`: 6 per node

  This is the format of iSS's `EOS_4D::read_dfCoeffs_binary`.

Both drivers are OpenMP-parallel. They also print the largest relative difference between the recomputed P and the table's P, as a check that they read the table correctly:

- 2D tables: 3e-5 (file precision).
- 4D table: 0.97%. The EoS series uses 5 terms, and the worst node sits at the kaon-condensation margin. With 5 terms the difference drops to 8e-6, which confirms the cause.

Run time for the 2D tables of all four lists plus the 1.6M-node 4D table: 34 s wall time on 10 cores.

## Validation

- **Same particle list, same (T, μ), ten points** (ThermoCoeff_HIC built with its tolerance set to 1e-15, ħc = 0.19733, and our UrQMD list):
  - ĉ² and all six 22-moment coefficients agree to the 1e-10 printed. At μ = 0, ε_Π,B/S/Q are zero to 1e-17.
  - η̂ agrees to 2e-6, the error of its K̃₄ table, except 1.5e-4 at (0.08, 0.8, −0.05, 0.2), which is problem 1.
  - ζ̂ agrees to 8e-5, except at (0.10, 0.7, −0.04, 0.18) and (0.08, 0.8, −0.05, 0.2), which differ by 0.2% and 3.5% (problem 1).
- **Against iSS's shipped `deltaf_tables/urqmd/NEoSBQS_*`** (made by ThermoCoeff_HIC from the old EoS tables), on the nB = 0 rows:
  - Below e = 1.4 GeV/fm³ they agree to 5e-5.
  - Above e = 1.47 GeV/fm³ the old tables are flat, because the old EoS tables were clamped at T = 0.19 GeV (`doc/2026-12-03-jam-list-and-table-update.md`). For example, the old ε_shear is 4.97 at every e ≥ 1.47, and the new one falls from 8.0 to 5.6.
  - SMASH differs by about 4e-3 throughout, from the different particle lists.
- **4D file layout:** twelve random nodes recomputed by ThermoCoeff_HIC agree to float precision (1e-8) for ĉ² and the 22-moment coefficients wherever problems 1 and 2 don't apply.
- **iSS, one viscous cell** (`testViscousOneFluidCell3`, Π ≠ 0, UrQMD, 2000 samples). Txx is reconstructed against the expected P + Π:

  | EoS | δf tables | Txx (expected) | nB (expected 5000) |
  |---|---|---|---|
  | 14 | none | 0.04370 (0.04169) | 5010 |
  | 14 | old 22-mom / CE | 0.04175 / 0.04176 | 5012 / 5199 |
  | 14 | new 22-mom / CE | 0.04174 / 0.04174 | 5012 / 5196 |
  | 20 | none | 0.04353 (0.04175) | 4986 |
  | 20 | new 4D 22-mom / CE | 0.04159 / 0.04156 | 4988 / 5170 |

  - The bulk shift in Txx is −0.00196 with EoS 14 and −0.00194 with EoS 20.
  - With EoS 20, T⁰⁰ is also 0.5% low, from the 4D table's interpolation (`doc/2026-12-03-iss-validation-hrg4d.md`), not from δf.
  - The 4% nB excess with CE appears with the old tables too. The CE bulk δf doesn't preserve n.
- **iSS tests:** `RunAutoTestViscous1`–`4` pass with the new 2D tables (SMASH CE and UrQMD 22-moment). Their residuals are the same as with the old tables, within sampling noise.

## Installed in iSS

iSS commit `a01858d` (on `dev`):

- It replaces `deltaf_tables/{urqmd,smash}/NEoSBQS_{CE,22mom}_deltafCoeff.dat` with the new tables.
- It adds `deltaf_tables/jam/`, and `FSSW::NEoSBQSDeltafFolder` reads that folder when `afterburner_type = 3` (before, JAM used the UrQMD files).
- The 8 CI one-cell tests pass. With EOS 14 and bulk δf, the viscous cell reproduces Txx to 0.1% for UrQMD, SMASH and JAM with both kinds.
- With the JAM file removed, a JAM run stops with "Can not found file: …/jam/…", which confirms the folder choice.

## Not done

- The 4D files (20 MB and 39 MB) are downloaded by iSS's `download_NEoS4D_deltafCoeffs.sh`, not tracked. They only fit a regenerated HRG4D table, which also isn't installed in iSS. So the 4D coefficient files with the Ktilde bug remain the ones iSS uses for EOS 20.
