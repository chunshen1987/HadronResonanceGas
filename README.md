HadronResonanceGas
==================

Computes the equation of state of a non-interacting hadron resonance gas.


Build
==================

You need GSL (`gsl-config` on the PATH) and an OpenMP-capable GNU g++.
On macOS, plain `g++` is Apple clang, which has no OpenMP, so install GCC, e.g. with Homebrew.

```bash
cd src
make            # builds src/HadronResonanceGas.e
make install    # also copies the binary to the repository root
```

The makefile picks the newest `g++-N` on the PATH; to use another compiler, run `make CC=<compiler>`.
After you change a header file, run `make distclean` before `make`.


Generating the EoS tables for iSS
==================

The program writes the HRG tables that iSS reads from `iSS_tables/EOS_tables/`.
For each point it solves for T and the chemical potentials that give the
requested energy and charge densities. No intermediate T-grid table or Python
conversion step is needed.

There is no command-line interface. You choose what to compute by editing
`main()` in `src/main.cpp`. Commented example calls are already there.

1. **Pick the particle list.** It must be the one that matches the iSS afterburner:

   | iSS `afterburner_type` | Particle list | Table name suffix |
   |---|---|---|
   | 1 (UrQMD) | `EOS/pdg-urqmd_v3.3+.dat` | `urqmd_v3.3+` |
   | 2 (SMASH) | `EOS/pdg-SMASH.dat` | `SMASH` |
   | 0 (PDG decays) | `EOS/pdg-s95pv1.dat` | `s95pv1` |
   | 3 (JAM) | `EOS/pdg-JAM.dat` | `JAM` |

   `EOS/pdg-SMASH.dat` and `EOS/pdg-JAM.dat` are filtered from iSS's full
   tables with `utilities/filter_pdg.py`, which drops leptons, heavy flavour
   and K_L/K_S (see the script header). iSS (since commit `c12e1ef`) uses
   the JAM tables when `afterburner_type = 3`.

2. **Replace the body of `main()`** with the calls for the tables you want.
   The current `main()` also reads `Latin_HPC_points4D.txt` and exits if that
   file is missing, so remove or comment out that block. For example, for
   UrQMD:

   ```cpp
   int main() {
       particleList hadronList("EOS/pdg-urqmd_v3.3+.dat");
       const std::string tag = "urqmd_v3.3+";

       // EOS_to_use 9/91 (mu = 0): e, P, s, T, cs^2
       hadronList.invertSystemEOS_PST({1e-3, 2.0, 2000},
                                      "HRGEOS_PST-" + tag + ".dat");
       // EOS_to_use 12 (muQ = muS = 0)
       hadronList.invertSystemEOS_NEoS2D(0, {1e-2, 2.0, 200}, 200, 0.8, 0.4,
                                         "HRGNEOS_B-" + tag + ".dat");
       // EOS_to_use 14 (nS = 0, nQ = 0.4 nB)
       hadronList.invertSystemEOS_NEoS2D(2, {1e-2, 2.0, 200}, 200, 0.8, 0.4,
                                         "HRGNEOS_BQS-" + tag + ".dat");
       // (e, nB, nQ) with nS = 0, binary
       hadronList.invertSystemEOS3D_StrangeNeutral(
           {1e-2, 0.6, 60}, 40, 40, 0.8, 0.12,
           "NEOS3D_StrangNeutral-" + tag + ".bin");
       // EOS_to_use 20 (4D), UrQMD only in iSS: writes HRG4D/HRG_*_b.dat
       hadronList.invertSystemEOS4D({0.06, 0.16, 41}, {-0.6, 0.6, 61},
                                    {-0.1, 0.1, 21}, {-0.3, 0.3, 31}, "HRG4D");
       // delta f coefficients on the grids of the tables just written
       hadronList.writeDeltafCoefficients2D("HRGNEOS_BQS-" + tag + ".dat",
           "NEoSBQS_CE_deltafCoeff.dat", "NEoSBQS_22mom_deltafCoeff.dat");
       hadronList.writeDeltafCoefficients4D("HRG4D",
           "NEoS4D_CE_deltafCoeff.bin", "NEoS4D_22mom_deltafCoeff.bin");
       return 0;
   }
   ```

3. **Build and run it from the repository root.** The particle-list paths are
   relative, and the tables are written to the current directory:

   ```bash
   cd src && make && cd .. && ./src/HadronResonanceGas.e
   ```

4. **Copy the tables into iSS:**

   ```bash
   cp HRGEOS_PST-*.dat HRGNEOS_*.dat NEOS3D_StrangNeutral-*.bin \
      ../iSS/iSS_tables/EOS_tables/
   cp -r HRG4D ../iSS/iSS_tables/EOS_tables/
   # urqmd for afterburner_type 1, smash for 2, jam for 3
   cp NEoSBQS_*_deltafCoeff.dat NEoS4D_*_deltafCoeff.bin \
      ../iSS/iSS_tables/deltaf_tables/urqmd/
   ```

Repeat steps 1–4 for each particle list you need.

| Table | iSS use | Grid (defaults) | Run time, 10 cores |
|---|---|---|---|
| `HRGEOS_PST-<tag>.dat` | `EOS_to_use` 9, 91 | 2000 e values in [0.001, 2] GeV/fm³ | < 1 s |
| `HRGNEOS_B-<tag>.dat` | `EOS_to_use` 12 | 200 e values in [0.01, 2] GeV/fm³; at each e, 200 nB values from 0 up to the nB where μB = 0.8 GeV | ~10 s |
| `HRGNEOS_BQS-<tag>.dat` | `EOS_to_use` 14 | same as `HRGNEOS_B` | ~10 s |
| `NEOS3D_StrangNeutral-<tag>.bin` | reader exists in iSS but is not called | 60 e values in [0.01, 0.6] GeV/fm³ × 40 nB values × 40 nQ values; nQ spans μQ = ±0.12 GeV | ~20 s |
| `HRG4D/HRG_{t,p,mub,muq,mus}_b.dat` | `EOS_to_use` 20 | uniform in iSS's T̃, μ̃B, μ̃Q and μ̃S (see below) | ~15 min |
| `NEoSBQS_{CE,22mom}_deltafCoeff.dat` | `EOS_to_use` 14 with `bulk_deltaf_kind` 21 (CE) or 20 (22 moments) | the grid of the `HRGNEOS_BQS` table it reads | ~1 s |
| `NEoS4D_{CE,22mom}_deltafCoeff.bin` | `EOS_to_use` 20 with `bulk_deltaf_kind` 21 or 20 | the grid of the `HRG4D` table it reads | ~30 s |

Notes:

- **Keep iSS's grid sizes.** iSS checks that the 2D tables have 200 nB points
  per e value, that both the e and nB grids are uniform, and that nB starts
  at 0. It also hard-codes the 3D table's 40 × 40 layout. The e range is free.
- **μQ in the 3D table must stay below m_π − 0.01 GeV.** That is where the
  solver stops, to avoid pion condensation.
- **The 4D grid is set in iSS's tilde variables, not in (T, μ).** They are
  T̃ = (12e/(19π²))^{1/4} and μ̃ = M·(nB, nQ, nS)/T̃², with e and n in natural
  units. Accuracy is limited by iSS's linear interpolation: halving every grid
  step cuts the error about fourfold. Parts of the grid that no hadron gas can
  reach (large |n| at small e) get the closest allowed solution, and the
  program reports how many points that affected.
  `doc/2026-12-03-eos4d-inversion.md` covers the format, the accuracy and the
  choice of grid.
- **δf coefficients.** iSS reads the δf coefficient files on the grid of the
  EoS table, so regenerate them whenever you regenerate `HRGNEOS_BQS` or
  `HRG4D`. `writeDeltafCoefficients2D/4D` compute them at the (T, μ) stored
  in those tables. This replaces the separate ThermoCoeff_HIC code; see
  `doc/2026-12-03-deltaf-coefficients.md` for the formulas and the
  comparison. iSS reads the 2D files from `deltaf_tables/urqmd`, `smash` or
  `jam`, by `afterburner_type` (1, 2 or 3; PDG decays use `urqmd`).
- The run time printed at the end ("Program totally finished in …") is CPU
  time summed over all threads, not wall time.


ToDo
==================

.: support partial chemical equilibrium

.: include finite volume effects for individual hadrons
