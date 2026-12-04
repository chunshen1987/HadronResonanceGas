# JAM particle list and the regenerated iSS EoS tables

**Date:** 2026-12-03
**What:** this adds `EOS/pdg-JAM.dat`, built from iSS's `iSS_tables/pdg-JAM.dat`. It also regenerates every HRG table in `../iSS/iSS_tables/EOS_tables/` with the inverter drivers (see `doc/2026-12-03-lower-dim-iss-tables.md`), including new JAM versions.

## The JAM list

iSS's `pdg-JAM.dat` has 216 records in the iSS pdg format. It can't be used directly, for three reasons:

- **Leptons.** It contains e± and μ±. The loader would add them to the gas as bosons, because their baryon number is 0.
- **Neutral kaons counted twice.** It lists K_L (130) and K_S (310), both with S = 0, next to K⁰ and K̄⁰ (311, −311). They are mixtures of K⁰ and K̄⁰, so keeping them would double the neutral kaons in the gas. iSS's `chosen_particles_JAM.dat` doesn't include them.
- **Decays into dropped particles.** Some decays produce dropped particles:
  - Dileptons: ρ⁰, ω, η′ and φ, with a total branching ratio below 0.11% per hadron.
  - K_L/K_S pairs: a₀(980), f₀(980), φ, a₂, f₀(1370), a₀(1450), f′₂(1525) and f₀(1710).

`utilities/filter_SMASH_pdg.py` is renamed to `utilities/filter_pdg.py` and now covers both lists:

- It drops K_L and K_S, in addition to the leptons and heavy-flavour states it already dropped.
- In the decays of the hadrons it keeps:
  - each K_L/K_S pair (K_L K_L, K_S K_S or K_L K_S) becomes K⁰ K̄⁰, the state it stands for, and channels that become identical are merged;
  - lepton channels are dropped, and the other branching ratios are rescaled to keep their total.
- Its SMASH output is byte-identical to the committed `EOS/pdg-SMASH.dat`.

```bash
python3 utilities/filter_pdg.py ../iSS/iSS_tables/pdg-JAM.dat EOS/pdg-JAM.dat \
    ../iSS/iSS_tables/chosen_particles_JAM.dat
```

The result has 210 records. With the antibaryons the loader adds, that is 326 species, matching `chosen_particles_JAM.dat`.

Sanity check: at T = 0.15 GeV and μ = 0, e is 0.235, 0.245 and 0.242 GeV/fm³ for UrQMD, SMASH and JAM.

The loader prints 272 `decay:` warnings for the JAM list (434 for SMASH): a parent is listed before one of its daughters. They come from the legacy decay-probability code and don't affect the thermodynamics. This is the known ordering issue noted for SMASH.

## Tables

All tables were generated with the default grids, which are iSS's. Each table reproduces its own (e, n) through the forward calculation to file precision, and the constraints hold: |nS| ≤ 3e-7 fm⁻³ and |nQ − 0.4 nB| ≤ 1.2e-6 fm⁻³.

| File in `iSS_tables/EOS_tables/` | Lists |
|---|---|
| `HRGEOS_PST-<list>.dat` | urqmd_v3.3+, SMASH, s95pv1, **JAM (new)** |
| `HRGNEOS_B-<list>.dat` | urqmd_v3.3+, SMASH, s95pv1, **JAM (new)** |
| `HRGNEOS_BQS-<list>.dat` | urqmd_v3.3+, SMASH, s95pv1, **JAM (new)** |
| `NEOS3D_StrangNeutral-urqmd_v3.3+.bin` | urqmd_v3.3+ (the only one shipped) |

The eight iSS sampling tests pass with the regenerated UrQMD, SMASH and s95pv1 tables (`doc/2026-12-03-lower-dim-iss-tables.md`).

## Limitations

- **iSS used the JAM tables only after a code change.** When the tables were made, `read_FOdata` forced `regulateEOS = 0` for `afterburner_type = 3`, and `read_in_HRG_EOS` fell back to the `s95pv1` files. iSS commit `c12e1ef` (on `dev`) loads the `-JAM` tables and treats JAM like the other afterburners. With EoS 14, the sampled JAM gas reproduces the one-cell fixture's T⁰⁰ to 0.1% and nB to 0.2%.
- **iSS's `.gitignore` hides the new files.** Its `*.DAT` pattern matches `.dat` on the case-insensitive repository, so the new JAM tables need `git add -f`, as the existing tables did. The same holds for `EOS/pdg-JAM.dat` here, because of `*.dat`.
- **The 4D HRG4D table was not installed.** It isn't tracked in iSS, and the 4D δf coefficient files are read on its grid.
