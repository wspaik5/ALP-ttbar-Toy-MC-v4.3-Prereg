# ALP-ttbar Toy MC v4.3 — Pre-Registration

**A Pre-Specified Background Model for Near/Far Material Categories in a Joint Dielectron Mass Fit in a Simplified LHCb VELO Geometry**

- DOI: [10.5281/zenodo.25652702](https://doi.org/10.5281/zenodo.25652702)
- Follows: v4.2 pre-registration [10.5281/zenodo.25590694](https://doi.org/10.5281/zenodo.25590694); v4.2 post-registration [10.5281/zenodo.25637333](https://doi.org/10.5281/zenodo.25637333)
- Date: 2026-12-27
- Author: Won Shik Paik (Independent Researcher, Auckland, New Zealand)

A toy Monte Carlo study of a displaced 17 MeV ALP → e⁺e⁻ in tt̄, not a detector simulation.

## Question

v4.1b and v4.2 found a near/far category gain after the material-tag cut, but with nearly empty background templates the result depended on a per-bin floor. v4.3 replaces the floor by a background model fixed in advance and asks: without a floor, does the near/far split still lower the expected limit at fine resolution, how much remains at the toy resolution, and does the gain vanish at k = 1.5?

## Notation

| Symbol | Meaning |
|---|---|
| k | v4.2 resolution scale (k = 1 is the toy, σ_z ≈ 1 mm) |
| ε_c | Jeffreys cut efficiency (n_cut,c + ½)/(n_all,c + 1) of category c |
| B_c,b | model background: ε_c × seed-averaged uncut template (no floor) |
| R_cat | UL_joint / UL_single with the model background |
| R′_null | model background split between near and far in proportion to the signal: the information-free reference (should be 1) |

## Design

- k = 0.25, 0.5, 1, 1.5; overlay x = 0 and 100; fit term L0.
- Evaluation seeds 1100–1199, calibration 1200–1249; excluded 50–1049 and the pilot 1300–1313.
- Gates: G0 (672 v4.2 template values reproduced exactly; the run stops otherwise), G1 (structure, every uncut bin filled), G2 (|R′_null − 1| < 0.05 in every cell).
- Paired bootstrap (200 draws, seed 43201) only for (0.25, 100), (0.5, 100), (1, 100), (1, 0), with the model recomputed in each replicate; bootstrap draws are reported only for these four cells.
- Reported: the floor-based ratio of v4.2, a shape G-test, and a variant M2 with the shape from smoothed cut counts.

## Predictions

| ID | Tier | Criterion |
|---|---|---|
| C1 | Core (primary) | bootstrap 95% upper bound of R_cat(k, 100) < 1 for k = 0.25 and 0.5 |
| C2 | Core | R_cat(0.25, 100) < R_cat(1, 100) < R_cat(1.5, 100) |
| C3 | Core | \|1 − R_cat(1.5, x)\| < 0.05 for x = 0 and 100 |
| C4 | Core | bootstrap 95% upper bound of R_cat(1, 100) < 1 |
| S1 | Secondary | bootstrap 95% upper bound of R_cat(1, 0) ≥ 1 |
| S2 | Secondary | \|R_cat(1, 100) − R_cat_floor(1, 100)\| < 0.03 |
| S3 | Secondary | shape G-test p ≥ 0.01 in both categories at (1, 0) and (1, 100) |
| D1 | Diagnostic | UL_joint(released)/UL_joint(cut) > 1 in every cell |

Values and the absolute deviations computed from them are rounded to 10 decimals before comparison; a value exactly on a strict boundary is refuted.

Verdict: C1 refuted → NOT SUPPORTED; C1–C4 confirmed → SUPPORTED; otherwise PARTIAL. A gate failure gives NOT EVALUATED; a core prediction that cannot be evaluated gives INDETERMINATE.

## Exploratory Geant4 closure check (not registered)

`geant4_pilot/` holds an unchanged package run in an independent computing environment (Geant4 11.05, FTFP_BERT): 100,000 photons of 5 GeV at normal incidence on 200 μm silicon give 166 conversions (0.166% ± 0.013%), identical on a repeat with the same seed, against the high-energy expectation (7/9)·t/X₀ = 0.166%. Geant4 reported that one or more data sets were not found; `datasets.txt` lists the data sets that were installed, and whether the missing ones affect this result was not independently verified. The package also contains a kinematic e⁺e⁻ separation calculation that is not a Geant4 simulation result. This check plays no part in any gate, prediction or verdict.

## Future directions

- **Hit-pattern categories:** locate the pair by the first module with hits, so that categories exist at VELO-like resolution.
- **Parallel Geant4 track:** from v4.3 on, each toy ingredient is cross-checked by a small independent Geant4 job. The toy reference value and the job specification are fixed before the run; code, logs and checksums are archived; a disagreement changes the toy only through a later pre-registration. Planned checks: G4-1 conversion probability vs thickness, energy and angle (η = 2, about 15.4°); G4-2 conversion position inside a module; G4-3 multiple scattering and energy loss of e± through silicon layers; G4-4 opening angle and mass of conversion pairs (zero in the toy); G4-5 hit patterns in a VELO-like layer stack.
- **FCC-ee:** open question requiring a dedicated simulation. **Later:** resolution-aware longitudinal term; π⁰ Dalitz pairs; two-dimensional geometry.

## Files

- `run_v43_prereg.py`: runner (`--closure`, `--pilot`, `--smoke`, full run)
- `logic_tests_v43.py` and its output; `v43_prefreeze_closure.json`, `closure_run.log`, `smoke_run.log`
- Pilot: `v43_pilot_results.json`, `v43_pilot_templates.csv`, `v43_pilot_prediction_scorecard.csv`, `pilot_run.log`; superseded first pilot: `v43_pilot0_results_superseded.json`, `pilot0_run_superseded.log`
- `generate_v43_prereg.py` and the pre-registration PDF
- `geant4_pilot/` and `ALP17_Geant4_Pilot.zip` (unchanged, with SHA256SUMS)
- Unchanged and MD5-verified: `run_v42_prereg.py` and its registered outputs, `run_v41b_prereg.py` … `run_v32_prereg.py`, fit-term and geometry modules, reference data, `frozen/`

## Reproduce

```
python run_v43_prereg.py --closure    # G0
python logic_tests_v43.py
python run_v43_prereg.py              # registered run (after publication only)
```

Requires Python 3, NumPy, SciPy, Matplotlib and ReportLab (frozen with Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1).

## License

Code: MIT. Text and figures: CC BY 4.0.
