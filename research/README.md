# Data and methods behind SpinPod RPM

SpinPod RPM evaluates equations for passive spherical particles in a fully filled horizontal vessel after spin-up. Five starter material profiles and three vessel geometries supply the input properties. Each eligible speed in the selected range is evaluated directly. There is no fitted model or training dataset. The Excel workbook and Python implementation are the references for the browser calculator. The Fluent results below provide separate numerical checks.

## Reproduce a decision

The reference implementation requires Python 3.10 or newer and uses the standard library. From the repository root, run

```sh
python research/biologist-tool/optimizer/verify_optimizer.py
```

This exercises 27 checks and regenerates the 19 comparison fixtures beside the script. The Python defaults use the 20 × 10 mm disk. For the app’s opening example, save the JSON below as `tube.json` in your working directory, then run `python research/biologist-tool/optimizer/bounded_optimizer.py --input tube.json`.

```json
{"radius_m": 0.015, "depth_m": 0.100, "target": 0.25, "metric": "particle_surface_rms_mPa"}
```

The other defaults describe a 2 µm particle at 1.08 × water density, 300 seconds, a starting radius of 0.8 times the vessel radius and speeds from 1 to 20 RPM. For the stress objective the minimum is **1 RPM** at **0.213211 mPa**. **20 RPM** comes closest to the target at **0.213214 mPa**. A target of 0.25 mPa is outside this range. Changing the metric to `deterministic_drift_bound_um` gives the lowest ideal displacement bound at **13 RPM** for this sample, vessel and duration.

| Reference | Contents |
|---|---|
| [Released Excel lookup](workbook/Spinpod_Particle_Shear_Lookup.xlsx) | The workbook's *Choose RPM* tab gives its two decision outputs. The *Methods* tab records the scope of the Fluent comparisons. The saved decision-layer report records 44 spreadsheet checks. |
| [Material profiles](biologist-tool/profiles/workbook_profiles.json) and [vessel profiles](biologist-tool/profiles/geometry_profiles.json) | Five provisional materials in water and three vessel geometries. The 20 × 100 mm tube has analytical coverage only. |
| [Optimization specification](biologist-tool/optimizer/optimizer_spec.json) and [reference methods](biologist-tool/optimizer/METHOD.txt) | Definitions of stress, drift and centrifugal acceleration, interval sampling, admissibility, tolerances and ties. Root-mean-square tangential stress is averaged over the sphere surface and a rotation cycle at fixed radius. |
| [Forward sweep](particle_model/particle_lookup_sweep.csv) and [inverse candidates](particle_model/inverse_grid.csv) | Original workbook study with 2,808 forward rows and 1,512 inverse candidates for two vessels, nine diameters and six density ratios. Higher-speed extrapolations and failed admissibility checks carry flags. Source equations and references accompany the [original derivation](particle_model/MODEL_AND_EXCEL_FORMULAS.txt). |
| [Independent drift check](checks/drift-ranking.csv) | 160 comparisons between a conservative displacement bound and ideal trajectories. At 13 RPM in the tube, the 2 µm heavy particle has a bound of 0.37415 µm and a largest ideal trajectory excursion of 0.37324 µm. |

To regenerate the original forward and inverse tables, run `python research/particle_model/particle_lookup.py --skip-trajectories` with NumPy installed. This archival calculator writes outputs beside its script. The browser evaluates the current bounded model for each user input.

## Fluent evidence

| Numerical check | Result and scope |
|---|---|
| [Settling-speed sphere](fluent/particle-sphere/native-sphere-summary.csv) | Three steady mesh/domain variants resolve a 2 µm sphere in water at an imposed slip speed of 0.1741 µm/s. At an outer extent of 128 sphere radii the resolved surface RMS stress is 0.21579 mPa. The unbounded Stokes prediction is 0.21321 mPa. This checks traction at the imposed speed. It leaves the tiny change in predicted stress from 1 to 20 RPM unresolved. |
| [3D tube startup](fluent/tube-startup/endpoint_comparison.csv) | Six observations across 1, 10 and 20 RPM at 0.25 and 0.50 seconds. Ambient RMS fluid stress at the end of the 0.25 s ramp is 0.655, 6.549 and 13.103 mPa. The 10 RPM source is the archived run. This stress measures deformation in the water during startup. |
| [20 RPM tube history](fluent/tube-20rpm/sampled_fields.csv) and [run audit](fluent/tube-20rpm/run_summary.json) | A 2,880-cell axisymmetric-with-swirl calculation reached 300 seconds. It crossed the 1% spin-up threshold between 40 and 50 s. All 525 steps through 180 s passed the initial criteria. Revised late-stage criteria held through 245.0 s. The last saved passing field is at 240 s. The remaining interval is marked diagnostic. The CSV contains 27 saved observations with an evidence status on each row. |
| [Time-step trial](fluent/tube-20rpm/late_timestep_comparison.csv) and [strain export check](fluent/tube-20rpm/native-strain-check.csv) | The time-step table identifies rejected trials. Independent integration of Fluent's exported cell strains reproduced its reported stress. Differentiating the saved velocities gave a different near-zero residual. A physical late-time stress level still needs measurement. |

These comparisons support a particle stress scale and an approximate startup time under the specified conditions. Bench measurements are still needed for settling speed, particle trajectories, fluid deformation in the camera planes and biological response. Brownian motion contributes a separate estimate of displacement. Motility, wall interactions and apparatus imperfections are outside the three analytical objectives.

[File provenance and SHA-256 hashes](manifest.json) identify each source by its project-relative location. The startup CSV retains the original numerical columns and uses project-relative run identifiers. The archive contains the released workbook and portable numerical data; the original solver case folders referenced by those identifiers are stored separately.
