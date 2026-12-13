# Motorcycle frame weight optimization with PSD-based durability

**Spectral (PSD) fatigue, a 101-run DOE, Gaussian-process surrogates and an FE-verified optimum, rebuilt end to end on an open, generic frame.**

This repository is an open rebuild of the workflow published in SAE Technical Paper 2026-28-0207, *A Surrogate Modeling Approach for the Weight Optimization of a Two Wheeler Chassis with PSD Based Durability Validation* (Chettiar, Vinothkumar, Deepak, Praveen; SAE APAC 2026). [doi:10.4271/2026-28-0207](https://doi.org/10.4271/2026-28-0207)

The rebuild uses a generic double-cradle frame generated from scratch and a synthetic road load. It contains no production geometry, measured data or employer data, so its numbers differ from the paper's (see [Paper vs. this rebuild](#paper-vs-this-rebuild)).

![Frame model, design variables and fatigue life before and after optimization](portfolio/fig1_model_life.png)

## Results

| | Baseline | Optimum |
|---|---|---|
| Design-tube wall thickness | all 2.0 mm | cradle 1.6 mm, other six groups 1.2 mm |
| Design-tube mass | 7.14 kg | **5.21 kg (−27 %)** |
| Minimum fatigue life, PSD + Dirlik in fe-safe | 380 laps | **221 laps** (target 100) |
| Hot spot | RH cradle tube at the support-stay joint | same location |

- A Gaussian-process surrogate predicts frame fatigue life with a leave-one-out R² of 0.997 on 101 FE runs (RMSE 0.06 decades of life, a typical error factor of 1.16).
- The optimum and three heavier designs from the mass–life front were re-solved in FE. Predictions are within −9 % to +13 % of FE, and every FE life is above the surrogate's 2σ lower bound.
- Cradle-tube thickness explains 97 % of the variance in frame life (Sobol total index). Thicker support tubes *shorten* cradle life, because they pull load into the cradle at the stay joint.

## Workflow

| Step | What | Where |
|---|---|---|
| 1. Geometry | Generic double-cradle frame written as exact NURBS tube mid-surfaces (IGES), seven tube groups as design variables | [`cad/`](cad/) |
| 2. Road load | Synthetic 4-channel axle acceleration: ISO 8608 class E rough pave with smooth turns, quarter-car model, 4 laps = 90 s, 3.00 g RMS vertical | [`signals/`](signals/) |
| 3. PSD fatigue baseline | OptiStruct modal FRF (large-mass base excitation, 13 modes to 200 Hz), 4 × 4 PSD matrix, fe-safe Dirlik + Miner | [`procedures/`](procedures/), [`analysis/1/`](analysis/1/BASELINE_PSD_RESULTS.md) |
| 4. DOE | 100 maximin Latin-hypercube designs + baseline, thickness 1.2–3.2 mm in 0.1 mm gauges, batch OptiStruct + fe-safe | [`analysis/doe/`](analysis/doe/) |
| 5. Surrogates and optimization | MLS, quadratic RSM, thin-plate RBF and GP compared by leave-one-out; differential evolution on the GP with a mean − 2σ life constraint; FE re-check | [`analysis/surrogate/`](analysis/surrogate/) |
| 6. Time-domain check | Modal transient + rainflow in fe-safe, to check the PSD lives | [`analysis/time_domain/`](analysis/time_domain/) |
| 7. Figures | Report figures below | [`portfolio/`](portfolio/) |

### Design variables

| Variable | Tube group | Baseline (mm) | Optimum (mm) |
|---|---|---|---|
| P1 | Cradle tubes, RH + LH | 2.0 | 1.6 |
| P2 | Cradle support tubes, RH + LH | 2.0 | 1.2 |
| P3 | Spine tube | 2.0 | 1.2 |
| P4 | Cross tube 1 | 2.0 | 1.2 |
| P5 | Cross tube 2 | 2.0 | 1.2 |
| P6 | Cross tube 4 | 2.0 | 1.2 |
| P7 | End cross tube 3 | 2.0 | 1.2 |

Mass is computed exactly as shell area × thickness × density (7850 kg/m³), so it needs no surrogate.

## Road load and PSD

![Axle acceleration and its PSD](portfolio/fig3_signal_psd.png)

The front vertical PSD peaks at 16 Hz (wheel hop) and 51 Hz (cobble joints at 30 km/h over 0.15 m blocks). The 4 × 4 PSD matrix (auto- and cross-spectra) is estimated from the rough sections and stands for 80 s of rough pave, one repeat of four laps.

## Surrogate accuracy and FE verification

![Surrogate accuracy and FE verification](portfolio/fig2_surrogate.png)

| Model | Frame-minimum life, LOO R² |
|---|---|
| Moving least squares (the paper's method) | 0.987 |
| Quadratic response surface | 0.985 |
| Radial basis functions | 0.988 |
| **Gaussian process** | **0.997** |

| Design | Mass (kg) | GP prediction (laps) | 2σ lower bound (laps) | FE life (laps) | Error |
|---|---|---|---|---|---|
| Cradle 1.6, others 1.2 (optimum) | 5.21 | 203 | 172 | 221 | −8 % |
| Cradle 1.8, cross 4 1.5, others 1.2 | 5.71 | 528 | 446 | 574 | −8 % |
| Cradle 2.4, cross 4 1.3, others 1.2 | 7.07 | 3,739 | 2,756 | 4,098 | −9 % |
| Cradle 2.8, cross 4 1.8, others 1.2 | 8.05 | 11,998 | 10,434 | 10,600 | +13 % |

## Sensitivity and the mass–life trade-off

![Sobol indices, one-at-a-time effects and mass vs. life](portfolio/fig5_insight.png)

## Time-domain cross-check

The PSD lives were checked with an OptiStruct modal transient and rainflow counting in fe-safe on the same model and signal:

| Design | PSD + Dirlik (S-N) | Time domain, rainflow (S-N) | Time domain, strain-life |
|---|---|---|---|
| Baseline | 380 laps | 793 laps | 13,102 laps |
| Optimum | 221 laps | 427 laps | 7,446 laps |

The PSD route is about 2× conservative on life because its hot-spot stress RMS is about 6 % higher (212 vs. 200 MPa), and the S-N slope (1/b = 11.5) turns that into a factor of 2 in life. Details in [`analysis/time_domain/README.md`](analysis/time_domain/README.md).

![Hot-spot strain history, rainflow and damage](portfolio/fig4_strain_rainflow.png)

A separate Python strain-life calculation on the optimum's hot-spot strain history ([`portfolio/strainlife.py`](portfolio/strainlife.py): rainflow, Neuber + Masing, Morrow, Miner) gives 10,648 laps. It uses a different cycle-counting and notch route from fe-safe's whole-model run (7,446 laps), so the two strain-life figures are not expected to agree exactly.

## Paper vs. this rebuild

| | SAE 2026-28-0207 | This rebuild |
|---|---|---|
| Frame | Production two-wheeler chassis | Generic double-cradle frame, generated in [`cad/`](cad/) |
| Road load | Measured | Synthetic ISO 8608 road + quarter car |
| Surrogate | Moving least squares, cross-validated R² > 0.90 | Four models compared; GP chosen, LOO R² 0.997 |
| Baseline life | ~247 laps | 380 laps |
| Optimum | 10 % frame mass reduction, 108 laps in FE | 27 % design-tube mass reduction, 221 laps in FE |

## Limitations

- **Fatigue is the only constraint.** Six of seven gauges finish on the 1.2 mm lower bound. Stiffness, static and abuse strength, buckling, crash and minimum practical gauge for ERW tube and welding are not checked.
- **Boundary conditions:** the front axle point is held in pitch, as in the original model. Most of the hot-spot stress is then the quasi-static load path through the suspension (see [`analysis/bc_check/`](analysis/bc_check/)).
- **Inputs are synthetic** and the material fatigue parameters are estimated from UTS (Seeger uniform material law), not measured.
- **Mass figures cover the seven design-tube groups only**, not the whole frame.

## What is in this repository

Source code, procedures, plots and images. The solver decks and results (about 22 GB of OptiStruct and fe-safe files), the generated signal and DOE data files, CAD exports and HyperMesh models are not included, so the scripts document the workflow but will not run without regenerating that data. `cad/frame_generator.py` and `signals/pave_signal.py` regenerate their own outputs; the analysis steps need OptiStruct and fe-safe. The figure scripts in `portfolio/` read the regenerated data from paths inside this repository.

Tools: Python (NumPy, SciPy, pandas, scikit-learn, Matplotlib), Altair HyperMesh and OptiStruct, Dassault fe-safe.

## License

Code and documentation: [MIT](LICENSE).
