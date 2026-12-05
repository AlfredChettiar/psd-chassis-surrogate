# Steps 8–9: surrogate models, optimisation and FE check

Run in this order (needs numpy, scipy, scikit-learn, pandas, matplotlib). Copy `../doe/doe_results.csv` and
`../doe/verify_results.csv` into this folder first.

| Script | What it does | Writes |
|---|---|---|
| `surrogate.py` | Fits log10 fatigue life per tube (RH cradle, LH cradle, cross tube 4, minimum over all tubes) with four models: moving least squares (MLS, the paper's model), Gaussian process (GP, Matern 5/2 with a length scale per variable), thin-plate RBF and a quadratic response surface. Scores each one by leave-one-out cross-validation on the 101 DOE runs. Mass is computed exactly as shell area × thickness × density. | `out/loo_metrics.csv`, `out/loo_predictions.csv`, `out/surrogates.json` |
| `figures_step8.py` | Parity plots, model comparison, Sobol sensitivity indices, one-at-a-time effects, mass shares | `out/fig_loo_parity.png`, `fig_model_comparison.png`, `fig_sobol.png`, `fig_oat_effects.png`, `fig_mass_share.png` |
| `optimize.py` | Finds the lightest design whose GP life minus 2σ stays at or above 100 laps for every tube, with gauges in 0.1 mm steps from 1.2 to 3.2 mm (differential evolution, integer variables, 5 seeds). Also sweeps the required life to trace the mass–life front, and writes the designs to re-solve in FE. | `out/optimum.json`, `out/pareto.csv`, `out/verify_matrix.csv` |
| `../doe/run_doe.bat run --matrix verify_matrix.csv` | Re-solves those designs in OptiStruct + fe-safe (runs 201–204) | `../doe/verify_results.csv` |
| `figures_step9.py` | Prediction vs FE table, mass vs life, thickness bars | `out/verification_table.csv`, `out/step9_summary.json`, `out/fig_mass_vs_life.png`, `fig_verification.png`, `fig_thickness_opt.png` |

## Results (29 Nov 2026)

- LOO R² of log10 life: GP 0.997–1.000 (RMSE 0.02–0.06 decades); MLS 0.987–0.997 (RMSE 0.07–0.14 decades). The GP is used for the optimisation.
- Cradle thickness accounts for 97 % of the variance of the minimum life (Sobol total index). Thicker support tubes *shorten* cradle life, because the stiffer supports pull more load into the cradle at the stay junction.
- Optimum: cradle 1.6 mm, all other tubes 1.2 mm. Design-tube mass 5.21 kg vs 7.14 kg baseline (−27 %).
- FE check of the optimum: 221 laps (target 100) against a GP prediction of 203 laps (−8 %). Across the four verified designs the prediction error is −9 % to +13 %, and every FE life is above the GP's 2σ lower bound.

## Limits

- Fatigue is the only constraint. Stiffness, strength under static or crash loads, buckling and the minimum practical gauge for ERW tube and welding are not checked, and six of the seven variables finish on the 1.2 mm lower bound. A real redesign would add those checks before cutting gauge this far.
- Life is gauge-limited: the next step down on the cradle (1.5 mm) does not hold the 2σ bound, so the optimum keeps more margin (221 laps) than the target asks for.
