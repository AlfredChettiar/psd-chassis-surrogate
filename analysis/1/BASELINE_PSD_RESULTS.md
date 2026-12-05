# Baseline PSD fatigue (fe-safe 2020, Dirlik) — 28 Nov 2026

**Result:** minimum life **95.1 repeats = 380 laps** (1 repeat = 4 laps = 80 s of rough pave),
at element 16145 (rh_cradle_tube, surface 2), against a 100-lap target (25 repeats): **3.8x margin**.
Largest damage 1.052E-2 per repeat. Run time 1 min 10 s.

## Minimum life per tube group

| PID | Tube | DOE variable | Min life (repeats) | Laps | Element |
|---|---|---|---|---|---|
| 2 | rh_cradle_tube | P1 (coupled 2+4) | 95.1 | 380 | 16145 (x=892, y=123, z=499) |
| 4 | lh_cradle_tube | P1 (coupled 2+4) | 147 | 588 | 33036 (x=892, y=-124, z=498) |
| 9 | cradle_cross_tube_4 | P6 | 50,886 | 203,544 | 48173 |
| 14 | weld | fixed | 280,931 | 1.1E6 | 64806 |
| 11 | cradle_end_cross_3 | P7 | 595,936 | 2.4E6 | 48969 |
| 1, 3, 5, 6, 7, 8, 10 | headstock, supports, spine, cross 1/2, support 5 | fixed / P2-P5 | >= 1E7 (cut-off) | — | — |

Hotspots: rear upright of the cradle loop where the rear support stay joins (z ~ 499 mm), and just below the
swingarm pivot (z ~ 389 mm); RH and LH mirror each other. Full worst-100 list in jobs/job_01/fe-results/*.log.

## Files that make this run (keep for the DOE loop)

| File | What it is |
|---|---|
| frame_all_11_psd5.fem | OptiStruct deck: large-mass method (CONM2 1.0E5 t at 62872/62873, DAREA forces 9.81E8 N = 1 g), SPC 2456 front / 246 rear, MFREQ 0.5-100 Hz (FREQ1 0.5 Hz steps + FREQ4), EIGRL to 200 Hz, RESVEC = NO, SDISPLACEMENT(PUNCH) in subcases 1-4, modal STRESS(OP2) in subcase 5 |
| psd_inputs5/frame_all_11_psd5_{1..4}.pch | generalized displacements split per load channel (fe-safe needs one file per channel, name ending _<channel>.pch) |
| psd_inputs5/rough_pave_4ch.psd | 4x4 PSD matrix in fe-safe's own .psd layout, exposure 80 s, cross terms in fe-safe phase convention |
| baseline_psd_dirlik.stlx | fe-safe analysis definition (groups, ERW1_ALLOY, Dirlik, critical plane normal, exports) |
| jobs/job_01/fe-results/frame_all_11_psd5Results.op2 | life/damage contours for HyperView |

## Why the deck changed from frame_all_11.fem
fe-safe's PSD route combines modal stresses (modes subcase) with generalized displacements (FRF subcases);
both must use the same modal basis. With SPCD enforced motion OptiStruct adds residual vectors to the FRF
basis (17 vectors) that the modes subcase does not have (9 or 13), and fe-safe refuses the mismatch. The
large-mass method removes residual vectors: both bases are 13 eigenmodes (2 rigid, 2 big-mass modes at
0.001/0.01 Hz, and the same 9 elastic modes as the original model, 24.08-174.2 Hz).

## Still as in the original deck (affects absolute life; keep fixed for the DOE or change before it)
- MAT1 13 (all tubes) GE = 0.2, ~10 % critical damping.
- No CONM2 payload masses (engine, rider, pillion, top box).
