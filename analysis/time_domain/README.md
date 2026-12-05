# Time-domain check of the PSD (Dirlik) fatigue lives

The frequency-domain files (DOE decks, FRF punches, .psd matrix, fe-safe PSD runs) are untouched. The time-domain
model is the same deck: same mesh, boundary conditions (SPC 2456 front / 246 rear), large masses, DAREA, CBUSH
suspension, EIGRL and material damping (GE 0.2 tubes / 0.04 weld). The bulk data was diffed line by line against
`../1/frame_all_11_psd5.fem`: the only differences are the load cards (TLOAD1/TABLED1 instead of RLOAD1), TSTEP and
PARAM,W4. The 13 mode frequencies are identical. The input is the raw 4-channel signal, 90 s = 1 repeat = 4 laps.

## Pipeline (main route)

| Step | Script | What it does |
|---|---|---|
| 1 | `make_transient.py ge`, `run_transient_GE.bat` | OptiStruct modal transient. A transient solution cannot use complex (hysteretic) damping, so OptiStruct converts GE into equivalent viscous damping at the frequency PARAM,W4. W4 = 2π·24.08 rad/s puts the exact match on the 24 Hz mode, the only damping-sensitive resonance at the hot spot. No modal damping is added. |
| 2 | `modal_histories.py baseline:GE optimum:GE` | Modal coordinates to fe-safe load histories plus an LDF. Content below 0.5 Hz is removed (cubic detrend, mirror, FFT). That is the same lower limit as the frequency-domain run (FREQ1 starts at 0.5 Hz). It is needed because the two near-rigid wheel-mass modes (0.001 and 0.01 Hz) drift in any time integration (|q| ~1e6), which would add a spurious ~10,000 MPa static stress. Nothing inside 0.5–100 Hz is changed. |
| 3 | `td_fesafe/td_fesafe.py` (`run_td.bat`) | fe-safe batch, whole model: modal stresses × q_i(t), critical-plane rainflow, Miner. `NormalStress` uses the same S-N curve as the PSD run; `NormalStrain` + Morrow is strain-life. |
| 4 | `compare_td.py` | Table and figures in `figures/`. |

Extra checks (not the main route): `frf_fine/` (PSD rerun with 0.02 Hz FRF steps; time histories synthesised from the PSD run's own FRFs) and the first transient with 10 % modal damping (superseded; its decks and results are in `_to_delete/`, but `baseline_fesafe/` is still used to recover the hot-spot modal stresses for the figures).

## Results (minimum life, laps; target 100)

| Design | Frequency domain, PSD + Dirlik (DOE) | Frequency domain, 0.02 Hz FRF | Time domain, transient + rainflow, S-N | Time domain, strain-life |
|---|---|---|---|---|
| Baseline | 380 | 433 | 793 | 13,102 |
| Optimum  | 221 | 246 | 427 | 7,446 |

The hot spot is element 16145 (RH cradle at the support-stay joint) in all S-N cases.

## Why the two differ by about 2x

1. **Stress:** at the hot spot the frequency-domain stress RMS is 212 MPa and the time-domain RMS is 200 MPa, 6 % apart (`fig_hotspot_spectrum.png`). The spectra overlap from 1 to 25 Hz. The two small differences:
   - At 0.5–1 Hz the PSD bin at the 0.5 Hz band edge holds a little more energy than the time signal, where the response weighting is steep (∝ 1/f⁴).
   - Above 30 Hz the time domain has lower response, because viscous damping converted at 24 Hz overdamps the higher modes. Hysteretic damping has no exact time-domain equivalent, so this cannot be matched at every frequency at once.
2. **Fatigue amplifies stress:** the S-N slope is 1/b = 11.5, so 6 % more stress gives (1.06)^11.5 ≈ 2× shorter life.
3. **Counting method:** Dirlik and rainflow agree. Dirlik applied to the time-domain stress itself gives 218 repeats, against 246 from rainflow. Applied with the 212 MPa frequency-domain RMS, it gives 110 repeats, which reproduces fe-safe's 95–108.

So the PSD route is about 2× conservative on life because its stress is about 6 % higher. Making the two match exactly would mean tuning damping or inputs, which we don't do.

## Why the time domain ran faster here

- Both routes share the expensive step, the eigen-solution (~15 s). The modal transient then integrates only 13 modal equations over 184k steps, which takes seconds.
- Only modal coordinates are written. fe-safe superposes 13 datasets × 46,080 points and gates out small reversals, so the whole model took 12–21 s on 12 cores.
- fe-safe PSD cost grows with the number of FRF frequencies: per item it works through a 4×4 cross-spectral product per frequency and plane. That took 75 s with about 250 frequencies and 24 min with 5,000.
- The time domain becomes the slow route when signals are long (hours of proving-ground data with many channels and events), when the solve is a direct or nonlinear transient, or when full stress histories are stored. Its cost grows with signal length; the PSD cost does not. Here the signal is 90 s with 4 channels.

## Other notes

- Strain-life gives about 17× longer lives than S-N, because fe-safe's S-N curve for this material is only the elastic line of the strain-life curve.
- At the hot spot about 180 of 200 MPa RMS comes from modes 3–4. That is the quasi-static load through the suspension, because the frame is held in pitch at the front wheel node (RY fixed, as in the original model; see `../bc_check`). The constraint is kept by decision and noted as a limitation.
