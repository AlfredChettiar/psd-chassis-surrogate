# Phase 3–4: synthetic 4-lap pave signal

Regenerate with `python pave_signal.py` (numpy, scipy, matplotlib). It is seeded, so the output repeats exactly.

## Spec and result

| Requirement | Result |
| --- | --- |
| RMS 3 g | Vertical channels 3.00 g overall (3.19 g on rough sections, 0.21 g in turns). Longitudinal 1.50 g (assumed 50 % of vertical). |
| 4 laps, rough then smooth turn | 4 × (20 s rough + 2.5 s smooth) = 90 s |
| Smooth ≤ 10–15 % of rough | 2.5 / 20 = 12.5 % |
| 4 channels for the 4 subcases | front_vertical, front_horizontal, rear_vertical, rear_horizontal |
| Front/rear phase | Rear = same road delayed by wheelbase / speed = 1.4 m / 30 km/h = 168 ms (recovered exactly from the signal) |
| Sample rate, band | 512 Hz, 0.5–100 Hz |
| Gaussian, as Dirlik assumes | Kurtosis 3.02–3.07 and skewness ≈ 0 on the rough sections |

## How it is built

1. **Road profile:** ISO 8608 displacement PSD, class E for pave and class A for the smooth turns, cosine-blended over 0.25 s. A narrow-band cobble-joint component (0.15 m block pitch, about 55 Hz at 30 km/h) and a tyre contact-patch envelopment filter are added.
2. **Spindle acceleration:** 2-DOF quarter car per axle (front and rear masses, spring/damper and tyre rates in the script), which gives the wheel-hop peak near 15 Hz.
3. **Longitudinal:** partially coherent with vertical (ρ = 0.6), shaped by the same dynamics. This channel is an approximation.
4. Each channel is scaled to its target overall RMS.

## Files (`out/`)

| File | Use |
| --- | --- |
| `pave_4laps_4ch.csv` | time + 4 channels in g |
| `ch1…ch4_*.txt` | single-column channels for fe-safe import (512 Hz) |
| `psdm_rough_block.csv` | 4×4 PSD matrix, rough sections (Welch, Hann, 2048 pts, 50 %, Δf 0.25 Hz). Auto-PSDs in g²/Hz, cross-PSDs re/im. |
| `psdm_smooth_block.csv` | same, for the smooth turns (512 pts, Δf 1 Hz, because the sections are short) |
| `psdm_whole_4laps.csv` | whole-signal PSD matrix, for comparison only |
| `signal_summary.json` | all statistics |
| `time_history.png`, `psd_coherence_phase.png` | plots |
