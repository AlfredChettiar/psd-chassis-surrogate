# Procedure 02: baseline PSD (frequency-domain) fatigue in fe-safe

**Inputs:** the OptiStruct modal FRF run in `analysis/1` and the signal in `signals/out/`.
**Output:** fatigue life in laps for every tube group. This baseline sets the DOE reference.

I can't open fe-safe from here, so menu names below are generic. Use the equivalent in your version.

---

## 0. Fix the deck before the baseline run (the DOE reuses it)

| Item | Now in `frame_all_11.fem` | Change to | Why |
| --- | --- | --- | --- |
| Response frequencies | `FREQ1` 1–51 Hz, `FREQ4` up to 50 Hz | `FREQ1,6,1.0,1.0,99` (1–100 Hz) and `FREQ4,6,1.0,100.0,0.05,5` | The input PSD carries energy to 100 Hz, including the cobble hump near 55 Hz. Modes at 64, 81 and 93 Hz are currently outside the FRF. |
| Modes | `EIGRL` 0–100 Hz (7 modes) | `EIGRL,5,,200.0` | Keep modes to about 2× the top excitation frequency, to limit modal truncation. |
| Load table | `TABLED1` 1–50 Hz | extend to 1–100 Hz at 1.0 | Covers the new range explicitly. |
| Damping | `MAT1 13` GE = 0.2 (≈10 % critical) on all tubes | GE = 0.04 (≈2 %), or `SDAMP` + `TABDMP1` 2 % critical, and keep it fixed for every DOE run | Resonant stress scales with 1/ζ. 10 % will under-predict damage strongly. |
| Non-structural mass | none (13.2 kg model, no CONM2) | Add CONM2 + RBE3 per `cad/out/lumped_masses.csv`: engine, rider, pillion, top box, tank, battery | Under base acceleration, frame stress comes from the inertia it carries. Without the ~235 kg of payload the loaded worst case isn't represented. |
| Stress output | `STRESS(OP2)=YES` | Same, but make sure the form is real/imaginary, and keep shell top and bottom fibres | fe-safe needs the complex FRF stress per subcase per frequency. |

Re-run and check the first modes again: with the masses added they will drop well below 24 Hz. Sending me the `.out` mode table is enough for me to check it.

## 1. Load cases: what the four subcases mean

| Subcase | Label | Input | Signal channel file |
| --- | --- | --- | --- |
| 1 | front_vertical | SPCD 1 g, node 62872 DOF 3 | `ch1_front_vertical.txt` |
| 2 | front_horizontal | SPCD 1 g, node 62872 DOF 1 | `ch2_front_horizontal.txt` |
| 3 | rear_vertical | SPCD 1 g, node 62873 DOF 3 | `ch3_rear_vertical.txt` |
| 4 | rear_horizontal | SPCD 1 g, node 62873 DOF 1 | `ch4_rear_horizontal.txt` |

Each subcase is a transfer function: stress per 1 g at the spindle. The signal is in g, so every scale factor in fe-safe is **1.0**.

## 2. Open the model in fe-safe

1. Open the FE model: select `frame_all_11.op2`.
2. In the pre-scan, read **stresses** for **all 4 subcases and all frequency steps**, real and imaginary parts. Include shell top and bottom surfaces.
3. Check the loaded datasets: 4 subcases × N frequencies, complex. Confirm the frequency list runs to 100 Hz after the deck fix.

## 3. Element groups (by element ID, see 6.1)

The element-ID ranges in the Word file match the property IDs, with one exception: `lh_cradle_tube` must end at **35118**, because elements 35119–35188 are PID 5 (`cradle_lh_support_tube`). The corrected table is in 6.1. DOE variables: P1 = PID 2+4 (coupled), P2 = PID 3+5 (coupled), P3 = 6, P4 = 7, P5 = 8, P6 = 9, P7 = 11. Fixed: 1 (headstock, 5 mm), 10, 14 (weld). That's 7 design variables, the same count as the paper.

## 4. Material: `erw1_alloy`

Create a new material in the database. Use *approximate from UTS* (Seeger / Uniform Material Law for steels) with UTS = 900 MPa and E = 210 000 MPa. Then set yield = 600 MPa and elongation = 30 %. Check that the generated constants match:

| Parameter | Value (Uniform Material Law, steel) |
| --- | --- |
| E | 210 000 MPa |
| σ′f (fatigue strength coeff.) | 1.5 × UTS = 1350 MPa |
| b | −0.087 |
| ε′f (fatigue ductility coeff.) | 0.59 ψ = 0.495, with ψ = 1.375 − 125·UTS/E = 0.839 |
| c | −0.58 |
| K′ / n′ (cyclic) | 1485 MPa / 0.15 |
| Endurance (2N = 10⁶) | ≈ 406 MPa stress amplitude |

If your version computes PSD damage with a stress-life curve, it derives one from these constants. Note which option it used: we keep the same option for every DOE run.

## 5. Loading: the PSD block

### 5.1 What fe-safe combines

For every node and shell surface, fe-safe builds the response stress PSD from the unit-load transfer functions and the input PSD matrix:

```latex
G_{\sigma\sigma}(f) = H(f)^{*}\,S_{aa}(f)\,H(f)^{T}
```

- H(f) holds the stress per 1 g for each of the 4 subcases.
- S_aa(f) is the 4 × 4 input matrix: 4 auto-PSDs on the diagonal, cross-PSDs off it.

fe-safe's PSD route opens the model through its PSD-specific dialog: a source FE model with the modal results, plus the file(s) providing modal participation factors (MPF) from the unit-load harmonic run. Check what your dialog accepted:

- **It took `frame_all_11.op2` as is** (complex stress per frequency per subcase): carry on.
- **It asks for modal results + MPF:** add to the deck (a) a normal-modes subcase with `STRESS(OP2)` output, which gives the modal stresses, and (b) `SDISPLACEMENT(OP2) = ALL` in the 4 MFREQ subcases, which gives the modal participation per frequency. Re-solve, and give fe-safe the eigen stresses as the source and the SDISP results as the MPF files.

### 5.2 One block is enough: rough pave, 80 s per repeat

| Block | √area of the vertical PSD | Time per repeat | Damage relative to rough |
| --- | --- | --- | --- |
| Rough pave | 3.16 g | 80 s | 1 |
| Smooth turns | 0.21 g | 10 s | ≈ (0.21 / 3.16)^11.5 × 10/80 ≈ 3 × 10⁻¹⁵ |

In high-cycle fatigue, damage scales roughly with RMS^(1/|b|) = RMS^11.5, so the turns add nothing measurable. Run only the rough block; the smooth block is optional, to show it in the report.

Don't use `psdm_whole_4laps.csv` for the baseline. Averaging the turns into the PSD lowers the RMS from 3.16 to 3.02 g, and the predicted damage drops by about half (0.95^11.5 × 90/80 ≈ 0.6).

### 5.3 The input PSD files

Use `signals/out/fesafe_psd/`. All files are ASCII, frequency in Hz in column 1, 0.5–100 Hz at Δf = 0.25 Hz.

| Matrix term | File | Columns |
| --- | --- | --- |
| S11 front_vertical | `rough_ch1_front_vertical_PSD.txt` | f, g²/Hz |
| S22 front_horizontal | `rough_ch2_front_horizontal_PSD.txt` | f, g²/Hz |
| S33 rear_vertical | `rough_ch3_rear_vertical_PSD.txt` | f, g²/Hz |
| S44 rear_horizontal | `rough_ch4_rear_horizontal_PSD.txt` | f, g²/Hz |
| S12 … S34 (6 cross terms) | `rough_csd_chIJ_*.txt` | f, real, imag, magnitude, phase (deg) |

Use whichever form your dialog asks for (real/imag or magnitude/phase). The lower triangle is the complex conjugate of the upper triangle (S21 = S12*), so only the 6 upper terms are given.

**Phase convention check.** The files use S_ij = E[X_i* X_j], so a delayed rear channel has negative phase: S13 phase = −360° × f × 0.168 s. That is −60.5° at 1 Hz, −121° at 2 Hz. If fe-safe defines the cross-PSD the other way (X_i X_j*), flip the sign of every imaginary part (or phase) before entering it. A sign error turns the wheelbase delay into a lead, and the pitch/bounce stress split comes out wrong.

**If your version only accepts uncorrelated inputs** (diagonal only), don't use that as the baseline. Front and rear vertical are about 0.98 coherent. Tell me, and I'll compute the full-matrix result in Python from the same op2.

**Optional cross-check (the paper's TIME2PSD step).** In fe-safe's signal-processing tools, build the PSD of `ch1_front_vertical.txt` from one rough section (0.25–19.75 s): 512 Hz, Hann window, 2048 points, 50 % overlap. It should overlay `rough_ch1…PSD.txt` (noisier, because it's one section instead of four), with √area ≈ 3.2 g.

### 5.4 Assigning the channels

| PSD input | Scales FE dataset | Scale factor |
| --- | --- | --- |
| 1 | Subcase 1 front_vertical | 1.0 |
| 2 | Subcase 2 front_horizontal | 1.0 |
| 3 | Subcase 3 rear_vertical | 1.0 |
| 4 | Subcase 4 rear_horizontal | 1.0 |

The factor is 1.0 because the FE unit load is SPCD = 9810 mm/s² = 1 g and the PSDs are in g²/Hz. (Had the unit load been 1 mm/s², the factor would be 9810 on amplitude, or 9810² on a PSD.)

### 5.5 Exposure and frequency range

- **Length per repeat = 80 s.** fe-safe then reports lives in repeats, and 1 repeat = 4 laps. **Target 100 laps = 25 repeats.**
- Frequency integration limits: 0.5–100 Hz.
- FRF resolution: the deck has `FREQ1` at 10 Hz steps plus 3 points per mode (`FREQ4`). The input PSD changes a lot within 10 Hz, and fe-safe interpolates H(f) between solved points. For the baseline, use `FREQ1,6,1.0,1.0,99` (1 Hz steps). The op2 grows about 3×, so for the DOE runs limit stress output to a `SET` of the tube elements.

## 6. Analysis settings

### 6.1 Groups and material

- Groups by element ID (corrected ranges):

| Group | Element IDs | PID |
| --- | --- | --- |
| rh_cradle_tube | 1–16283 | 2 |
| cradle_rh_support_tube | 16284–18805 | 3 |
| lh_cradle_tube | **18806–35118** (35119–35188 belong to the LH support tube) | 4 |
| cradle_lh_support_tube | 35119–37651 | 5 |
| spine_tube | 37652–44651 | 6 |
| cradle_cross_tube_1 | 44652–45556 | 7 |
| cradle_cross_tube_2 | 45557–47163 | 8 |
| cradle_cross_tube_4 | 47164–48890 | 9 |
| cradle_cross_tube_3 (end cross) | 48891–51041 | 11 |

- Assign `erw1_alloy` to every tube group. The weld shells (PID 14) use MAT 12 in the deck. Either give them `erw1_alloy` too, or exclude them and say so in the report; don't mix the two between runs.
- Surface finish / Kt = 1.0 (polished) for all groups, recorded as an assumption. A welded-detail S-N class is out of scope (as in the paper).

### 6.2 PSD algorithm options

| Setting | Choose | Why |
| --- | --- | --- |
| PSD method | **Dirlik** | Broad-band road response; the paper's method. Narrow-band / Lalanne as extra runs only. |
| Stress quantity | Critical-plane normal stress (or signed von Mises if that's the only option) | Thin-walled tubes in bending, mostly uniaxial at the surface. |
| Fatigue curve | From `erw1_alloy` (UML E-N constants; fe-safe derives the curve it needs) | Same material law for every DOE run. |
| Mean stress | None | The random stress is zero-mean and there is no static subcase. Add Morrow later only if a 1 g static case is added, and then in every run. |
| Cycle range cut-off | 6–8 × RMS stress (the fe-safe default is fine) | Covers the Dirlik PDF tail. |
| Stress bins | ≥ 100 | Smooth integration of the PDF. |
| Shell surfaces | Top **and** bottom | The bending peak can be on either fibre. |
| Life cut-off ("infinite") | e.g. 10⁸ repeats | Keeps contour scales readable. |

Record every setting in a note (or save the fe-safe project). The DOE loop reruns these exact settings headless.

### 6.3 Outputs to request

- Log life (repeats) and damage per repeat, at nodes, for contour plots.
- RMS stress. It's the first thing I check against the Python calculation.
- Worst-life list / hotspot export, with element, node, surface, group, life.
- Minimum life per group (from the analysis log or a group summary).

### 6.4 Sanity checks before trusting the baseline

1. **RMS stress magnitude:** at the hotspot it should be a sensible fraction of the endurance stress (~406 MPa amplitude). Tens of MPa RMS is plausible here.
2. **Margin:** for a useful optimization the baseline should sit at a few times the target (the paper had 247 laps vs a 100-lap target). If the minimum life is millions of repeats, the 10 % damping (GE 0.2) and the missing lumped masses are why: fix those before the DOE. If it's far below 25 repeats, also tell me before going further.
3. **Hotspot location:** expect the swingarm-pivot region, the cradle bends and the tube intersections near the headstock and the rear uprights.

## 7. Run and send back

1. Run the baseline.
2. Export the life/damage contour (for the portfolio image) and a **hotspot table**: element, group, life in repeats, damage per repeat.
3. Send me: minimum life per group (P1–P7), the top 10 hotspots, and the `.out` mode table from the re-run. I'll check them against a Dirlik calculation in Python on the same FRFs (the cross-check in the plan), and then set up the DOE.

## Notes for the DOE loop later

- The DOE script only rewrites the thickness `T` on PSHELL 2–9 and 11, with 2/4 and 3/5 kept equal.
- fe-safe can run from the command line with a saved project, so the loop is: OptiStruct → `.op2` → fe-safe batch → hotspot CSV → response matrix.
- Each `.op2` will be large at 100 Hz resolution. Request stress only on the tube elements (`SET`) to keep it manageable.
