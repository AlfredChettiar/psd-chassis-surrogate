# Phase 1: generic double-cradle frame (CAD for meshing)

The frame is built from scratch with generic proportions, so it carries no production-frame geometry and no licence questions. Regenerate everything with `python frame_generator.py` (needs numpy and matplotlib only), and re-check the IGES files with `python check_iges.py out/*.igs`.

![preview](out/preview.png)

## What you get (`out/`)

| File | Use |
| --- | --- |
| `T1_BACKBONE.igs` … `T6_STAY.igs` | The 6 DOE thickness groups. Import each into its own component. |
| `H0_HEADSTOCK.igs`, `X1_CROSS.igs`, `X2_PIVOTTUBE.igs` | Fixed parts (not design variables). |
| `frame_all.igs` | Everything in one file, with IGES level = group number (1–9). |
| `centerlines.igs` | Tube centrelines (lines + exact arcs), for 1D beam checks or HyperMesh tube tools. |
| `tube_groups.csv` | OD, baseline t, mid-surface radius, DOE bounds, length, area, mass per group. |
| `hardpoints.csv` | Axles, steering axis, swingarm pivots, shock, engine and top-box mounts. |
| `lumped_masses.csv` | Generic masses for the worst-case loaded condition (rider + pillion + top box). |

The surfaces are already **tube mid-surfaces**, written as exact NURBS: cylinders, with torus sections for bends. No midsurface extraction is needed.

## Conventions

- Units: mm. Axes: **X rearward, Y to the rider's right, Z up**. Origin on the ground directly below the front axle.
- Wheelbase 1400 mm, wheel radius 310 mm, rake 26°, trail 100 mm.
- T2–T5 are one continuous bent loop tube per side (down tube → cradle rail → rear upright → seat rail): OD 28 mm, one shared mid-surface radius (13.0 mm), so the segment edges coincide exactly. Only the wall thickness differs between these groups. The mid-surface offset error this introduces for t ≠ 2.0 mm is at most 0.45 mm, which is ignored as usual for shells.

| Group | Component | OD × t baseline (mm) | DOE t range (mm, ±25%, 0.1 steps) |
| --- | --- | --- | --- |
| T1 | Backbone | 40 × 2.0 | 1.5 – 2.5 |
| T2 | Down tubes L/R + front bends | 28 × 2.0 | 1.5 – 2.5 |
| T3 | Cradle rails L/R + rear bends | 28 × 1.8 | 1.4 – 2.2 |
| T4 | Rear uprights L/R + top bends | 28 × 2.5 | 1.9 – 3.1 |
| T5 | Seat rails L/R | 28 × 1.6 | 1.2 – 2.0 |
| T6 | Subframe stays L/R | 19 × 1.5 | 1.1 – 1.9 |
| H0 | Headstock (fixed) | 54 × 6.0 | — |
| X1 | Cross members (fixed) | 22 × 1.6 | — |
| X2 | Pivot cross tube (fixed) | 30 × 3.0 | — |

Bare tube mass is about 8.5 kg, before trimming at the joints. Brackets, gussets and the pivot plates are not modelled.

## Suggested HyperMesh steps

1. **Import:** File → Import → Geometry, one IGES per group, each into its own component named as the file. (Or import `frame_all.igs` and split by level.) Units: mm.
2. **Joints:** tubes meet by intersecting (backbone and down tubes into the headstock; stays, cross members and the pivot tube into the uprights and rails). Use Surface Edit → *trim with surfaces*, then delete the portions inside the larger tube. Bend-to-tube joints along the loop are already shared edges, so only check them with *equivalence edges*.
3. **Mesh:** 2D automesh, quad-dominant, about 4–5 mm, at least 16 elements around the 13 mm tubes. Expect about 20k (5 mm) to 32k (4 mm) shells. Add a washer/refinement ring at the welds if you want cleaner weld-toe stresses for fe-safe.
4. **Properties, keep these IDs fixed:** PSHELL **PID 1–6 = T1–T6** with the baseline thickness; PID 7–9 for H0, X1, X2. The DOE script will rewrite only the `T` field of PSHELL 1–6.
5. **Material:** generic structural steel: E = 210 000 MPa, ν = 0.3, ρ = 7.85e-9 t/mm³.
6. **Hardpoints:** import `hardpoints.csv` as nodes and connect RBE2/RBE3 to the tube nodes nearby. Engine as a CONM2 on an RBE3 to the 7 ENG_MOUNT points; rider, pillion, top box, tank and battery as in `lumped_masses.csv`.
7. **Check before Phase 2:** total mass and COG vs. the CSV values, free-free modes (first six ≈ 0 Hz), no free edges except tube ends.

## Things to confirm

- Proportions and tube sizes are generic choices. Change any value at the top of `frame_generator.py`, rerun it, and re-import.
- Masses and their COGs are assumptions for a loaded roadster, not measured data.
