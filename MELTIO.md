# Meltio fork: the high-fidelity track-simulation anchor

Fork of [micmog/LaserbeamFoam](https://github.com/micmog/LaserbeamFoam) (GPLv3).
Role and boundaries are defined in the platform monorepo's
`docs/MULTIPHYSICS_TRACK_SIM.md` (§3b, §4) — read that first. In one paragraph:

This repo is the **explicit-VOF anchor**, not the sweep engine and not a product.
A handful of resolved cases validate and quantify what cheaper models fudge:
single-track bead cross-sections (width / height / wetting angle vs power, speed,
working distance, interpass T₀), pool depth/dilution, the camera-visible hot zone
vs the true liquid surface, and the 9-beam dead-laser asymmetry replay. Its outputs
feed the part-scale bead-response function in `projects/simcal` — the 2026-08-06
calibration (`simcal beadcal`, an honest negative) showed the measured working-distance
signal cannot constrain the wetting physics, so these simulated cross-sections are the
primary source of quantitative bead-shape truth until the implicit-SPH sweep engine
exists.

## Ground rules

- **Branching**: `OpenFoam_com_main` / `Openfoam_org_main` track upstream — do not
  commit Meltio work there; pull upstream into them. Meltio work lives on
  `meltio-main` (default) and `meltio/*` feature branches.
- **The boundary to the monorepo is distilled data, not code.** Regime tables,
  fitted constants and parquet extracts get committed to
  `process-intelligence-repo/projects/simcal/calibration/` (the #328 pattern) with
  provenance pointing at a commit + case id here. The monorepo never imports code
  from this repo; nothing here imports the platform.
- **Case outputs stay out of git** (multi-GB): `cases/**/processor*`, time
  directories and `postProcessing/` are gitignored. Durable artifacts worth keeping
  beyond a run go to `D:/Meltio/process-intelligence-repo-static/` on the dev box
  (or the equivalent on the Linux box), never into this repo.
- **Environment**: OpenFOAM v2506 (com branch lineage) on Linux — the Ubuntu dev
  box. Building on Windows is not supported; don't try WSL heroics, wait for the box.

## Case definitions

Cases are parameterised by the shared JSON contract (also consumed by simcal sweeps
and any future sweep engine) — see `cases/case-def.schema.json`:

```json
{
  "power_w": 900,
  "speed_mm_s": 10.0,
  "wire_feed_mm_s": 15.28,
  "wd_mm": 6.0,
  "t0_c": 400,
  "geometry_class": "bulk"  // bulk | thin_wall | edge | substrate
}
```

`t0_c` is the simcal RC interpass temperature at the segment being reproduced — the
handshake variable (monorepo direction doc §4). One case = one JSON + one generated
OpenFOAM case directory; the mapping script lands with the first case
(`cases/README.md` tracks status).

## Roadmap here (monorepo doc §6, step 3)

1. Build upstream solvers as-is on the Linux box; run an upstream tutorial to
   validate the toolchain.
2. Single-track 316L case with wire feed + the 9-beam ring source
   (geometry constants: `simcal physics.py` — 9 lasers, Ø1.5 mm ring, 25°
   incidence, spot r 0.6 mm; machine wire Ø1.0 mm).
3. Bead cross-section sweep (the "rough bead shapes"): θ, W, H vs (P, v, WD, T₀)
   over the M600 parameter window → distilled table → bead-response v1 in simcal.
4. The dead-laser-#0 octagon asymmetry replay; camera-area vs liquid-surface
   comparison (the 13.84× question).
