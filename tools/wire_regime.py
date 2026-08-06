#!/usr/bin/env python3
"""Regime readout for a --wire-feed case: stubbing, bridging, or bead?

The question these cases exist to answer is qualitative -- does the fed wire
melt back into a pool that wets the substrate (a bead), does it stay solid and
plough (stubbing), or does it melt and pull away (a sheet)?  This prints the
few numbers that separate those, per written time step.

  Tmax / molten    - is anything liquid at all, and how much
  wireTipZ         - height of the LOWEST still-solid marked wire cell.  Rising
                     means the wire is melting back; pinned at the first cell
                     above the substrate means the column is still standing on
                     the plate, i.e. stubbing.
  offAxisMetal     - metal volume above the substrate that is NOT the wire
                     column footprint: the deposit, if there is one.  (Do not
                     measure "bead width" in the first cell row above z=0 --
                     the flat substrate's own alpha=0.5 interface lives there
                     and reads as a domain-wide 4 mm bead.)
  bridge           - one CONNECTED T>Tliquidus metal region spanning both the
                     substrate surface and a height well above it.  This is the
                     liquid bridge; without it there is no transfer.
  markVol          - wire-marker volume, for solver-side sanity (it should sit
                     near the initial column volume until melting eats it).

Usage: CASE=<case dir> [HALF=4.5e-4] python3 wire_regime.py
"""
import os
from pathlib import Path

import numpy as np
import pyvista as pv

case = Path(os.environ["CASE"])
(case / "case.foam").touch()
reader = pv.OpenFOAMReader(case / "case.foam")
TLIQ, TSOL = 1727.0, 1673.0
HALF = float(os.environ.get("HALF", "4.5e-4"))   # wire column half-width [m]

print(f"{'t[ms]':>7} {'Tmax':>7} {'molten':>7} {'liqVol':>9} {'wireTipZ':>9} "
      f"{'offAxis':>9} {'bridge':>7} {'markVol':>9}")
for t in [x for x in reader.time_values if x > 0]:
    reader.set_active_time_value(t)
    mesh = reader.read()["internalMesh"]
    c = mesh.cell_centers().points
    V = np.asarray(mesh.compute_cell_sizes(length=False, area=False).cell_data["Volume"])
    a = np.asarray(mesh.cell_data["alpha.metal"])
    T = np.asarray(mesh.cell_data["T"])
    wm = (np.asarray(mesh.cell_data["wireMarker"])
          if "wireMarker" in mesh.cell_data else np.zeros_like(a))

    metal = a > 0.5
    liquid = metal & (T > TLIQ)

    tip = (np.abs(c[:, 0]) <= HALF) & (np.abs(c[:, 1]) <= HALF) & (wm > 0.5)
    tip_z = c[tip, 2].min() * 1e3 if tip.any() else float("nan")

    off = metal & (c[:, 2] > 0) & ((np.abs(c[:, 0]) > HALF) | (np.abs(c[:, 1]) > HALF))

    bridge = "no"
    if liquid.sum() > 1:
        mesh.cell_data["liq"] = liquid.astype(np.int8)
        try:
            reg = mesh.threshold(0.5, scalars="liq").connectivity("all")
            lab = np.asarray(reg.cell_data["RegionId"])
            cc = reg.cell_centers().points
            for k in np.unique(lab):
                s = lab == k
                if (cc[s, 2] < 1.6e-4).any() and (cc[s, 2] > 4.5e-4).any():
                    bridge = "YES"
                    break
        except Exception as exc:
            bridge = f"err:{type(exc).__name__}"

    print(f"{t*1e3:7.2f} {T.max():7.0f} {int(((a>0.5)&(T>TSOL)).sum()):7d} "
          f"{float((a*V)[liquid].sum())*1e9:9.4f} {tip_z:9.3f} "
          f"{float((a*V)[off].sum())*1e9:9.4f} {bridge:>7} "
          f"{float((wm*V).sum())*1e9:9.4f}")
print("\nvolumes mm3, lengths mm, T in K. molten = cells with alpha>0.5 and T>Tsolidus.")
