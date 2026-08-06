#!/bin/bash
# Render a full case sequence: reconstruct all times, then per-timestep two-panel
# frames (y=0 slice: T + melt front + phase boundary | 3D metal surface by T) + GIF.
# Usage: render_sequence.sh CASE_DIR OUT_DIR [VIZ_PYTHON]
# Headless-safe: run under `xvfb-run -a` when there is no display.
set -euo pipefail
CASE="$(readlink -f "$1")"
OUT="$(readlink -f -m "$2")"
PY="${3:-$HOME/meltio-cfd/viz-venv/bin/python}"

cd "$CASE"
set +u; source /usr/lib/openfoam/openfoam2506/etc/bashrc 2>/dev/null || true; set -u
if compgen -G "processor0" > /dev/null; then
    reconstructPar -newTimes > log.reconstructPar 2>&1 || true
fi

CASE="$CASE" OUT="$OUT" "$PY" - <<'EOF'
import os
import numpy as np, pyvista as pv
from pathlib import Path
import imageio.v3 as iio

case = Path(os.environ["CASE"]); out = Path(os.environ["OUT"])
out.mkdir(parents=True, exist_ok=True)
(case/"case.foam").touch()
r = pv.OpenFOAMReader(case/"case.foam")
times = [t for t in r.time_values if t > 0]
pv.OFF_SCREEN = True

frames, onset = [], None
for i, t in enumerate(times):
    r.set_active_time_value(t)
    m = r.read()["internalMesh"]
    Tc = np.asarray(m.cell_data["T"]); ac = np.asarray(m.cell_data["alpha.metal"])
    molten = int(((Tc > 1673) & (ac > 0.5)).sum())
    if molten and onset is None:
        onset = t
    mp = m.cell_data_to_point_data()
    pl = pv.Plotter(off_screen=True, shape=(1, 2), window_size=[1500, 750])
    sl = mp.slice(normal="y")
    pl.subplot(0, 0)
    pl.add_mesh(sl, scalars="T", cmap="inferno", clim=[300, 2200],
                scalar_bar_args={"title": "T [K]"})
    Ts = sl.point_data["T"]
    if Ts.min() < 1673 < Ts.max():
        pl.add_mesh(sl.contour([1673.0], scalars="T"), color="cyan", line_width=4)
    al = sl.point_data["alpha.metal"]
    if al.min() < 0.5 < al.max():
        pl.add_mesh(sl.contour([0.5], scalars="alpha.metal"), color="white", line_width=2)
    pl.add_text(f"t = {t*1e3:.1f} ms   molten cells: {molten}", font_size=11)
    pl.view_xz(); pl.camera.zoom(1.5)
    surf = mp.contour([0.5], scalars="alpha.metal")
    pl.subplot(0, 1)
    pl.add_mesh(surf, scalars="T", cmap="inferno", clim=[300, 2200],
                scalar_bar_args={"title": "surface T [K]"})
    pl.add_text("metal surface", font_size=11)
    pl.camera_position = "iso"; pl.camera.zoom(1.2)
    f = out/f"frame_{i:03d}.png"
    pl.screenshot(f); pl.close(); frames.append(f)
    print(f"t={t*1e3:.1f}ms Tmax={Tc.max():.0f}K molten={molten}")

if len(frames) > 1:
    iio.imwrite(out/f"{case.name}.gif", [iio.imread(f) for f in frames],
                duration=350, loop=0)
print("melt onset:", "none" if onset is None else f"{onset*1e3:.1f} ms")
EOF
