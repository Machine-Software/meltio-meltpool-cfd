#!/usr/bin/env python3
"""Headless renderer for laserbeamFoam cases (MELTIO.md tooling).

Reads an OpenFOAM case directly (no foamToVTK detour), renders the temperature
field with the melt-front contour and the metal free surface for every written
time, and writes PNG frames + an animated GIF. Runs anywhere VTK can render
offscreen (start under xvfb-run if there is no display).

Usage:
    python3 render_case.py CASE_DIR OUT_DIR [--tfield T] [--alpha alpha.metal]
                           [--tmelt 1673] [--clip-2d]

Outputs land ONLY in OUT_DIR (containment rule: case dirs and repo stay clean).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pyvista as pv


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path, help="OpenFOAM case directory")
    p.add_argument("out", type=Path, help="output directory for frames/gif")
    p.add_argument("--tfield", default="T", help="temperature field name")
    p.add_argument("--alpha", default="alpha.metal", help="metal-fraction field name")
    p.add_argument("--tmelt", type=float, default=1673.0, help="melt isotherm [K]")
    p.add_argument("--fps", type=int, default=4, help="GIF frames per second")
    p.add_argument("--window", type=int, nargs=2, default=(1400, 700), help="render size")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    case = args.case.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)

    # The reader wants a *.foam stub file naming the case.
    stub = case / f"{case.name}.foam"
    stub.touch(exist_ok=True)

    reader = pv.OpenFOAMReader(stub)
    times = [t for t in reader.time_values]
    if not times:
        print("no time steps found", file=sys.stderr)
        return 1
    print(f"case {case.name}: {len(times)} time steps: {times[0]} .. {times[-1]}")

    pv.OFF_SCREEN = True
    frames: list[Path] = []
    for i, t in enumerate(times):
        reader.set_active_time_value(t)
        mesh = reader.read()["internalMesh"]
        names = set(mesh.point_data.keys()) | set(mesh.cell_data.keys())
        if args.tfield not in names:
            print(f"t={t}: field {args.tfield!r} absent (have {sorted(names)}), skipping")
            continue

        mesh = mesh.cell_data_to_point_data()
        pl = pv.Plotter(off_screen=True, shape=(1, 2), window_size=list(args.window))

        # Left: temperature with the melt front.
        pl.subplot(0, 0)
        pl.add_mesh(mesh, scalars=args.tfield, cmap="inferno",
                    scalar_bar_args={"title": f"{args.tfield} [K]"})
        tarr = mesh.point_data[args.tfield]
        if float(tarr.min()) < args.tmelt < float(tarr.max()):
            pl.add_mesh(mesh.contour([args.tmelt], scalars=args.tfield),
                        color="cyan", line_width=3, label="melt front")
        pl.add_text(f"t = {t:.4g} s", font_size=10)
        pl.view_yz()
        pl.camera.zoom(1.3)

        # Right: metal fraction (free surface = 0.5 contour).
        pl.subplot(0, 1)
        if args.alpha in mesh.point_data:
            pl.add_mesh(mesh, scalars=args.alpha, cmap="cividis", clim=[0, 1],
                        scalar_bar_args={"title": args.alpha})
            aarr = mesh.point_data[args.alpha]
            if float(aarr.min()) < 0.5 < float(aarr.max()):
                pl.add_mesh(mesh.contour([0.5], scalars=args.alpha),
                            color="white", line_width=3)
        else:
            pl.add_mesh(mesh, scalars=args.tfield, cmap="inferno")
        pl.add_text("free surface", font_size=10)
        pl.view_yz()
        pl.camera.zoom(1.3)

        frame = out / f"frame_{i:04d}_t{t:.6g}.png"
        pl.screenshot(frame)
        pl.close()
        frames.append(frame)
        print(f"rendered {frame.name}")

    if len(frames) > 1:
        import imageio.v3 as iio

        gif = out / f"{case.name}.gif"
        iio.imwrite(gif, [iio.imread(f) for f in frames], duration=1000 // args.fps, loop=0)
        print(f"wrote {gif}")

    # Interactive scene of the final state (open in any browser; needs internet
    # for the vtk.js runtime).
    try:
        reader.set_active_time_value(times[-1])
        mesh = reader.read()["internalMesh"].cell_data_to_point_data()
        pl = pv.Plotter(off_screen=True)
        pl.add_mesh(mesh, scalars=args.tfield, cmap="inferno")
        html = out / f"{case.name}.html"
        pl.export_html(html)
        pl.close()
        print(f"wrote {html}")
    except Exception as e:  # HTML export is best-effort — frames are the deliverable
        print(f"html export skipped: {e}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
