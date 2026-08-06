# Meltio tooling

- `render_case.py` — headless renderer for any case in this repo: temperature
  field + melt-front contour and the metal free surface per written time, PNG
  frames + GIF + (with `pyvista[jupyter]`) an interactive HTML scene.

  Environment (once): `python3 -m venv viz-venv && viz-venv/bin/pip install "pyvista[jupyter]" imageio`
  Run (headless): `xvfb-run -a viz-venv/bin/python tools/render_case.py CASE_DIR OUT_DIR`

Containment rule (MELTIO.md): run cases in a directory OUTSIDE the repo
(e.g. `~/meltio-cfd/cases-run/`), render into a sibling `renders/` — the repo
working tree stays clean and `git status` stays readable.
