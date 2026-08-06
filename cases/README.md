Case status tracker — one row per case id once the first mapping script lands.
Outputs (time dirs, processor*, postProcessing/) are gitignored; distilled results go to the
monorepo calibration folder with provenance.

| case id | def | build | status | finding |
|---|---|---|---|---|
| `wire-feed-coarse` | `examples/a3-wirefeed-900w-10mms.json` | 150 µm, 13860 cells, 24 ranks, 12 ms (39 min) | done 2026-08-06 | **Stubbing.** Melt onset 5.0 ms, only 50 molten cells at 12 ms, no liquid bridge, wire column still standing on the plate. Renders: `~/meltio-cfd/renders/wire-feed-coarse`. |
| `wire-feed-a3` | `examples/a3-wirefeed-900w-10mms.json` | 150 µm, 16380 cells, 24 ranks, 100 ms | launched 2026-08-06 | the long horizon for the same point — does the pool eventually grow enough to melt the wire back? |

Caveats that apply to every wire-feed case today:

- **Material properties are still the upstream tutorial's Ti-6Al-4V** (ρ 4420, ν 1.35e-6,
  L_f 2.96e5, κ = 10 + 0.015 T, c_p = 520 + 0.075 T). `make_case.py` overrides only
  T_solidus / T_liquidus / σ to 316L. Regime verdicts are usable; absolute bead geometry is
  not, until the 316L property audit lands.
- **Metal volume does not conserve while the wire is jammed against a cold plate.** The
  inlet forces volume in at the commanded rate and, before there is a pool to accept it,
  bounded advection clips it away: −0.04 mm³ by 5.6 ms, recovering to −0.005 mm³ by 12 ms as
  the pool forms. That is 0.2 % of the domain metal but ~100 % of the wire fed in 12 ms, so
  **do not read a deposition rate off a short run**. `tools/mass_audit.py` prints the budget;
  the identical case without a wire conserves ∫α dV to ten digits over 40 ms, so this is the
  wire contact, not the co-moving frame.
