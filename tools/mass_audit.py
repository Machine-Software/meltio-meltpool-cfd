"""Metal mass-conservation audit for a --wire-feed case.

isoAdvector registers no metal-only face flux, but rhoPhi is linear in the face
alpha, so per patch:  alphaPhi = (sum(rhoPhi) - rho2*sum(phi)) / (rho1 - rho2).
OpenFOAM boundary phi is outward-positive, so inflow is negative.

Cumulative form: compare V_metal(t) - V_metal(t0) against -integral(net out).

Usage: python3 massaudit.py CASE_DIR [RHO1] [RHO2]
"""
import sys
from pathlib import Path
import numpy as np

case = Path(sys.argv[1])
rho1 = float(sys.argv[2]) if len(sys.argv) > 2 else 4420.0
rho2 = float(sys.argv[3]) if len(sys.argv) > 3 else 1.78


def load(path):
    t, cols = [], []
    for ln in Path(path).read_text().splitlines():
        if ln.startswith("#"):
            continue
        p = ln.split()
        if len(p) < 2:
            continue
        t.append(float(p[0]))
        cols.append([float(x) for x in p[1:]])
    return np.array(t), np.array(cols)


def series(pp, name, fname):
    ts, cs = [], []
    for d in sorted((pp / name).glob("*"), key=lambda d: float(d.name)):
        f = d / fname
        if f.exists():
            a, b = load(f)
            ts.append(a)
            cs.append(b)
    t = np.concatenate(ts)
    c = np.concatenate(cs)
    o = np.argsort(t)
    t, c = t[o], c[o]
    keep = np.concatenate(([True], np.diff(t) > 0))
    return t[keep], c[keep]


pp = case / "postProcessing"
tv, vol = series(pp, "metalVolume", "volFieldValue.dat")
vol = vol[:, 0]

patches = ["wireInlet", "inletMetal", "outlet", "atmosphere"]
flux = {}
for p in patches:
    tp, c = series(pp, f"flux_{p}", "surfaceFieldValue.dat")
    flux[p] = (tp, (c[:, 1] - rho2 * c[:, 0]) / (rho1 - rho2))

print(f"case: {case}")
print(f"samples: {len(tv)} volume, {len(flux['wireInlet'][0])} flux; "
      f"t = {tv[0]*1e3:.3f} .. {tv[-1]*1e3:.3f} ms")

# resample every flux onto the volume sample times
net = np.zeros_like(tv)
print("\nmean metal volume flux over the window (mm3/s, +ve = OUT):")
for p in patches:
    tp, ap = flux[p]
    api = np.interp(tv, tp, ap)
    net += api
    print(f"  {p:<12} {np.trapezoid(api, tv)/(tv[-1]-tv[0])*1e9:+10.4f}")
print(f"  {'NET OUT':<12} {np.trapezoid(net, tv)/(tv[-1]-tv[0])*1e9:+10.4f}")

cum_flux = -np.concatenate(([0.0], np.cumsum(0.5*(net[1:]+net[:-1])*np.diff(tv))))
cum_vol = vol - vol[0]
feed = -np.interp(tv, *flux["wireInlet"])
cum_feed = np.concatenate(([0.0], np.cumsum(0.5*(feed[1:]+feed[:-1])*np.diff(tv))))

print(f"\n{'t[ms]':>8} {'V_metal[mm3]':>13} {'dV meas[mm3]':>13} "
      f"{'dV flux[mm3]':>13} {'wire fed[mm3]':>14} {'err/fed':>9}")
n = len(tv)
for i in range(0, n, max(1, n // 20)):
    e = ((cum_vol[i] - cum_flux[i]) / cum_feed[i] * 100) if cum_feed[i] > 0 else 0.0
    print(f"{tv[i]*1e3:8.3f} {vol[i]*1e9:13.5f} {cum_vol[i]*1e9:13.5f} "
          f"{cum_flux[i]*1e9:13.5f} {cum_feed[i]*1e9:14.5f} {e:+8.2f}%")
i = n - 1
e = ((cum_vol[i] - cum_flux[i]) / cum_feed[i] * 100) if cum_feed[i] > 0 else 0.0
print(f"{tv[i]*1e3:8.3f} {vol[i]*1e9:13.5f} {cum_vol[i]*1e9:13.5f} "
      f"{cum_flux[i]*1e9:13.5f} {cum_feed[i]*1e9:14.5f} {e:+8.2f}%")
print("\ndV meas  = domain metal volume growth from volIntegrate(alpha.metal)")
print("dV flux  = -integral(net metal flux out) over the same window")
print("err/fed  = (dV meas - dV flux) as a % of the wire volume fed so far")
