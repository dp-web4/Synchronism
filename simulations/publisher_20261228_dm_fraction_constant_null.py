"""Publisher 2026-12-28: what does "99.4% success on Santos-Santos dark-matter fractions" measure?

Whitepaper 5.15 and 7 print 99.4% (Session #49, 160 galaxies, error < 0.20 in dark-matter fraction, mean error 3.2%).
Session #49 compares 1 - C with 1 - Mbar/M200, both from data/little_things/tablea1.dat (Santos-Santos et al. 2020).

EXPECTED BEFORE THE RUN (written first):
  E1  C is so close to 0 that the constant answer "100% dark matter" scores the same 159/160 and the same 3.2%.
  E2  M200 is a function of Vmax alone (a model halo mass), so the target is not a measured fraction.
  E3  The normalisation A can move by orders of magnitude without changing the score.
  E4  Session #52's recalibrated A = 0.028, B = 0.5 scores clearly worse than the constant.
  E5  Against fractions built from the table's measured velocities, 1 - Vb^2/V^2, the same predictions do much worse.

CONTROLS: reproduce Session #49 (159/160, mean error 0.0319, r = 0.186) and Session #52 (mean errors 0.0317, 0.1708;
its densities use the volume convention in its own script). Exit 1 if one fails.
LIMITS: E5 uses Session #49's whole-galaxy mean density, not the local density at that radius. It scores those
predictions, not the rotation-curve model that SPARC tests (52%).

Run from the repo root: python3 simulations/publisher_20261228_dm_fraction_constant_null.py
"""
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
rows = [l for l in (ROOT / "data/little_things/tablea1.dat").read_text().splitlines() if l.strip()]
col = lambda a, b: np.array([float(l[a:b]) for l in rows])
Vmax, Vbmax, Vfid, Vbfid = col(15, 21), col(22, 28), col(29, 35), col(36, 42)
Mbar, rh, M200 = col(43, 51), col(52, 57), col(58, 66)
n = len(rows)
target = 1 - Mbar / M200
ok = True


def C(A, B, k):
    """k = radius of the averaging sphere in units of the half-mass radius."""
    rho = Mbar / (4 / 3 * np.pi * (k * rh * 1000) ** 3)
    return np.tanh(2.0 * np.log(rho / (A * Vmax**B) + 1))


def score(pred, obs):
    e = np.abs(obs - pred)
    return int((e < 0.20).sum()), float(e.mean())


def show(label, pred, obs=target):
    s, m = score(pred, obs)
    print(f"  {label:52s} {s:3d}/{n} = {s / n:6.1%}   mean error {m:.4f}")
    return s, m


def control(label, value, expected, digits):
    global ok
    good = round(value, digits) == round(expected, digits)
    ok &= good
    print(f"  control {label}: {value:.{digits}f} vs {expected} {'ok' if good else 'FAIL'}")


src52 = (ROOT / "simulations/session52_full_validation.py").read_text()
print("Session #52 volume lines:", sorted(set(re.findall(r"volume_pc3 = [^\n]*|r_\w+ = [^\n]*kpc[^\n]*", src52))))

print(f"\n== Session #49 score, n = {n} ==")
c49 = C(0.25, 1.62, 3)
s, m = show("Session #49 model (A = 0.25, B = 1.62)", 1 - c49)
control("successes", s, 159, 0)
control("mean error", m, 0.0319, 4)
control("r(obs, pred)", np.corrcoef(target, 1 - c49)[0, 1], 0.186, 3)
print(f"  C: median {np.median(c49):.1e}, max {c49.max():.1e}")
show("constant: every galaxy 100% dark matter", np.ones(n))
show("constant: every galaxy 90%", np.full(n, 0.9))
print("  misses of the constant:", [rows[i][:11].strip() for i in np.where(np.abs(target - 1) >= 0.2)[0]],
      "Mbar/M200 =", np.round((Mbar / M200)[np.abs(target - 1) >= 0.2], 3))

print("\n== The normalisation does not matter ==")
for f in (1e-3, 1e-2, 1e-1, 10, 1e3):
    show(f"A x {f:g}", 1 - C(0.25 * f, 1.62, 3))

print("\n== Session #52, recalibrated ==")
for k in (1, 2, 3):
    a, b = score(1 - C(0.25, 1.62, k), target), score(1 - C(0.028, 0.5, k), target)
    print(f"  sphere {k} r_half: original {a[0]}/{n}, {a[1]:.4f}   recalibrated {b[0]}/{n}, {b[1]:.4f}")

print("\n== Is the target measured? ==")
x, y = np.log10(Vmax), np.log10(M200)
fit = np.polyfit(x, y, 3)
res = y - np.polyval(fit, x)
print(f"  log M200 against log Vmax: cubic residual rms {res.std():.5f} dex, max {np.abs(res).max():.5f} dex")
print(f"  slope of a straight line {np.polyfit(x, y, 1)[0]:.2f}; Mbar/M200 median {np.median(Mbar / M200):.4f}, max {np.max(Mbar / M200):.3f}")

print("\n== Same predictions against velocity-based fractions, 1 - Vb^2/V^2 ==")
for name, v, vb in (("at the radius of Vmax", Vmax, Vbmax), ("at r_fid = 2 (Vmax/70) kpc", Vfid, Vbfid)):
    good = v > 0
    obs = 1 - (vb / v) ** 2
    print(f"  {name}: observed fraction median {np.median(obs):.2f}, range {obs.min():.2f} to {obs.max():.2f}, V = 0 rows {int((~good).sum())}")
    show("  Session #49 model", 1 - c49, obs)
    show("  constant 100%", np.ones(n), obs)
    show("  constant at the sample median (fitted)", np.full(n, np.median(obs)), obs)

sys.exit(0 if ok else 1)
