"""Publisher 2026-12-30: which part of the TEST-09 law misses the BTFR slope, the cap or the exponent?

The law TEST-09 and TEST-10 ran is C_a = Om + (1 - Om) x^e / (1 + x^e), x = g_bar/a0, e = 1/phi = 0.618,
g_obs = g_bar / C_a. PREDICTIONS.md (2026-12-29) records that it is not MOND with a cap: it differs from MOND in the
floor Om (the cap on the boost) AND in e (MOND's deep limit needs 1/2). The same block says both kills are "at the
cap". For TEST-10 that is true by construction (f_DM > 1 - Om is the cap). For TEST-09 nobody separated the two.

Factorial inside one family, C = f + (1 - f) x^e / (1 + x^e), same a0 = 1.05e-10, same sample, cuts, M/L and V_flat
estimator as TEST-09 (functions imported from the site's script, not copied):
    floor f in {0.315, 0}  x  exponent e in {0.618, 0.5}
plus two reference laws at a0 = 1.2e-10: MOND's nu as TEST-09 used it, and that nu cut off at 1/Om.

EXPECTED BEFORE THE RUN (committed first). Deep limit without a floor: V^2 ~ M^(1-e) r^(2e-1).
  E1  Without the floor, e = 0.618 does NOT fire (|dn| <= 0.3).
  E2  With the floor, e = 0.5 fires too (|dn| > 0.3).
  E3  MOND's nu cut off at 1/Om fires.
  E4  Removing the floor moves n by more than changing e does, at either level of the other factor.
  If E1 and E2 both hold, TEST-09 is a result about the cap. If E1 fails, the exponent is a second cause.

CONTROLS (exit 1 on failure): TEST-09's own law gives |dn| = 0.406 to 0.001 against the catalogue slope; the e = 0.618,
f = 0.315 member of the family equals the site's g_obs_sync to 1e-12.
LIMITS: fixed M/L, one a0 per law, no uncertainty beyond a paired galaxy bootstrap; "fires" is the registered
point-estimate rule |dn| > 0.3. Slope only: a law can pass it and still fail rotation curves (last column).

Run from the repo root: python3 simulations/publisher_20261230_test09_cap_or_exponent.py [path to TEST-09 script]
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else (
    ROOT.parents[1] / "synchronism-site/explorer/scripts/test09_btfr_bounded_boost_real_sparc.py")
spec = importlib.util.spec_from_file_location("test09", SRC)
t9 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t9)
t9.BASE = str(ROOT / "sparc_real_data") + "/"
OM, A0 = t9.OM, t9.A0_SYNC
E = 1.0 / t9.PHI


def family(floor, e):
    def law(g):
        y = (g / A0) ** e
        return g / (floor + (1.0 - floor) * y / (1.0 + y))
    return law


LAWS = {
    "floor 0.315, e 0.618 (TEST-09's law)": family(OM, E),
    "no floor,    e 0.618": family(0.0, E),
    "floor 0.315, e 0.5": family(OM, 0.5),
    "no floor,    e 0.5": family(0.0, 0.5),
    "MOND nu cut off at 1/Om": lambda g: np.minimum(t9.g_obs_mond(g), g / OM),
    "MOND nu": t9.g_obs_mond,
}

tbl, mm = t9.load_galaxy_table(), t9.load_mass_models()
logM, vcat, vlaw, res = [], [], {k: [] for k in LAWS}, {k: [] for k in LAWS}
for name, t in tbl.items():  # TEST-09's cuts, in its order
    if name not in mm or t["Q"] > 2 or t["Inc"] < 30.0 or t["Vflat"] <= 0 or t["L36"] <= 0:
        continue
    gal = mm[name]
    R, Vb = gal["R"], t9.v_bar(gal)
    ok = (R > 0) & np.isfinite(Vb) & (Vb > 0)
    R, Vb, Vo = R[ok], Vb[ok], gal["Vobs"][ok]
    if len(R) < 3:
        continue
    r_m = R * t9.KPC
    g = (Vb * t9.KMS) ** 2 / r_m
    logM.append(np.log10((t9.UP_DISK * t["L36"] + 1.33 * t["MHI"]) * 1e9))
    vcat.append(t["Vflat"])
    for k, law in LAWS.items():
        v = np.sqrt(law(g) * r_m) / t9.KMS
        vlaw[k].append(t9.v_flat_estimator(R, v))
        good = Vo > 0
        res[k].append(2 * np.log10(Vo[good] / v[good]))  # log10 g_obs(data) - log10 g_obs(law)
logM, lcat = np.array(logM), np.log10(vcat)
lv = {k: np.log10(v) for k, v in vlaw.items()}


def slope(i, y):
    return 1.0 / np.polyfit(logM[i], y[i], 1)[0]


allg = np.arange(len(logM))
rng = np.random.default_rng(20261230)
boots = [rng.choice(allg, len(allg)) for _ in range(4000)]
n_obs = slope(allg, lcat)
print(f"{len(allg)} galaxies; observed slope n = {n_obs:.3f}; registered bar |dn| > 0.3\n")
print(f"{'law':<38}{'n':>7}{'|dn|':>8}{'sd':>7}  {'fires':<6}{'bootstrap >0.3':>15}{'median':>9}{'rms dex':>9}")
dn, n = {}, {}
for k in LAWS:
    n[k] = slope(allg, lv[k])
    dn[k] = abs(n_obs - n[k])
    b = np.array([slope(i, lcat) - slope(i, lv[k]) for i in boots])
    r = np.concatenate(res[k])
    print(f"{k:<38}{n[k]:7.3f}{dn[k]:8.3f}{b.std():7.3f}  {'YES' if dn[k] > 0.3 else 'no':<6}"
          f"{100 * np.mean(np.abs(b) > 0.3):14.0f}%{np.median(r):+9.3f}{np.sqrt(np.mean(r**2)):9.3f}")

ours, nofloor, half, nofloor_half, moncap, _ = LAWS
fl = (n[nofloor] - n[ours], n[nofloor_half] - n[half])
ex = (n[half] - n[ours], n[nofloor_half] - n[nofloor])
print(f"\nremoving the floor changes n by {fl[0]:+.3f} at e = 0.618 and {fl[1]:+.3f} at e = 0.5")
print(f"e from 0.618 to 0.5 changes n by {ex[0]:+.3f} with the floor and {ex[1]:+.3f} without")

print("\nboost g_obs/g_bar at a common a0, and local slope d ln g_obs / d ln g_bar of TEST-09's law:")
for x in (0.01, 0.1, 1.0, 1.9, 10.0):
    g, h = x * A0, 1e-5
    s = np.log(LAWS[ours](g * (1 + h)) / LAWS[ours](g)) / np.log(1 + h)
    simple = 0.5 + np.sqrt(0.25 + 1 / x)
    print(f"  g/a0 = {x:<5} TEST-09's law {LAWS[ours](g) / g:.3f}  MOND simple nu {simple:.3f}, "
          f"capped {min(simple, 1 / OM):.3f}  slope {s:.3f}")

probe = np.logspace(-14, -8, 200)
c1 = abs(dn[ours] - 0.406) < 0.001
c2 = np.max(np.abs(LAWS[ours](probe) / t9.g_obs_sync(probe) - 1)) < 1e-12
print(f"\ncontrol |dn| = 0.406: {'pass' if c1 else 'FAIL'} ({dn[ours]:.4f}); "
      f"control same law as the site's: {'pass' if c2 else 'FAIL'}")
print("E1", dn[nofloor] <= 0.3, "| E2", dn[half] > 0.3, "| E3", dn[moncap] > 0.3,
      "| E4", min(map(abs, fl)) > max(map(abs, ex)))
sys.exit(0 if c1 and c2 else 1)
