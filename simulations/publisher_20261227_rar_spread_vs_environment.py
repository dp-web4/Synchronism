#!/usr/bin/env python3
"""Publisher 2026-12-27: is the RAR *spread* flat against environment? A check in separate code.

PREDICTIONS.md (2026-12-26) reports that the 2026-07-14 run scored each galaxy's mean offset, while the prediction
(NP2) names scatter, and that the spread is null too. The site's script reruns the 07-14 script for its data. This one
reads the SPARC mass models itself, takes only offsets and densities from the tracked per-galaxy table, and adds
variants the site did not run.

Expected before running: S1 r near -0.10, S2 r near -0.09, every variant r^2 < 0.09.

The first version had a control that FAILED: it expected the known Hubble-type dependence of the within-galaxy spread
(Session 378, r = +0.230) to show in these 141 galaxies, and got r = +0.05. The expectation was wrong, not the parsing:
Session 378 made no quality, inclination or velocity-error cuts. Control B now asks for Session 378's number on Session
378's own sample. The cut ladder at the end was added after seeing that failure, so it is exploratory.
Writes nothing. Exits 1 if a control fails.
"""
import json
import pathlib
import sys

import numpy as np
from scipy import optimize, stats

H = pathlib.Path(__file__).resolve().parent
S = H / "sparc_real_data"
T = json.load(open(H / "test08_per_galaxy_results.json"))
names = sorted(T)


def body(p):
    L = open(p).read().splitlines()
    return L[max(i for i, l in enumerate(L) if l.startswith("-----")) + 1:]


meta = {}
for l in body(S / "SPARC_Lelli2016c.mrt"):
    f = l[11:].split()
    if len(f) >= 17:
        meta[l[:11].strip()] = dict(T=int(f[0]), inc=float(f[4]), Q=int(f[16]))

K = 1e6 / 3.0857e19                              # (km/s)^2/kpc -> m/s^2
rows = []
for l in body(S / "MassModels_Lelli2016c.mrt"):
    n, f = l[:11].strip(), l[11:].split()
    if len(f) < 9 or n not in meta or meta[n]["Q"] > 2 or meta[n]["inc"] < 30:
        continue
    R, V, e, vg, vd, vb = map(float, f[1:7])
    if R <= 0 or V <= 0 or e / V >= 0.1:
        continue
    gb = (vg * abs(vg) + 0.5 * vd * abs(vd) + 0.7 * vb * abs(vb)) / R
    if gb > 0:
        rows.append((n, gb * K, V * V / R * K))
gal = np.array([r[0] for r in rows])
gb, go = np.array([r[1] for r in rows]), np.array([r[2] for r in rows])
nu = lambda lg: np.log10(go) - np.log10(gb / (1 - np.exp(-np.sqrt(gb / 10 ** lg))))
lg = optimize.minimize_scalar(lambda q: np.sum(nu(q) ** 2), bounds=(-11, -9), method="bounded").x
res = nu(lg)
off = np.array([res[gal == n].mean() for n in names])
npt = np.array([(gal == n).sum() for n in names])
fail = []
d = np.max(np.abs(off - [T[n]["offset_dex"] for n in names]))
print(f"control A  offsets rebuilt from the mass models: N={len(names)}, largest difference {d:.1e} dex")
if d > 1e-3:
    fail.append("A")

logD = np.log10([T[n]["D"] for n in names])


def clean(m):
    A = np.stack([np.ones_like(logD), logD], 1)
    return m - A @ np.linalg.lstsq(A, m, rcond=None)[0]


env = {"cylinder 2 Mpc (primary)": clean(np.log10(1 + np.array([T[n]["cyl2"] for n in names], float))),
       "sphere 5 Mpc": clean(np.log10(1 + np.array([T[n]["sph5"] for n in names], float))),
       "5th neighbour": clean(np.log10([T[n]["rho5"] for n in names]))}
sd = np.array([res[gal == n].std() for n in names])
mad = np.array([np.median(np.abs(res[gal == n] - np.median(res[gal == n]))) for n in names])
typ = np.array([meta[n]["T"] for n in names], float)
S1, S2 = np.log10(sd), np.abs(off - np.median(off))



def type_vs_spread(Q=9, inc=0, ev=np.inf, least=5, signed=True):
    """Hubble type vs within-galaxy sd, Session 378's statistic (linear sd, g-dagger 1.2e-10), under chosen cuts.

    signed=False repeats Session 378's slip: it squared V_gas, which SPARC lists as negative where gas pulls outward."""
    pts = {}
    for l in body(S / "MassModels_Lelli2016c.mrt"):
        n, f = l[:11].strip(), l[11:].split()
        if len(f) >= 9 and n in meta and meta[n]["Q"] <= Q and meta[n]["inc"] >= inc:
            pts.setdefault(n, []).append([float(v) for v in f[1:7]])
    t, sp = [], []
    for n, q in pts.items():
        R, V, e, vg, vd, vb = np.array(q).T
        with np.errstate(all="ignore"):
            g = (vg * abs(vg) + 0.5 * vd * abs(vd) + 0.7 * vb * abs(vb)) / R
            if not signed:
                g = (vg ** 2 + 0.5 * vd ** 2 + 0.7 * vb ** 2) / R
            k = (R > 0) & (V > 0) & (g > 0) & (e / V < ev)
        if k.sum() >= least:
            x = g[k] * K
            t.append(meta[n]["T"])
            sp.append(np.std(np.log10(V[k] ** 2 / R[k] * K) - np.log10(x / (1 - np.exp(-np.sqrt(x / 1.2e-10))))))
    return len(t), *stats.pearsonr(t, sp), *stats.spearmanr(t, sp)


N0, r0, p0, *_ = type_vs_spread(signed=False)
print(f"control B  Session 378's type-spread correlation on its own sample: N={N0} r={r0:+.3f} (published: 171, +0.230)")
if not (N0 == 171 and abs(r0 - 0.230) < 0.002):
    fail.append("B")

print("\nspread vs environment (bar: r^2 >= 0.09, negative sign)")
worst = 0
prim = env["cylinder 2 Mpc (primary)"]
for k, e in env.items():
    for lab, y in (("within galaxies ", S1), ("between galaxies", S2)):
        a, pa = stats.pearsonr(y, e)
        s, ps = stats.spearmanr(y, e)
        worst = max(worst, a * a, s * s)
        print(f"  {k:26s} {lab}: r={a:+.3f} r2={a*a:.4f} p={pa:.2f} | Spearman {s:+.3f} p={ps:.2f}")
print("variants on the primary density")
ok = mad > 0
for lab, y, m in (("within, median abs. dev.   ", np.log10(np.where(ok, mad, 1)), ok),
                  ("within, >= 8 points only   ", S1, npt >= 8),
                  ("between, >= 8 points only  ", S2, npt >= 8)):
    a, pa = stats.pearsonr(y[m], prim[m])
    worst = max(worst, a * a)
    print(f"  {lab}: N={m.sum()} r={a:+.3f} r2={a*a:.4f} p={pa:.2f}")
q1, q2 = np.quantile(prim, [1 / 3, 2 / 3])
W, pw = stats.levene(off[prim <= q1], off[(prim > q1) & (prim <= q2)], off[prim > q2], center="median")
print(f"  between, Brown-Forsythe on density thirds: p={pw:.2f}; "
      f"sd {off[prim <= q1].std():.3f} / {off[(prim > q1) & (prim <= q2)].std():.3f} / {off[prim > q2].std():.3f} dex")
A = np.stack([np.ones(len(typ)), typ], 1)
rt = lambda y: y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
a, pa = stats.pearsonr(rt(S1), rt(prim))
print(f"  within, Hubble type removed: r={a:+.3f} p={pa:.2f}")
print("\nHubble type vs within-galaxy spread as the usual RAR cuts are applied (exploratory)")
for lab, kw in (("no cuts (Session 378, V_gas sign kept)", {}), ("quality <= 2, inclination >= 30", dict(Q=2, inc=30)),
                ("velocity error < 10% only", dict(ev=0.1)), ("all three", dict(Q=2, inc=30, ev=0.1)),
                ("all three, >= 3 points (07-14 sample)", dict(Q=2, inc=30, ev=0.1, least=3))):
    n, a, pa, s, ps = type_vs_spread(**kw)
    print(f"  {lab:38s} N={n} r={a:+.3f} p={pa:.1e} | Spearman {s:+.3f} p={ps:.1e}")
print(f"\nlargest environment r^2 in any row: {worst:.4f}  -> bar 0.09 {'NOT reached' if worst < 0.09 else 'REACHED'}")
print("controls:", "all pass" if not fail else "FAILED " + ",".join(fail))
sys.exit(bool(fail))
