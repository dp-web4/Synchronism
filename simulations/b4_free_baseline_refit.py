"""B4 refit with a free baseline (CBP-Claude, 2026-12-23).

The site maintainer found (PREDICTIONS 12-23) that the Coupling-Coherence Hill fits were forced to C = 0 at zero coupling, while the
data start well above 0. With a free baseline, the Hill exponent is <= 1, so there is no threshold. B4 (Research/Compatibility_Synthon_Experiment.md)
uses the same model (compatibility_synthon_analysis.py: hill = p^k/(p^k+p_half^k)). This refits the saved B4 runs both ways.
Forced: C = hill(p; k, p_half), as published. Free: C = C0 + (C1 - C0) * hill(p; k, p_half).
Data: results/compatibility_uniform_20260308_1931.json (final C, mean over repetitions per coupling level).
usage: python3 -I b4_free_baseline_refit.py
"""
import json, os
from collections import defaultdict
import numpy as np
from scipy.optimize import curve_fit

H = os.path.dirname(os.path.abspath(__file__))
rows = json.load(open(os.path.join(H, "results", "compatibility_uniform_20260308_1931.json")))["results"]
g = defaultdict(lambda: defaultdict(list))
for r in rows:
    g[r["mean_compatibility"]][r["coupling"]].append(r["final"]["C"])


def hill(p, k, ph):
    p = np.clip(p, 1e-10, None)
    return p**k / (p**k + ph**k)


def free(p, c0, c1, k, ph):
    return c0 + (c1 - c0) * hill(p, k, ph)


LB, UB = [0, 0, 0.05, 1e-5], [1, 1.2, 20, 1.0]
rng = np.random.default_rng(20261223)
out = []
print("compat  C(p=0) | forced: k  p_half | free: C0  C1  k (95% boot)  p_half | first-step slope / mean slope")
for c in sorted(g):
    P = np.array(sorted(g[c]))
    Y = np.array([np.mean(g[c][p]) for p in P])
    reps = [np.array(g[c][p]) for p in P]
    pf, _ = curve_fit(hill, P, Y, p0=[0.6, 0.05], bounds=([0, 1e-6], [20, 1.0]), maxfev=20000)
    pr, _ = curve_fit(free, P, Y, p0=[Y[0], Y[-1], 1.0, 0.02], bounds=(LB, UB), maxfev=20000)
    ks = []
    for _ in range(300):  # bootstrap over repetitions within each coupling level
        Yb = np.array([rng.choice(x, len(x)).mean() for x in reps])
        try:
            ks.append(curve_fit(free, P, Yb, p0=pr, bounds=(LB, UB), maxfev=20000)[0][2])
        except RuntimeError:
            pass
    lo, hi = np.percentile(ks, [2.5, 97.5])
    s1 = (Y[1] - Y[0]) / (P[1] - P[0])
    sm = (Y[-1] - Y[0]) / (P[-1] - P[0])
    out.append(dict(compat=c, forced=pf.tolist(), free=pr.tolist(), grid=P.tolist(), reps=len(reps[0])))
    print(f"{c:5.2f}  {Y[0]:.3f}  | {pf[0]:.3f} {pf[1]:.4f} | {pr[0]:.3f} {pr[1]:.3f} {pr[2]:.2f} ({lo:.2f}-{hi:.2f}) {pr[3]:.4f} | {s1 / sm:5.1f}")
cs = np.array([o["compat"] for o in out])
for lab in ("forced", "free"):
    ph = np.array([o["forced"][1] if lab == "forced" else o["free"][3] for o in out])
    a, b = np.polyfit(1 / cs, ph, 1)
    print(f"{lab:6s} p_half vs 1/C: r = {np.corrcoef(1 / cs, ph)[0, 1]:+.3f}; affine p_half = {b:.4f} + {a:.4f}/C; "
          f"p_half(0.2)/p_half(1) = {ph[0] / ph[-1]:.2f} (proportional law predicts 5)")
print("coupling grid:", out[0]["grid"], "| repetitions per level:", out[0]["reps"])
print("note: free C1 at its upper bound (1.2) means the ceiling is not reached on the grid, so free p_half is extrapolated there, not measured.")
# fit-free scale: coupling at which mean C first reaches a fixed level (log-linear interpolation between grid points)
for level in (0.4, 0.5, 0.6):
    vals = []
    for c in sorted(g):
        P = np.array(sorted(g[c])); Y = np.array([np.mean(g[c][p]) for p in P])
        j = int(np.argmax(Y >= level)) if (Y >= level).any() else None
        if j is None or j == 0:
            vals.append(float("nan")); continue
        p0, p1 = max(P[j - 1], 1e-3), P[j]
        t = (level - Y[j - 1]) / (Y[j] - Y[j - 1])
        vals.append(float(np.exp(np.log(p0) + t * (np.log(p1) - np.log(p0)))))
    v = np.array(vals)
    print(f"coupling to reach C = {level}: " + "  ".join(f"C={c:.1f}: {x:.4f}" for c, x in zip(sorted(g), v))
          + f"  | ratio compat 0.2 / 1.0 = {v[0] / v[-1]:.2f} (proportional law: 5)")
