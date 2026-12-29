"""Publisher 2026-12-29: what does "52% SPARC success, zero per-galaxy free parameters" measure?

Whitepaper 0, 5.15 and 7 print 52% (81.8% on dwarfs, "46% failure in massive galaxies", "zero per-galaxy free
parameters"). Source: Sessions #43, #44, #77. "Success" there is reduced chi^2 < 5.

READ FROM THE CODE, before any run:
  - Every galaxy's own rotation curve is fitted with a dark-matter amplitude alpha (0.01 to 100).
  - rho_crit = A * Vmax^B takes Vmax from the same curve; A = 0.25, B = 1.62 were fitted to SPARC (Session #42).
  - The formula scored is rho_DM = alpha * (1 - C) * rho^0.30, not the G/C printed in 5.15.

EXPECTED BEFORE THE RUN (committed first):
  E1  Failure among massive galaxies (Vmax >= 100) is about 61%; 46% is the failure rate over ALL galaxies in #43.
  E2  Setting C = 0 (same fit, no coherence) costs less than 10 points overall, and at most 2 of the 22 dwarfs.
  E3  A flat line, one fitted speed per galaxy and no physics, scores 30-40% overall.
  E4  One alpha for all galaxies, the real "zero per-galaxy" version, scores below 25% at its best value.
  E5  The printed formula, V^2 = Vbar^2 / C with the same A and B and no fit, scores below 25%.
  E6  The RAR curve with a0 = 1.2e-10 and fixed M/L (nothing fitted per galaxy) scores 45-65%.

CONTROLS: reproduce simulations/empirical_vs_derived_results.json for both parameter sets (chi^2 of every galaxy to
1e-6 relative). Exit 1 if one fails.
LIMITS: chi^2 < 5 is Session #43's threshold, kept as is. The loader's mass model (cumulative sums of surface density;
gas from Vgas^2) is Session #43's too; E5 and E6 use SPARC's own velocity components instead, so they differ from the
rest in mass model as well as in law. SPARC errors omit distance and inclination.

Run from the repo root: python3 simulations/publisher_20261229_sparc_success_nulls.py
"""
import contextlib
import io
import json
import os
import sys
from pathlib import Path

import numpy as np

SIM = Path(__file__).resolve().parent
sys.path.insert(0, str(SIM))
os.chdir(SIM)  # the loader's data path is relative to simulations/
import matplotlib
matplotlib.use("Agg")
from synchronism_real_sparc_validation import RealSPARCLoader  # noqa: E402

G = 4.3e-6
ALPHAS = np.logspace(-2, 2, 100)
with contextlib.redirect_stdout(io.StringIO()):
    gals = sorted(RealSPARCLoader().load_all_galaxies(), key=lambda g: g.name)
raw = {g.name: np.genfromtxt(f"sparc_real_data/galaxies/{g.name}.dat", comments="#") for g in gals}
vmax = np.array([g.v_obs.max() for g in gals])
BINS = {"all": vmax > 0, "dwarf <50": vmax < 50, "50-100": (vmax >= 50) & (vmax < 100), "massive >=100": vmax >= 100}


def chi2(g, v, npar):
    w = 1 / (g.v_err**2 + 1e-6)
    return np.sum((g.v_obs - v) ** 2 * w, axis=-1) / max(len(g.v_obs) - npar, 1)


def coherence(rho, rc):
    return np.clip(np.tanh(2.0 * np.log(rho / rc + 1)), 0, 0.99999)


def halo_curves(g, C, alphas):
    rho = g.total_baryonic_density()
    dr = np.diff(g.radius, prepend=0)
    tot = rho + np.asarray(alphas)[:, None] * (1 - C) * rho**0.30
    M = np.cumsum(2 * np.pi * g.radius * tot * 1e6 * dr, axis=1)
    return np.sqrt(G * M / np.maximum(g.radius, 1e-6))


def grid(cfun, npar=1):
    """chi^2 for every galaxy (rows) and alpha (columns)."""
    return np.array([chi2(g, halo_curves(g, cfun(g), ALPHAS), npar) for g in gals])


def show(name, x):
    s = x < 5
    print(f"{name:44s}" + "".join(f"{100*s[m].mean():7.1f} ({s[m].sum():3d}/{m.sum():3d})" for m in BINS.values())
          + f"  median chi2 {np.median(x):7.2f}")
    return s


ok = True
model = lambda A, B: grid(lambda g: coherence(g.total_baryonic_density(), A * g.v_obs.max() ** B))
gE, gD = model(0.25, 1.62), model(0.028, 0.5)
rec = json.load(open("empirical_vs_derived_results.json"))["detailed_results"]
for key, x in (("Empirical (arxiv-v1)", gE.min(1)), ("Derived (draft_v1)", gD.min(1))):
    r = {d["name"]: d["chi2_red"] for d in rec[key]}
    dev = max(abs(x[i] / r[g.name] - 1) for i, g in enumerate(gals))
    ok &= dev < 1e-6 and len(r) == len(gals)
    print(f"CONTROL {key}: {len(r)} galaxies, worst relative deviation {dev:.1e}")

print("\nper cent with reduced chi2 < 5".ljust(45) + "".join(f"{k:>17s}" for k in BINS))
sE = show("Session #43/#77 model, alpha fitted", gE.min(1))
show("  same, derived A = 0.028, B = 0.5", gD.min(1))
g0 = grid(lambda g: 0.0)
s0 = show("C = 0 (no coherence), alpha fitted", g0.min(1))


def flat(g):
    w = 1 / (g.v_err**2 + 1e-6)
    return chi2(g, np.sum(w * g.v_obs) / w.sum(), 1)


sF = show("flat line, one speed fitted", np.array([flat(g) for g in gals]))
uni = lambda gr: gr * np.array([max(len(g.v_obs) - 1, 1) / len(g.v_obs) for g in gals])[:, None]  # no fit: dof = N
uE, u0 = uni(gE), uni(g0)
jE, j0 = (uE < 5).sum(0).argmax(), (u0 < 5).sum(0).argmax()
show(f"model, one alpha for all (best: {ALPHAS[jE]:.1f})", uE[:, jE])
show(f"C = 0, one alpha for all (best: {ALPHAS[j0]:.1f})", u0[:, j0])


def vbar2(g):
    d = raw[g.name]
    return np.maximum(d[:, 3] * np.abs(d[:, 3]) + 0.5 * d[:, 4] ** 2 + 0.7 * d[:, 5] ** 2, 0)


show("printed formula Vbar^2/C, nothing fitted", np.array([chi2(g, np.sqrt(
    vbar2(g) / np.maximum(coherence(g.total_baryonic_density(), 0.25 * g.v_obs.max() ** 1.62), 1e-9)), 0) for g in gals]))


def rar(g, a0=1.2e-10):
    gb = np.maximum(vbar2(g), 1e-9) * 1e6 / (g.radius * 3.0857e19)
    return np.sqrt(gb / (1 - np.exp(-np.sqrt(gb / a0))) * g.radius * 3.0857e19) / 1e3


show("RAR curve, nothing fitted", np.array([chi2(g, rar(g), 0) for g in gals]))
show("baryons only, nothing fitted", np.array([chi2(g, np.sqrt(vbar2(g)), 0) for g in gals]))

print("\nPaired, model against each one-parameter null (galaxies only one of them passes):")
for n, s in (("C = 0", s0), ("flat line", sF)):
    for k in ("all", "dwarf <50", "massive >=100"):
        m = BINS[k]
        print(f"  {n:10s} {k:14s} model only {np.sum(sE & ~s & m):3d}   null only {np.sum(~sE & s & m):3d}")
a = ALPHAS[gE.argmin(1)]
print(f"\nfitted alpha: 5th-95th percentile {np.percentile(a,5):.1f} to {np.percentile(a,95):.1f}; "
      f"at a bound of the grid: {np.sum((a == ALPHAS[0]) | (a == ALPHAS[-1]))}")
print("controls", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
