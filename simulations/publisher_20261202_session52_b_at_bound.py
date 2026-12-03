#!/usr/bin/env python3
"""Publisher check 2026-12-02: is Session 52's B = 0.5 a fitted optimum or the optimizer's bound?

Session 52 (simulations/session52_parameter_recalibration.py, approach 1) fits rho_crit = A * V^B to
dark-matter fractions with differential_evolution under bounds B in [0.5, 3.0], and its committed result
is B = 0.500000000449952. This script imports that module's own data and error function (nothing is
re-typed) and profiles the error over B with A optimised at each B.

Controls:
  1. Identity: at B = 0.5 the profile must return Session 52's A = 0.02837 and its "rms" 0.117265.
     (The committed "rms" is sqrt of compute_error's mean squared error; both are printed.)
  2. The module's own approach 4 ("Standard (A x V^B)", bounds B in [0.1, 3.0]) is read from the
     committed JSON and must sit on the same profile.
"""
import importlib.util
import json
import os

import numpy as np
from scipy.optimize import minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "s52", os.path.join(HERE, "session52_parameter_recalibration.py"))
s52 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s52)  # guarded by __main__, so nothing runs or is written

data = (s52.CALIBRATION_DATA['etgs'] + s52.CALIBRATION_DATA['dwarfs']
        + s52.CALIBRATION_DATA['spirals'])
print(f"calibration entries: {len(data)} "
      f"(etgs {len(s52.CALIBRATION_DATA['etgs'])}, dwarfs {len(s52.CALIBRATION_DATA['dwarfs'])}, "
      f"spirals {len(s52.CALIBRATION_DATA['spirals'])})")


def best_A(B):
    """Minimise Session 52's own error over log10 A in [-6, 1] at fixed B."""
    f = lambda la: s52.compute_error([10 ** la, B], data)
    # coarse scan then refine, so a multi-modal profile cannot trap the bounded search
    grid = np.linspace(-6, 1, 141)
    vals = [f(g) for g in grid]
    i = int(np.argmin(vals))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    r = minimize_scalar(f, bounds=(lo, hi), method='bounded', options={'xatol': 1e-10})
    return 10 ** r.x, r.fun


committed = json.load(open(os.path.join(HERE, "session52_recalibration_results.json")))
c1 = committed['calibration_results']['approach_1_equal_weights']
c4 = committed['calibration_results']['approach_4_formulas']['Standard (A×V^B)']
print(f"\ncommitted approach 1 (bounds B in [0.5, 3.0]): A = {c1['A']:.6f}, B = {c1['B']:.12f}, "
      f"error = {c1['rms']:.6f}")
print(f"committed approach 4 (bounds B in [0.1, 3.0]): A = {c4['params'][0]:.6f}, "
      f"B = {c4['params'][1]:.6f}, error = {c4['rms']:.6f}")

A, e = best_A(0.5)
print(f"\ncontrol 1, profile at B = 0.5: A = {A:.6f}, mse = {e:.6f}, rms = {np.sqrt(e):.6f} "
      f"(committed A {c1['A']:.6f}, rms {c1['rms']:.6f})")
A4, e4 = best_A(c4['params'][1])
print(f"control 2, profile at B = {c4['params'][1]:.4f}: A = {A4:.6f}, mse = {e4:.6f}, rms = {np.sqrt(e4):.6f} "
      f"(committed A {c4['params'][0]:.6f}, rms {c4['rms']:.6f})")

print("\nprofile (A optimised at each B; compute_error rejects B <= 0, so the scan starts above 0):")
print(f"{'B':>6} {'A_best':>12} {'rms':>10} {'d(rms) vs B=0.5':>18}")
e05 = e
rows = []
for B in [0.01, 0.05, 0.1, 0.116, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 1.5, 2.0, 3.0]:
    A, e = best_A(B)
    rows.append((B, A, e))
    print(f"{B:>6.3f} {A:>12.6f} {np.sqrt(e):>10.6f} {np.sqrt(e) - np.sqrt(e05):>+18.6f}")

r = minimize_scalar(lambda B: best_A(B)[1], bounds=(0.001, 3.0), method='bounded',
                    options={'xatol': 1e-6})
A, e = best_A(r.x)
print(f"\nfree-B optimum on (0, 3]: B = {r.x:.4f}, A = {A:.6f}, rms = {np.sqrt(e):.6f}")
print(f"rms at B = 0.5 is {np.sqrt(e05):.6f}: {100 * (np.sqrt(e05 / e) - 1):.1f}% above the optimum, on {len(data)} entries")
mono = all(rows[i][2] <= rows[i + 1][2] + 1e-12 for i in range(rows.index(next(x for x in rows if x[0] == 0.5)),
                                                             len(rows) - 1))
print(f"rms rises monotonically from B = 0.5 to B = 3.0: {mono}")
print("(so a search bounded below at 0.5 returns 0.5 whatever the data prefer below it)")
