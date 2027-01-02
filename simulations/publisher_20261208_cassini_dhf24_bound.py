"""Publisher 2026-12-08: which Cassini bound are the §5.15 item (5) compander tensions against?

The 12-01 CHECKED note in §5.15 item (5) prints the calibrated-footing compander tensions (13.8σ fiducial, 11.4σ M/L free,
7.1σ / 5.5σ bulge-free at γ = 2 / 3, "no pass up to disc M/L 3.0", galaxy-level ≥ 3.85σ / ≥ 2.95σ) without naming the
Cassini bound. The site explorer scripts compute two:

    Park et al. 2026 (DE440):  tp = (Q2 - 1.6e-27) / hypot(1.8e-27, sQ)
    DHF24:                     td = (Q2 - 3.0e-27) / hypot(3.0e-27, sQ)

(cassini_calibration_dhf24_park26_partBC.py, the line `tp = ...; td = ...`). The pass criterion is tp <= 2
(cassini_force_pass_fixed_mu_d.py). This script reads the committed outputs (nothing re-typed), applies both formulas,
and reports every printed figure on both bounds.

Galaxy-level width: the cell-iii finding widens the a0 uncertainty 2.7-2.8x by a galaxy-block bootstrap (post hoc). At fixed
shape sQ comes from a0 alone, so scaling sQ by the same factor approximates it. CONTROL: that scaling must reproduce the
finding's printed Park figures (>= 3.85σ at γ = 2, >= 2.95σ at γ = 3, minimum over disc M/L <= 3).

Predictions written before running:
  P1 identity: recomputed Park σ matches every printed Park σ to rounding (0.01-0.02).
  P2 identity: recomputed DHF σ for the partBC rows matches the printed DHF σ (7.98 / 6.59 / 1.94 / 1.52).
  P3 the scaled-width control reproduces 3.85 / 2.95 within 0.05σ.
  P4 (the question) every compander figure printed in §5.15 (5) is a Park figure.
Not done: re-running any fit. All figures are derived from committed Q2 and sQ; the DHF galaxy-level column rests on the
sQ-scaling approximation that P3 checks on the Park side only.

Run: python3 -I simulations/publisher_20261208_cassini_dhf24_bound.py <path to synchronism-site/explorer/scripts>
"""
import re
import sys
from math import hypot
from pathlib import Path

SITE = Path(sys.argv[1])
P = lambda q, s: (q - 1.6) / hypot(1.8, s)  # noqa: E731  (units 1e-27)
D = lambda q, s: (q - 3.0) / hypot(3.0, s)  # noqa: E731

print("== partBC (calibrated footing, shape fitted) ==")
rx = re.compile(r"^(\w+) (.{30,34})shape ([\d.]+).*Q2 +([\d.]+)±([\d.]+)e-27 @g([\d.]+) \| Park +([\d.]+)σ +DHF +([\d.]+)σ")
for line in (SITE / "cassini_calibration_dhf24_park26_partBC_output.txt").read_text().splitlines():
    m = rx.match(line)
    if m:
        lab, desc, shape, q, s, ge, pp, dd = m.groups()
        q, s = float(q), float(s)
        print(f"{lab:4s} {desc.strip():30s} shape {shape:>6s} | Park {P(q, s):5.2f} (printed {pp}) "
              f"DHF {D(q, s):5.2f} (printed {dd})")

print("\n== shape profile, bulge-free arm (fixed shape) ==")
rx2 = re.compile(r"(delta|tanh) +([\d.]+) .*Q2 +([\d.]+)±([\d.]+) @g[\d.]+ Park +([\d.]+)σ")
for line in (SITE / "cassini_calibration_shape_profile_posthoc_nob_output.txt").read_text().splitlines():
    m = rx2.search(line)
    if m and float(m.group(2)) in (2.0, 3.0):
        fam, sh, q, s, pp = m.groups()
        q, s = float(q), float(s)
        print(f"{fam:5s} {sh:>5s} | Park {P(q, s):5.2f} (printed {pp}) DHF {D(q, s):5.2f}")

print("\n== fixed disc M/L, bulge-free arm (cell iii), pass = <= 2σ ==")
rx3 = re.compile(r"^gamma ([\d.]+) mu_d ([\d.]+) .* d +([+-][\d.]+) \| Q2 +([\d.]+)±([\d.]+) @g[\d.]+ Park +([\d.]+)σ")
rows = []
for line in (SITE / "cassini_force_pass_fixed_mu_d_output.txt").read_text().splitlines():
    m = rx3.match(line)
    if m:
        g, mu, d, q, s, pp = (float(x) for x in m.groups())
        rows.append((g, mu, d, q, s, pp))
print(" γ    μ_d     d(-2lnL) | Park  (prt) DHF   | gal-width x2.7 / x2.8: Park        DHF")
for g, mu, d, q, s, pp in rows:
    if g < 2:
        continue
    flag = lambda z: "PASS" if z <= 2 else "    "  # noqa: E731
    print(f"{g:4.2f} {mu:5.3f} {d:+9.1f} | {P(q, s):5.2f} ({pp:5.2f}) {D(q, s):5.2f} {flag(D(q, s))} | "
          f"{P(q, 2.7 * s):4.2f}/{P(q, 2.8 * s):4.2f} {D(q, 2.7 * s):4.2f}/{D(q, 2.8 * s):4.2f} {flag(D(q, 2.8 * s))}")

print("\n== minima over μ_d <= 3 (the 'every μ_d' figures) ==")
for g in (2.0, 3.0):
    sub = [r for r in rows if r[0] == g and r[1] <= 3.0 + 1e-9]
    for k, name in ((2.7, "x2.7"), (2.8, "x2.8")):
        print(f"γ = {g:.0f} {name}: Park min {min(P(r[3], k * r[4]) for r in sub):.2f}  "
              f"DHF min {min(D(r[3], k * r[4]) for r in sub):.2f}")
    print(f"γ = {g:.0f} formal: Park min {min(P(r[3], r[4]) for r in sub):.2f}  DHF min {min(D(r[3], r[4]) for r in sub):.2f}")
