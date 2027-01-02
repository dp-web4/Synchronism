"""Publisher 2026-12-25: two rows of the "Validated Predictions" tables contain no gamma. What does gamma itself give?

Whitepaper 5.12 and Appendix B.5 list "Bulk modulus, B vs E_coh/V_a, r = 0.951, #120"; 5.12 also lists
"Melting point, T_m vs E_coh, r = 0.948, #77". Cohesive energy and atomic volume are measured inputs, not functions of gamma.

Part 1 reads the data tables of the original session scripts (parsed, not retyped, not executed) and computes the printed
row, the same property against 1/gamma_phonon = theta_D/(2T), and both with diamond left out.
Part 2 reads the site explorer's committed Cassini output and applies the galaxy-block width factor (2.7 to 2.8, ledger
2026-12-01 (iii)) to the bulge-free gamma = 2 and 3 rows printed in 5.15 item (5), on both Cassini bounds.

CONTROLS: part 1 must reproduce 0.951, 0.719, 0.712, 0.948; part 2 must reproduce 7.1, 5.5 (point level) and
4.9, 3.9 (galaxy level, Park). Exit 1 if any fails.
Not done: no fit is re-run. The bracketed (DHF24) galaxy-level figures scale the width and are not a refit.

Run from the repo root:
  python3 simulations/publisher_20261225_rows_without_gamma.py <path to synchronism-site/explorer/scripts>
"""
import ast
import re
import sys
from math import hypot
from pathlib import Path

import numpy as np

CHEM = Path(__file__).resolve().parent / "chemistry"
ok = True


def table(script, name):
    for node in ast.parse((CHEM / script).read_text(encoding="utf8")).body:
        if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", None) == name:
            return ast.literal_eval(node.value)
    raise SystemExit(f"{name} not found in {script}")


def r(x, y):
    return float(np.corrcoef(x, y)[0, 1])


def control(label, value, expected, digits):
    global ok
    good = round(value, digits) == expected
    ok &= good
    print(f"  control {label}: {value:.{digits + 1}f} vs {expected} {'ok' if good else 'FAIL'}")


print("== Part 1: rows without gamma ==")
d = table("bulk_modulus_coherence.py", "materials")
for label, names in (("all", list(d)), ("no diamond", [k for k in d if k != "Diamond"])):
    B = [d[k]["B"] for k in names]
    coh = r(B, [d[k]["E_coh"] / d[k]["V_a"] for k in names])
    gam = r(B, [d[k]["theta_D"] for k in names])
    print(f"#120 {label:10s} n={len(names)}  B vs E_coh/V_a {coh:.3f}   B vs 1/gamma_phonon {gam:.3f}")
    if label == "all":
        control("#120 E_coh/V_a", coh, 0.951, 3)
        control("#120 1/gamma", gam, 0.719, 3)

d = table("elastic_moduli_coherence.py", "elements_data")
for label, names in (("all", list(d)), ("no diamond", [k for k in d if k != "C-d"])):
    gam = r([d[k]["B"] for k in names], [d[k]["theta_D"] for k in names])
    print(f"#110 {label:10s} n={len(names)}  B vs 1/gamma_phonon {gam:.3f}")
    if label == "all":
        control("#110 1/gamma", gam, 0.712, 3)

d = table("melting_point_coherence.py", "elements")
tm = r([v[0] for v in d.values()], [v[2] for v in d.values()])
print(f"#77  all        n={len(d)}  T_m vs E_coh {tm:.3f}")
control("#77 T_m vs E_coh", tm, 0.948, 3)
d = table("elastic_moduli_coherence.py", "elements_data")
for label, names in (("all", list(d)), ("no diamond", [k for k in d if k != "C-d"])):
    print(f"#110 {label:10s} n={len(names)}  T_m vs 1/gamma_phonon "
          f"{r([d[k]['Tm'] for k in names], [d[k]['theta_D'] for k in names]):.3f}")

print("\n== Part 2: Cassini tensions, bulge-free, fixed shape ==")
rx = re.compile(r"tanh +([\d.]+) .*Q2 +([\d.]+)±([\d.]+) @g[\d.]+ Park")
text = (Path(sys.argv[1]) / "cassini_calibration_shape_profile_posthoc_nob_output.txt").read_text(encoding="utf8")
want = {2.0: (7.1, 4.9), 3.0: (5.5, 3.9)}
seen = set()
for line in text.splitlines():
    m = rx.search(line)
    if not m or float(m.group(1)) not in want or float(m.group(1)) in seen:
        continue
    g, q, s = (float(v) for v in m.groups())
    seen.add(g)
    park = [(q - 1.6) / hypot(1.8, k * s) for k in (1, 2.7, 2.8)]
    dhf = [(q - 3.0) / hypot(3.0, k * s) for k in (1, 2.7, 2.8)]
    print(f"gamma={g:.0f} Q2={q}+-{s}  Park point {park[0]:.2f}, galaxy {park[1]:.2f}/{park[2]:.2f}   "
          f"DHF24 point {dhf[0]:.2f}, galaxy {dhf[1]:.2f}/{dhf[2]:.2f}")
    control(f"gamma={g:.0f} Park point", park[0], want[g][0], 1)
    near = min(abs(p - want[g][1]) for p in park[1:]) <= 0.1
    ok &= near
    print(f"  control gamma={g:.0f} Park galaxy within 0.1 of {want[g][1]}: {'ok' if near else 'FAIL'}")
if seen != set(want):
    ok = False
    print("  FAIL: a gamma row is missing from the site output")

print("\nALL CONTROLS OK" if ok else "\nCONTROL FAILURE")
sys.exit(0 if ok else 1)
