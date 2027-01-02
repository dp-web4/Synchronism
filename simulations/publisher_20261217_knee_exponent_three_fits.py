"""rho_crit exponent = s - 2, s = dlog Sigma_c / dlog V, SPARC Table 1. Forward, orthogonal and inverse fits, galaxy bootstrap.
Usage: python3 publisher_20261217_knee_exponent_three_fits.py sparc_real_data/SPARC_Lelli2016c.mrt"""
import sys
import numpy as np
rows = []
for ln in open(sys.argv[1], encoding="utf-8", errors="replace"):
    t = ln.split()
    if len(t) < 18 or not t[1].isdigit() or not t[17].isdigit():
        continue
    try:
        rows.append((float(t[12]), float(t[15]), int(t[17]), float(t[11])))
    except ValueError:
        pass
assert len(rows) == 175
a = np.array([r for r in rows if r[2] <= 2 and r[1] > 0 and r[0] > 0 and r[3] > 0])
assert len(a) == 129
x, y = np.log10(a[:, 1]), np.log10(a[:, 0])


def fits(x, y):
    c = np.cov(x, y)
    fwd = c[0, 1] / c[0, 0]
    inv = c[1, 1] / c[0, 1]
    w, v = np.linalg.eigh(c)
    return np.array([fwd, v[1, 1] / v[0, 1], inv]) - 2


p = fits(x, y)
rng = np.random.default_rng(1217)
b = np.array([fits(x[i], y[i]) for i in rng.integers(0, len(x), (5000, len(x)))])
for k, nm in enumerate(("forward", "orthogonal", "inverse")):
    print(f"{nm:11s} exponent {p[k]:+.2f}  boot sd {b[:, k].std():.2f}  95% [{np.percentile(b[:, k], 2.5):+.2f}, {np.percentile(b[:, k], 97.5):+.2f}]"
          f"  z(+2) {(2 - p[k]) / b[:, k].std():+.1f}  z(+0.5) {(0.5 - p[k]) / b[:, k].std():+.1f}  z(0) {-p[k] / b[:, k].std():+.1f}")
