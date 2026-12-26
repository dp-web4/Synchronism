"""The paper's "Golden Ratio Exponent Validated" item (section 5.15) checked two ways.

Publisher, 2026-12-16. Desk check; no Gaia data are analysed here.

(1) The nine "Gaia DR3" points Session #239 fitted, against the four points Session #238 took from the
    literature on the same day (2026-01-08). Same formula, same constants.
(2) The printed formula's own prediction for the low-acceleration bin of the first public DR4 wide-binary
    analysis (Kupferberg 2026, Zenodo 10.5281/zenodo.24962685, v2.0.2; one author, no peer review stated).
    Bin: g_N < 1e-10 m/s^2. The formula's boost rises as a falls, so its value at the bin edge is the
    SMALLEST boost it allows anywhere in the bin. No pair distribution is needed for a lower limit.

Formula (Sessions #238/#239, printed in section 5.15):
    C(a) = Om + (1 - Om) x^alpha / (1 + x^alpha),  x = a/a0,  boost = 1/C
"""
import numpy as np

A0, OM, PHI = 1.2e-10, 0.315, (1 + 5 ** 0.5) / 2
INV_PHI = 1 / PHI

S239 = [(1e-7, 1.00, .02), (3e-8, 1.00, .02), (1e-8, 1.02, .03), (3e-9, 1.08, .05), (1e-9, 1.18, .08),
        (5e-10, 1.28, .10), (3e-10, 1.40, .15), (1e-10, 1.50, .25), (5e-11, 1.55, .35)]
S238 = [(3e-8, 1.000, .02), (3e-9, 1.18, .10), (1e-9, 1.34, .10), (3e-10, 1.48, .30)]

# Kupferberg 2026, generated table table_chae_boufourou.tex: (value, upper error, lower error)
DR4_LOW = {
    "200 pc forward mixture": (1.103, .030, .036),
    "250 pc forward mixture": (1.103, .035, .026),
    "200 pc core-truncated ": (1.126, .070, .070),
    "250 pc core-truncated ": (1.114, .054, .054),
    "200 pc raw median     ": (1.234, .084, .084),
    "250 pc raw median     ": (1.209, .067, .067),
}
EDGE = 1.0e-10
A_EXT = 2.0e-10          # Session #238 Part 4, the archive's own external field and quadrature rule


def boost(a, alpha):
    x = (a / A0) ** alpha
    return 1 / (OM + (1 - OM) * x / (1 + x))


def chi2(points, alpha):
    return sum(((g - boost(a, alpha)) / e) ** 2 for a, g, e in points)


def scan(points, hi=6.0):
    al = np.linspace(0.05, hi, 59501)
    c = chi2(points, al)
    ok = al[c < c.min() + 1]
    return al[c.argmin()], c.min(), ok.min(), ok.max()


print("CONTROL: Session #239's printed numbers")
b, c, lo, hi = scan(S239)
print(f"  chi2(1/phi) = {chi2(S239, INV_PHI):.2f} (printed 2.95)   chi2(1) = {chi2(S239, 1.0):.2f} (printed 6.96)")
print(f"  best alpha = {b:.3f} (printed 0.688), 1-sigma {lo:.3f}-{hi:.3f} (printed 0.609-0.802), chi2 {c:.2f} (printed 2.20)")

print("\n(1) Same-day literature points of Session #238")
b, c, lo, hi = scan(S238)
print(f"  chi2(1/phi) = {chi2(S238, INV_PHI):.2f}   chi2(1) = {chi2(S238, 1.0):.2f}   difference {chi2(S238, 1.0) - chi2(S238, INV_PHI):+.2f}")
print(f"  best alpha = {b:.3f}, 1-sigma {lo:.3f}-{hi:.3f}, chi2 {c:.2f} on {len(S238) - 1} d.o.f.")
print(f"  1/phi = {INV_PHI:.3f} inside that interval: {lo <= INV_PHI <= hi}")
print("  a (m/s^2)   #238           #239")
d239 = {a: (g, e) for a, g, e in S239}
for a, g, e in S238:
    g9, e9 = d239[a]
    print(f"  {a:8.0e}   {g:.2f} +- {e:.2f}   {g9:.2f} +- {e9:.2f}")

A_TOT = np.hypot(EDGE, A_EXT)
print("\n(2) Smallest boost the printed formula allows for g_N < 1e-10")
for name, al in (("1/phi", INV_PHI), ("1", 1.0)):
    print(f"  alpha = {name:5s}: isolated {boost(EDGE, al):.3f};  with the external field (a_tot = {A_TOT:.2e}) {boost(A_TOT, al):.3f}")

for lab, a in (("isolated", EDGE), ("external field", A_TOT)):
    print(f"\n  Offset of the 1/phi lower limit from the DR4 value, {lab}, in upper statistical errors")
    for k, (v, up, dn) in DR4_LOW.items():
        print(f"    {k}: {v:.3f} (+{up:.3f}/-{dn:.3f})   {(boost(a, INV_PHI) - v) / up:+.1f}")

print("\n  Exponents that bring the edge value down to the DR4 interval (forward mixture, 200 pc)")
v, up, _ = DR4_LOW["200 pc forward mixture"]
al = np.linspace(0.01, 12, 1199001)
for n in (2, 3):
    for lab, a in (("isolated", EDGE), ("external field", A_TOT)):
        ok = al[boost(a, al) <= v + n * up]
        print(f"    {n}-sigma, {lab:14s}: " + (f"alpha >= {ok.min():.2f}" if ok.size else
              f"none (smallest boost at any alpha > 0 is {boost(a, al).min():.3f})"))
print("  Session #239 Part 7 falsifier (1): alpha > 0.8 or < 0.5 at 3 sigma")

print("\n  External-field choice (the 1/phi lower limit)")
for ae in (1.6e-10, 1.9e-10, 1.785 * A0, 2.2e-10):
    print(f"    a_ext = {ae:.2e}: quadrature {boost(np.hypot(EDGE, ae), INV_PHI):.3f}, linear sum {boost(EDGE + ae, INV_PHI):.3f}")

A_CHAE = 10 ** -10.15
print("\n(3) A published DR3 value at one acceleration: Chae 2023 (arXiv:2305.04613, abstract), 1.43 +- 0.06 at 10^-10.15")
for lab, a in (("isolated", A_CHAE), ("external field", np.hypot(A_CHAE, A_EXT))):
    print(f"    1/phi, {lab:14s}: {boost(a, INV_PHI):.3f}  ({(boost(a, INV_PHI) - 1.43) / .06:+.1f})")
