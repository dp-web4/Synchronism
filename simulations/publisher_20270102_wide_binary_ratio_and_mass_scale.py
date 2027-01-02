"""Correction to publisher_20261216_wide_binary_exponent_vs_dr4.py, part (2).

Publisher, 2027-01-02. Desk check; no Gaia data are analysed here. Not registered: the sizes were worked out
roughly by hand before this script was written.

(1) The 12-16 script compared the formula's ABSOLUTE boost with all three DR4 estimators of Kupferberg 2026
    (v2.0.2). Only the forward mixture is absolute. In the author's code (src/wb_gravity/estimators.py) the raw
    and core-truncated values are (median v / median v in the control bin)^2, control = log g_N in [-9, -7.5].
    The formula boosts the control bin too, so those two must be compared with the formula's low/control RATIO.
(2) An error shared by all star masses multiplies every absolute value by one factor and cancels in that ratio.

Formula (Sessions #238/#239): C(a) = Om + (1-Om) x^al/(1+x^al), x = a/a0, boost = 1/C, falls as a rises.
Smallest low/control ratio the formula allows: both bins at the edges nearest each other.
"""
import numpy as np

A0, OM, INV_PHI = 1.2e-10, 0.315, 2 / (1 + 5 ** 0.5)
LOW_EDGE, CTRL_EDGE, A_EXT = 1e-10, 1e-9, 2e-10
GM_SUN, AU = 1.32712e20, 1.495979e11


def boost(a, al=INV_PHI):
    x = (a / A0) ** al
    return 1 / (OM + (1 - OM) * x / (1 + x))


def tot(a, ext):
    return np.hypot(a, ext)


# value, upper error, lower error; control mixture from the same table
RATIO = {"200 pc raw median": (1.234, .084), "250 pc raw median": (1.209, .067),
         "200 pc core-truncated": (1.126, .070), "250 pc core-truncated": (1.114, .054)}
MIX = {"200 pc": ((1.103, .030, .036), (1.035, .015, .017)), "250 pc": ((1.103, .035, .026), (1.027, .015, .012))}

rng = np.random.default_rng(20270102)
r = 10 ** rng.uniform(np.log10(0.5), np.log10(30), 400000) * 1e3 * AU   # illustrative: log-uniform separations
g = GM_SUN * 1.5 / r ** 2                                               # illustrative: 1.5 solar masses per pair
lo, hi = g < LOW_EDGE, g >= CTRL_EDGE

print("CONTROL: 12-16 figures", *(f"{boost(tot(LOW_EDGE, e)):.3f}" for e in (0, A_EXT)), "(printed 1.57, 1.38)")
for lab, ext in (("isolated", 0.0), ("with the Galaxy's field", A_EXT)):
    bl, bc = boost(tot(LOW_EDGE, ext)), boost(tot(CTRL_EDGE, ext))
    rmin = bl / bc
    rtyp = np.median(boost(tot(g[lo], ext))) / np.median(boost(tot(g[hi], ext)))
    print(f"\n{lab}: smallest low boost {bl:.3f}, largest control boost {bc:.3f}, smallest ratio {rmin:.3f}; "
          f"illustrative population ratio {rtyp:.3f}")
    print("  estimator                 value   vs absolute (12-16)   vs smallest ratio   vs illustrative ratio")
    for k, (v, e) in RATIO.items():
        print(f"  {k:24s}  {v:.3f}   {(bl - v) / e:+6.1f}                {(rmin - v) / e:+6.1f}              {(rtyp - v) / e:+6.1f}")
    for k, ((v, up, _), (c, _, cd)) in MIX.items():
        q = v / c
        s = q * np.hypot(up / v, cd / c)
        print(f"  {k} mixture, low/control    {q:.3f} +- {s:.3f} (errors treated as independent): "
              f"vs smallest ratio {(rmin - q) / s:+.1f}, vs illustrative {(rtyp - q) / s:+.1f}")
        print(f"     shared mass overestimate that lifts the low value to the formula's minimum: {bl / v - 1:.0%}; "
              f"the control value would then read {c * bl / v:.2f}, formula's maximum there {bc:.2f}")
