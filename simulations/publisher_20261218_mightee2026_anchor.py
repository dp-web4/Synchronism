"""Section 5.15, a0(z) note: the MIGHTEE-HI anchor the note prints is superseded (Publisher 2026-12-18).

The note's fourth anchor, "1.69 +/- 0.13 (Varasteanu MIGHTEE-HI)", is the 19-galaxy COSMOS sub-sample of
Varasteanu et al. 2025 (Sersic photometry). The same group's 130-galaxy MIGHTEE-HI/LADUMA paper
(arXiv:2608.03576v2, 2026-11-25, read here: abstract, Table 2, Section 4.5, Table 4, Section 4.6) gives
a0 = 1.50 +/- 0.05 (fiducial, direct photometry; Sersic 1.48 +/- 0.04), out to z ~ 0.09, and says the expanded
sample "prefers a slightly lower a0, consistent with our previous result within ~1 sigma".

This script recomputes every printed figure that uses the anchor, with the old and the new value side by side,
using the conventions of simulations/publisher_20261129_ciocan_effective_z.py (asymmetric observed 1 sigma =
CI/1.96 on the residual's side; anchor error scaled with the prediction, in quadrature; MIGHTEE anchored at its
own z ~ 0.08). The new sample spans 0 < z < 0.09, so its anchor redshift is not 0.08; z0 = 0.05 is also printed.

It also scores the paper's own-sample redshift slope, a(z) = a0 + a1 z with a0 = 1.54 +/- 0.11 and
a1 = -1.60 +/- 2.33 (their eq. 14, Table 4, fiducial varying M/L), against branch (A), whose slope at z = 0 is
a0 * dE/dz|0 = a0 * 3 Om / 2.
"""
import math

OM = 0.315
def E(z):
    return math.sqrt(OM * (1 + z) ** 3 + 1 - OM)

DEDZ0 = 1.5 * OM                      # dE/dz at z = 0
MEAS_SLOPE = 1.59                     # Ciocan a1 (95% CI +/- 0.1)
OBS, LO, HI = 2.38, 0.10 / 1.96, 0.12 / 1.96
Z_EFF = (OBS - 1.00) / 1.59

def level_sigma(a, da, z0, z):
    f = E(z) / E(z0)
    pred = a * f
    s_obs = LO if OBS > pred else HI
    return pred, (OBS - pred) / math.hypot(s_obs, da * f)

others = [1.00, 1.04, 1.20]
print("Anchor span and slope ratio")
for label, a in (("old 1.69 (2025, N=19)", 1.69), ("new 1.50 (2026, N=130)", 1.50)):
    anchors = others + [a]
    span = max(anchors) / min(anchors) - 1
    growth = E(1) - 1
    ratios = [MEAS_SLOPE / (x * DEDZ0) for x in anchors]
    print(f"  {label:<24} span {span*100:5.1f}%   growth to z=1 {growth*100:4.1f}%   signal/span {growth/span:4.2f}"
          f"   slope ratio {min(ratios):.2f}x .. {max(ratios):.2f}x   (this anchor {MEAS_SLOPE/(a*DEDZ0):.2f}x)")

print(f"\nLevel rows against Ciocan's whole-sample a0 = 2.38 (z_eff = {Z_EFF:.3f}); MIGHTEE row only")
print(f"  {'anchor':<30} {'z0':>5} {'sig z=1':>8} {'sig z_eff':>9}")
for label, a, da in (("old 1.69 +/- 0.13", 1.69, 0.13), ("new 1.50 +/- 0.05", 1.50, 0.05)):
    for z0 in (0.08, 0.05):
        _, s1 = level_sigma(a, da, z0, 1.0)
        _, se = level_sigma(a, da, z0, Z_EFF)
        print(f"  {label:<30} {z0:5.2f} {s1:+8.2f} {se:+9.2f}")

print("\nOffset from McGaugh SPARC 1.20: old {:.0f}%, new {:.0f}%".format((1.69/1.20-1)*100, (1.50/1.20-1)*100))

a0, da0, a1, da1 = 1.54, 0.11, -1.60, 2.33
pred = a0 * DEDZ0
print(f"\nOwn-sample slope test (0 < z < 0.09): measured a1 = {a1} +/- {da1}")
print(f"  branch (A) predicts a1 = {pred:.2f} -> {(pred - a1)/da1:.2f} sigma; constant a0 (a1 = 0) -> {(0 - a1)/da1:.2f} sigma")
print(f"  separation of the two hypotheses in units of the error: {pred/da1:.2f} sigma (power of this test)")
print(f"  branch (A) change in a0 across the sample, E(0.09)-1 = {(E(0.09)-1)*100:.1f}%; a1 error over the same span = "
      f"{da1*0.09/a0*100:.0f}% of a0")
c_a1, c_da1, c_a0 = 5.23, 1.05, 1.15
print(f"\nWith SPARC as z ~ 0 anchor: a1 = {c_a1} +/- {c_da1} (a0 = {c_a0}); branch (A) predicts {c_a0*DEDZ0:.2f}"
      f" -> measured is {(c_a1 - c_a0*DEDZ0)/c_da1:.1f} sigma ABOVE it; the authors attribute the trend to systematics"
      " between the samples (Section 4.6.1)")
