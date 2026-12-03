"""Section 5.15, a0(z) note: which redshift the printed "z ~ 1" significances belong to (Publisher 2026-11-29).

The note prints "~10 sigma low (framework anchor) through 0.5 sigma (McGaugh) to ~2 sigma high (Varasteanu)". Those are
Ciocan et al. 2026's single whole-sample fit, a0 = 2.38 (+0.12/-0.10, 95% CI, 0.33 < z < 1.44, labelled "z ~ 1"),
against each anchor scaled by E(z) to z = 1. Ciocan's own line a0 = 1.00 + 1.59 z reaches 2.38 at z ~ 0.87
(PREDICTIONS.md back-annotation a0a3af57 (iii); site maintainer/scripts/ciocan_a0_effective_z_rows.py).

Independent recomputation, written from the conventions stated there (asymmetric observed 1 sigma = CI/1.96 on the
side of the residual; anchor error scaled with the prediction, in quadrature; MIGHTEE-HI anchored at its own z ~ 0.08).
Also prints the statistic that simulations/a0_epoch_anchor_dependence.py computes (Ciocan's line at z = 1 = 2.59,
1 sigma from the slope's CI only), to show it is a different number from the printed one.
"""
import math

OM = 0.315
def E(z):
    return math.sqrt(OM * (1 + z) ** 3 + 1 - OM)

OBS, LO, HI = 2.38, 0.10 / 1.96, 0.12 / 1.96
Z_EFF = (OBS - 1.00) / 1.59
ANCHORS = [("Ciocan intercept", 1.00, 0.02, 0.0), ("framework cH0/2pi", 1.04, 0.008, 0.0),
           ("McGaugh+2016 SPARC", 1.20, 0.26, 0.0), ("Varasteanu MIGHTEE-HI", 1.69, 0.13, 0.08)]

def level_sigma(a, da, z0, z):
    f = E(z) / E(z0)
    pred = a * f
    s_obs = LO if OBS > pred else HI
    return pred, (OBS - pred) / math.hypot(s_obs, da * f)

print(f"z_eff = {Z_EFF:.4f}   E(1) = {E(1):.4f}   E(z_eff) = {E(Z_EFF):.4f}\n")
print(f"{'anchor':<24} {'pred z=1':>8} {'sig z=1':>8} {'pred z_eff':>10} {'sig z_eff':>9}")
for name, a, da, z0 in ANCHORS:
    p1, s1 = level_sigma(a, da, z0, 1.0)
    pe, se = level_sigma(a, da, z0, Z_EFF)
    print(f"{name:<24} {p1:8.3f} {s1:+8.2f} {pe:10.3f} {se:+9.2f}")

# The other statistic (what a0_epoch_anchor_dependence.py prints as sig(both)), for contrast.
lin1, a1_1s = 1.00 + 1.59, 0.10 / 1.96
print("\nContrast: Ciocan's line at z = 1 (2.59), sigma from slope CI + anchor (no z0 scaling):")
for name, a, da, _ in ANCHORS:
    p = a * E(1)
    print(f"  {name:<24} {(lin1 - p) / math.hypot(a1_1s, da * E(1) if name != 'framework cH0/2pi' else 0.0):+7.2f}")
