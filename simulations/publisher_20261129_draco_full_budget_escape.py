"""Draco: escape M/L for the 6.39 cap on the FULL error budget (Publisher 2026-11-29, answers Nova's HOLD on #21).

The 2026-11-27 UPDATE in section 5.15 (TEST-10) printed "on the full budget ... excluded at 5.2-11 sigma, and escaping
it needs M/L ~ 19". The 19 is the sigma-only row (Geha+2026 + 0.3 km/s definition systematic, Wolf k = 3, inherited
L = 2.2e5) of synchronism-site explorer/findings/scripts/draco_sigma_update_cap_reach.py (blob 27c9109a), which
carries no luminosity, radius or distance error. The 5.2-11 sigma comes from that script's full-budget block, in
ln(B_req). This computes the escape on that same full budget, at the six-system Sidak threshold 3.51:

    z(M/L) = ln(B_req(M/L) / 6.39) / sd(ln B),   B_req(M/L) = B_req(4) * 4 / (M/L)
    => M/L_esc = 4 * B_req(4) / (6.39 * exp(3.51 * sd))

Inputs copied from the source script (constants and error terms unchanged).
"""
import math

G = 4.300917270e-6           # kpc (km/s)^2 / Msun
R, K, CAP, THR = 0.29, 3.0, 6.39, 3.51
s, e = 9.55, math.hypot(0.26, 0.3)  # Geha+2026 sigma, stat + 0.3 definition systematic

print(f"{'luminosity':<22} {'dM_V':>4} {'B_req(4)':>8} {'sd(lnB)':>7} {'z@6.39':>6} {'M/L_esc':>7} {'z check':>8}")
for Lx, lab in ((2.2e5, "L=2.2e5 (inherited)"), (2.83e5, "L=2.83e5 (M_V=-8.8)")):
    for dMV in (0.3, 0.1):
        sn = math.sqrt(G * (Lx * 4 / 2) / (K * R))
        b4 = (s / sn) ** 2
        sd = math.sqrt((2 * e / s) ** 2 + (0.4 * math.log(10) * dMV) ** 2 + (19 / 221) ** 2 + (6 / 76) ** 2)
        z4 = math.log(b4 / CAP) / sd
        ml = 4 * b4 / (CAP * math.exp(THR * sd))
        zc = math.log(b4 * 4 / ml / CAP) / sd
        print(f"{lab:<22} {dMV:4.1f} {b4:8.1f} {sd:7.3f} {z4:6.1f} {ml:7.2f} {zc:8.3f}")

# Control: the sigma-only escape the 11-27 note printed (no photometric/radius/distance error, L = 2.2e5).
s3 = s - THR * e
ml_sig = (s3 / math.sqrt(CAP)) ** 2 * K * R / G * 2 / 2.2e5
print(f"\nsigma-only control (source script row 'Geha+2026 + 0.3 defn sys', Wolf): M/L_esc = {ml_sig:.2f}")
