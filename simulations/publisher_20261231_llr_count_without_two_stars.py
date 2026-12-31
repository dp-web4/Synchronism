#!/usr/bin/env python3
"""Does "lunar ranging excludes 68 of 74 density laws (Gaussian kernel, 1 pc)" survive without its two main stars?

The executive summary and conclusion print 68 of 74. The 2026-12-30 ledger block says the general 1 pc bound gets
about five times weaker without alpha Centauri and Barnard's Star, but does not redo the 68, which was computed
with the older hand list of stars (site explorer 2026-09-23 and 2026-10-20) and a cut loosened to 1e-12 /yr.

Expectation written before the run (from margins already printed in unfloored_c_rho_llr_output.txt, so this is a
calculation, not a blind test): the two gamma = 2, rho_c = 0.00175 laws drop out at the 1e-12 cut, leaving 66;
at the published 2-sigma edges nothing falls below 68.

Control: with every star kept, the count at 1e-12 must be 68.

Usage: python3 publisher_20261231_llr_count_without_two_stars.py <synchronism-site/explorer/scripts>
"""
import sys

sys.path.insert(0, sys.argv[1])
import density_keyed_gdot_solar_motion as kin   # noqa: E402
import llr_under_smoothed_l3 as l3              # noqa: E402

ELL = 1.0
CUTS = [("1e-12, the cut behind the printed 68", 1e-12),
        ("Hofmann & Mueller 2018, 2 sigma edge", 7.1e-14 + 2 * 7.6e-14),
        ("Biskupek et al. 2021, 2 sigma edge", 2.4e-14)]
ALPHA = {"alpha Cen AB", "Proxima"}
CASES = [("all stars", set()), ("no alpha Cen system", ALPHA), ("no Barnard", {"Barnard"}),
         ("neither", ALPHA | {"Barnard"})]

all_stars = list(kin.STARS)
laws = l3.laws()
counts = {}
for label, drop in CASES:
    kin.STARS = [s for s in all_stars if s[0] not in drop]
    r = kin.rates(ELL)
    rate = max(r["smooth_min"], r["discrete"])
    print(f"{label:>20}: |d ln rho_s/dt| = {rate:.3g} /yr (stars {r['discrete']:.3g}, smooth floor {r['smooth_min']:.3g})")
    for cut_name, cut in CUTS:
        survivors = [name for name, _, s, *_ in laws if abs(s(r["rho"])) * rate <= cut]
        counts[label, cut] = len(laws) - len(survivors)
        print(f"{'':>22}{cut_name}: {len(laws) - len(survivors)}/{len(laws)} excluded; pass: {survivors}")

assert counts["all stars", 1e-12] == 68, "control failed: the printed 68 is not reproduced"
print("\ncontrol: 68/74 with every star at 1e-12: reproduced")
