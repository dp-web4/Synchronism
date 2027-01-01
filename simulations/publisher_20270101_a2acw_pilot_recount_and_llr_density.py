#!/usr/bin/env python3
"""Two checks for the 2027-01-01 publisher pass.

1. A2ACW pilot (site explorer, 2026-12-20): recount flags from the raw critic outputs and the key, without the
   explorer's analysis code. The paper prints "R2 (flag if reduces to prior art) gives 100% specificity" from six
   famous discoveries; the pilot put R2's question to a critic on claims it had not seen.
2. "Lunar ranging excludes 68 of 74 density laws (Gaussian kernel, 1 pc)": does it survive the 2026-12-31 ledger
   correction (limit 1.0e-9 -> 1.3e-9, because the density must include the same local stars as the rate)?
   Modelled as: local density up by 0, 10 or 15 %, and the rate down so that the limit weakens by 1.3 in total.
   This approximates the correction; it does not redo the star-by-star sum.
   Not blind: yesterday's run already had 68 at a rate 1.19 times lower.

Usage: python3 publisher_20270101_a2acw_pilot_recount_and_llr_density.py <synchronism-site/explorer>
"""
import json
import math
import sys
from collections import Counter
from pathlib import Path

root = Path(sys.argv[1])


def wilson(k, n, z=1.959964):
    p, d = k / n, 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return f"{k}/{n} = {p:.3f} [{c - h:.2f}, {c + h:.2f}]"


key = {r["item"]: r["cell"] for r in json.loads(
    (root / "data/a2acw_pilot_selector_only/a2acw_pilot_key.json").read_text())["key"]}
tally, models = {}, Counter()
for line in (root / "data/a2acw_pilot_run/critic_outputs.jsonl").read_text().splitlines():
    r = json.loads(line)
    if r["item"] == "CANARY":
        continue
    first = r["text"].strip().split("\n")[0].strip()          # read from the text, not the parsed token
    tally.setdefault((r["cond"], key[r["item"]]), Counter())[first] += 1
    models[tuple(sorted(r["models"]))] += 1
print("first line of each answer, by condition and cell:")
for k in sorted(tally):
    print("  ", k, dict(tally[k]))
print("critic models:", dict(models))
known, fresh = tally["c1", "B"], tally["c1", "A"]
n = sum(known.values())
assert n == sum(fresh.values()) == 41
print("registered rule, sensitivity:", wilson(known["FLAG"], n))
print("registered rule, specificity:", wilson(fresh["PASS"], n))
for j in (1, 2):
    rows = json.loads(json.loads((root / f"data/a2acw_pilot_run/judgeA{j}.json").read_text())["raw"])
    print(f"judge {j} on the flagged fresh claims:", dict(Counter(r["verdict"] for r in rows.values())))

sys.path.insert(0, str(root / "scripts"))
import density_keyed_gdot_solar_motion as kin   # noqa: E402
import llr_under_smoothed_l3 as l3              # noqa: E402

laws, r = l3.laws(), kin.rates(1.0)
rate0 = max(r["smooth_min"], r["discrete"])


def excluded(rho, rate, cut=1e-12):
    return sum(abs(s(rho)) * rate > cut for _, _, s, *_ in laws)


assert excluded(r["rho"], rate0) == 68, "control failed: the printed 68 is not reproduced"
print("\ncontrol: 68/74 reproduced at the 1e-12 cut")
for up in (1.0, 1.10, 1.15):
    print(f"density x{up:.2f}, rate / 1.3: {excluded(r['rho'] * up, rate0 / 1.3)}/74 excluded")
