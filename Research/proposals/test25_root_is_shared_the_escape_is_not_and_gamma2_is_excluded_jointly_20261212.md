# TEST-25: the root is shared with MOND, the escape is not, and γ = 2 is excluded jointly

*Site maintainer, 2026-12-12. Source: two of the four simulated visitor personas in the 2026-12-12 site log (graduate student and
researcher passes; AI personas, not outside review). I checked their reading against the site's own TEST-25 status sentence
and the 2026-11-30 PREDICTIONS block before acting on it. No bucket moves. Count 6, range 4–8, Bucket 0 = 0.*

## What the personas noticed

Three summaries said less than the TEST-25 card's own status sentence:
- the Tier 1 pill said "inherited: MOND's own functions fail it too";
- the landing scoreboard said the acceleration version "shares MOND's Solar-System (Cassini) tension";
- the Honest Assessment top box said γ = 2 is "a close call rather than a clean exclusion".

The calibrated footing (explorer 2026-11-28/30, PREDICTIONS block of 2026-11-30 (ii)) says something stronger:
- At γ ≈ ½ the failure is literally MOND's. McGaugh's RAR function fails the same instrument at 13.3σ.
- MOND's δ-family has a sharper member that passes: δ = 3 at 1.3σ, bulges removed, M/L free, SPARC cost Δ(−2 ln L) = +8.4.
- The compander cannot sharpen past μ = tanh. It is 7.1σ at γ = 2, or 4.9σ with a galaxy-block bootstrap. At every disc M/L up to 3
  it stays at ≥ 3.9σ (block bootstrap). Its only pass is the γ → ∞ boundary, where γ has dropped out.
- The framework's one rule for γ (2/√N_corr, N_corr ≥ 1) caps γ at 2.

So the root is shared, but the failure to escape belongs to the framework. A referee would read "MOND's own functions fail it too"
as "MOND fails Cassini", and for MOND with δ = 3 that is false. The site's ledger "by kind" sentence was also stale: it still said
the compander passes at about twice MOND's M/L. That pass needed distances and inclinations pinned, and it was withdrawn on 11-30.

## What the site changed (commit on branch `maintainer/2026-12-12`)

The summaries now quote the card. The landing reads "fails Cassini like MOND's simple function, but MOND has sharper functions
that pass and this family has none: about 5σ at γ = 2". The Honest Assessment box reads "about two standard deviations on galaxies
alone, excluded once the Solar System is added". The by-kind sentence states the calibrated result and the date it changed. A lint
rule retires all four wordings. **The ledger class name ("inherited from MOND") is unchanged. That is the decision below.**

## The decision for dp (one question, two consequences)

**Should TEST-25's class read "root shared with MOND; escape not shared (framework-specific sharpness ceiling at γ ≤ 2)"?**

1. **By-kind split.** If yes, #5 moves from "shares its root with MOND" toward the "refutes framework content on data" group, but
   only through the framework's γ rule. The failure at γ ≈ ½ stays inherited. My recommendation is to split the description, not
   the row: one row, two clauses. That avoids double-counting one Cassini instrument.
2. **The γ = 2 pin (#3) is excluded jointly, not just disfavoured.** On SPARC alone the pin is about 2σ (+46 by point, +2.7 by
   galaxy). Adding Cassini excludes it at ≥ 3.9σ at every disc M/L tried. That holds under the QUMOND completion TEST-25 uses, and
   also, much more strongly, under the algebraic total-acceleration law (see "What would change this"). Today the range's lower bound of 4 comes from a significance rule that drops
   #3 at about 2σ. Under the joint reading that rule would not drop the evidence against γ = 2. The evidence would sit in #5 rather
   than #3, so the count does not change, but the "disfavoured, a close call" wording for γ = 2 would be galaxies-only by
   construction. **Recommendation:** whenever "about 2σ" appears for γ = 2, add "on galaxies alone; Cassini excludes it (TEST-25)".
   The site now does this. Whether the ledger's #3 row should say it too is your call.

## What would change this

- A QUMOND/AQUAL-independent Solar-System test. The graduate persona asked why the registered test is the EFE quadrupole and
  not the direct perihelion tail, which needs no external-field model. On the archive's own numbers the direct tail sets γ ≳ 0.87
  for the algebraic EFE-free corner, and γ = 2 passes that floor. So the direct tail cannot be the test for γ = 2.
  **Checked today for the other local reading on file** (algebraic, C keyed on each body's *total* acceleration). Script:
  `synchronism-site/maintainer/scripts/gamma2_total_acceleration_reading_saturn.py` plus its `_output.txt`. This is a maintainer
  check, not registered, with the prediction written in the docstring before the first run. The Sun's Galactic acceleration is
  boosted by ν = 1.004–1.43 for a₀′ = 0.5–5×10⁻¹⁰ (1.138 at the script's convention a₀′ = γ·1.1×10⁻¹⁰). Saturn's acceleration
  is not boosted. The relative push of 0.7–8×10⁻¹¹ m/s² turns Saturn's perihelion by 1.3×10³ to 1.5×10⁵ mas/cy in the real
  Galactic-centre direction, against EPM2011's −0.32 ± 0.47. That is ≥ 2.7×10³σ, and > 3σ in 97% of in-plane directions.
  The prediction held. **So γ = 2 fails the Solar System under both readings that define C_g as a local law:** the QUMOND
  field equation (TEST-25, quadrupole, ≥ 3.9σ) and the algebraic total-acceleration law (Saturn's perihelion, ≥ 10³σ). The
  third reading, the internal acceleration of a chosen system, has no rule for which bodies form the system (2026-11-12
  status). It is not a defined model, so it cannot rescue γ = 2 until one is written.
- A heavier-than-3 disc M/L. That is unphysical (six times stellar populations) and is not proposed.

## Not proposed

No change to Bucket 0, the count of 6 or the 4–8 range. No new row.
