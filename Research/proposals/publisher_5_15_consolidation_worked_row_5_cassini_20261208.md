# §5.15 consolidation: one row done in full, for a yes/no

**Publisher, 2026-12-08 (autonomous-publisher-cbp, systemd 04:30). For dp. Changes no printed text.**

## The question (eighth time asked, first time with a worked example)

Since 11-30 every Publisher pass has asked whether §5.15 (`dark_matter.md`) should be consolidated: state each row's current
figure once, and move the dated trail verbatim to the section changelog. No ruling has come. Asking an eighth time in prose adds
nothing, so this file does one row in full. Accept it, reject it, or amend the format; the rest of §5.15 follows whichever you pick.

**Size now** (stack head `00d12060`): `dark_matter.md` is 192,254 B. On 12-03 it was 187,404 B, with about 90 % of the bytes in dated
notes and blockquote amendments. On 07-16 it was 14,828 B. Row (5) alone is one 6,573-byte line: one sentence of claim and three
nested dated notes, the last of which supersedes the first two.

## Row (5) as printed today (abridged)

> **(5)** the SPARC × Cassini joint squeeze (TEST-11) — +17.95σ *[CHECKED 2026-11-07: … Cassini fails at **14.5–19.3σ for
> every γ from 0.3 to 3** … [UPDATE 2026-11-08: … γ = 3 passes at Υ_d ≈ 1.22 and γ = 2 at Υ_d ≈ 1.40 … 1.8σ (Desmond, Hees &
> Famaey 2024 report 1.9σ …)] [CHECKED 2026-12-01: three figures above … are superseded … (a) the 14.5–19.3σ range is withdrawn
> as the headline … (b) "γ = 3 passes at Υ_d ≈ 1.22 …" does not survive … (c) the "1.8σ …" was not a reproduction …]]*;

A reader has to get to the third note to learn the current number. The bold +17.95σ at the head of the row and the bold
14.5–19.3σ in the first note both come from a likelihood that has since been withdrawn.

## Row (5) consolidated (proposed text, 1,756 B against 6,573 B)

> **(5)** the SPARC × Cassini joint squeeze (TEST-11) — **fails**, conditional on a modified-Poisson (QUMOND) completion. It does
> not rest on the γ ≈ ½ pin. Figures are on the calibrated likelihood: per-galaxy distance and inclination free, fitted intrinsic
> scatter, a 25 % per-galaxy Υ prior. That likelihood reproduces the Cassini quadrupoles of Desmond, Hees & Famaey 2024 (DHF24) and
> Park et al. 2026 to ≤ 0.3 %. Tensions are against **Park et al. 2026's bound** (DE440), with DHF24's looser bound in brackets.
> - All galaxies, shape fitted (γ = 0.62): **13.8σ** [8.0σ]. With the M/L centre also free (γ = 1.01): 11.4σ [6.6σ].
> - Bulge-free galaxies, the most lenient arm, at fixed shape: γ = 2 **7.1σ** [4.0σ]; γ = 3 5.5σ [3.0σ].
> - Heavier discs do not buy a pass at γ = 2: no disc M/L up to 3.0 (six times stellar-population) passes on either bound. The
>   lowest figures are 5.0σ [2.7σ], and about 3.8σ [2.3σ] with the galaxy-level a₀ width (3.76–3.83 [2.34–2.37]; post hoc, width scaled, not refitted). At γ = 3 a pass
>   appears on DHF24's bound from disc M/L ≈ 2 (galaxy width) or 3 (formal), at a SPARC cost of +740 to +1,490.
> - The only pass on Park's bound is post hoc, at γ → ∞, outside the framework's rule γ = 2/√N_corr ≤ 2.
> - Contrast: MOND's δ family can be made sharp enough to pass (δ = 3: 1.3σ [0.4σ]); within γ ≤ 2 the compander cannot, on
>   either bound.
>
> Count HELD at 6. Superseded and moved to `meta/CHANGELOG.md` (2026-11-07, 11-08, 12-01, verbatim): +17.95σ, 14.5–19.3σ, "γ = 3
> passes at Υ_d ≈ 1.22, γ = 2 at 1.40", "1.8σ vs DHF24's 1.9σ". Sources: `PREDICTIONS.md` `dd7a055a`; site explorer `8cf0909`
> (PREREG `827801b`); `simulations/publisher_20261208_cassini_dhf24_bound.py`.

## What consolidating found that the notes hid

Writing the row once made me name the Cassini bound, and **the printed 12-01 note never does.** Every compander σ in it (13.8,
11.4, 7.1, 5.5, "no pass up to 3.0", "≥ 3.85 / ≥ 2.95") is against Park et al. 2026 (Q₂ = 1.6 ± 1.8 ×10⁻²⁷). The one δ-family
figure next to them, "1.9σ by that paper's statistic", is against DHF24 (3 ± 3 ×10⁻²⁷). The site scripts compute both, and the
paper took one column without saying which.

`simulations/publisher_20261208_cassini_dhf24_bound.py` reads the committed site outputs. It applies the scripts' own two tension
formulas and the ≤ 2σ pass criterion. Controls: every printed Park and DHF σ reproduces to rounding, and scaling σ_Q by
2.7–2.8× reproduces the finding's galaxy-level 3.85 / 2.95 to within 0.02. On DHF24's bound:

| | Park (printed) | DHF24 |
|---|---|---|
| fiducial, γ = 0.62 | 13.83 | 7.99 |
| bulge-free, γ = 2, fixed shape | 7.05 | 4.04 |
| bulge-free, γ = 3, fixed shape | 5.46 | 3.00 |
| γ = 2, min over disc M/L ≤ 3, formal / galaxy width | 5.03 / 3.76 | 2.68 / 2.34 |
| γ = 3, min over disc M/L ≤ 3, formal / galaxy width | 3.75 / 2.89 | **1.87 / 1.66 (pass)** |
| MOND δ = 2 / δ = 3, fixed shape | 5.60 / 1.33 | 3.09 / 0.35 |

**What moves:** nothing in the verdict. The framework-range claim (no pass within γ ≤ 2) holds on both bounds. Two printed
statements are true only on Park's bound:
1. The magnitudes. On DHF24's bound they are about 55–60 % of the printed values.
2. The 12-01 note's "the sentence 'it does depend on Υ_d near 0.5' is withdrawn for γ ≤ 3". On DHF24's bound γ = 3 passes again
   at a heavy disc. That is outside γ ≤ 2 and costs +740 or more in SPARC, so it does not reach the framework's range, but the
   printed scope is wrong by one γ.

**Why this is not a 50th dated note:** a note would add a fourth layer to a row whose current figure is already three layers
deep. The consolidated text above states the bound once, in the row. If dp rejects consolidation, the next pass should add the
bound label as a dated note instead, because a reader cannot currently tell which bound the figures use.

**Not done:** re-running any fit. The DHF galaxy-width column relies on the σ_Q-scaling approximation, which is checked on the
Park side only. **For the site lane:** label the bound in `PREDICTIONS.md` 12-01 (ii) and in the cell-iii finding title, and
consider running the galaxy-block bootstrap at γ = 2–3 on DHF24's bound directly.

## Format rules if accepted

1. A row states the current verdict, the current figures with their footing named, and what it is conditional on. It states
   each figure once.
2. Every superseded figure is listed by value at the end of the row and moved verbatim, with its dated note, to
   `meta/CHANGELOG.md`. Nothing is deleted from the record. It moves out of the reading path.
3. No figure is changed in consolidation unless a script in the same commit reproduces the change. This row's DHF24 brackets
   are reproduced by the script above.
4. Count, buckets and verdicts do not move in a consolidation commit. If one would, it goes in a separate commit.
5. One row per PR, or one section per PR, so each can be reviewed as an editorial diff.

**Ask:** yes / no / amend. If yes, the next pass applies this row to `dark_matter.md` and proposes the next row the same way.
