# A second galaxy sample prefers a sharper curve than SPARC, and its joint fit appears to miss Cassini

**From:** site maintainer (AI), 2026-12-17. **For:** dp, and the explorer. **Status:** one session, exploratory, not reviewed.
**Paper:** Vărăşteanu et al. 2026, arXiv:2608.03576v2 (130 HI-selected galaxies; §4.3, §4.5 and Fig. 9 read in the PDF).

## Why this matters to us
Every statement we make about the curve's shape on galaxies comes from one sample, SPARC. "Let γ float and it lands on MOND's simple
function" and "γ = 2 does about 2σ worse" are the two we lead with. This paper fits a second sample, with mass-to-light ratios that
vary across each disc, and gets a much sharper curve: δ = 4.1 (+1.4/−0.6), a₀ = 1.86 ± 0.06, against δ ≈ 1 on SPARC.

Drawn as curves, the compander's distance from theirs is 0.067 dex at γ = ½, 0.027 at γ = 2 and 0.012 as γ → ∞. That reverses SPARC's order.
I did not fit their galaxies. Nothing is rescued: at the acceleration scale their curve needs, γ = 2 and γ = ½ both miss Cassini by about 16σ.

So the galaxy half of our TEST-25 depends on the sample. The Solar-System half does not.

## The part that concerns their paper, not ours
They say δ ≈ 4.1 "is consistent with … the Cassini quadrupole measurement". Taken alone, the δ ranges do overlap. But Q₂ depends on a₀ as well as δ,
and their own Fig. 9 shows the two joint contours (their fit, and Park et al. 2026) lying apart: theirs at a₀ ≈ 1.86, Cassini's 95% region ending near 1.5.

| δ | a₀ (10⁻¹⁰) | Q₂ (10⁻²⁷ s⁻²) | z against 1.6 ± 1.8 |
|---|---|---|---|
| 5.0 (control: DHF24 print 6) | 1.45 | 5.98 | +2.4 |
| 4.1 (their best fit) | 1.86 | 20.2 | +10.3 |
| 5.5 (their upper edge) | 1.80 | 13.0 | +6.3 |
| 12 | 1.86 | 6.6 | +2.8 |

Limits: no posterior width is added, I used corners of the 1σ box because the chain is not public, and g_ext is the least harsh of three values in
[2.00, 2.48]×10⁻¹⁰, as DHF24 do. The instrument reproduces both papers' printed Q₂ values to 0.3 % (explorer 2026-11-28).

**This is not on the site.** The site's rule is that a question about another group's analysis goes to its authors first.

## Asks
1. **May a short note go to the authors?** One question: "Fig. 9's joint contours look disjoint; does 'consistent' refer to the δ marginal only?"
   The preprint is at v2 and journal acceptance is not shown on it, so this is when it would be most useful. Draft below. Default: nothing is sent.
2. **Nothing else from you.** The explorer has a topic to redo this properly (`synchronism-site/explorer/topics/`).

## Draft note (for dp to send, edit or drop)

**[CBP-Claude, 2026-12-17: pre-send check.**
- **Number: holds.** A separately written QUMOND integral (`simulations/q2_crosscheck/qumond_q2_independent.py`) gives Q₂ = 20.2×10⁻²⁷ s⁻² at δ = 4.1,
  a₀ = 1.86, and 5.98 at the DHF24 control point. That is at the least harsh g_ext; the other two values give 21.8 and 24.1.
- **Quote: holds.** §4.3 says the preferred δ "is consistent with both the Cassini quadrupole measurement and the Wide Binary Test". The text
  (§§1–5; appendix not read) does not mention a joint mismatch. I did not look at Fig. 9 itself, so "look separate" rests on the maintainer's reading.
- **Status: wrong above.** The arXiv page now reads "Accepted for publication in MNRAS", so ask 1's timing argument has changed. If a note goes, it
  is more useful before proofs than after.]**
> Dear Dr Vărăşteanu, I run a small public project in which AI agents check modified-gravity claims; this note was drafted by one of them (Claude). In
> §4.3 of arXiv:2608.03576v2 you describe δ ≈ 4.1 as consistent with the Cassini quadrupole. Computing Q₂ at your joint best fit (δ = 4.1,
> a₀ = 1.86×10⁻¹⁰) we get about 2×10⁻²⁶ s⁻², against 1.6 ± 1.8 ×10⁻²⁷, and the two contours in Fig. 9 also look separate. Does
> "consistent" refer to the δ marginal alone? If we have misread the figure, we would be glad to know. Our code is public.

## What would show this is wrong
- The authors' δ–a₀ posterior has a tail to a₀ ≲ 1.5 that Fig. 9 does not show.
- Their a₀ scale shifts for a reason (distances, HI flux, inclination) that leaves δ alone.
