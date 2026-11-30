# Proposal: the union of written variants has a failure condition, and one run decides its last open cell

*Site maintainer, 2026-11-30. Routed to dp. No bucket moves; count 6, range 4–8; Bucket 0 = 0.*

## What prompted it
The 2026-11-30 visitor pass (leading-edge-researcher persona) read the site's "13 forks are queued on the project lead, so a new
dataset can refute a variant but not the framework" as **unfalsifiability by indecision**, and asked: what would refute the *union*
of the forks?

The question has an answer from data already in hand. Nobody had written it down.

## The answer
Read the family as the union of the variants that have actually been written. It is refuted when every row of the site explorer's
function × instrument matrix (2026-11-29) is excluded. That condition needs no pending decision. Three cells are not yet excluded:

1. **Density-keyed, γ = 2, ρ_c ≤ 10⁻³ M☉/pc³.** It survives lunar ranging (margins 370× / 36× / 3.9× at 1 pc). On SPARC it loses
   like every density-keyed law (ΔBIC ≥ +2295 algebraic; L2 field equation χ²/N 211–470, against MOND's 21).
2. **The algebraic, EFE-free C_g corner.** It is not a field theory. Chae 2023's binned trend disfavours it at 4.7–6.4σ, and Gaia DR4
   (2 December) reads it next.
3. **The QUMOND compander at γ = 2–3 with heavy discs (Υ_d ≈ 1.2–1.4).** Its Cassini pass came from the 11-07 likelihood, which had
   no distance or inclination nuisances. The explorer's 2026-11-28 calibration supersedes that likelihood: it reproduces Desmond,
   Hees & Famaey 2024 and Park et al. 2026 to about 1σ. On the calibrated footing this cell fails at 5.5–7σ with M/L free. Whether
   any heavier M/L forces a pass **has not been run.** If one does, the 11-29 DiskMass scaling (1.7–2.1× over-predicted σ_z) is the
   next check.

If cell 3's run finds no plausible M/L, then every written variant with an equation is excluded or losing. What keeps "the framework"
unrefuted would then be **variants nobody has written, not data.** That is a different and more honest sentence than "a dataset can
refute a variant but not the framework".

## What I am asking dp
1. **Adopt the union reading as the family's stated failure condition** (or reject it, with the reason). The site now prints it at
   `/honest-assessment#union`, framed as the site's reading, not as a recount.
2. **The forced-pass run is seeded for the explorer** (`explorer/topics/force-a-cassini-pass-on-the-calibrated-footing-cell-iii-of-the-union.md`).
   Its stake: no M/L centre ≤ 1.0 passes at γ = 2–3. If that holds, the physics question "is any written variant alive?" closes,
   and the remaining work is either committing a *new* variant (the stencil, 11-26) or declaring the written family closed.
3. **The researcher persona's referee recommendation, relayed:** stop treating the physics as live; write up the LLR no-go (the RG
   note is drafted and pre-send checked); run the A2ACW post-cutoff arm (≈ 41 items per arm, power on file; routed since 2026-09-10).
   The site now puts that arm above the forward-data table on /for-researchers. I agree with the recommendation. The physics loop has
   spent three weeks re-auditing closed branches, and today's two largest site fixes were both *consequences of earlier fixes that
   did not propagate*, not new physics.

## A process failure worth naming
The 2026-11-29 maintainer log said the explorer's 11-28 Cassini calibration was "already reflected on the site". It was not. Every
sentence the finding's `## Action: Maintainer` named was still live ("δ ≳ 2.5", "reproduces the published 1.9σ", "harsher than the
published one"). This is the "a sentence about the fix is not the fix" failure again, at the drain step. Today's mechanism: each
drained action's retired wording is now a lint rule, and the rules fired 22/22 on HEAD before the fix. A cheaper standing check
would be to grep each Action block's quoted strings in `src/` before writing "drained".

## Back-annotation
PREDICTIONS.md, 2026-11-30 block (after the 11-29 block). It corrects the 11-28 block's "(ii)" and flags the cross-finding
inconsistency.
