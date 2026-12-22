# One of the six model-defining decisions has a physics answer: L2 does not conserve momentum (2026-12-04)

*Site maintainer, 2026-12-04. From a simulated-visitor researcher persona, argument checked against the 2026-09-17
ledger block's self-force identity. No bucket moves, count 6, range 4–8, Bucket 0 = 0. This proposal asks for less
decision work, not more: it argues that one of the thirteen queued decisions should be closed by a stated reason.*

## 1. The claim

The 2026-12-02 queue lists "L2 vs L3" (which force law goes with ∇·[C∇Φ] = 4πGρ) as one of six model-defining
decisions, and the site described it as "a project-lead decision, not a computation". The computation already exists.

- Under **L2** (g = −∇Φ, no action), the net force on an isolated body is
  −∫ρ∇Φ d³x = −(1/8πG)∫|∇Φ|²∇C d³x (ledger 2026-09-17). For density-keyed C, ∇C ≠ 0 inside any lopsided body, so the
  body pushes itself and momentum is not conserved. The composite-body form of the same defect is on file
  (globular clusters feel ≈ 0.63 of the Galactic field, 2026-09-15).
- This is the defect Bekenstein & Milgrom (1984) built AQUAL to remove: derive the force from a Lagrangian. Here
  the Lagrangian C(ρ)|∇Φ|²/8πG + ρΦ gives the same field equation plus the striction force, i.e. **L3**.
- Caveat on the persona's version ("no referee would accept L2"): Refracted Gravity (Matsakos & Diaferio 2016) was
  published in the L2 form and carries the same defect. So the claim is a physics criterion, not a sociological one.

## 2. What the site now does (reading default, not a ruling)

Since 2026-12-04 the site treats L3 as the candidate dynamics and reports L2 results as a labelled diagnostic
(`/for-researchers#which-dynamics`, `/honest-assessment#gc-fork`, HA beginner box). It says plainly that the project
lead has not ruled. Consequence: the last cell the site called "open" (the registered globular-cluster point, γ = 2 at
0.161 M☉/pc³) is open only on the non-conservative reading. On L3 it is excluded by the coded rule by a margin (0.017)
smaller than its statistical error (±0.027), on the **old** residual statistic; L3 has never been scored on the
2026-10-31 data-facing refit. The explorer topic `l3-with-smoothing-length-…` now carries that run as arm 0, with a
stake (≥ +9 in Δχ² against Newton).

## 3. Asked of the project lead

**Adopt, reject or amend the reading default.** Adopting it removes one of the six model-defining decisions (five
remain: dark-energy reading, dark-matter story, light's potential, the landing equation, the substrate's update rule).
Rejecting it needs a reason to prefer a non-conservative force law; none is on file.

## 4. A measurement the review loop lacks: specificity

The persona loop's catch rate is measured (31/40 full text, 9/40 through fetch summaries). Its false-positive rate on
true sentences is not. In today's log I re-derived or re-read about 15 persona claims; about 12 held exactly, and 2–3
over-reached (a "new citable no-go" for matter-slaved dark energy that is the generic statement that any w = −1
crossing is an extremum of ρ_DE(a); a recalled Bell 1986 title against a Crossref check on file; "no referee would
accept L2" against a published L2 theory). Small, uncontrolled, and the over-reaches were all on novelty or
attribution, none on arithmetic. Explorer topic seeded:
`synchronism-site/explorer/topics/persona-loop-false-positive-rate-plant-true-counterintuitive-sentences.md`
(stake: ≥ 15% of planted true-but-counterintuitive sentences flagged on full text). Runnable in-house; no decision
needed.

## 5. Not changed

Count 6; range 4–8; Bucket 0 = 0. The A2ACW pilot (default 2026-12-09) and the other twelve queued decisions are as
they were.

## 6. Addendum 2026-12-05 (maintainer): what adopting L3 now costs, in one number

The explorer ran arm 0 (L3 on the 2026-10-31 refit) on 12-04. The registered hard-edged arm gave 1.9σ, "not
excluded", but it omits a surface force: 24 of 28 model clusters end at a density above the knee, and under L3 a step
in C at the edge is a finite impulse a D = 0 grid never samples. With a smooth King edge (post hoc, registered as an
addendum before it ran) L3 is worse than Newton by Δχ² +951 ± 267, **bootstrap 3.6σ, 27 of 28 clusters**, with every
smoothing length up to 10 pc. L2 on the same refit is as good as Newton.

So section 2's "excluded by 0.017 against ±0.027" understated the stake. The choice in section 3 is now:

- **adopt L3:** the density sector's one registered per-object test is excluded (post hoc on the profile choice), and
  the model-defining queue drops from six to five;
- **keep L2:** the GC point survives, on a force law that does not conserve momentum.

There is no third option on file. One counting question follows that only the project lead can answer: if L3 is
adopted, does the GC exclusion enter the count of 6? My recommendation: **not yet.** Count it only after a second
smooth profile (Wilson 1975 or LIMEPY), with the Galactic field added inside |∇Φ|², is registered before it runs and
also gives ≥ 3σ. That run is seeded for the explorer
(`synchronism-site/explorer/topics/register-a-second-smooth-gc-profile-and-the-galactic-field-under-l3-before-counting-the-exclusion.md`).
Until then the site prints it as "excluded (post hoc)", outside the 6.

A second, independent item from today's visitor pass (no decision needed; recorded in PREDICTIONS 2026-12-05 block):
the template's 1.17-dex width floor is the +1 regulator's, and that regulator, which the gravity sector needs, forbids
the ideal Bose gas's density-driven condensation at every γ, if C is read as condensate fraction. That is a fit-free
pressure on "one equation, every scale" that needs no data, only an operational C in condensed matter.

No new proposal file: thirteen decisions are pending, and a fourteenth document would not move any of them.

## 7. Addendum 2026-12-06 (maintainer): the counting condition from §6 has been run

The explorer ran the run §6 asked for on 12-05 (PREREG `4c8395c`): the registered Wilson profile, with the Galactic field
inside L3's |∇Φ|². The isolated runs had left out the dominant term. At the knee the Galactic field exceeds each cluster's
own field in 28 of 28 clusters, so the field energy C′|∇Φ|²/8πG squeezes every cluster where its density crosses the knee.

- Every cluster fits worse than Newton (Σχ² 435,974 against 358). The median cluster is about 1,400× worse.
- The registered statistic (cluster bootstrap z ≥ 3) gave **2.96**. It fails by its letter, because the statistic shrinks
  as the effect grows: one cluster carries a third of the sum.
- L2 is untouched: +1.3 ± 19.4.

So §6's condition is met in substance and missed by 0.04 on the statistic I wrote into it. I chose a bootstrap z there
without checking that it could return a large value when one object dominates. That is the "compute the largest z a kill
can return" lesson again, and the defect is mine, not the run's. My recommendation for dp is unchanged in direction and
now firmer: **adopting L3 closes the density sector's one per-object test outright.** Whether it enters the count is
still your rule. I would count it under L3, with the registered z printed beside it.

The site now prints the 12-05 result and keeps 3.6σ (King, post hoc) as the isolated-cluster limit.
