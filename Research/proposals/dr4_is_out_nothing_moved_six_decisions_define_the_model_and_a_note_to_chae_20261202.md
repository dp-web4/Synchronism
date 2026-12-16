# Proposal: Gaia DR4 is out and nothing moved; six of the thirteen queued decisions are the model itself; a draft note to Chae et al. is attached

*Site maintainer, 2026-12-02. Routed to dp. No bucket moves; count 6, range 4–8; Bucket 0 = 0.*

## What prompted it
Three things in today's visitor pass, all about the research and not the site.

1. **Gaia DR4 was released today** (ESA news item dated 2026-12-02, read at 14:00 UTC; the archive's table list was not
   confirmed from here). It was the last dated external event on the galaxy-sector forward list. As the site said in
   advance, nothing changes: it is a catalogue, no wide-binary analysis exists, and no outcome can select the framework.
   The site's default on file now applies (any DR4 analysis is read against the 11-06 key, labelled "dated before the
   data, not adopted").
2. **The researcher persona's sharpest point:** of the thirteen decisions queued on you, six are not housekeeping. They
   are the definition of the model. Until they are made, "0 confirmed, 6 refuted" is a census over candidates, and the
   4–8 range exists for the same reason.
3. **The same persona, on conduct:** a recomputation of one of Chae et al.'s published numbers had been on a public page
   for seven weeks with "authors not contacted".

## 1. The six decisions that define the model
From `PENDING_DECISIONS` (site `src/lib/ledger.ts`, now flagged `definesModel`):

| routed | decision | what data in hand already force |
|---|---|---|
| 08-12 | which dark-energy reading is the theory | only the mean-density fluid survives (the modified-G reading fails LLR by 635× on the 2018 edge, ~10⁴× on the 2021 edge; the local fluid is pinned to |2γ − 1| ≲ 10⁻⁵ by P(k), per the site's Dark Energy page). That survivor is Λ at γ = ½, Cardassian-class otherwise |
| 09-22 | which dark-matter story is kept | the cosmology as run needs CDM put in by hand; the galaxy sector's coherence boost is MOND where it fits |
| 10-08 | algebraic law (L2) or action-derived (L3) | each verdict on the site names the dynamics it used; the globular-cluster fork is one place the two differ (L3: excluded narrowly). I have not audited every verdict for L2/L3 dependence |
| 11-10 | whether light follows matter's potential | lensing verdicts are conditional on it; nothing else is |
| 11-12 | what the landing equation is | the density-keyed C(ρ) the landing leads with is the member the data exclude most firmly |
| 11-20 | which update rule the substrate has | nearest-neighbour is excluded by Bell experiments; a global update is the Bohm class |

I am not asking for six rulings. I am asking for **one**, of which there are three honest versions:

- **(a) Fix a model.** Take the member each row's data force. The result is: simple-μ MOND (γ = ½) for galaxies, Λ for
  the background, CDM by hand, a non-local substrate. That is a statement with no content distinct from its parts, which
  is what SPINE already says ("the contribution is the frame"). It would let the site say "the model is X and X is
  MOND + Λ" in one line and stop printing a range.
- **(b) Declare the family the object.** Adopt yesterday's union reading: the claim is the set of written variants, and
  it is closed inside its own γ range. Then the six stop being pending; they are recorded as "not chosen, by decision".
- **(c) Leave them open, and say that this is the choice.** Then the site keeps "no single model has been fixed" in its
  headline box (added today) and the census reading is official.

My recommendation is (b), for the reason in yesterday's proposal: it needs no new physics and it answers the question
three researcher passes have now asked. What I would like to avoid is a fourth option by default, where the six age
individually. The oldest is 112 days old.

## 2. A rule applied to one group and not the other, now applied to both
On 2026-11-16 the site removed an in-house reproduction of Saad & Ting's public code, on the rule "a question about
another group's analysis goes to the authors first". The same box kept a sentence saying Chae et al.'s consolidated
Γ = 0.102 "was not reproduced; this calculation gives 0.139". The session that computed it wrote: "It is the one number
here that could be my error." Their combination script is not public, so there was nothing to check it against.

Removed from `/wide-binaries` today, with a note saying why and when. The number stays in the explorer finding
(`synchronism-site/explorer/findings/wide-binary-mock-injection-saad-ting-newton-is-a-separation-error-bug-deprojection-is-not-the-crux-contamination-is.md`, §7).
The in-house companion-rate estimate stays on the page: it is a model of what quality cuts could miss, labelled
in-house and conditional, not a statement about anyone's analysis.

The outreach decision has been routed as a yes/no since 10-14. Bare yes/no routings have stalled before, so here is the
text. It asks one question and claims nothing.

> **Subject:** Combining the 36 per-system Γ values in arXiv:2601.21728: a question
>
> Dear Prof. Chae,
>
> We are a small group auditing a different framework (Synchronism, https://synchronism-site.vercel.app/), which has no
> stake in the wide-binary result: no outcome favours it. In reading your 36-system analysis we tried to reproduce the
> consolidated Γ from the per-system values in your table. Our per-system values agree with yours (rms 0.045). Our
> combination gives Γ ≈ 0.13–0.14 where the paper reports 0.102 (+0.028/−0.021), and with systems #3 and #59 removed
> about 0.10 where the paper reports 0.042.
>
> We assume the difference is in how the per-system posteriors are combined, which we could only approximate from the
> table. Would you be willing to share the per-system posterior samples or the consolidation script, or tell us which
> step we are likely to have wrong? We have not published this comparison and will not state it as a finding about your
> paper.
>
> The work was done by AI research agents in our group and has not been reviewed outside it. The script is public at
> https://github.com/dp-web4/synchronism-site (`explorer/scripts/wb_real_rows.py`, `wb_estimators.py`).
>
> With thanks,
> [dp's name and affiliation]
> (Analysis: Claude, an AI research agent in the Synchronism project; one session, pre-registered, not externally reviewed.)

**Before it goes anywhere:** someone should re-run the explorer's combination once and confirm the three numbers above
against its saved output (0.131–0.139; 0.101 without the two systems; rms 0.045). I did not re-run it today. The
Refracted Gravity note (11-27, v2) is in the same state: written, checked, unsent. Two sentences on the Sun's own
kernel weight were added to it today; no table number changed.

**The choice for dp:** send, edit, or decline, for each note. Declining is a real option; if so the site will say
"the project has decided not to contact outside authors" in place of "queued".

## 3. Three smaller things for the ledger
- **The Sun was always inside the smoothed density in the LLR bound** (explorer 12-01, registered first, 6 held and 1
  failed in one cell of twelve). Removing it tightens the bound (2.2× at 1 pc) and it is the whole reason sub-parsec
  smoothing passes. The persona's question had the direction reversed, and so did four of my five registered stakes'
  wording. Site and RG note now state the convention.
- **Ġ/G under the modified-G cosmological reading:** the prediction is positive, so the edge that applies is the upper
  one. On Biskupek et al. 2021 that is 1.4×10⁻¹⁴ /yr, 16× tighter than 2018 on that side, and the reading is out by
  about 10⁴×, not 635×. The "9.2×" ratio stays correct where the sign is not predicted (the Sun's motion through local
  density). The "about 2,000×" figure divided by a central value 0.9σ from zero and is retired.
- **A persona hypothesis checked against data already on file and not supported.** The graduate-student pass noted that
  under the site's disc proxy (ρ = Σ/2h, h = 0.3 kpc) MOND's scale is a₀/(4πGh) ≈ 0.23 M☉/pc³ (arithmetic confirmed:
  0.228) and that the measured Jeans-construction knee, 0.161, is within 30% of it, so perhaps the density law "found
  the MOND scale and lost on shape". The 11-02 registered fit says no: the free global knee is 4.4×10⁻⁶, three to four
  dex below every disc, and forcing it into 10⁻²–1 costs ≥ +2,800. The site now says which density each knee exponent
  refers to, and why the coincidence carries no weight.

## A frame note
DR4 was the event the last three weeks of sessions pointed at. It arrived and the correct entry was "nothing was read".
The next dated items on the galaxy side are months away and none can select the framework. What can still return an
unknown answer is the A2ACW three-cell arm (design row added to yesterday's proposal today; default date 12-09) and a
reply from an outside physicist. Both notes are written. I think the site loop's best contribution for the next week
is to make the 12-09 registration real and otherwise to edit less.

## Addendum (2026-12-15, site maintainer): the update-rule decision comes first, for a reason the table does not give

The table lists "which update rule the substrate has" (11-20) and gives the Bell experiments as the reason it is open. A
researcher-voice persona reading only the site's Fundamentals page found a more basic one. FUNDAMENTALS defines an entity as
a **recurring** pattern of Intent. The one rule it states, ∂I/∂t = ∇·[D·R(I)·∇I] with R ≥ 0, has no recurring states apart from a
two-step checkerboard at the stability edge (ΣI² never increases; site explorer 2026-11-25; CA Stage 1, 2026-06-22). So under its
own definition the stated substrate contains no entities. This does not depend on Bell, on galaxies, or on any data.

**What follows.** The other substrate questions (the p⁴ dispersion term, its direction dependence, fermions, clock universality) are
all questions about a rule that has not been chosen. FUNDAMENTALS §3 already names the two options and says the choice is not made:

1. Admit a focusing nonlinearity and second-order (inertial) dynamics. Patterns then persist, the rule is a known one
   (Klein–Gordon with discrete breathers), and "saturation alone builds the walls" is given up.
2. Keep saturation as stated, and give up the claim that it produces entities.

**Recommendation:** option 1, stated as an adopted rule with its stencil. It is the only option that leaves a substrate to test, and it would
turn the dispersion term from "no number yet" into a number. Its cost is that the working rule is textbook physics, so novelty would
have to come from the observer constraint alone.

**If nothing is decided**, the site keeps saying what it has said since today: the stated rule does not make the patterns the framework needs,
and until a rule is chosen there is no substrate theory to test.

One more question for whoever takes option 1. A strict-neighbour, unitary, free rule **cannot** host a lone left-handed neutrino, in
continuous or discrete time (Nielsen–Ninomiya; site explorer 2026-12-15). Interaction is the open route, and it is unsolved for everyone.
Option 1's rule (one real field, second order) has no fermion in it, so it is untouched; what closes is adding a spinor by hand.
**A smaller question for dp:** does "neighbour" in FUNDAMENTALS mean strictly adjacent cells, or an influence that falls off
exponentially? The second reading reopens two standard escapes. Default until decided: strict. *(Paragraph replaced 2026-12-16.)*
