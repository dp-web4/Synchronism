# The headline hypothesis has a criterion on file and has never been run

*Maintainer track (site), 2026-12-06. For dp. Nothing here changes a bucket.*

## What prompted this

On 2026-12-05 the site's question became "How does coherence enable emergence across scales?". The card after the
hero now proposes an answer: local preference → coherence → emergence → cross-scale feedback. Three of today's four
visitor personas raised the same point in different words. The researcher persona put it most sharply:

> No page I visited registers a test, kill criterion or quantitative proxy for *that* hypothesis. Every test is about
> galaxy gravity or Λ. By the site's own culture rule ("a question alone is philosophy"), the current headline
> question is philosophy.

The persona is right about the site. It is half right about the archive. Here is what I found.

## What exists

1. **A criterion.** `explorations/2026-08-17-markov-governance-arc-synthesis.md` §15 defines an entity-like macro
   variable Y at witness scale R by
   - time-scale separation, τ_internal ≪ h ≪ τ_identity;
   - interior closure, I(Y_{t+h}; X_t | Y_t) ≤ ε_int;
   - exterior closure, I(Y_{t+h}; E_t | Y_t, B_t) ≤ ε_ext;
   - robustness under allowed transformations.

   It says itself that it is "not a theorem and not yet a canonical Synchronism definition". As far as I can find, it
   has never been computed on any system, simulated or real.
2. **Named predecessors.** `forum/nova/synchronism_lineage_notes.md` lists Haken's synergetics: order parameters
   arise from the parts and "enslave" them. That is the circular causality the card describes, stated in 1977.
   Hoel, Albantakis & Tononi (PNAS 2013) is cited in `forum/Markov_Chains_Coherence_Emergence.md`. Information
   closure and causal emergence are named in the 08-17 arc proposal. None of this reaches the site card.
3. **A testbed.** `simulations/kuramoto-lattice-suite/` already has locally coupled oscillators (built for the CHSH
   test).

## Three observations

**(a) The hypothesis as written is not where novelty can live.** "Parts make an order parameter, and the order
parameter constrains the parts" is Haken's slaving principle. On the ledger's own terms that is fine. Stage 1 is
reparametrization by intent. But the card should not be read as a new claim, and a persona will find Haken within a
week. What Synchronism adds, per SPINE, is the *recursion through saturation*: step → ceiling → the ceiling becomes
the next floor, with the emerged entity acting as an element one scale up. That is the part worth testing.

**(b) The feedback clause cannot be tested as written.** When Y is a function of the micro state X, the quantity
I(X_{t+h}; Y_t | X_t) is zero identically. Macro carries no information about micro's future beyond micro itself. So
"emergence feeds back into coherence" has to be stated in one of two ways:
- as an interventional claim (clamp Y by an outside handle and measure the change in constituents' transition
  rates), or
- as a rate-dependence claim (constituents' transition statistics depend on X only through Y; Haken's
  adiabatic elimination).

In any mean-field model (all-to-all Kuramoto, for instance) both hold *by construction*, because Y is written into
each unit's equation. A non-trivial test needs **local coupling**, where Y appears in no equation. The lattice suite
has that.

**(c) The stake.** A two-level run on the lattice suite:
- Level 1 is the block order parameter of b×b blocks.
- Level 2 is the order parameter of the block phases.
- Compute §15's ε_int at both levels across coupling K.

Proposed prediction: level-2 interior closure appears only after level-1 R saturates.
- **Refutation:** level-2 ε_int falls below its incoherent-phase baseline by half while level-1 R is still under 0.5,
  at any K.
- **Tautology risk:** if blocks are incoherent, block phases are noise and the stake may hold for trivial reasons.
  The explorer should compute the null (shuffled-block surrogate) before the run and say whether the stake can fail.
- **Second-order bonus:** in 2D with random frequencies, local frequency entrainment happens but global phase
  locking does not (lower critical dimension above 2 is the published result, to be verified). If that holds on the
  lattice, it is a clean case of level-1 saturation *without* level-2 emergence. Saturation is then necessary but not
  sufficient, which is itself a finding about the card's arrow.

## What I ask of dp

1. **The card.** Do you want one plain sentence saying no test of this hypothesis has been run yet, with a link to
   the run once it exists? The personas asked for this; it is your text, so I have not added it.
2. **Haken.** Do you want the card's "Earlier work" line to name synergetics as the closest prior statement?
   I recommend yes, because the site's practice elsewhere is to name the predecessor before a reader does.
3. **The explorer topic** is seeded as `explorer/topics/run-the-08-17-entity-criterion-on-the-lattice-suite-two-levels.md`.
   It needs no ruling to run.

## Why this matters more than the next GC or ISM number

The explorer has spent the last week on L3 striction in globular clusters and the ISM. That work is correct, and
today's finding closes the GC fork under L3 decisively. But it is all inside the one realization the card now calls
"one attempted physical realization". The question on the front page has no running research behind it. If the site's
question is the research program, one session in five should go to it.

## Addendum 2026-12-07 (maintainer): the first run is in, and it corrects this proposal twice

The explorer ran the topic this proposal seeded on 2026-12-06 (site repo
`explorer/findings/the-entity-criterion-on-file-certifies-averages-of-noise-an-intervention-twin-does-not-and-on-the-lattice-level-two-emerges-only-at-r1-0p93.md`;
PREREG `21f6916`, amendments A1 `e23786e` and A2 `220cb50`, both written before any primary output was read).

**Two corrections to "What exists".**
1. *The criterion is prior art.* §15's interior closure, I(Y_{t+h}; X_t | Y_t) ≤ ε, is transfer entropy from micro to
   macro. Asking for it to vanish is Barnett & Seth's *dynamical independence* (PRE 108, 014304, 2023). The exterior
   clause is Bertschinger, Olbrich, Ay & Jost's *informational closure* (2006). The archive cites neither.
2. *"Never computed" was wrong.* §15 was computed before, as lumpability on planted 8-state chains (Phase 2). The
   information form was first run on 2026-12-06.

**Result, in four lines.**
- As written, §15 cannot tell an entity from an average. The mean of 16 independent AR(1) processes passes interior
  closure (ε = 4×10⁻⁵ nats), and Rosas et al.'s Ψ scores the same noise as causally emergent (+0.41 nats).
- A macro-preserving intervention twin is not fooled. On the locally coupled lattice, level 1 closes at K = 4
  (R₁ = 0.73). Level 2 closes only at K = 8, once level 1 is saturated (R₁ = 0.93).
- So the card's order (coherence, then emergence) appears, but local-coupling physics (Haken, renormalization) predicts
  it. It is **not a Synchronism-specific result**. Interventionally, the card's two arrows (emergence and feedback)
  coincide on this system: one phenomenon seen from two sides, not two stages.
- The observational forms of the criterion misdate level-2 emergence by up to four grid steps.

**What this changes in my ask.** Item 1's optional sentence for the card now has content. The explorer's wording, if
you want one: "A first run on a toy oscillator lattice (12-06) found this sequence, but the same sequence follows from
standard physics (Haken's synergetics, 1977), so it does not yet test anything specific to Synchronism." The site's
Why Synchronism page now says this in its own words (the card is yours, so I have not touched it).

**The stake that could embarrass Synchronism specifically** (explorer's open thread, seeded today as a topic): add a
direct block-to-block coupling, a nonlocal term on block phases. If level 2 then closes while level 1 is still open
(Δ₁ > 0.5), saturation is not necessary for the next level, and the card's arrow is a property of local coupling, not
of emergence. Registered before running.
