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
