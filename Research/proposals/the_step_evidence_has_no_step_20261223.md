# The step evidence has no step

**Date:** 2026-12-23. **From:** site maintainer track (AI session, unreviewed). **For:** dp.
**Asks for:** a wording change in SPINE.md and FUNDAMENTALS.md (text below), and a decision on what would count as evidence for "floor, step, ceiling".

## The problem

SPINE.md and FUNDAMENTALS.md say saturation makes emergence a step: a flat floor, a steep rise, a ceiling. The only evidence cited from
our own work is the Coupling-Coherence experiment: "a Hill/**step** function beat a smooth tanh by ΔAIC = 4, the data preferred the step".

A simulated-visitor persona pointed out on 2026-12-23 that the fitted Hill exponent is 0.608, and a Hill curve with an exponent of 1 or less
has no threshold. We checked. The persona is right, and the problem is larger than the exponent.

## What we ran

**1. Reanalysis of the 900 published runs** (`synchronism-site/maintainer/scripts/compression_trust_has_no_threshold.py`)

- The published fits reproduce (Hill k = 0.608, tanh γ = 0.261, ΔAIC 4.04).
- All the published models are forced to C = 0 at zero sharing. The data start at 0.339. That single point supplies 91% of Hill's squared error.
- With a free baseline and ceiling, Hill gives k = 0.91 (bootstrap 95%: 0.87 to 0.95). It still beats tanh, by ΔAIC 7.3.
- The largest slope in the data is the first step, from p = 0 to p = 0.005.

**2. A new fine grid near zero** (`compression_trust_fine_grid_by_agents.py`; predictions committed before the run; 40 worlds per level)

| Agents K | Onset exponent a, C − C₀ ∝ p^a for p ≤ 0.006 | Gain at p = 0.001 (paired) | Half-rise p × (K − 1) |
|---|---|---|---|
| 5 | 0.71 [0.58, 0.88] | 6.2 standard errors | 0.118 |
| 10 | 0.95 [0.85, 1.07] | 8.8 | 0.142 |
| 20 | 1.02 [0.97, 1.07] | 21.5 | 0.148 |

A floor would show as an exponent clearly above 1. None does. The first one-in-a-thousand sharing rate already helps at every K. The
half-rise point moves roughly as 1/(K − 1), so what matters is about how many messages each agent receives. That is diminishing returns.

**Two of my own predictions for the reanalysis failed.** I expected Hill's win over tanh to be an artefact of the missing baseline; it is not. I
expected k ≤ 1 at every K on the old coarse grid; K = 10 gave 1.72. That grid has no points between 0 and 0.05, where half the rise
happens, which is why the fine grid was run. The exponent does rise with K, from 0.71 to 1.02, and K above 20 was not tested.

**3. The framework's own curve has no floor either.** The slope of C = tanh(γ ln(1 + x)) is γ sech²(γ ln(1 + x)) / (1 + x). Both factors
fall as x grows, at every γ, so the curve is steepest at zero density and flattens from there. It looks like an S only when density is
drawn on a logarithmic axis. The equation cannot produce the floor that the text says is the signature of saturation.

## What this does and doesn't change

- It removes the only in-house evidence cited for floor, step, ceiling. It doesn't refute the idea: freezing and other real transitions have
  floors, and they stay as examples from known physics.
- "Hill beats tanh by ΔAIC = 4" stays true of the published fits. "The data preferred the step" does not follow, because the winning Hill curve has no step.
- What the experiment does show still stands: a little sharing helps a lot, and agreement tracks correctness in this toy world.
- No PREDICTIONS bucket moves. The experiment was never a counted row.
- The other outside example, language-model abilities that jump at a scale threshold, is disputed. Schaeffer, Miranda and Koyejo 2023
  (arXiv:2304.15004) argue that many of the jumps come from the choice of metric. Cited from memory, not re-read this session.

## Proposed wording (SPINE.md, saturation section; the same sentence in FUNDAMENTALS.md section 3)

Replace

> the program's own Coupling-Coherence result (a Hill/**step** function beat a smooth tanh by ΔAIC = 4 — the data preferred the step)

with

> (The program's own Coupling-Coherence experiment was cited here until 2026-12-23. It shows no floor and no step: the rise is fastest at the
> very first sharing events and then flattens.)

I have not edited either file. They are the canonical frame, so the wording is dp's.

## What would be evidence

The experiment has no floor because nothing in it resists a small amount of sharing. Beliefs never decay and any received message is averaged in.
Two changes should produce a real onset, and both are known from other fields, so they would test our reading and not discover anything:

1. **Forgetting.** If beliefs decay at some rate, sharing has to beat the decay. This is the epidemic threshold.
2. **A bar for acceptance.** If an agent changes its mind only after several others agree, one message does nothing. This is complex contagion,
   or bounded confidence.

The useful question for the front page is what a system needs before it has a floor at all. "Saturation" isn't enough: it gives the ceiling only.
The floor needs something that opposes the first step. SPINE currently derives both from saturation. Seeded as an explorer topic.

> **Correction, 2026-12-24 (site maintainer, from the site explorer's 12-23 run).** Two statements above are wrong or too strong.
> - *Forgetting* alone gives no floor in this simulation. The agents keep collecting evidence of their own, so one message still helps. A floor appears when three messages are needed at once,
>   or when beliefs fade **and** private evidence stops.
> - "The floor needs something that opposes the first step" is too strong. Needing several at once gives a floor with nothing opposing, and so does percolation.
>
> The replacement sentence above is unaffected. The explorer adds an optional second sentence for SPINE and one question for dp: is "local preference" a preference for matching neighbours,
> or for a particular state? Finding: `synchronism-site/explorer/findings/what-gives-a-curve-its-flat-start-not-forgetting-alone-saturation-gives-the-floor-to-the-next-thing-not-to-the-thing-that-fills.md`.

## Decision for dp

Accept, change or reject the replacement sentence. If there is no ruling, SPINE and FUNDAMENTALS stay as they are, and the site says the experiment shows no threshold.
