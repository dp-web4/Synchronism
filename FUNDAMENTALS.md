# Synchronism — Fundamentals

*Canonical reference. Check all work against this. If a session's output contradicts these definitions, the session drifted — not the fundamentals.*

---

## The Four Foundations

### 1. Discrete CFD Substrate

The universe is **modeled as** a discrete-time computational-fluid-dynamics substrate on which Intent flows. The model commits to this structure literally — it is the *dynamics* the framework runs on, not a loose metaphor — but the "IS" is a **modeling commitment, not a metaphysical assertion** (Intent itself is a reification; see §2). What keeps that "IS" from being unfalsifiable theology is a **named falsifier**: the cellular-automaton challenge (`explorations/`). If local discrete-grid rules cannot produce stable particle-like patterns → interaction → mass-like and quantum-like behavior, the identity claim fails. *(Per Kimi's 2026-06-21 review: a framework that absorbs its own falsification into its ontology is not doing science — the "IS" is legitimate only if it names what would break it. It does, here. The earlier wording "Not metaphor. Not analogy. This IS the model." overstated the metaphysics and is replaced by this.)*

- Discrete time: Planck time (5.39 × 10⁻⁴⁴ s) is the tick rate
- Discrete space: Planck length (1.62 × 10⁻³⁵ m) is the grid resolution
- What flows: Intent (reified "greater force"), not particles or fields
- Update rule: all cells simultaneously evaluate neighbor tensions and step forward together — massively parallel, not sequential
- No "background": Intent field IS spacetime, not "in" spacetime

### 2. Intent Is Reification, Not Ontology

Intent is a **computational abstraction** that makes an underlying "greater force" computable within the model.

**Intent is NOT:**
- A fundamental force
- Ontologically real
- A claim about what reality "is"
- Anthropocentric or philosophical "intent"

**Intent IS:**
- A variable we can quantify
- A framework enabling predictions
- A useful fiction for computation — like π in mathematics

The "greater force" that governs pattern transitions may be too complex to model directly, unknowable from our perspective, or incomputable without abstraction. Intent reifies this into something tractable. Demanding SI units for Intent is like demanding SI units for π — a category error.

### 3. Saturation as Foundational Mechanism

Without saturation, Intent dissipates down gradients. No patterns form. No entities exist. The universe is uniform noise.

```
R(I) = [1 - (I/I_max)^n]
```

- R(I) ≈ 1 when I << I_max (minimal resistance, free transfer)
- R(I) → 0 as I → I_max (extreme resistance, transfer blocked)

Saturation is not a computational convenience. It is THE mechanism that makes pattern existence possible. Every entity — from quantum particles to galaxies — depends on saturation resistance for stability. The filling region resisting further inflow IS the wall that holds a pattern together.

**Caveat (saturation is necessary but not sufficient — Foundation 3 is under active revision).** Saturation remains the phase-transition / boundary mechanism — it is **necessary** (without it, Intent dissipates and no patterns form). But **monotonic** saturation alone is **not sufficient** for self-confined, particle-like patterns. CA Stage 1 (2026-06-22) tested this directly: monotonic-saturation substrates (1st-order diffusion *and* 2nd-order wave with monotonic R) disperse or dissipate at a 0% pass rate; only a substrate with a *focusing* nonlinearity self-confines into a stable, localized, oscillating bound state. The **working self-confinement substrate is therefore a 2nd-order wave equation with a focusing nonlinearity** (a textbook Klein-Gordon / MacKay–Aubry discrete breather), *not* the framework's own R(I) — which is monotonic and defocusing (reproduces S617 / S19 / S665). Because the focusing ingredient breaks the "saturation alone builds the walls" axiom, **Foundation 3 as stated is under active revision, not settled**: the open question is whether to revise it to admit a focusing nonlinearity, or to accept that self-confinement does not come from the stated saturation mechanism (a research/dp decision, not yet made). See `explorations/2026-06-22-phase1-stage1-localized-oscillation-result.md`, PREDICTIONS.md Bucket 2, and STATUS.md (two-substrates note).

**Saturation makes emergence a step function, not a hockey stick.** Because resistance is flat-then-steep-then-blocked, every emergence and phase change has three regimes:

- **Flat floor** — pre-threshold, little changes. *Can be mistaken for "no effect / refuted."*
- **Step** — past threshold, steep and fast. *Can be mistaken for "unstable / unbounded."*
- **Ceiling** — saturation blocks further change, the rise plateaus — **and the ceiling becomes the next floor**, a new baseline from which a later step can rise.

Floor → step → ceiling-as-next-floor is the saturation signature, seen in phase transitions, the Coupling-Coherence Hill-beats-tanh result (ΔAIC=4 — the data preferred the *step*), and outside physics in capability-vs-parameter-count scaling. A bounded plateau is the mechanism working, not failing; **a flat floor is not automatically a refutation.**

The resistance function behaves like a viscosity (shear-thinning, power-law). The original claim that this yields Navier-Stokes "by construction" was **refuted** (S617 / S665 / S666: the prior transfer rule is 1-DOF scalar diffusion — irrotational, dissipative); substrate reformulation is active. See STATUS.md.

### 4. Paradigm Shift Over Epicycles

When facing mysteries: "Am I adding epicycles to save the paradigm, or is nature telling me to change the paradigm?"

- Bad paradigm: more parameters, more complexity, less explanatory power
- Good paradigm: simpler equations, fewer assumptions, broader applicability

Synchronism is orthogonal to anthropocentric science, not a refinement of it. Like heliocentrism didn't refine epicycles but made them irrelevant.

---

## Core Definitions

### Entity

A single tick's output — one global Intent distribution — is not an entity. For anything to exist, its Intent distribution must **recur** across a sequence of ticks. Entity = recurring pattern of Intent distribution over tick sequences.

- Oscillation period τ = ticks per cycle. Characteristic frequency f = 1/τ
- For quantum particles: f = E/h (de Broglie frequency). Energy is how fast the pattern oscillates. Mass is the base oscillation frequency at rest
- Stability is dynamic and cyclical — patterns are always cycling, never truly at rest

### Interaction (Resonance / Dissonance / Indifference)

When tension fields of two self-sustaining oscillations share the same region of the grid:

- **Resonance**: Tension contributions add constructively over many ticks. Patterns draw together, phases lock, binding occurs. (Matter interacting with matter)
- **Dissonance**: Tension contributions cancel destructively over many ticks. Patterns repel. (Antimatter annihilation, destructive interference)
- **Indifference**: No consistent phase relationship. Patterns coexist without coupling. (Dark matter, light through glass, neutrinos through matter)

This is not a separate interaction mechanism. Quantum interference, chemical bonding, and gravitational attraction are all resonance at different scales and oscillation frequencies.

### Dark Matter

"Dark matter" = patterns interacting **indifferently** with patterns we perceive as matter at our MRH. Not mysterious, not exotic — patterns at different resonance scales. Like light through glass: acknowledges presence (gravitational effect on trajectories) but doesn't engage structurally (no electromagnetic or chemical interaction).

### Markov Relevancy Horizon (MRH)

For an interacting pattern, the MRH is the scope of interactions relevant to its dynamics at its scale and over time. Beyond it, a pattern may respond to an aggregate effect while individual contributions go unresolved. Its horizon is **fractal**. A pattern built of interacting parts can itself participate in a larger pattern, whose horizon differs from those of the parts.

A test of how much information improves a prediction over a chosen time and tolerance can help us locate a horizon. The interactions occur whether or not an analyst runs that test.

### One observer, many witnesses

**Observer.** Synchronism is a single-observer model. The universe itself is the one observer. Its single, all-encompassing MRH includes every interaction at every scale. Neither the reference frame we choose nor the tick sequence of our model has that role.

**Witness.** An emergent pattern participating in the same dynamics it witnesses. Each witness interacts within its own fractal MRH. A detector can witness an interaction without a person reading its record. Conscious awareness is a separate question.

**Objective and subjective.** Synchronism reserves *objective* for taking everything into account. A witness necessarily abstracts. Because its abstraction leaves detail out, its perspective is subjective by definition. A count of a paddle wheel's turns can be exact and reproducible while omitting the shape of every ripple. Even a model of the entire universe is a witness's abstraction.

### Witnessing

Witnessing is participation in an interaction. Synchronization is one proposed way patterns can acquire a correlation. How strongly an interaction changes either pattern depends on the coupling.

In the CRT example, changing a camera's exposure can change its image while the screen keeps scanning. That special case gives no general rule of zero disturbance. The CRT's sequential scan illustrates witness sampling. The modeled Planck grid updates in parallel.

### Gravity

Stable patterns maintain saturated cores (Intent near I_max). These create saturation gradients — declining Intent concentration spreading spherically outward. Other patterns in these gradients experience transfer bias — statistically more likely to drift toward saturation cores. This IS gravitational attraction: asymmetric Intent transfer probability, not a force pulling.

### "Curvature"

There is no continuous spacetime to "curve." What appears as curvature is phase/frequency shifts of surrounding Intent patterns. Your perception of curved spacetime = how Intent patterns phase-shift relative to your pattern's reference frame.

---

## What Synchronism Does Not Claim

- Replace physics — GR and QM work beautifully in their domains
- Explain "why" teleologically — no purpose, just dynamics
- Have solved consciousness, gravity, or force unification — mechanisms proposed, validation required
- Describe ultimate reality — "All models are wrong. Synchronism itself is wrong." The question is which model is less wrong.

---

## The Navier-Stokes Connection

> **⚠ Refuted as stated (back-annotated from the site, 2026-11-13).** The equivalence below is the claim §"resistance" above
> already records as refuted: the transfer rule is 1-DOF scalar diffusion (irrotational, dissipative, no inertia), so it
> cannot produce Navier–Stokes (S617 / S665 / S666; PREDICTIONS Bucket 2, "Transfer rule ⇒ Navier-Stokes"). The section is
> kept as written for the record. It was the only canonical-doc statement of a Bucket-2 equation without a caveat (site
> explorer 2026-11-12, `exclusion_table_by_equation.py`).

Intent conservation + saturation resistance = Navier-Stokes in the continuum limit.

| Intent Dynamics | N-S Term |
|----------------|----------|
| I/I_max | Density |
| Intent flux J/I | Velocity |
| I_max − I | Pressure |
| D·R(I) = D·[1−(I/I_max)^n] | Viscosity |
| External gradient sources | Body force |
| Intent conservation | Incompressibility (∇·v = 0) |

Same structure at every MRH scale. The substrate is not just described by fluid dynamics — it is fluid dynamics, all the way up.

---

*Source: Synchronism whitepaper (executive summary, introduction, fundamental concepts, intent transfer, universe grid) and RESEARCH_PHILOSOPHY.md. This document extracts — it does not interpret or extend.*
