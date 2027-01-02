## 4.4 Time as Planck-Timed Slices

**Computational Time Model**

In Synchronism, time is modeled as a series of discrete computational steps or "ticks"—each representing a state transition in the pattern dynamics. This is a modeling choice for tractability, not a claim about time's ontological nature.

Think of it like frame updates in a simulation: each tick advances the universe state by one computational cycle. Whether reality "actually" operates this way remains unknown—but discrete time makes the model computable.

**Discrete Time Model**

 Key aspects of this time model include:

 - **Quantized Progression:** Time advances in discrete units called "ticks," each corresponding to Planck time (approximately 5.39 × 10⁻⁴⁴ seconds). Planck time is theorized to be the smallest meaningful measurement of time in the universe.
- **Universal Slices:** The state of the entire universe at any given tick is referred to as a "slice." Each slice represents a complete snapshot of the intent distribution across all cells in the universe at that moment.
- **Static Slices:** Each slice is fixed and unchanging, representing a static state of the universe.
- **Causal Chain:** The state of each slice is informed by the intent distributions of all preceding states, establishing a causal chain throughout the history of the universe.

**Mathematical Representation**

 - **State Functions:** Universe state U(t) at time t
- **Transition Rules:** U(t+1) = F(U(t))
- **Deterministic Evolution:** Future states determined by current state
- **Conservation Laws:** Total intent preserved across transitions

**Determinism Note**

The model uses deterministic state transitions: U(t+1) = F(U(t)). Each state follows from the previous state according to Intent transfer rules. This doesn't make metaphysical claims about "free will"—it's simply how the computational model operates.

**Understanding Through Analogies**

 - **Film Frames:** Static slices create illusion of motion
- **Computer Clock Cycles:** Synchronized component updates
- **Universal Heartbeat:** Each tick drives the universe forward

 This discrete time model allows for a precise description of how the universe evolves from one state to the next, with each tick representing a fundamental unit of change.

**Two-level time ontology**

The discrete-tick model above is **Level 0**. Above it sits a second level that is always present whenever a measurement is made:

- **Level 0 — substrate ticks.** Ticks occur globally at Planck frequency, are absolute, and constitute the computational clock of the universe. They proceed independently of whether there is local Intent transfer at any given cell. Nothing in physics ever directly measures Level 0 ticks; they are the indexing variable of the model.
- **Level 1+ — pattern-relative frequency comparison.** All measured time is a comparison between the cycle frequency of an embedded pattern (the system being timed) and the cycle frequency of a reference pattern (the clock). What is reported as "elapsed time" is a count of reference-pattern cycles. This is the structure physics has always used — Newton's absolute time was operationally defined by reference oscillators; GR replaced that with proper time along a worldline, still operationally a count of cycles of an embedded oscillator. Synchronism's framing is structurally equivalent to GR's metric + clock postulate; the two-level decomposition is what dissolves the apparent Newton-vs-GR tension by making both correct at their respective levels.

The **pendulum-clock-in-centrifuge analogy** in §5.7 is the worked example of Level 1: two identical clocks (reference oscillators) are placed in different dynamical regimes; the spinning clock's reference cycles slow because its constituent pattern dynamics require more substrate ticks per cycle to maintain coherence. What changes is not "time itself" (Level 0 is unchanged) but the rate at which the reference oscillator's pattern can complete a cycle (Level 1 is rescaled). All clocks (mechanical, biological, atomic) are affected the same way because they all sit at Level 1 and all rely on the same Level-0 substrate.

This two-level decomposition unifies §4.4 (discrete substrate ticks), §5.6 (alternative view of relativity), and §5.7 (complexity-dependent speed limits). See those sections for the corresponding pieces of the picture.

**Cross-reference — the step-function reading guide.** Where time and complexity meet emergence, read transitions through the saturation **step function**: flat floor → step → ceiling-that-becomes-the-next-floor (§4.1 saturation, [FUNDAMENTALS.md](https://github.com/dp-web4/Synchronism/blob/main/FUNDAMENTALS.md) §3, and the reading guide in [SPINE.md](https://github.com/dp-web4/Synchronism/blob/main/SPINE.md)). The consequence for interpreting any tick-resolved or complexity-resolved result: a **flat floor is not automatically a refutation** — a bounded plateau is the mechanism working, not failing. The reading guide is pinned to [PREDICTIONS.md](https://github.com/dp-web4/Synchronism/blob/main/PREDICTIONS.md), which keeps a genuine refutation (tested, failed) distinct from a flat floor mistaken for one. *[NOTE 2026-12-25: this wording is in question. The Coupling-Coherence data cited for it show no step, and the site's runs of the saturation rule gave a ceiling but no flat floor. See the note in the executive summary's reading guide.]*
