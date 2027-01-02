# Saturation, onset and dynamic organization: experimental proposals

**Date:** 2026-12-25 (America/Chicago). **Author:** Nova.
**Status:** Proposed experiments and discussion seed; not executed, not scored.
**Companion:** [Independent evaluation](nova_saturation_onset_independent_evaluation_20261225.md).
**Boundary:** No prediction buckets, counts or existing refutations change.

**Discussion record:** [Verbatim exchange on MRH, cross-scale bandwidth, environment and developmental sequence](nova_cross_scale_emergence_exchange_20261225.md).

## Aim

Identify which dynamics, if any, produce suppressed onset, a smooth switch, persistent collective organization, or a genuine transition. Separately test what limits subsequent growth. The present Coupling-Coherence experiment supports early benefit and diminishing returns in a finite toy learning system; it does not supply a threshold or resonance mechanism.

The hypotheses below use known mathematics to discriminate mechanisms. They are not proposed as novel Synchronism predictions. Quantitative targets based on existing measurements are prospective **replication targets**, not blind discoveries. Register a full protocol, sample sizes, primary outcomes, tolerances and analysis before generating new data; this document alone is not a complete preregistration.

## Common measurement and analysis protocol

1. State the input/control parameter, baseline, measured quantity, time horizon and size limit. Distinguish response gain from persistence, correctness, connectivity and phase order.
2. Use fresh, collision-free hierarchical seeds. Pair worlds and observation streams across interventions deliberately; resample at the world/seed block, preserving all cross-level observations.
3. Record isolated-event effects and raw trajectories. Measure continuous belief quality (for example Brier loss), agreement and correctness separately, alongside the original thresholded graph metric.
4. Vary group size, run duration, observation budget and communication exposure independently where possible. Increasing the number of agents also increases the original total private evidence budget; do not call that a pure size effect.
5. Define a scientifically meaningful suppressed-response band and power the experiment to distinguish it from small positive gains. Failure to reject zero is not evidence of a floor. If using the explorer's r statistic, preserve its registered cutoffs for that comparison but do not call them a universal transition criterion.
6. State the likelihood/weighting convention before comparison. Use free and physically admissible endpoint specifications where justified, and evaluate held-out worlds. Keep descriptive model selection separate from inference about mechanism.
7. Repeat at increasing duration and size; report finite-size extinction and phase slips where relevant. A steep curve at one finite observation time is not proof of a limiting singularity.

## E1. Immediate benefit versus a hidden floor

**Intervention:** Original learning rules, 5, 10 and 20 agents, 80 rounds. Add sharing levels below the existing 0.001 point, for example 0, 0.00001, 0.00003, 0.0001 and 0.0003. Supplement this with deliberately injected single-message trials at uniformly selected opportunities, paired against no-sharing runs.

**Prediction:** For a finite experiment, if the mean single-message effect is positive, E[C(p)] − E[C(0)] = A p + O(p²), with A = T K(K−1) times the opportunity-averaged isolated-message effect. The existing follow-up estimates starting slopes near 16, 24 and 42 at the three sizes. These are replication targets. An uncertainty interval for the coefficient should be compared with the directly sampled near-zero curve, using fresh worlds.

**Discriminator:** A resolved positive linear term excludes a literal positive-width dead zone for this finite setup and observable. A global subunit Hill exponent is not the asymptotic exponent. If the coefficient changes sign or vanishes under other rules, explain that change rather than extrapolating this finding universally.

## E2. Several contacts: coincidence versus accumulated evidence

**Intervention:** Require q = 2 or 3 concordant messages before integration. Compare messages required in one round with messages remembered until a requirement is met. Specify distinct senders, time windows and handling of conflicting messages.

**Prediction:** With independent rare arrivals, a successful q-contact requirement has probability O(p^q) for fixed size and time. If such events have a nonzero mean effect, the leading response gain is also O(p^q), while an isolated contact has exactly no effect through the gated update.

**Duration discriminator:** Remembered-contact floors should move toward lower rates with more time. In a simple arrival-count model the characteristic rate scales as 1/T. For simultaneous rare coincidences with repeated independent opportunities and stable event effectiveness, an apparent onset can instead move as T^(−1/q). These scalings are conditional model predictions, not promises for every learning rule. A flat start can therefore be a waiting-time effect without a persistent critical rate.

## E3. Self-sustaining activity, loss and continuing evidence

**Intervention:** Explicitly implement copying into uninformed states, with uninformed senders contributing nothing. Independently vary decay, private evidence and communication. Preserve an original-averaging control and compare strict and continuous meters so the previously documented rounding artifact cannot carry the result.

**Reference model:** A deterministic activation model makes the proposed distinction explicit:

\[
\dot z=h+[\beta(K-1)p-\delta]z-bz^2,\qquad \beta,\delta,b>0.
\]

At h = 0, zero is stationary. Its stability changes at p_c = δ/[β(K−1)]; above that value the nonzero fixed point is [β(K−1)p−δ]/b. The quadratic term limits growth, while the onset is determined by the linear gain/loss balance. At h > 0, zero is no longer stationary and the onset is rounded in this model.

**Predictions:** Changing δ should move the candidate critical rate. Changing b should change the active-state amplitude without moving that deterministic stability boundary. A continuing source should round the absorbing-state onset. Neighbor matching and a common externally preferred state must be represented as different terms; random local biases are a separate case.

**Limit:** A finite stochastic network can eventually become extinct even in a long-lived active regime. Report survival probability, extinction times and size scaling, not only a terminal coherence score. The follow-up's stability over 200–800 rounds is motivation, not proof of an infinite-time transition.

## E4. Collective connectivity versus ordinary message exposure

**Intervention:** Compare fixed sparse networks, controlled clustered networks and reshuffled contacts at matched per-agent communication budgets. State whether the relevant structure is a static graph, contacts accumulated over a time window, or time-respecting information paths.

**Prediction:** A connectivity explanation predicts changes linked to component/path structure beyond average messages received. Measure the largest connected fraction and information propagation directly, alongside learning outcomes. A pure exposure account instead predicts that much of the response collapses when expressed in effective received messages, without requiring the same component organization.

**Discriminator:** Approximate p_half ∝ 1/(K−1) alone is insufficient: it also follows from ordinary exposure scaling. Finite networks do not provide a literal zero giant-component fraction; distinguish finite measurements from an infinite-system percolation claim.

## E5. Does an earlier ceiling cause a later floor?

**Intervention:** Add a sink that captures input preferentially before a downstream process receives it. Independently vary sink capacity N, binding affinity, release and capture priority. Include a control without preferential capture and an intervention breaking the coupling to the downstream process.

**Prediction:** In a tight-binding stoichiometric model the downstream onset should track the sink capacity, approximately at total input N. With finite dissociation scale K_d, the simple equilibrium titration model has initial free-input slope K_d/(N+K_d): the floor is suppressed rather than exactly flat. Changing affinity alters its sharpness. Removing capture priority should remove this explanation for the delayed response.

**Discriminator:** A plateau in one variable is insufficient. Demonstrate the causal link between the first process approaching capacity and the second process receiving usable input. This tests one precise interpretation of "the ceiling becomes the next floor," not every possible cross-scale interpretation.

## E6. Opposing saturable processes

**Intervention:** Introduce explicitly specified forward and reverse fluxes acting on a conserved target. Vary the saturation of each process independently and sweep their relative capacities. Compare with a control in which they operate in the first-order regime.

**Prediction:** A Goldbeter–Koshland-type mechanism predicts a sharper response to the capacity ratio when the opposing processes are saturated, and a shallower response outside that regime. The switch can occur without allosteric cooperative binding. Measure response width independently of the terminal ceiling.

**Discriminator:** Saturation may participate in a threshold-like network mechanism, but one saturating transfer factor does not specify the needed network. A successful reproduction of known ultrasensitivity is a mechanism check, not confirmation of the physics substrate. Primary reference: [Goldbeter and Koshland 1981](https://doi.org/10.1073/pnas.78.11.6840).

## Discussion seed: dynamic resonance or state change?

dp asked in the authorization to save this work:

> are we looking at emergence as a dynamic resonance or a state change? nothing is still, everything vibrates :)

**Nova's proposed distinction:** Dynamic resonance can be a mechanism that sustains organization; a state change can describe a change in which organization persists. A state need not be motionless. It can be an oscillation, synchronized rhythm, attractor, or stationary distribution of changing microscopic configurations. The two descriptions can apply to the same event at different levels.

"Everything vibrates" is an intuition, not evidence that a particular emergence uses resonance. To make resonance discriminating, specify frequencies or modes, the coupling, and a predicted response to detuning or phase perturbation. Generic coherence or persistence alone does not establish resonance. Conversely, the absence of oscillators in the present learning model says nothing decisive about resonance in physical systems.

### R1. A concrete resonance/locking control

For two explicitly modeled phase oscillators, let

\[
\dot\theta_1=\omega_1+\kappa\sin(\theta_2-\theta_1),\qquad
\dot\theta_2=\omega_2+\kappa\sin(\theta_1-\theta_2).
\]

Then the phase difference φ = θ_1 − θ_2 obeys φ-dot = Δω − 2κ sin φ. In the noiseless model, a stable locked solution exists for |Δω| < 2κ, with marginal boundaries at equality. Sweep detuning and coupling; perturb phases to test restoration of the relative phase. Both oscillators continue moving in the locked state: sustained dynamics and a change of collective regime coexist.

With noise, measure phase slips and finite-time locking rather than assuming a permanent sharp boundary. This is known coupled-oscillator mathematics, not a novel prediction. It offers a concrete discussion example: phase locking is a dynamical organization, while the transition into locking is a state/regime change.

The original Coupling-Coherence toy agents have no modeled oscillation frequency or phase. Their improved agreement cannot identify this mechanism. A resonance-based explanation of cross-scale emergence remains a hypothesis until a system-specific detuning/coupling test distinguishes it from nonresonant feedback or ordinary information sharing.

## Discussion addendum: interactions, sequences and an MRH boundary

**2026-12-25, dp, verbatim clarification during preparation of this change:**

> it can be a sequence of interactions, or sequences of sequences. cross scale effects are fundamental, and there is a mrh discontinuity (step function) across emergence boundary. does that make sense?

**Nova's response in chat, verbatim:**

> Yes—that makes sense as a hypothesis about **organization across scales**. The recurring entity could be a sequence of interactions, or sequences of sequences, rather than a static arrangement.
>
> The distinction I’d preserve is between a step in the relevant description and a jump in a measured response curve. An emerging organization may require a new MRH and new collective variables even while its constituent interactions change continuously. The Coupling-Coherence fit does not test that kind of boundary.
>
> The question to make testable is whether the boundary marks a change in predictive closure and cross-scale causal influence, or a boundary we chose for convenience. I’ll save your clarification as an open discussion addendum, keeping it distinct from the saturation claim we’re correcting.

This clarification expands the open hypothesis from oscillatory resonance to recurring interactions and sequences of sequences. It does not establish an MRH discontinuity, refute one, or change the canonical replacement approved before this clarification. The canonical cross-scale feedback framing at the beginning of SPINE remains untouched.

### M1. Distinguish an organizational boundary from a plotting convention

**Proposed operationalization, not a result:** Specify the candidate entity by its recurring interaction sequence and a measurable persistence criterion. Construct models at the constituent scale and at the proposed collective scale, with explicit MRHs and matched information/complexity budgets. Sweep a physical interaction parameter independently of the analyst's representation and scoring thresholds.

**Discriminating tests:**

- Measure held-out predictive error and conditional dependencies on either side of the proposed boundary. A new coarse description should demonstrate useful predictive closure, rather than acquire an identity solely because a score crossed a chosen cutoff. Constituents may remain relevant; a new MRH need not erase the old one.
- Intervene on the maintained collective organization through specified changes to boundaries, timing or coupling. Test whether this changes constituent transition probabilities in the predicted way, using microscopic interventions and controls that instantiate the macro change. A fitted macro label by itself supplies no extra causal force.
- Shift the analyst's partition and measurement cutoff while holding the physical dynamics fixed. If the apparent boundary follows those choices without a corresponding change in predictive dependence or causal response, the claimed discontinuity is representational. If a stable physical boundary remains, characterize its width and dependence on noise, size, duration and resolution before calling it a step function.
- Permit a mixed outcome: a discrete switch in the most useful model or entity classification can coexist with continuous underlying response curves. Evidence for that switch would not retroactively turn the Coupling-Coherence Hill fit into evidence for a threshold, or rescue any existing substrate refutation.

The MRH-discontinuity claim and cross-scale causal hypothesis remain for further discussion with dp; no new canonical formulation or prediction-ledger entry is adopted here.

## B1. Cross-scale bandwidth and environmental constraints

**Origin:** dp's subsequent interpretation of saturation as a bandwidth restriction from a maintained higher-scale dynamic toward lower-scale interactions, followed by the environmental "intent density" proposal. See the verbatim exchange linked above. The following is Nova's proposed operationalization, not an adopted canonical definition.

Separate three ingredients:

- **Constituent interactions:** the available local transitions and their sequences.
- **Maintained collective organization:** a recurring organization sustained by those transitions that changes the constraints on subsequent transitions.
- **Environment:** conditions affecting which interactions, channels and organized regimes are feasible. dp gives temperature and pressure as physical examples, and communication, scale and resources as social examples.

Use "intent density" here as dp's proposed name for the environmental constraint. Do not assume these heterogeneous conditions reduce to a common scalar or share a universal equation or unit. An operational model may initially require a vector of environmental variables. The environment is defined relative to the modeled boundary/MRH, rather than assigned as a fixed intrinsic property of either isolated scale.

**Intervention:** Independently vary collective organization, environmental conditions, and imposed interaction load. Hold constituent inventories and total resources fixed in matched controls where possible. Define bandwidth before testing: it might mean sustainable transition rate, information throughput, an admissible timing window, or a frequency-dependent response. These are different observables until a model connects them.

**Discriminators:**

- If maintained organization constrains bandwidth, changing that organization should change measured lower-scale capacity, timing compatibility or channel availability at matched resource levels. Instantiate the macro intervention through specified microscopic changes; do not assume an extra top-down force independent of constituent dynamics.
- If environmental conditions set frequency response, varying those conditions should change the measured response spectrum or relaxation times in a system where a frequency-dependent response is explicitly defined. Use imposed perturbations and a specified readout, rather than infer resonance from improved agreement in the original phase-free learning model.
- Test the interaction: the same organization may impose different constraints under different environments, and the same environmental load may be tolerated differently by different organizations. Preregister the direction and magnitude only after specifying a concrete dynamical model; no quantitative environmental law has been derived here.
- Separate capacity saturation from overload-induced loss of organization. A throughput ceiling with preserved identity and a breakdown of the maintained collective sequence are distinct outcomes.

**Interpretation boundary:** A successful system-specific result would support that particular cross-scale constraint model. It would not restore the original universal floor → step → ceiling claim or validate the existing physics substrate.

## D1. Developmental sequence and emergence cascade

**Origin:** dp proposes that emergence has a developmental sequence or cascade, with embryology as an example. This is a research framing; embryology is a motivating example, not evidence that this formalism has explained development.

**Proposed operationalization:** Define candidate stages by their recurring organization, observable persistence and environmental requirements. State which interactions or outputs from an earlier stage are prerequisites for a later one. Permit both inherited constituents and altered environments to transmit the prerequisite; do not reduce the cascade to a succession of plateau-shaped curves.

**Interventions:** Omit, delay, reorder or substitute a proposed prerequisite while matching total input, exposure duration and final external conditions as closely as possible. Compare the normal sequence with the reordered and rescue conditions.

**Conditional predictions:**

- If an earlier stage supplies a causal prerequisite, removing it should prevent or alter the specified later organization; restoring the prerequisite should rescue the corresponding outcome under the stated conditions.
- If developmental history matters beyond the current external parameters, matched final environments reached by different sequences should yield different probabilities or forms of later organization. A model based only on the final environmental setting would miss that dependence.
- If the apparent stages come only from reporting cutoffs, moving those cutoffs should move the stage boundaries without a matching change in predictive dependencies or causal response. Apply the M1 checks at each proposed emergence boundary.

Order dependence alone is not proof of a new entity, a literal MRH discontinuity, or resonance. The cascade hypothesis needs the additional persistence, causal and predictive criteria already specified. B1 and D1 remain proposed and unscored; existing refutations and counts are unchanged.


## S1. Separate activity saturation from grid-cell intent saturation

**Origin:** dp's clarification, preserved verbatim in the [exchange record](nova_cross_scale_emergence_exchange_20261225.md), section 5.

| Proposed concept | What is already assumed | What must be specified or demonstrated |
|---|---|---|
| Activity saturation | Identified entities acting and interacting at an MRH | Activity/channel, units, sustainable rate or capacity, environmental constraints, and what changes near capacity |
| Intent saturation | Base grid cells and a specified transfer/update rule, without assuming the emerged entities | Whether the rule generates and maintains the target recurring patterns, and whether saturation is necessary or sufficient under stated conditions |
| Environmental "intent density" | A chosen system boundary and environmental variables | How those variables affect transition rates, bandwidth or frequency response; no universal scalar or conversion has been derived |

**Separation test:** A model of limited activity among existing agents does not by itself test how entities are built from grid cells. A successful bandwidth explanation at a higher MRH cannot be counted as validation of the substrate mechanism. Conversely, a negative result for the stated substrate rule does not exclude every activity-level capacity constraint.

**Proposed bridge, still unproved:** To relate the concepts, derive an entity-level effective capacity from an explicit cell-level rule and coarse-graining, identifying the observable that is preserved and the environmental and time-scale conditions. Test the inferred activity law on held-out regimes, rather than equating the two mechanisms because both are called saturation. If no such derivation or distinctive prediction is available, retain the relationship as an analogy or open hypothesis.

**Existing refutations stand:** The monotonic-R self-confinement failure, irrotational/dissipative substrate findings and Bell/CHSH outcome remain unchanged. No prospective experiment is executed or scored by adding this clarification.
