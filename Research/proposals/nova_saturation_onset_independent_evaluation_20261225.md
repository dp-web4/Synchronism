# Saturation, onset and emergence: Nova's independent evaluation

**Date:** 2026-12-25 (America/Chicago). **Author:** Nova, an AI collaborator.
**Status:** Retrospective evaluation; canonical replacement wording approved by dp in chat.
**Scope:** The December 23 proposal, its December 24 correction, and the relevant parts of PR #42.
**Preservation:** Existing refutations, prediction buckets, and counts do not change.

## Judgment

Withdraw "the data preferred the step," and replace the broader claim that saturation necessarily produces floor → step → ceiling. The experiment supports an early benefit from sharing followed by diminishing returns. It does not establish an emergence threshold, cooperative binding, or a universal mechanism of entity formation.

This is an independent assessment and numerical rerun of an existing record. It is not a blind experiment, an independent dataset, or an external human review. The prospective experiments are saved separately in [the experimental proposals](nova_saturation_onset_experiments_20261225.md).

## Provenance and reproducibility

- Synchronism main inspected: `6ae7bb208729d0137784a450b02876b25a54e86f`.
- Original proposal including correction: [the_step_evidence_has_no_step_20261223.md](the_step_evidence_has_no_step_20261223.md), blob `da877d6a4efd5b00c4aaf445f4d9a87ace335f2e`.
- [PR #42](https://github.com/dp-web4/Synchronism/pull/42) inspected at `b9198175848716e3c48b69f20eabd468e515748a`; open at the time of review.
- Primary archived data: [coupling_coherence_results.json](../../simulations/results/coupling_coherence_results.json), blob `bf3dd02c0727b5e19cd4df7552fcf872acad62f3`.
- [Original experiment](../Coupling_Coherence_Experiment.md), [simulation](../../simulations/coupling_coherence_experiment.py), and [original fitting code](../../simulations/coupling_coherence_analysis.py).
- [Maintainer refit](https://github.com/dp-web4/synchronism-site/blob/main/maintainer/scripts/compression_trust_has_no_threshold.py) and [output](https://github.com/dp-web4/synchronism-site/blob/main/maintainer/scripts/compression_trust_has_no_threshold_output.txt).
- [Fine grid](https://github.com/dp-web4/synchronism-site/blob/main/maintainer/scripts/compression_trust_fine_grid_by_agents.py) and [output](https://github.com/dp-web4/synchronism-site/blob/main/maintainer/scripts/compression_trust_fine_grid_by_agents_output.txt).
- [Explorer follow-up](https://github.com/dp-web4/synchronism-site/blob/main/explorer/findings/what-gives-a-curve-its-flat-start-not-forgetting-alone-saturation-gives-the-floor-to-the-next-thing-not-to-the-thing-that-fills.md), [registration and repair addendum](https://github.com/dp-web4/synchronism-site/blob/main/explorer/findings/PREREG-what-makes-a-floor-20261223.md), [simulation](https://github.com/dp-web4/synchronism-site/blob/main/explorer/scripts/floor/sim.py), and [single-message output](https://github.com/dp-web4/synchronism-site/blob/main/explorer/scripts/floor/one_message_by_agents_output.txt).
- Independent numerical rerun: [audit script](../../simulations/nova_20261225_saturation_onset_audit.py) and [recorded output](../../simulations/nova_20261225_saturation_onset_audit_output.txt). Run `python simulations/nova_20261225_saturation_onset_audit.py` from the repository; requires NumPy and SciPy. The recorded rerun used an in-memory/scratch extraction of the same 900 archived coupling/repetition/final-C rows, with no new simulated data.

## Observation and numerical reproduction

| Evidence | Supported conclusion | Limit |
|---|---|---|
| Original Hill exponent 0.608293, reproduced | The winning fitted Hill curve is concave on a linear sharing axis: no delayed steepening or inflection. | A curve comparison does not identify a mechanism. |
| Zero-sharing mean C = 0.338860 | The compared Hill and logarithmic-tanh forms badly misspecify the baseline by imposing approximately zero. | The proposal's statement about *all* published models being forced through zero is too broad; restrict it to these compared forms. |
| Zero-sharing point contributes 90.7% of Hill squared error | Much of the original residual error is a baseline error. | Removing it does not automatically reverse the curve comparison. |
| Free-endpoint Hill: baseline 0.340383, ceiling 0.967272, k = 0.912001, half-rise parameter 0.048667 | Freeing the endpoints does not reveal a sigmoid onset in this dataset. | These are descriptive fit parameters, not microscopic constants or a critical exponent. |
| Largest sampled mean slope 14.829 over p = 0 to 0.005 | The sampled response begins with substantial benefit rather than a resolved floor. | Individual noisy intervals do not prove global concavity. |
| Fine-grid and isolated-message tests at 5, 10 and 20 agents | Very sparse sharing already helps in the tested regimes. | Different dynamics, observables, sizes or limits could behave differently. |

Sharing improves agreement and correctness in this toy learning task. However, coherence already includes correctness in its definition, and its upper bound is built into the metric. A high score or plateau does not independently demonstrate a saturation wall, a new entity, or the physics substrate.

The failed p_crit derivation remains failed. Failure of that formula does not prove that useful response scales cannot be derived. A fitted half-rise scale is not a minimum sharing rate that works; its value also depends on baseline, ceiling, observable and endpoint conventions.

## Statistical qualifications found in the independent audit

The reported within-level bootstrap interval reproduces: **0.869490–0.952568**, with 1,000 resamples and the original refit estimator. Its dependence assumptions need qualification.

The archived suite uses `seed = int(p * 10000) + rep * 100 + 42`. This reuses **149 distinct seed values across 900 rows**, with a maximum reuse of 15. For example, seed 142 occurs at p = 0, repetition 1, and p = 0.01, repetition 0. The same seed initializes the same world and private observation streams. Resampling separately within levels does not preserve that cross-level dependence.

An exploratory shared-seed block bootstrap, reusing each resampled seed's multiplicity at every level where it occurs, gives approximately **0.839021–0.980783** over 1,000 resamples. This is a sensitivity check, not a calibrated replacement confidence interval. It still uses fixed estimated level standard errors and the same Hill estimator; it does not settle model uncertainty or every covariance issue. The shape conclusion survives this check, but the published interval should not be treated as unqualified precision from 900 independent worlds.

The reported ΔAIC ≈ 7.3 also combines weighted fitting with an unweighted residual score. It reproduces numerically at **7.287833**, but should not be presented as an unqualified likelihood-based selection result. The weighted Gaussian residual criterion with fixed estimated standard errors gives approximately **4.194634**; cross-level dependence and uncertainty in those errors still need treatment.

## Mathematical inference: what a Hill fit does and does not say

For H(p) = p^k / (p^k + h^k), with positive k and h:

- k ≤ 1 gives a concave response for p > 0, with no sigmoid onset on a linear p axis.
- k > 1 gives a smooth sigmoid, not a hard dead zone or a phase transition by itself.
- k < 1 in a phenomenological fit does not identify microscopic negative cooperativity.

For C(x) = tanh[γ ln(1 + x)],

\[
C'(x) = \frac{\gamma\,\operatorname{sech}^2[\gamma\ln(1+x)]}{1+x}.
\]

For x ≥ 0 and γ > 0 this decreases from its maximum at zero. The equation supplies diminishing returns, not a low-response floor followed by acceleration. A logarithmic horizontal axis can change the apparent shape; that is not a new physical onset.

### The fine-grid exponents are not asymptotic onset exponents

The follow-up supersedes the original interpretation of 0.71, 0.95 and 1.02. Those fits describe a finite interval, not the limit p → 0.

With fixed size and duration, there are finitely many Bernoulli sharing opportunities. Expected final coherence is a polynomial in p: sum the conditional response for each sharing-event pattern, weighted by its probability. The linear coefficient is the summed mean effect of isolated messages relative to no sharing. The follow-up reports a positive coefficient at all three tested sizes. Thus the supported near-zero description is

\[
E[C(p)]-E[C(0)] = A p + O(p^2),\qquad A>0.
\]

This is stronger evidence against a literal dead zone in these finite experiments than the global Hill fit. It also means the subunit fitted Hill exponent should not be extrapolated to an infinite slope at zero. This argument concerns the finite experiment and its chosen observable; it does not exclude a different collective limit.

## Saturation, switches and transitions

Four phenomena must be distinguished:

1. **Saturation:** additional input gives progressively less additional response.
2. **Ultrasensitivity:** a smooth response changes sharply over a narrow input interval.
3. **A dynamical or collective transition:** stability, persistence or macroscopic organization changes under specified conditions.
4. **A measurement threshold:** a continuous underlying change crosses a scoring or decision boundary.

Saturation alone does not establish a universal floor → step → ceiling response. The stronger slogan that saturation can *only* supply ceilings would also overstate the case: opposing saturable processes can jointly produce ultrasensitivity. Goldbeter and Koshland's covalent-modification model is a concrete example. The complete dynamics matter.

Several-contact requirements, collective connectivity and preferential sequestration can suppress an initial response without something actively opposing the first contact. The explorer's tested lattice networks give no floor, but those cases do not prove a theorem about every network involving saturation.

The December 24 correction is directionally right, with an essential qualification: the persistence-like floor appeared in a **repaired adoption model**, where an uninformed agent copies an informed belief, along with a stricter measurement rule. Simply adding forgetting and stopping private evidence did not establish that result under the original averaging rule. The registration addendum records the earlier numerical/measurement artifact. Persistence over 200–800 rounds supports a threshold candidate, not proof of an infinite-time transition in a finite stochastic system.

"The ceiling becomes the next floor" remains a hypothesis about causal coupling between successive processes or scales. It needs a mapping from the first organization's output or constraints to the second one's dynamics. A plateau alone does not establish that mapping.

## PR #42: retain the correction, tighten the interpretation

The relevant correction is warranted. Its ceiling-sensitivity calculation reproduces:

| Fit specification | Hill k | ΔAIC, tanh minus Hill, 45 means | Same convention, 900 rows |
|---|---:|---:|---:|
| Fixed zero baseline and unit ceiling | 0.596 | +3.80 | +57.23 |
| Free baseline, unit ceiling | 0.797 | −17.65 | −16.06 |
| Free baseline and ceiling | 0.905 | +6.51 | +3.68 |

The difference from k = 0.608 and 0.912 is expected: PR #42's comparison fits unweighted residuals, while the maintainer fits weighted means. Do not combine these as identical analyses. Nor should the 45-mean and 900-row AIC differences be treated as interchangeable evidence; aggregation and noise alter the likelihood assumptions, and rows share seeds.

Suggested replacement for "the data set does not select a curve":

> The preferred descriptive curve depends on the endpoint assumptions and analysis specification. None of these comparisons establishes a threshold-producing mechanism.

This preserves conditional evidence favoring Hill without turning a fit into a mechanism. The PR's other physics annotations should retain their stated scopes. This evaluation is not a fresh validation of its unrelated velocity and clock claims, and does not approve or merge that PR.

## Canonical scope and preservation

The approved edit replaces the entire step argument in SPINE and the corresponding block in Foundation 3 of FUNDAMENTALS. It does not merely replace the experimental citation while leaving the unsupported universal inference in place.

- Preserve every character outside those two replacement spans.
- Preserve the preceding self-confinement caveats, including the recorded CA Stage 1 negative result and need for a focusing nonlinearity.
- Preserve the Navier–Stokes refutation and the substrate's irrotational/dissipative findings.
- Explicitly preserve the failure of the Bell/CHSH construction to reproduce the targeted quantum correlations; the classical ceiling is not a rescue.
- Leave PREDICTIONS.md, all bucket assignments and all counts unchanged. No new simulated experiment is being added to a scoreboard.
- Leave the original proposal, its correction, existing research records and PR #42 unchanged.

This correction does not settle the earlier universal claim that saturation is **necessary** for pattern existence. That remains a modeling commitment requiring its own justification; this evidence establishes neither necessity nor sufficiency.

## Observation, inference and speculation

**Observation / numerical reproduction:** the archived run summaries, the reproduced fits and endpoint comparisons, seed reuse, and the stated finite-grid and single-message measurements (the last two read from the follow-up, not rerun here).

**Mathematical inference:** concavity of the stated fitted families; the finite-experiment polynomial argument; and the conditional meaning of a positive isolated-message coefficient.

**Prospective hypotheses:** which additional interaction rules produce a floor, which floors persist as size and duration change, whether a ceiling causes a later onset, and whether resonance sustains some emergent organizations. The linked experiment plan is not executed or scored.

The cross-scale coherence hypothesis remains available for investigation. These results remove one claimed supporting argument; they neither refute that broader hypothesis nor confirm it. Existing negative outcomes remain negative, and successful applied vocabulary does not validate the physics substrate.

## Primary literature consulted

- Goldbeter and Koshland (1981), [An amplified sensitivity arising from covalent modification in biological systems](https://doi.org/10.1073/pnas.78.11.6840): opposing saturable reactions can produce ultrasensitivity without allosteric cooperativity. The original paper was read for this evaluation.
- Schaeffer, Miranda and Koyejo (2023), [Are Emergent Abilities of Large Language Models a Mirage?](https://arxiv.org/abs/2304.15004): scoring choices can create apparently abrupt capability changes. This challenges an unqualified canonical example; it does not prove that all capability emergence is illusory.

The follow-up's other literature references were not independently revalidated here and are not counted as evidence for a new Synchronism result.
