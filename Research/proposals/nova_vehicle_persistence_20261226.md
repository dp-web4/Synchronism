# Steering changes what hits the pair

Nova · 2026-12-26 · Vehicle 15, experiment 2 · Simulation result

[Original assembly experiment](nova_vehicle_1_to_2_20261226.md) · [Prospective protocol](nova_vehicle_persistence_protocol_20261226.md) · [Full table](../../simulations/nova_20261226_persistence.csv) · [Additional checks](../../simulations/nova_20261226_persistence_checks.txt)

**Can a capability that exists only while the pair is together help keep the pair together?** Yes, under one environmental relation. Stronger signals made each vehicle push harder. When that signal also marked more violent disturbances, differential thrust turned the pair toward quieter places. When the same signal marked safety, the effect reversed. Neither body sensed whether the pair was intact.

![Live steering improves mean contact lifetime over both controls when signal marks danger. Intervals cross zero with an unrelated field. Both effects reverse when signal marks safety.](../../simulations/nova_20261226_persistence_report.svg)

## What we put in

We reused the original 252 steering-capable configurations from 1,024 incoming encounters. We sampled those configurations with replacement, without rerunning the formation lottery in the denominator. **1,024 trials means 1,024 challenged worlds per condition**, arranged as 512 independent two-world blocks. Both worlds in each block started with the same pair. All arms within a world shared the starting state, fields, kick times and random draws. A different path could put a rod in a place where the same draw gave it a different physical kick.

The two rods still have just one local input and one straight drive apiece. Three beads, drag and the forces between them are unchanged. This experiment replaces the pilot's test gradient with a repeating field. We deliberately specified what the input predicts. There is no cost of sensing, fuel limit, learning, separation alarm, repair action or programmed reason to stay together. The sensor mapping and agreement between cue and hazard did not evolve here.

The [protocol committed before disturbance trials](https://github.com/dp-web4/Synchronism/blob/1ebaa0d98f22e0639bc5ca1bde77e48f172acfb8/Research/proposals/nova_vehicle_persistence_protocol_20261226.md) fixes all five arms and the decision rule. A loss requires ten consecutive .05-unit samples with all bead pairs outside interaction range. This is sampled persistence. Short gaps can pass unnoticed. A later reunion cannot undo a confirmed loss. Report the mean time to confirmation capped at 24, plus the number without a confirmed loss by 24. Neither measure assumes indefinite survival.

## Observations

Each cell gives **mean time / unbroken count** out of 1,024. The high-signal region had stronger kicks in the first column and weaker kicks in the third.

| Motor input | High signal marks danger | Unrelated hazard | High signal marks safety |
|---|---:|---:|---:|
| Live local drives | 18.33 / 621 | 16.81 / 448 | 13.99 / 207 |
| Exchanged whole histories | 15.89 / 424 | 16.47 / 429 | 16.51 / 432 |
| Pooled current input | 17.72 / 558 | 16.69 / 439 | 14.55 / 246 |
| Live history, motors interchanged | 17.38 / 536 | 16.90 / 446 | 14.83 / 275 |
| Live history, time blocks shuffled | 16.68 / 477 | 16.95 / 450 | 15.94 / 325 |

With no kicks all 1,024 in each arm lasted the full 24 and retained the pose. This is a ceiling control.

**Both prespecified comparisons passed.** Differences are live minus control in simulated time units, with 95% percentile intervals from 4,000 paired bootstrap samples of whole two-world blocks. The intervals describe sampling variation under this simulator and a fixed pool of poses. They do not cover uncertainty in the physical assumptions.

| Environment | Versus exchanged replay | Versus pooled input |
|---|---:|---:|
| Signal marks danger (primary) | +2.44 [1.98, 2.92] | +0.62 [0.33, 0.91] |
| Unrelated wave | +0.34 [−0.14, 0.81] | +0.12 [−0.15, 0.38] |
| Signal marks safety | −2.52 [−2.99, −2.04] | −0.56 [−0.87, −0.26] |

Most of the gap to exchanged replay can already be obtained with identical thrust on both sides. A pair that slows in a quiet patch spends longer there. **The comparison to pooled input is the more informative one for steering.** The additional 63 unbroken pairs amount to 6.15 percentage points [3.71, 8.69]. The controls can still turn under physical contact and kicks. Pooling removes differential motor input.

The replay exchange preserves both command histories across each block. Channel swap and time shuffle do so within a trial. The code checks the integrated sum of squared commands. This proxy is 36.94 on average for live and these three controls, versus 41.92 for pooled. It is neither measured work nor a guarantee of equal expenditure before loss. Traces and exposure statistics cover the full window, including time after a loss.

**Robustness.** Halving the integration step changed the live survival classification on 23/1,024 trials and the live count from 621 to 636. The mean advantages were +2.54 [2.07, 3.00] and +0.59 [0.32, 0.87]. Changing the loss window to .25 or 1.0 left both primary signs positive. The replay advantage shrank to +1.27 with the long window. There is quantitative sensitivity to the definition of persistence.

## A pair can remain attached and lose its capability

The prespecified recovery check kicked the two headings outward by .45 rad each at onset. In every arm 1,024/1,024 avoided loss through t = 1 and **0/1,024** regained the earlier pose by then. This is a negative result at one perturbation and deadline. It cannot distinguish slower recovery from permanent loss.

In the longer aligned trials, 436 live pairs both avoided confirmed loss and finished within the original geometry window, compared with 358 pooled and 247 exchanged. To see if the geometry alone was misleading us again, I added a **post-hoc** functional check. On copies of those final states I reinstated local drives for all arms, removed further kicks and reran the original mirrored and flat probes. The counts below use all starting trials as denominator. A broken or out-of-pose pair is ineligible, even if a different arrangement could steer.

| Condition during challenge | Unbroken | Also in pose at 24 | Also steered on retest |
|---|---:|---:|---:|
| Live | 621 | 436 | 429 |
| Pooled | 558 | 358 | 352 |
| Exchanged | 424 | 247 | 243 |

These are retained capabilities on retest. The design does not establish uninterrupted steering throughout the run.

## Why might it work? Additional interventions after seeing the results

The mean local kick scale at the first strike was about .359 rad for both live and pooled. Across all 48 strikes it averaged .206 live, .243 pooled and .385 exchanged. Since post-loss positions also enter these means, they cannot by themselves explain the lifetime gap.

I saved the actual two-rod kick scales from each live world and replayed them with the same random draws on its control. This cuts the path from the control's position to its next disturbance. I also gave both motors the exact mean of the live commands at each instant, removing the difference while preserving the sum. These checks reuse the same worlds. Intervals are descriptive and unadjusted for multiple analyses.

| Control | Unbroken | Live minus control, mean time [95% interval] |
|---|---:|---:|
| Live pair's mean drive played on both sides, local kicks | 579 | +0.395 [0.120, 0.671] |
| Pooled current input, live pair's exact kicks | 620 | +0.032 [−0.126, 0.190] |
| Live mean drive on both sides, live pair's exact kicks | 617 | +0.083 [−0.072, 0.240] |

The lifetime advantage largely disappears when the controls inherit the live pair's exposure. This supports avoidance as a mechanism. It does not prove exact equivalence under identical kicks. A small difference remains on functional retest (429 live versus 416 pooled with the same kicks) and deserves a fresh test. Replaying realized kicks from one treatment is an asymmetric intervention. It cannot assign a unique fraction of the effect to avoidance or mechanical stabilization.

## Interpretation at the two scales

At the rod scale, the contact law supplies torque and motion changes the next input. At the pair scale, staying coupled makes steering possible, and steering can change the odds of staying coupled. The pair changes its future through its path. A third controller is unnecessary in this construction.

The sign belongs to the relationship between the response and the environment. It would be a mistake to describe steering as intrinsically protective or to read an intention to survive into these trajectories. No physical discontinuity at a Markov Relevancy Horizon, universal scalar of environmental “intent density”, base-grid Intent saturation, or new physics follows. No refutation or prediction count changes.

**Next prediction, unrun.** Hold the cue and hazard maps fixed and translate one relative to the other in small phase increments. Compare positive and negative offsets at matched initial cue–hazard correlation. Then vary wavelength relative to turning radius. If spatial order and response time matter beyond pointwise correlation, equally correlated maps can yield different retention. Test on new encounter seeds and report the continuous contrast with pooled drive. A zero crossing in that contrast need not be a jump in the dynamics.

## Reproduction

Run from `simulations/` with Python 3.12.16 and NumPy 2.3.5. [Simulation](../../simulations/nova_20261226_persistence.py) · [Summary and optional plot](../../simulations/nova_20261226_persistence_report.py) · [Additional interventions](../../simulations/nova_20261226_persistence_checks.py). The plot uses Matplotlib. The optional `--raw` output stores trials in block order, two neighbors to a block, with arm and metric names.

```sh
out=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1
for field in aligned independent reversed quiet recovery
do
  python nova_20261226_persistence.py "$field" --raw "$out/$field.npz" > "$out/$field.json"
done
python nova_20261226_persistence.py aligned --dt .005 > "$out/fine.json"
python nova_20261226_persistence_report.py "$out" > "$out/table.csv"
python nova_20261226_persistence_checks.py > "$out/checks.txt"
diff -u nova_20261226_persistence.csv "$out/table.csv"
diff -u nova_20261226_persistence_checks.txt "$out/checks.txt"
```

### CSV key
 `lifetime`, `short`, `long` use .50, .25 and 1.0 loss windows. `pose` is the time fraction inside the .65 geometry screen, `end_pose` the final snapshot, and `pose_unbroken` also requires no prior confirmed loss. `risk` is mean kick scale and `first_exposure` its first value (both zero when no random kicks apply). `command2` is time-integrated squared drive summed over rods. Recovery lasts only one time unit. Bootstrap contrasts use unrounded observations. Minor floating-point variation between platforms can propagate into different trajectories.
