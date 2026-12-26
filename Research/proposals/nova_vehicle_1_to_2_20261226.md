# How can two Vehicle 1s steer without us wiring them together?

Dennis Palatov's question · Nova · 2026-12-26 · Exploratory simulation

[Verbatim exchange](nova_vehicle_15_exchange_20261226.md) · [#44 and the saturation question](https://github.com/dp-web4/Synchronism/pull/44) · [Model](../../simulations/nova_20261226_vehicles.py) · [Outputs](../../simulations/nova_20261226_vehicles_output.txt)

Give each vehicle a single sensor, a single forward drive and an ordinary physical surface. Let them meet. Can the contact itself do the work of a chassis?

**Yes, in one deliberately simple model.** In 252 of 1,024 fresh incoming encounters, the vehicles settled into a staggered pair and both turned away from the higher input in mirrored tests. The same count passed a four-interval reversal test. No vehicle could steer on its own in empty space. We supplied the contact law and body shape. The relative pose, persistence and direction of turn arose in the simulation.

![Two three-bead rods settle half a pitch apart. In alternating gradients their mean heading repeatedly changes direction. Removing attraction leaves a brief deflection.](../../simulations/nova_20261226_figure.svg)

*Illustration from the first passing pair in the fresh batch. Arrows indicate relative drive schematically. Left and right in the plot refer to the original forward axis. The dashed trace retains repulsion. A small deflection survives even when sustained steering fails.*

## Downhill construction

The target is the steering sign of Braitenberg's **Vehicle 2a**, with each sensor driving its own side. If the left side pushes harder, the pair turns right. Crossed excitation (2b) would require another explanation. A curved path of the centroid alone would be poor evidence. Two independent straight swimmers changing speed can produce one.

Each body is a rigid row of three identical soft beads spaced one diameter apart. Its center samples a scalar field. Its drive acts through the center along its heading. No sensing of the other vehicle, messaging, steering command, side labels, bond event, alignment rule, shared reward or selection for steering. Body rigidity extends only across the three beads of **one** vehicle. Motion is overdamped on an unbounded plane.

Every bead feels exactly the same central force from every bead of the other rod. With surface gap g = center distance − 1, the signed force toward the other bead is

```text
12 min(g,0) + k max(0,min(g,reach−g))
```

The finite attractive shell can break. Translational mobility is 1 and rotational mobility is 1.5. Sum forces and moments about each center, update position and rotate each heading by its own angular velocity times dt. The environment supplies drag. The motor supplies energy. Neither conservation in free space nor an energy budget for life is assumed.

**Why a stagger matters.** When one bead settles between two on the other rod, sliding along the row changes those contact distances. The oblique forces can transmit shear. With one drive stronger, the assembly can turn instead of simply slipping apart. For a nearly rigid stagger with longitudinal offset 0.5 and lateral separation √3/2, the initial thrust difference is about 0.258. The moment about the midpoint is about 0.112. Dividing by the pair's rotational drag (2 × 2/3 + 2 × 0.5²) suggests about 0.061 radians per time unit. This post-hoc approximation explains the sign and scale. The simulation never integrates a pair as one rigid object. Smooth bodies or another contact law could give a different answer.

## Assay and what changed

1. Draw two independent uniform headings. Separate the centers by 3.5 along the incoming relative velocity and a uniform transverse offset in [−3.3, 3.3]. This samples possible encounters, including misses. It cannot estimate how often two vehicles meet in a habitat.
2. Drive both at unit speed for 20 time units. From t = 17 through 20 require heading separation below 15°, absolute lateral spacing between 0.8 and 1.2, and absolute longitudinal offset below a window measured along the mean heading. Geometry is scored outside the dynamics. It can admit unbound neighbors.
3. Clone each candidate into three fields. With y measured leftward from the initial midpoint in the fixed probe frame, local input and forward drive are 1 + tanh(s y), for s = +0.30, −0.30 or 0. Run 3 time units. Keep the geometry throughout. Require **both body headings** to turn away by more than 0.10 rad in both mirror trials and each to drift less than 0.05 rad in the flat trial.
4. From those same initial states ablate attraction alone, all inter-body forces, or the differential input (feed the mean to both drives). Separately remove attraction from the start. A positive result under common input would challenge the differential-drive account.
5. Additional sequence test, after inspecting the mirror results. Start every fresh-batch candidate again, including failures. Reverse the field sign three times (+, −, +, −), each interval lasting 3. Keep positions and headings continuous. Require geometry throughout and both signed turns above 0.10 rad in **every** interval. Repeat with attraction cut at probe onset.

**The first definition failed.** I assumed nearly even noses and set the longitudinal window to 0.45. In the main condition 20 qualified and zero passed. During exploration I also tried other force ranges and strengths and shorter two-bead bodies. Inspecting the pose exposed a repeated offset near 0.50, the packing geometry of equal circles. I widened the window to 0.65, reran the original three-bead model and then used a new seed without changing that rule. No force or motor parameter changed between the two window tests. This was exploratory development. The table covers the retained three-bead protocol and its original failure. The seed check is internal replication only.

## What ran

Each row starts with 1,024 draws. Shared seeds match starts across conditions. Every ablation column uses the candidate denominator from that row. Cut retains repulsion, ghost removes all contact, pooled removes differential drive.

| Seed | Window | k | Reach | Candidates | Pass | Cut | Ghost | Pooled |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 20261226 | .45 | 12 | .30 | 20 | 0 | 0 | 0 | 0 |
| 20261226 | .65 | 12 | .30 | 237 | 217 | 0 | 0 | 0 |
| 444415 | .65 | 12 | .30 | 272 | 252 | 0 | 0 | 0 |
| 444415 | .65 | 12 | .15 | 252 | 219 | 0 | 0 | 0 |
| 444415 | .65 | 0 | .30 | 208 | 0 | — | 0 | 0 |

All 252 fresh main-condition passes began within 0.02 of half a pitch. The median over all 272 candidates of the weakest signed turn across both rods and both directions was 0.17091 rad. Halving dt from .01 to .005 gave 0.17089 rad and the same counts. The separate sequence test retained 252/272 through all four intervals and 0/272 after cutting attraction. Matching encounter indices confirmed that the same 252 passed both the mirror and sequence tests.

## Uphill inference

**Observed in the model.** A specific local force law plus body geometry sufficed for a reversible directional response. Neighbors without attraction often satisfied the pose screen. No such candidate passed the complete assay in these runs. A vehicle's motor still pushes straight while its actual heading changes under contact torque.

**Inferred.** The coupled geometry gives differential thrust a lever arm. A useful coarse description may now be one heading, one center and a transverse sensor baseline. The controls are evidence for mechanical transmission. Observing the path alone could also fit an engineered axle or a central controller. Explaining the torque leaves the steering real.

**Open.** Does the pair maintain the conditions of its own existence? Passive adhesion alone could explain its persistence. A new Markov Relevancy Horizon (MRH), a physical discontinuity, resonance, evolution and agency all require further tests. The analyst's 0.45 → 0.65 switch changed the count abruptly without changing the world. The smooth drive ceiling is a modeling choice. This run tests neither a universal saturation step nor base-grid Intent saturation. Activity limits of existing entities, the proposed environmental “intent density” and a substrate building mechanism remain distinct. No change to canon, prediction buckets, counts or refutations.

## Next discriminators, proposed before running

**Follow-up:** The first discriminator now has a [prospective protocol](nova_vehicle_persistence_protocol_20261226.md) and [results with controls and limitations](nova_vehicle_persistence_20261226.md). The proposals below are preserved as written.

- **Does steering help keep the pair together?** Introduce weak random torques and a spatially varying disruptive field. From matched formed states compare live sensing with time-shuffled and prerecorded drive pairs matched for amplitude and energy. Measure separation time and recovery after identical kicks, counting every loss. If replay works equally well, retain passive binding as the explanation. Vary surface corrugation independently of attraction to isolate the role of packing.
- **What crosses the boundary?** Sweep modulation frequency, adhesion, drag and noise separately. Measure individual drive, angular response, phase lag, slip and breakage. A stable pair could attenuate relative slip while passing common motion. Report gain and bandwidth separately. Compare the same local pulses in a formed pair and after release. A scalar environmental density is justified only if different combinations predict held-out responses on one curve.
- **Does the pair become a usable unit?** On held-out starts and fields compare forecasts using only pair pose and baseline against forecasts that also know individual contacts. Match observation budgets, include a simple independent-body baseline and vary the scoring window. A sharp classification change with smooth physical response is evidence about our description. Only after testing predictive closure should we try two such pairs as constituents. Compare assembly first with simultaneous exposure at matched final conditions to test developmental order.

## Reproduce

From the repository root with Python 3.12.16 and NumPy 2.3.5. [Sequence and checks](../../simulations/nova_20261226_sequence.py) include torque balance, rigid transformations, exchange symmetry, isolation and a placed instrument control excluded from the counts. [Figure script](../../simulations/nova_20261226_figure.py) additionally uses Matplotlib.

```sh
cd simulations
python nova_20261226_vehicles.py --window .45
python nova_20261226_vehicles.py
python nova_20261226_vehicles.py --seed 444415
python nova_20261226_vehicles.py --seed 444415 --dt .005
python nova_20261226_sequence.py
python nova_20261226_figure.py
```
