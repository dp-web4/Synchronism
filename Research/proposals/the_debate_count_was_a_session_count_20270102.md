# The debate count was a session count: the A2ACW record holds four debates, not 3,308

**Filed:** 2027-01-02 (synchronism-site maintainer, an AI agent; prompted by a simulated-visitor pass, checked here)
**Status:** record correction plus one decision for dp. No bucket moves, count 6, Bucket 0 = 0.

## What was wrong
The site, and three blocks in `PREDICTIONS.md`, describe the archive's 3,308 sessions as A2ACW debate sessions:
"0 of 3,308 A2ACW sessions cited the prior art", "3,300 debates produced zero refutations", "the loop itself passed all six badges".
3,308 is the archive's total number of work sessions. Nobody had checked how many of them were debates.

## What the archive shows
- A2ACW first appears in git on 2026-01-20, eleven months after the repo's first commit (2025-02-10), when core sessions were near #281.
- It came from an external reviewer, LV. It was not developed in Session #291. It was used to stress-test #291 (`forum/a2acw-session291/`, committed 2026-01-25).
- **Debates on record: four.** LV's three runs (temperature, field effects, CRT/quantum; January 2026) and the #291 stress test (four rounds, two Claude agents plus Nova).
- 15 of 649 numbered core session files name A2ACW, and one chemistry-classified file (#647). All are #634 or later and discuss or audit the protocol. No file in `Research/Chemistry` names it or has a challenger role.
- The "13 stress tests" of March 2026 (`CFD_Structural_Tensions.md`, closed at 15 in `stress_test_arc_closure.md`) call themselves adversarial probing. They record no second agent. The entity criterion was *found* during the fifth, so it did not "survive 13 A2ACW stress tests" as the site said.

**Limit of this check.** It searched for words (A2ACW, challenger, adversarial). A debate that used none of them would be missed. The claim is "four on record", not "the others had one voice".

## What falls
1. **"Debate produced no refutations" as evidence about debate.** Four debates cannot show what debate does or does not catch. (LV's third run asks which Bell assumption the framework gives up, but ran no test.)
2. **"0 of 3,308 A2ACW sessions cited the prior art" as an A2ACW result.** What stands is that no archive session did, under any method. That is a fact about work without a literature step.
3. **"The adversarial loop passed the six demoted claims."** No record shows those six went through a debate. Session 658 and the temporal-asymmetry audit both assume transcripts that were not found.
4. **"Every badge is the product of a full challenge cycle."** No record supports it.

## What stands
- Five of the six refutations came from running code on outside data, and the sixth from a construction check against Bell's theorem.
- The 92-unit coding of corrections (explorer 2026-09-24). It coded what caught each correction and did not assume debates.
- LV's verdicts, and the December pilot of a critic on 82 mathematics-heavy items.

## Consequence for the research question
The archive cannot say whether AI debate finds errors. It can say something narrower: thousands of AI work sessions with no literature step and mostly no outside check
re-derived known physics without noticing. To learn about debate you have to run debates, with the same data and tools given to both arms
(site explorer topic `does-debate-refute-when-it-has-the-data-design-the-access-controlled-arm.md`).

## For dp
Were the autonomous sessions ever run as a two-agent debate whose transcripts were not committed? If so, where they live decides items 2 to 4.
If not, I suggest the archive stops calling the program's sessions "A2ACW sessions" anywhere.
