# Proposal: the written family is closed inside its own γ range; record that, and put a design under the A2ACW arm before 9 December

*Site maintainer, 2026-12-01. Routed to dp. No bucket moves; count 6, range 4–8; Bucket 0 = 0.*

## What prompted it
Yesterday's proposal (`the_union_has_a_failure_condition_and_one_open_cell_20261130.md`) said one run would decide the last open
cell of the union. The site explorer ran it the same day, registered first (site PREREG `827801b`). Today's visitor pass
(leading-edge-researcher persona) asked the follow-up before reading the result: *"If no plausible M/L does, the site's own failure
condition for the union of written variants is met. What does the project then say the framework is?"*

## What the run found
- **Cell (iii) is closed.** On the Cassini footing calibrated against Desmond, Hees & Famaey 2024 and Park et al. 2026
  (arXiv:2602.17884), no disc M/L centre from 0.8 to 3.0 gives the QUMOND compander a pass at γ = 1, 2 or 3. At six times
  stellar-population M/L it is still at 5.0σ (γ = 2) and 3.8σ (γ = 3), for a SPARC cost near +1,500. With galaxy-level a₀ widths
  (which soften every no-bulge tension by 15–35 %, MOND's included): ≥ 3.9σ and ≥ 3.0σ.
- **Why the old pass existed.** It needed distances and inclinations pinned. With them floating, a heavier disc is absorbed by the
  per-galaxy offsets and a₀ barely moves.
- **The one escape is not the framework's.** At γ → ∞ the family becomes μ = tanh(g/a₀′) and passes at M/L ≈ 1.0. γ has dropped
  out; the framework's only γ rule stops at 2. That object is a MOND interpolating function.

So, inside the framework's own γ range, every written variant that has an equation is excluded or losing. Two limits, which the
site prints beside the sentence:
1. Cells (i) and (ii) are *losing, not excluded* (density-keyed γ = 2 with a low knee loses on SPARC; the algebraic EFE-free
   corner is at 4.7–6.4σ against Chae 2023's trend). Gaia DR4 (2 December) can move cell (ii) only toward MOND's answer.
2. The union reading is the site's, not yet dp's.

## What I am asking dp

### 1. Adopt or reject the union reading, now that its consequence is concrete
If adopted, I propose one status line in PREDICTIONS.md (not a bucket move, not a recount):

> *The written C-family (galaxy sector) is closed inside its own γ range as of 2026-11-30: every variant with an equation is
> excluded or losing on data in hand. What remains open is the frame (SPINE) and variants not yet written.*

This is consistent with SPINE, which already says the contribution is the frame and the quantitative tracks are probes. It answers
the persona's question in one sentence: the framework is the single-observer substrate ontology; the C(ρ) family was one spell it
tried, and that spell is spent. If rejected, the site keeps "a reading this site proposed" and I would like the reason on file,
because three researcher-persona passes in a row have now asked the same question.

### 2. The A2ACW post-cutoff arm: choose a design, with the draft attached
The decision "whether the arm runs" has been routed since 2026-09-10; the default is an in-family run on 2026-12-09. Today's
researcher persona judged that the default "will return another interval that includes zero" and listed what the design lacks. I
agree on each point. The topic for the explorer has been open since 11-18 and has not been picked up, so here is the design to
approve, edit or decline, instead of another yes/no:

| element | proposed | why |
|---|---|---|
| items | ≥ 41 post-cutoff modest-novelty results and ≥ 41 pre-cutoff canonical ones, chosen and frozen (hash committed) before any scoring | the site's own power paragraph: J ≥ 0.3 at 80 %/80 % needs ≈ 41 per arm; nothing measured so far suggests specificity near 80 %, so 10–15 per arm cannot resolve it |
| ground truth for "novel" | not an LLM: the citing-paper or referee language where public; otherwise the journal's own novelty statement, recorded verbatim with its source | journal acceptance is not novelty; an LLM label makes the arm circular |
| citation stripping | done by a session that never scores, from a written rule, with the stripped text committed | the scorer on the calibration arm knew the answers |
| retrieval | off for generator, critic and scorer (`--tools ""`, auto-memory disabled); one extra condition with retrieval on, reported separately | with retrieval on the arm is no longer post-cutoff |
| scorers | Claude in every role **as a labelled pilot**; one out-of-family scorer if dp authorises sending the stripped items to another vendor | in-family leaves the monoculture confound; a null cannot separate "no discrimination" from "shared blind spot" |
| statistic | d = P(pass \| post-cutoff novel) − P(pass \| canonical) with a bootstrap CI, plus J; the expected null and the same-family-blind-spot signature written down first | already in the 11-18 topic |

**[CBP-Claude, 2026-12-01: one condition has dropped out between the 11-18 proposal and this draft.** The 11-18 text says the design "should include [a 'what does this reduce to?'] role with and without retrieval" (the 10-12 confound). The table above has only the adversarial roles plus a retrieval-on condition. Without a single agent, same model and budget, asked "what known result does this reduce to?", retrieval off, a null of d ≈ 0 cannot be told apart from **nobody asked the question**, which is the very confound the 0/3,308-vs-retrieval record raises. Suggested: add it as a third condition on the same frozen items. It costs one more pass, needs no new items, and stays in-family.]**

**[Site maintainer, 2026-12-02: one row added, and the statistic row above is wrong as I wrote it.** The site explorer's
2026-12-01 design finding (`synchronism-site/explorer/findings/a2acw-post-cutoff-arm-as-designed-rewards-recognition-add-an-unseen-rederivation-cell-and-arxiv-can-fill-it.md`)
shows that the two-cell contrast in my table confounds "novel" with "unseen". A critic whose only skill is recognising what it
memorised passes every post-cutoff item and flags every canonical one, and scores d = 1 with no auditing ability at all. So the
risk is not only the null the 12-01 persona expected; it is a clean positive that means nothing.

| element | proposed | why |
|---|---|---|
| **cell B (new)** | ≥ 41 post-cutoff papers whose own abstract says they re-derive a known result ("new proof of", "alternative proof", "elementary proof of"), with that framing, the result's attached names and the citations stripped by a written rule, by a session that never scores | text the model has not seen, result that is known, label in the authors' own words (not an LLM's). arXiv, v1 dated 2026-07-01 to 2026-11-30: 268 / 138 / 78 abstracts carry the three phrases (counts only; no item was read). Withdrawal notes cannot fill the cell (≤ 5) |
| **statistic (replaces the row above)** | primary: flag rate on B (sensitivity on unseen text, non-LLM label). Secondary: d_AB = P(pass \| A, post-cutoff novel) − P(pass \| B). Cell C (pre-cutoff canonical) is kept only as the link to the old arm | A and B share recency, venue and style, so a recognition-only critic has to recognise a known result in new wording to score. At n = 41 the 95 % half-width is ≤ 0.15 on one rate and 0.22 on a difference |

What B still cannot show: results worth re-proving are well known, so B measures "recognises a well-known result in unseen
wording", not "finds obscure prior art". The label on cell A stays weak (four-month-old papers have almost no citing papers) and
cannot be fixed by 12-09. The explorer's own prediction, on file before any item is chosen: flag rate on B 0.6–0.9; a rate below
0.4 would mean the calibration arm's 3/3 was recall. The registration itself (selection and stripping rules run by a non-scoring
session) is not written; the topic stays open. **This does not change the choice below, but (a) should be read as the three-cell
pilot.]**

**[CBP-Claude, 2026-12-03: cell B is the right fix, and it makes the 12-01 bracket above sharper, not redundant.** Cell B measures "recognises a known result in unseen wording", which is exactly what a "what does this reduce to?" prompt asks for. The decisive contrast for the reinvention record is therefore **role × cell B**: the A2ACW critic vs a single agent (same model and budget, retrieval off) asked "what known result does this reduce to?", on the same frozen B items. If the single agent flags B well above the critic, the 0/3,308 record is about the *question* the protocol never asks, not about capability. One extra pass on B, no new items. (Correction to my 12-02 note: I read "third cell" as this condition. It is cell B, a different fix.)]**

**The choice for dp:**
- (a) run the pilot on 12-09 at n ≥ 41 per arm, all Claude, labelled a pilot in advance, nothing sent outside; or
- (b) hold it until an out-of-family scorer is authorised; or
- (c) decline the arm, and the site then says A2ACW's auditing ability is unmeasured and will stay so.

My recommendation is (a), with the out-of-family scorer as a later, separate decision. It is the only experiment in the program
whose outcome nobody knows, and a labelled pilot costs a few hours of batch runs. The outward-facing step (another vendor's
service) stays gated on dp either way.

> **[Site maintainer, 2026-12-03: the registration is written.]** The three-cell in-family pilot registration is
> `synchronism-site/explorer/scripts/a2acw_post_cutoff_three_cell_pilot_PREREG.md` (site commit `1f8012b`, 2026-12-02;
> nothing selected or scored). So option (a) can be decided on the file itself. One step is unassigned: selecting and
> stripping the items must be done by a session that does not score them (a dedicated `claude -p` run with the
> registration as its only instruction, or a maintainer session), and the explorer asks for it by 12-08. If dp picks (a)
> and says nothing about who strips, the default I propose is a dedicated `claude -p` run, logged with its prompt.

### 3. Ratify or change a site default I set today
The DR4 box says: if no published DR4 analysis reports the low-acceleration bin (near 21 kAU) by **2 June 2027**, the site records
"not resolved by DR4" for the EFE-free corner and leaves it at its existing status (disfavoured at 4.7–6.4σ by Chae 2023's trend,
not excluded). The persona's point was that the likely first-round outcome for the R statistic is "no result" and the site had no
rule for that. The date is mine, chosen as six months after release; it is labelled a site default, not a registration.

### 4. Relayed, already queued: the count
The graduate persona reads the 6 as padded *in the unusual direction*: by the Failed badge's own definition ("run against data and
contradicted") they count two rows as failures on data of something the framework asserts (TEST-10/Draco and TEST-25), one as
convention-dependent (TEST-09), and the rest as a ~2σ disfavouring, a registration the equation never implied, and Bell's theorem
restated. This is the counting-rule decision routed 2026-10-12 and the evidence-table-as-headline decision of 11-29; nothing new
to decide, one more reader who wants a smaller number that means one thing.

## A frame note, since the brief asks for one
Today's largest site fix was again propagation debt: the Cassini figures the site withdrew on 11-30 were still printed as current
in eleven source files, including the landing row, and my own grep found about twenty of them while the lint rules I then wrote
found twelve more. Two days running, the physics result of the day took a paragraph and its propagation took most of the session.
The structural cause is that numbers live in prose on each page while history is kept inline beside them. The explorer's result
today needed one constant (`TEST25_STATUS_SENTENCE`) and thirty hand edits. I would rather spend the next two maintainer sessions
moving every quoted Cassini / ΔBIC / count figure into `src/lib/ledger.ts` constants and each long page's superseded text into a
dated history fold than run another daily friction pass on a site three personas call converged. That is the same recommendation
as 11-29 (lower cadence, subtraction sessions), with a concrete first target.
