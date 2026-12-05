# What the strongest version of this paper actually claims

Every number below is recomputed from the per-design files in this repository; the new
analysis is in `analysis/scripts/mechanism.py`. Framing is a scientific decision, so
this is a proposal for the authors, not a change anyone should make unilaterally.

## Short answer

No, humanness is not the strongest story, and the current framing undersells the paper while
leaving it exposed on its weakest flank.

The strongest story is mechanistic and it is already in the data, unreported:

> Adding AbLang to ProteinMPNN makes de novo CDR sequences markedly more human. The entire
> structural and interface cost of doing so falls on CDR-H3. Whether that cost matters depends
> not on antibody format but on how much accurate CDR-H3 geometry the baseline had to lose.

## Why the current framing is weak

Three problems with leading on humanness.

**It is the expected result.** del Alamo and colleagues already showed AbLang plus ProteinMPNN
raises humanness on redesigned scaffolds. Showing it again on de novo backbones is a replication.
Reviewers reward the surprise, and there is a real one here.

**It is partly circular.** AbLang is trained on the OAS
repertoire and OASis is built from the same repertoire. "Grading its own homework" is her phrase.
Any story whose headline is the OASis number inherits that objection.

**It makes the two-system limitation fatal.** If the claim is "the ensemble improves humanness
with system-dependent structural cost", then a reviewer correctly asks for more systems, With two complexes that claim cannot be supported.

## The mechanism, which is new and is not in the paper

Breaking the antigen-contact analysis down per loop, which nobody appears to have done:

**9NH7, the nanobody.** 14 contact residues: 4 in CDR-H1, 10 in CDR-H3.

| Loop | contacts | preserved at 3 Å, baseline | ensemble | change |
|---|---|---|---|---|
| H1 | 4 | 53.5% | 50.2% | -3.3 |
| H3 | 10 | 100% | 67.1% | -32.9 |

**96% of every lost contact on 9NH7 is in CDR-H3.** Mean Cα displacement in H3 goes from 0.95 Å
to 2.76 Å. H1 does not move.

**9NFU, the scFv.** 14 contact residues spread across five loops: H1 3, H2 1, H3 7, L1 2, L2 1.

| Loop | contacts | preserved at 3 Å, baseline | ensemble | change |
|---|---|---|---|---|
| H1, H2, L1, L2 | 7 | 100% | 100% | 0 |
| H3 | 7 | 56.6% | 59.0% | +2.4 |

Nothing degrades. CDR-H3 is unchanged, displacement 3.01 Å against 3.02 Å.

## Why the two systems differ, and why it is not about format

The paper calls the difference system-dependent and stops. The data say something sharper.

On 9NH7 the baseline predicted CDR-H3 almost perfectly: 100% of contacts preserved, 0.95 Å
displacement, loop RMSD 0.896 Å. There was a great deal of accurate geometry available to lose,
and the ensemble lost it.

On 9NFU the baseline already predicted CDR-H3 badly: 56.6% preserved, 3.01 Å displacement, loop
RMSD 2.939 Å. There was nothing left to lose, so no cost appeared.

So the cost is not a property of VHH versus scFv. It is the product of two things that happen to
differ between these two complexes: how concentrated the antigen interface is in CDR-H3, and how
accurate the baseline's CDR-H3 prediction was to begin with.

**This is the move that rescues the two-system problem.** A mechanism demonstrated through an
internal contrast needs two cases, not four. The paper stops claiming anything about formats, and
That objection stops applying to the headline claim. Four validated complexes become the
natural next experiment that tests a stated prediction, rather than a missing control.

The prediction is falsifiable and worth writing down: the interface cost of the ensemble on any
new complex should scale with the fraction of antigen contacts sitting in CDR-H3, multiplied by
how well the baseline predicted CDR-H3.

## The sharpest sentence in the paper, which nobody has written

Put the ablation next to the contact analysis and CDR-H3 is where the ensemble gains the least
and costs the most.

- Humanness gain per designed position is **lowest** in CDR-H3: +0.0040 against +0.0053 for the
  other loops on the 9NFU heavy chain, and the same direction in all three comparisons.
- Yet CDR-H3 carries **96%** of the interface damage on 9NH7.

The paper's own explanation for the first half is good and should be kept: CDR-H3 is the most
diverse loop and carries the least germline signal, so a repertoire-trained model has the least
to offer there. The second half is new. Together they say the ensemble is applying its weakest
prior to its most structurally sensitive loop.

## Which turns the paper into a recommendation, not just a measurement

If CDR-H3 is where AbLang helps least and hurts most, the obvious method is to leave it alone:
apply AbLang's logits everywhere except CDR-H3.

The existing ablation already estimates what that buys, because the "other loops" condition is
exactly that configuration:

| 9NH7 heavy OASis | value |
|---|---|
| ProteinMPNN baseline | 0.598 |
| AbLang on non-H3 loops only | 0.756 |
| Full ensemble | 0.819 |

Non-H3-only captures roughly 70% of the humanness gain. On the evidence above it should incur
essentially none of the interface cost, because the cost is entirely an H3 phenomenon.

**Important caveat, and it must be stated plainly in the paper.** The ablation measured humanness
only. Nobody refolded those designs, so the "no structural cost" half is a prediction the current
data support but do not demonstrate. Verifying it means refolding the existing ablation outputs
and rerunning the contact analysis. The sequences already exist and both scripts already exist,
so this is a small job, and it would convert the paper's conclusion from a caution into a fix.

If that run lands, the paper stops being "we measured a trade-off" and becomes "we found a
trade-off, explained it, and removed it". That is a different class of paper.

## What I would do to the structure

1. **Abstract and title lead with the trade-off and the mechanism**, not the OASis number.
2. **Figure 1 is the contact figure**, split by loop, showing the 96% concentration. The current
   `fig3_contacts.png` becomes Figure 1 and gains a per-loop panel.
3. **Humanness moves to a supporting result.** It is large, clean and above the natural SAbDab
   median, and it is no longer carrying the paper, so the circularity objection stops biting.
4. **The ablation becomes the bridge**, not an appendix: it is what tells you where the gain
   comes from and sets up the recommendation.
5. **AF3 refolding stays the right next experiment**, and under this framing it is sharper. Every
   structural claim currently rests on ESMFold predictions of the antibody alone, with no antigen
   present. The paper is honest about this already. An antigen-aware predictor tests the one
   mechanism the paper now stakes itself on, which is a much better motivation than "ESMFold
   feels thin".
6. **AbMPNN earns its place** rather than being a provenance liability: at 93/100 and 90/100
   low-confidence CDR-H3 folds against the baseline's zero, it is a third data point for the same
   claim, that repertoire-flavoured sequence design degrades CDR-H3 confidence.

## What is demonstrated versus proposed

| Claim | Status |
|---|---|
| Humanness gain, large and consistent | Demonstrated, reproduces exactly |
| Interface cost on 9NH7, none on 9NFU | Demonstrated, survives all three cutoffs |
| 96% of 9NH7 contact loss is in CDR-H3 | Demonstrated, new, recomputed today |
| Baseline H3 accuracy explains the difference between systems | Strongly supported by two cases, stated as a mechanism with a falsifiable prediction |
| AbLang gains least per position in CDR-H3 | In the paper, but see the Table 7 statistics problem in `assumption-tests.md` |
| Sparing CDR-H3 keeps most of the gain and avoids the cost | **Proposed, not tested.** Humanness half is estimated from the existing ablation; structural half needs a refold |
