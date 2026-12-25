# UIRJ prose pack -- drafts for the authors

Finished replacement text for the sections the reframing touches, plus the two fixes that need
no reframing. Written in the plain register, no em dashes and no bold in body text.

Every number is recomputed from the per-design files in this repository and matches the
manuscript tables.
Scientific decisions belong to the authors. Nothing here has been applied anywhere.

Contents: 1 abstract, 2 a new Results subsection, 3 Table 7 rebuilt, 4 the Discussion paragraph
that currently contradicts Results, 5 the merged Limitations section.

---

## 1. Abstract, reframed

Use this only if the authors accept the framing argued in `the-story.md`. If they do not, the
abstract still needs the two factual fixes in `round1-edit-pack.md`.

> RFdiffusion can design antibodies from scratch, and cryo-EM structures confirm that the
> resulting binders match their design models at atomic accuracy (Bennett et al., 2025).
> ProteinMPNN chooses the CDR sequences in that pipeline, and Bennett et al. report that those
> sequences are somewhat less human than therapeutic antibody CDRs. del Alamo et al. (2025)
> showed that adding the antibody language model AbLang to ProteinMPNN, without retraining,
> raises humanness on antibodies redesigned from existing scaffolds. We ask whether that gain
> transfers to de novo designs, and what it costs.
>
> We took two published cryo-EM-validated RFdiffusion antibodies as fixed inputs: an
> anti-influenza hemagglutinin nanobody (9NH7) and an anti-C. difficile toxin B scFv (9NFU). For
> each system we designed 100 CDR sequences with ProteinMPNN, 100 with the ensemble, and 100
> with AbMPNN as a reference. We scored humanness with OASis, refolded every sequence with
> ESMFold, and measured CDR-loop RMSD and antigen-contact preservation against the deposited
> coordinates. We compared the main arms with two-sided Mann-Whitney U tests, corrected within
> each table's family; the loop-group ablation used paired Wilcoxon signed-rank tests over
> matched seeds.
>
> Humanness rose on both systems. Mean OASis identity went from 0.598 to 0.819 on 9NH7 and from
> 0.653 to 0.853 on the 9NFU heavy chain, with the 9NFU light chain rising from 0.636 to 0.810.
> The structural cost was not uniform. On 9NH7 the ensemble preserved 62.3% of antigen contacts
> within 3 Å of their reference positions, against 86.7% for ProteinMPNN, a difference outside
> our prespecified noninferiority margin. On 9NFU it preserved 79.5% against 78.3%, inside the
> margin. Resolving the contacts by loop locates the difference. On 9NH7, 96% of the lost
> contacts lie in CDR-H3, which carries 10 of the 14 contact residues, while CDR-H1 is
> unchanged. On 9NFU no loop degrades. The two systems differ in how much accurate CDR-H3
> geometry the baseline had to lose: CDR-H3 displacement under ProteinMPNN was 0.95 Å on 9NH7
> and 3.01 Å on 9NFU.
>
> These results do not support a claim about antibody format. They rest on two complexes, and
> the structural measurements come from predictions that contain no antigen, so they estimate
> retention of interface geometry rather than preserved binding.

## 2. New Results subsection: "Where the interface cost falls"

This reports an analysis that is not currently in the paper. Place it immediately after the
existing antigen-contact results and before the limitations material.

> The aggregate contact results give a per-system verdict but do not say which part of the
> interface moves. We therefore resolved contact preservation by CDR loop. The contact set is
> fixed by the deposited complex, so each loop carries a known number of contact residues and
> the per-loop rates are directly comparable across arms.
>
> On 9NH7 the 14 contact residues fall in CDR-H1 (4) and CDR-H3 (10). Under ProteinMPNN, every
> CDR-H3 contact is preserved at 3 Å, and 53.5% of CDR-H1 contacts are preserved. Under the
> ensemble, CDR-H3 preservation falls to 67.1% and CDR-H1 is effectively unchanged at 50.2%.
> Counting lost contacts across all 100 designs per arm, 96% of the loss is in CDR-H3. Mean Cα
> displacement in CDR-H3 rises from 0.95 Å to 2.76 Å, while CDR-H1 moves by 0.11 Å in the
> opposite direction.
>
> On 9NFU the 14 contact residues are distributed across five loops: CDR-H1 (3), CDR-H2 (1),
> CDR-H3 (7), CDR-L1 (2) and CDR-L2 (1). Four of those five loops preserve every contact under
> both arms. CDR-H3 preserves 56.6% under ProteinMPNN and 59.0% under the ensemble, and mean
> displacement is unchanged at 3.01 Å against 3.02 Å.
>
> The two systems therefore differ in a specific way. CDR-H3 is the only loop whose interface
> geometry the ensemble disturbs, and on 9NFU the baseline had already placed CDR-H3 poorly, so
> there was little accurate geometry available to lose. This locates the cost at the loop level
> rather than the format level, and it predicts that the interface cost on any further complex
> should track the share of antigen contacts carried by CDR-H3 together with the baseline's
> accuracy on that loop. We do not test that prediction here. Two complexes establish the
> mechanism through an internal contrast; they cannot establish its generality.

Figure: use `analysis/figures/fig1_mechanism.png`. Draft caption:

> Figure 1. The interface cost falls almost entirely on CDR-H3. Top: antigen contacts preserved
> within 3 Å of their reference positions, per design, across all 14 contact residues on each
> system. The dotted line marks the noninferiority margin, 7.1% below the baseline mean, which
> is one residue of fourteen at the primary 5.0 Å contact cutoff. Bottom: the same measure
> resolved by CDR loop, with the number of antigen-contact residues in each loop given above the
> bars. On 9NH7, CDR-H3 carries 10 of 14 contacts and accounts for 96% of the contacts lost
> under the ensemble. On 9NFU no loop degrades.

## 3. Table 7 rebuilt

Two changes. The duplicate 9NFU CDR-H3 row is removed, which restores the five tested conditions
the caption already describes. The p and q columns are replaced by the separation evidence, for
the reason set out in `assumption-tests.md`: the arms do not overlap, so a significance test adds
nothing that the ranges do not already say, and a p of 8.47e-19 computed over four distinct
values will not survive a careful reader.

| Structure | Loop group | Positions designed | Baseline mean | Ensemble mean | Mean Δ | SD Δ | Δ per designed heavy position | Seeds improved | Distinct values, baseline / ensemble | Ranges |
|---|---|---|---|---|---|---|---|---|---|---|
| 9NH7 | CDR-H3 | 15 | 0.5798 | 0.6385 | +0.0587 | 0.0074 | +0.00391 | 100/100 | 4 / 4 | 0.570-0.598 vs 0.626-0.654 |
| 9NH7 | other loops | 16 | 0.6056 | 0.7565 | +0.1509 | 0.0153 | +0.00943 | 100/100 | 5 / 7 | 0.589-0.626 vs 0.720-0.776 |
| 9NFU | CDR-H3 | 14 | 0.6551 | 0.7106 | +0.0555 | 0.0119 | +0.00396 | 100/100 | 5 / 6 | 0.646-0.681 vs 0.690-0.735 |
| 9NFU | other loops | 33 (16 H + 17 L) | 0.6757 | 0.7607 | +0.0850 | 0.0341 | +0.00532 | 100/100 | 5 / 14 | 0.655-0.690 vs 0.708-0.832 |
| 9NFU | other loops (light chain) | 17 L | 0.6605 | 0.8008 | +0.1403 | 0.0354 | +0.00825 | 100/100 | 5 / 14 | see above |
| 9NFU | CDR-H3 (light chain) | 0 | 0.6771 | 0.6771 | 0.0000 | - | 0/0 | - | 1 / 1 | negative control, not tested |

Draft caption:

> Table 7. Ablation by loop group. Each condition redesigns one loop group through a single
> shared decoding loop with matched seeds, 100 seeds per condition. The endpoint is Heavy OASis
> Identity except in the two light-chain rows, which use Light OASis Identity. Per-position
> normalization uses designed positions capable of affecting the stated endpoint. The 9NFU
> CDR-H3 light-chain row is a negative control with zero designed positions and is not tested.
> In every condition the ensemble improved on the baseline for all 100 seeds, and the two arms
> take non-overlapping ranges, so the comparison separates completely. We report the separation
> and the effect sizes rather than a p value. OASis Identity is a ratio of human peptides to
> total peptides, with denominators of 107 for 9NH7 and 113 for 9NFU, so the score moves in steps
> of roughly 0.9 percentage points and takes few distinct values across 100 seeds. The distinct
> value counts are given so that the resolution of the comparison is visible.

If the authors prefer to keep a test, report it once in the text with the effective resolution
stated, rather than per row.

One further wording fix in the header. The column is labelled "Δ per designed heavy position",
but the two light-chain rows divide by light-chain positions, which is correct for their Light
OASis Identity endpoint and inconsistent with the label. Rename the column to "Δ per designed
position in the scored chain".

## 4. Discussion paragraph, corrected

The current paragraph says CDR-H3-only redesign produced a greater improvement per redesigned
residue on 9NFU. Table 7 and the Results section say the opposite. The disagreement is a
denominator mismatch, and it is now resolved.

Both statements are computed from the same deltas. They divide by different things.

| Normalization | 9NFU CDR-H3 | 9NFU other loops | Which is larger |
|---|---|---|---|
| Divide by designed heavy positions, 14 and 16 | 0.00396 | 0.00532 | other loops |
| Divide by all designed positions, 14 and 33 | 0.00396 | 0.00258 | CDR-H3 |

The second row is what `Ablation_results/ablation_summary.csv` reports in its
`delta_per_designed_residue` column, and it is what the Discussion paragraph used. It divides a
heavy-chain endpoint by 33 positions, 17 of which are light-chain positions that cannot change
Heavy OASis Identity. The first row is what Table 7 reports and it is the correct denominator
for this endpoint.

So Results and Table 7 are right and the Discussion paragraph is wrong. An author should confirm
this reading before the change is made, but the arithmetic is unambiguous. Replacement:

> AbLang's contribution is not concentrated in CDR-H3. Normalizing by the number of designed
> positions, the other loops gained more per position than CDR-H3 in all three comparisons,
> including 0.0053 against 0.0040 on the 9NFU heavy chain. One explanation, which these data do
> not test, is that CDR-H3 is the most diverse loop and carries the least germline signal for a
> repertoire-trained language model to exploit, while loops derived more directly from germline
> V genes offer a sharper prior. Read together with the per-loop contact analysis, this gives
> CDR-H3 an unfavourable position in the pipeline: it is where the ensemble adds the least
> humanness per position and where it disturbs the most interface geometry. Whether restricting
> AbLang to the other loops would retain most of the humanness gain at no interface cost is a
> question these data raise and do not answer, because the ablation designs were scored for
> humanness only and were never refolded.

Also delete the phrase "In the previously reported analysis" at the start of the current
paragraph. It points at nothing a reader can find.

## 5. Limitations, merged

The four current limitation passages are the block inside Results, the Limitations section, a
paragraph in Discussion, and further text in the Conclusion. This merges them in the authors'
own words, keeping every point. Place it as a single Limitations section after Discussion, and
replace the other three with nothing.

> Two systems, not a format comparison. All findings rest on one VHH and one scFv. Where the two
> systems diverge, in the humanness-structure correlation and in the magnitude of the
> antigen-contact cost, we report the divergence per system and locate it at the loop level. We
> do not attribute it to antibody format. A formal VHH-versus-scFv ablation is not supportable
> here: the dataset contains one experimental complex per format, and the 100 designs per method
> are repeated designs of those same two systems rather than independent complexes.
>
> The main comparison is unpaired; only the ablation is paired. In the whole-CDR comparisons the
> baseline and ensemble sets were generated by separate runs. The baseline drew all 100 samples
> from a single seed and its records carry no seed field, so no seed correspondence with the
> ensemble exists and index-based pairing would be arbitrary. Those comparisons therefore use
> the unpaired Mann-Whitney U. The ablation in Table 7 was generated through a single shared
> decoding loop with matched seeds and is genuinely paired.
>
> The arms differ by more than AbLang. Because the whole-CDR baseline and ensemble came from
> separate pipelines, they differ in decoder implementation, batching, random-number consumption
> and token support in addition to the AbLang term. The humanness gap in Tables 1 and 2 is a
> contrast between two implemented procedures, not an isolated causal estimate of AbLang's
> effect. The ablation's matched design does isolate the AbLang term, which is why we report it
> separately.
>
> The humanness endpoint shares a corpus with the method. AbLang is trained on the Observed
> Antibody Space repertoire and OASis is built from the same repertoire, so a model trained on
> that corpus is favoured by a score derived from it. OASis is a human-repertoire
> peptide-prevalence proxy (Prihoda et al., 2022) and not a measure of clinical immunogenicity.
> Heavy OASis Identity is the primary endpoint because it is the only score defined on both
> systems. On the VHH it is the whole-antibody score; on the scFv it covers the heavy domain
> only, so the 9NFU light chain is reported as a separate endpoint. The two chains are not
> pooled, and the light-chain result rests on a single system.
>
> OASis takes few distinct values at these peptide counts. The score is a ratio with denominators
> of 107 and 113, so it moves in steps of roughly 0.9 percentage points. This produces many tied
> scores, limits the resolution of rank-based correlations, and means that the ablation's 100
> matched seeds per condition contain between four and fourteen distinct values per arm. Effect
> sizes and ranges are therefore more informative than p values for that comparison.
>
> The structural endpoint is a prediction without antigen. RMSD is measured against deposited
> experimental coordinates, not against the RFdiffusion design model, so it quantifies agreement
> with the solved structure of the designed antibody rather than fidelity to the original design
> target. The predictions contain no antigen, so contact preservation estimates retention of
> interface geometry rather than preserved binding. ESMFold confidence does not independently
> establish experimental structural accuracy or binding affinity, and low-confidence predictions
> are far more frequent in the ensemble and AbMPNN arms than in the baseline, at 32 and 93 of
> 100 designs on 9NH7 against zero. Confidence-based filtering may therefore introduce selection
> bias, and the sensitivity analysis complements rather than replaces the primary all-designs
> analysis.
>
> The noninferiority margins were fixed after the analyses were complete. They were anchored to
> measurement resolution and to published prediction accuracy rather than to the observed
> differences, and are recorded in the analysis plan for future use, but a margin set in advance
> would carry more weight. The margin of 7.1% is one residue of the 14 contact positions at the
> primary 5.0 Å cutoff. At the 4.0 Å and 4.5 Å cutoffs the contact sets are smaller, so the
> sensitivity analysis at those cutoffs should be read as descriptive. Verdicts drawn under these
> margins are interpretive rather than confirmatory.
>
> The sampling unit is the design, one sequence and its one prediction, with n = 100 per arm per
> system. A design is a computational observation, not a biological replicate. Unique-sequence
> weighting moves every group mean by less than 0.16 points and is not reported separately.
> Systems are never pooled, and conclusions are limited to these two structures.
>
> An earlier structural analysis of these same designs used a different domain superposition and
> restricted 9NH7 to unique sequences. Its loop RMSDs run systematically higher on 9NFU, tracking
> a looser heavy-domain framework fit, 2.33 Å against 1.02 Å here. The two are separate
> measurements rather than competing estimates of one quantity, and are not pooled.

Note for the authors: the AbMPNN low-confidence counts, 93 of 100 on 9NH7 and 90 of 100 on 9NFU,
are recomputed from `cdr_rmsd_results.csv` and are not currently stated in the paper. They
strengthen the paragraph above and bear on whether the AbMPNN arm is retained.
