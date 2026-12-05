# UIRJ: testing the claims before a reviewer does

Read-only analysis of the per-design tables in this repository. Scripts are in
`analysis/scripts/`. Every number below is reproducible from those files.

The three headline results hold up. Two statistical presentations do not. A third item, an
identical test statistic across the three contact cutoffs, looked wrong and turns out to be
correct; section 3 shows why. Taking these in order of how badly they would hurt at review.

---

## 1. Table 7's p-values are not interpretable as written. High risk.

The paper reports the loop-group ablation as a paired Wilcoxon test over 100 matched seeds per
condition, giving W = 0, rank-biserial +1.00 and p values down to 8.47e-19. It already carries a
caution that perfect separation "is more consistent with a deterministic offset than with a
stochastic biological effect". That caution is correct, and the data show why it is correct.

Across 100 seeds, here is how many **distinct** OASis values actually occur:

| Condition | distinct baseline values | distinct ensemble values | baseline range | ensemble range |
|---|---|---|---|---|
| 9NH7 CDR-H3 | 4 | 4 | 0.5701 to 0.5981 | 0.6262 to 0.6542 |
| 9NH7 other loops | 5 | 7 | 0.5888 to 0.6262 | 0.7196 to 0.7757 |
| 9NFU CDR-H3 | 5 | 6 | 0.6460 to 0.6814 | 0.6903 to 0.7345 |
| 9NFU other loops | 5 | 14 | 0.6549 to 0.6903 | 0.7080 to 0.8319 |

In every condition the two ranges **do not overlap at all**. The lowest ensemble value exceeds
the highest baseline value. W = 0 and r = +1.00 are therefore arithmetic restatements of
non-overlapping ranges, not independent evidence from 400 comparisons.

The p-values treat 100 pairs as 100 independent observations when the underlying data take four
to fourteen distinct values. One single delta value accounts for 33% to 46% of the pairs in each
condition. The effective sample size is closer to the number of distinct designs than to 100,
so a p of 1e-18 overstates the evidence by a wide margin.

There is also a measurement-granularity reason for the discreteness. OASis identity is a ratio
of human peptides to total peptides, and the denominators here are 107 for 9NH7 and 113 for
9NFU. So the score can only move in steps of about 0.9 percentage points. Every reported delta
is a small whole number of those steps.

**None of this makes the effect false.** The ensemble genuinely scores higher in every single
pair, and the separation is clean. The problem is only the claim of precision.

Suggested fix, which needs an author to approve: keep Table 7, keep the effect sizes and the
seed counts, add the distinct-value counts and the non-overlapping ranges as the evidence, and
either drop the p and q columns or replace them with a sentence saying the arms separate
completely so a significance test adds nothing. That is a stronger result honestly stated than a
p of 1e-18 a reviewer will not believe.

## 2. The same thing will happen to the matched whole-CDR rerun. Plan for it now.

The four pending FASTA files are the whole-CDR matched comparison: baseline and ensemble for both
systems through one shared decode loop. When BioPhi returns the scores, expect the same pattern,
non-overlapping ranges and a vanishing p. Decide the reporting convention before the numbers
arrive, rather than reporting another 1e-18.

That rerun is one BioPhi scoring run from done.

## 3. The contact-cutoff sensitivity is correct. The identical statistic is arithmetic, not a copy.

The contact cutoff sensitivity analysis covers 4.0, 4.5 and 5.0 Å.
For 9NFU preservation, the test statistic is identical at all three cutoffs:

| Cutoff | contact residues | baseline % | ensemble % | U | p |
|---|---|---|---|---|---|
| 4.0 Å | 11 | 72.36 | 73.91 | 4148.0 | 2.129734e-02 |
| 4.5 Å | 12 | 74.67 | 76.08 | 4148.0 | 2.129734e-02 |
| 5.0 Å | 14 | 78.29 | 79.50 | 4148.0 | 2.129734e-02 |

We flagged this as possibly uncomputed and then checked it. It is correct, and no re-run is
needed. The residues that enter the 9NFU contact set when the cutoff widens are preserved at
3 Å in every one of the 200 designs, in both arms. Adding the same constant to every design's
numerator while the denominator grows is a strictly monotone transform of each design's rate, so
every rank and every tie survives unchanged, and so do U and the tie-corrected p.

The arithmetic confirms it in all four cells. Predicting each wider-cutoff mean from the narrower
one under that assumption, as `cutoff_sensitivity_check.py` does:

| Step | added residues | arm | predicted | observed |
|---|---|---|---|---|
| 4.0 → 4.5 Å | 1 | baseline | 74.66% | 74.67% |
| 4.0 → 4.5 Å | 1 | ensemble | 76.08% | 76.08% |
| 4.5 → 5.0 Å | 2 | baseline | 78.29% | 78.29% |
| 4.5 → 5.0 Å | 2 | ensemble | 79.50% | 79.50% |

The same check explains why 9NH7 behaves differently, which is the useful half of this result.
There the added residues are not preserved everywhere: at 4.0 → 4.5 Å the baseline arm matches
the prediction exactly (89.00% predicted, 89.00% observed) while the ensemble arm falls 13.67
points short of it, and at 4.5 → 5.0 Å both arms fall short. The added 9NH7 contacts are
differentially preserved between the arms, the ranks change, and U moves (6733, 7822, 7897).
That contrast is worth one sentence in the paper, because the stable 9NFU statistic and the
moving 9NH7 statistic have the same cause.

This does not license a claim that the 9NFU result is robust in any deeper sense. The unchanged
p reflects that widening the cutoff on 9NFU adds no information, not that the effect was tested
three times and held.

## 4. The noninferiority verdicts are sound, with one caveat about the margin.

Recomputed from `contact_noninferiority.csv`, and these are internally consistent:

| System | Endpoint | Baseline | Ensemble | Difference | 95% CI | Verdict |
|---|---|---|---|---|---|---|
| 9NH7 | preserved 3 Å | 86.71 | 62.29 | -24.43 | -29.07 to -19.93 | inferior |
| 9NH7 | preserved 2 Å | 73.86 | 46.50 | -27.36 | -31.57 to -22.86 | inferior |
| 9NH7 | identity conserved | 8.14 | 9.36 | +1.21 | +0.07 to +2.36 | equivalent |
| 9NFU | preserved 3 Å | 78.29 | 79.50 | +1.21 | -0.64 to +2.93 | equivalent |
| 9NFU | preserved 2 Å | 57.64 | 76.43 | +18.79 | +17.57 to +19.86 | superior |
| 9NFU | identity conserved | 47.57 | 65.43 | +17.86 | +15.86 to +19.86 | superior |

The caveat: the margin Δ = 7.1% is defined as one residue out of fourteen contact positions.
That is true at the 5.0 Å cutoff. At 4.0 Å, 9NH7 has only **five** contact residues, where one
residue is 20%. The sensitivity analysis applies the fixed 7.1% at every cutoff. Either re-derive
the margin per cutoff, or state that the margin is defined at the primary 5.0 Å cutoff and the
other cutoffs are descriptive only. The second is one sentence and is probably what was meant.

## 5. The humanness-structure correlation is weak evidence. Soften the wording.

| System | Arm | distinct OASis values in 100 designs | Spearman rho | permutation p |
|---|---|---|---|---|
| 9NH7 | baseline | 6 | +0.19 | 0.058 |
| 9NH7 | ensemble | 10 | +0.23 | 0.022 |
| 9NFU | baseline | 7 | +0.00 | 0.996 |
| 9NFU | ensemble | 21 | -0.27 | 0.007 |

The two significant correlations point in **opposite directions**, on a variable that takes six
to twenty-one distinct values across a hundred designs. The paper already notes the ties problem
in Limitations. Calling this "system-dependent" is defensible, but it should not be leaned on,
and it should not be described as a relationship between humanness and structural accuracy
without the tie caveat right next to it.

## 6. The Discussion contradiction is a denominator mismatch, and Results is right

The paper's Discussion and Results disagree about whether CDR-H3 or the other loops gain more
humanness per redesigned residue on 9NFU. Both numbers are correct arithmetic on the same
deltas, divided by different denominators.

| Normalization | 9NFU CDR-H3 | 9NFU other loops |
|---|---|---|
| By designed heavy positions, 14 and 16 | 0.00396 | 0.00532 |
| By all designed positions, 14 and 33 | 0.00396 | 0.00258 |

`ablation_summary.csv` reports the second row in its `delta_per_designed_residue` column, and
the Discussion used it. That column divides a Heavy OASis Identity delta by 33 positions, 17 of
which are light-chain positions that cannot affect the heavy endpoint. Table 7 uses the first
row, which is the right denominator.

Results and Table 7 are correct. The Discussion paragraph needs the fix in `prose-pack.md`
section 4. An author should confirm the reading before the change is made.

## 7. What does hold up, and should be said with confidence

- Every number in Tables 1, 3 and 6 reproduces exactly from the per-design files.
- The humanness gain is large, consistent and lands above the natural SAbDab median on two of
  three endpoints. That is the paper's strongest result and it is not in doubt.
- The contact trade-off is real and genuinely system-dependent: clearly inferior on the VHH,
  equivalent or better on the scFv, and that pattern survives at all three cutoffs for 9NH7.
- The low-confidence-fold asymmetry is real, and bigger than the paper says. AbMPNN is at 93/100
  on 9NH7 and 90/100 on 9NFU, against 32 and 18 for the ensemble and zero for the baseline.
