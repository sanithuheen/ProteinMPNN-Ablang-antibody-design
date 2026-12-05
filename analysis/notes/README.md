# Review notes

Working notes produced while building the figures in `analysis/figures`. They are here so the
manuscript discussion has something concrete to refer to.

Status, so nothing here is mistaken for a decision: everything in this folder is a proposal or a
finding, not an agreed change. No manuscript text has been edited on the basis of any of it.
Framing, which claims to lead with, and which figures go where are decisions for the authors.

| File | What it is |
| --- | --- |
| `references.md` | The reference list the manuscript is missing, 60 entries. 50 verified against publisher records. 10 tagged NEEDS VERIFICATION, usually a missing page range or an unresolved preprint-versus-journal version. Do not submit those ten as they stand. |
| `statistics-review.md` | Findings from re-deriving the published tables out of the raw per-design data. The headline results reproduce exactly. Two statistical presentations do not hold up as written. The cutoff sensitivity analysis is correct, including the identical test statistic that looked like a copy-paste error. |
| `proposed-framing.md` | An argument that the paper should lead with the per-loop interface mechanism rather than the humanness number, with what is demonstrated separated from what is only proposed. |
| `proposed-text.md` | Draft replacement text: abstract, a new Results subsection for the per-loop analysis, Table 7 rebuilt, a corrected Discussion paragraph, and the limitations passages merged into one section. |
| `manuscript-fixes.md` | The smaller corrections that need no scientific judgement, with exact replacement wording. |

## The short version

Three things reproduce exactly from the raw data: the humanness gain, the CDR-loop RMSD tables,
and the antigen-contact results.

One new analysis, in `analysis/scripts/mechanism.py`: resolving antigen contacts by CDR loop
shows that on 9NH7, 96% of the contacts lost under the ensemble are in CDR-H3, which carries 10
of the 14 contact residues, while CDR-H1 is unchanged. On 9NFU no loop degrades. The two systems
differ in how much accurate CDR-H3 geometry the baseline had to lose, 0.95 Å displacement against
3.01 Å.

One thing to fix before submission. Table 7's p values treat 100 matched seeds as 100
independent observations when the underlying scores take four to fourteen distinct values and the
two arms never overlap, so the separation is real but the stated precision is not.

Two questions resolved. The 9NFU contact sensitivity returns an identical test statistic at all
three cutoffs because the contacts added when the cutoff widens are preserved in every design of
both arms, which leaves every rank and every tie untouched. No re-run is needed, and the same
check explains why 9NH7's statistic does move. And the Discussion and Results disagreement about per-residue gain is a
denominator mismatch, and Table 7 uses the correct denominator. Details in
`statistics-review.md`.
