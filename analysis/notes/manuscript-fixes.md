# UIRJ Round 1 edit pack

Exact replacement text for the fixes that need no scientific judgement. Line numbers point into
a plain-text export of the manuscript. Nothing has been applied anywhere.

The reference list is done and lives in `references.md`: 60 entries, 50 fully verified,
10 tagged NEEDS VERIFICATION. The AbNatiV citation gap and the del Alamo version question are
recorded there.

---

## E1. Abstract, statistical test (L33-35)

The abstract names the wrong test for the main comparison. The two statements cannot both be right.

REPLACE:
> ...and conserved more of the original contact residue identities.Ablations compared CDRH3
> with the other loops, and nanobody with scFv format. We compared methods with paired
> Wilcoxon signed-rank tests, corrected for multiple comparisons

WITH:
> ...and conserved more of the original contact residue identities. Ablations compared CDRH3
> with the other loops, and nanobody with scFv format. We compared the main arms with two-sided
> Mann-Whitney U tests, Benjamini-Hochberg corrected across each table's family; the loop-group
> ablation used paired Wilcoxon signed-rank tests over matched seeds.

Evidence: Methods L382-387 state the main comparison is unpaired Mann-Whitney U, because the
baseline and ensemble sets were generated independently and carry no seed correspondence. The
Limitations block at L1007-1012 says the same. Only Table 7 is paired. The abstract also runs
"identities.Ablations" together with no space and ends with no full stop.

## E2. Abstract, framework versus loop RMSD (L26-29)

The current sentence is wrong in three separate ways, not just garbled.

REPLACE:
> Furthermore, we refolded every sequence with ESMFold and measured CDR loop RMSD against the
> original design, noting larger mean framework RMSD values for all 9NFU loops and 9NH7 loops
> with the ensemble model.

WITH:
> Furthermore, we refolded every sequence with ESMFold and measured CDR-loop RMSD against the
> deposited experimental coordinates. Framework RMSD was essentially unchanged between the arms,
> while the CDR loops deviated further under the ensemble, most strongly for 9NH7 CDR-H3 (median
> 0.896 to 2.275 Å).

Three errors in the original, all checkable against Table 3 (L675-708) and Table 4 (L712+):

| Claim in abstract | What the tables show |
|---|---|
| "against the original design" | Table 3 caption: measured against deposited experimental coordinates. Limitations L1128 says explicitly it is not against the RFdiffusion design model. |
| "larger mean framework RMSD" | 9NH7 framework 1.452 baseline vs 1.430 ensemble, so slightly lower. 9NFU VH 1.009 vs 1.019, VL 1.506 vs 1.521. Unchanged, not larger. |
| "all 9NFU loops" | 9NFU H1 improves under the ensemble, Hodges-Lehmann shift −0.171 Å, q = 1.11e-26. L1 is flat. So not all loops. |

## E3. Table 7, duplicate row (L963-970)

The "9NFU CDRH3" row appears twice with identical values in every column. Delete the second one.

This is safe to delete rather than a number that needs checking: the caption (L940-945) says
q values are adjusted "across the five tested conditions in this table", and after the duplicate
is removed there are exactly five tested conditions plus the untested light-chain negative
control. The duplicate is a paste error.

While the table is open, the headers are broken across lines ("Positio / ns", "En / se / m / ble",
"Se / ed / +/-"). Rebuild as one header row:
Structure | Loop group | Positions designed | Baseline | Ensemble | Mean Δ | SD Δ | Δ per designed heavy position | Seeds +/- | W | p | q

## E4. Merge the four Limitations passages

Limitations currently appears in four places:
- a block inside Results, L991-1042, immediately after Table 7
- the Limitations section proper, L1141-1156
- a limitations paragraph in Discussion, L1121-1130
- more in the Conclusion, L1232-1237

The Results-embedded block is the strongest of the four. It is the one that discloses the unpaired
main comparison, the two-system limit, the margins being fixed after the analysis, and the ties in
OASis. Move that block whole into the Limitations section, merge the existing section text into it,
and replace the Discussion and Conclusion repeats with a pointer.

Keep the authors' wording. Where that block goes is an author call, but it should not sit in the
middle of Results.

## E5. Cut lab-notebook text from Methods

Three passages are audit trail rather than manuscript content, and they cost space that an
IEEE page limit will not forgive:

- L206-210, the stale `Parameters_for_replication/` manifest note.
- L312-321, the parallel RMSD analysis and "not accompanied by a recorded pinned-revision
  recomputation".
- L451-462, the Software paragraph's "a separate Windows environment of the same name carries
  AbLang but not BioPhi" and "that environment no longer exists, so manifest values are reported
  as recorded".

Replace with one reproducibility sentence, e.g.:
> Weights were verified by checksum and all run manifests, per-design output tables and analysis
> code are released with the repository.

Move the detail to the repo README or a supplement.

## E6. Template leftovers

- L81: "Related Works: (cite 5-30 papers)" -> "Related Work"
- L175: "Methods: (closer to 1 page) (draft to refine soon)" -> "Methods"

## E7. Units

Use Å throughout. Currently mixed:
- L675, Table 3 caption: "RMSD (A)" -> "RMSD (Å)"
- L555, Table 2 header: "(A)" next to "Median (B)"
- L31, abstract: "3 angstrom and 2 angstrom" -> "3 Å and 2 Å"

## E8. Typos, one pass

| Line | Current | Fix |
|---|---|---|
| 70 | Bennet et al. | Bennett et al. |
| 116 | CRDs- and its the exact limitation | CDRs -- and it's the exact limitation |
| 79 | recovery- in order | recovery -- in order |
| 108 | ProteinMPN | ProteinMPNN |
| 115 | Alamo et al. | del Alamo et al. |
| 121 | assemblies.Ingraham | assemblies. Ingraham |
| 357 | can be read exactly zero | can read as exactly zero |
| 438 | antibodies,the | antibodies, the |
| 443-444 | unfavorable / unfavourable mixed | pick one spelling |
| 848 | baselines 47.57% | baseline's 47.57% |
| 867 | those structures figures | (unclear, authors to reword) |
| 875 | Benjamin-Hochberg | Benjamini-Hochberg |
| 875 | per-specified | prespecified |
| 1028 | publish prediction accuracy | published prediction accuracy |
| 1100 | contact residues retraining their reference positions | retaining |

Note L115: "del Alamo" is the surname, so the in-text form is "del Alamo et al." and it
alphabetizes under D. This matters for the reference list too.

---

## Needs an author, not me

**A1. The per-residue ablation claim contradicts itself.**
Discussion L1090-1098 says that for 9NFU, CDRH3-only redesign produced a greater improvement per
redesigned residue. Results L923-930 says the other loops gained more per position in all three
comparisons, including 1.3-fold on the 9NFU heavy chain, +0.0053 against +0.0040. Table 7's
"Δ per designed heavy position" column supports Results: 9NFU CDRH3 +0.00396 against 9NFU other
loops +0.00532. Discussion also opens with "In the previously reported analysis", which reads
like a stale pointer. Whoever ran the ablation should say which definition was intended; the
table and Results agree with each other, so the likely fix is to correct Discussion.

**A2. AbNatiV has no Methods and no Results.**
Discussion L1078-1088 reports 10 paired designs per domain, all 30 paired domain comparisons
favouring the AbLang pipeline, adjusted p = 0.005859. Nothing in Methods or Results describes how
this was run. If this is meant to serve as an independent humanness scorer
outside the OAS repertoire, it needs a Methods paragraph and a Results entry, and AbNatiV needs
citing. If it is not, it should come out.

**A3. The AbMPNN arm.**
L233-235 still says no checkpoint file, hash or run manifest. A provenance recovery pass found the notebook,
FASTAs, 9NFU configs, historical checkpoint MD5 and git commit, but the checkpoint
binary and 9NH7 configs are still missing. She asked whether that is enough to retain the arm.
Decision needed:
keep the arm, or drop the claims that depend on it.

**A3b. New number relevant to the AbMPNN decision.**
Recomputing the low-confidence counts from `cdr_rmsd_results.csv` gives, for CDR-H3 mean pLDDT
below 70:

| Arm | 9NH7 | 9NFU |
|---|---|---|
| ProteinMPNN baseline | 0/100 | 0/100 |
| Ensemble | 32/100 | 18/100 |
| AbMPNN | 93/100 | 90/100 |

The 32 and 18 match the values stated in the paper. The AbMPNN figures are not
in the paper. Limitations currently says only that low-confidence predictions are frequent "in
the ensemble and AbMPNN arms", without the numbers. Nine in ten AbMPNN designs failing the
confidence threshold is a stronger argument for how that arm should be described than the missing
checkpoint is, and it is worth putting in the text whichever way the provenance question lands.

**A4. Conclusion contradicts itself on where the gain sits.**
L1209-1210 says there is no evidence AbLang's contribution is concentrated in a particular loop
type. L1224-1226 says it is concentrated outside CDRH3 in the nanobody. Same section. Related to
A1 and should be settled with it.

---

## Blocked on inputs

**Figures, drafted.** All figures are built and sit in `analysis/figures/` with captions and the
scripts that make them. Every plotted quantity was re-derived from the raw data and matches Tables 1, 3 and 6
exactly. See `analysis/figures/README.md`.

What still needs a decision is which figures go in and in what order. Leading with the contact result rather than with humanness is worth considering.

**Venue.** The target venue is not yet fixed. A two-column template means
a two-column template with a hard page limit, against a current 26-page Google Doc. Template,
page limit, citation style and anonymity rules all hang on this, and so does how much of E5 and
E4 has to be cut rather than merely moved.
