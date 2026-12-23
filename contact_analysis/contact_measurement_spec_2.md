# Antigen-contact measurement — specification

Written before the code, so the rebuild could be checked against a stated
method rather than drifting into a slightly different one. Everything here is
taken from the Methods section of the manuscript; where the manuscript is
silent, the choice is marked **[decision]** and given a reason.

Implemented by `compute_contacts.py`. Parameters are recorded per run in
`contact_analysis/run_manifest.json`.

## Why this document exists

The original contact analysis had no spec. Its measurement code was never
archived (provenance gap 2), and its 9NFU rows depended on a residue-mapping
table that was never archived (gap 3). Without a written method there was
nothing to check the code against, which is how a wrong domain split survived
unnoticed.

## Inputs

| Structure | Reference file | Antibody chain | Antigen chains |
|---|---|---|---|
| 9NH7 | `9NH7_EBH.pdb` | E (VHH) | B (HA1), H (HA2) |
| 9NFU | `9NFU.pdb` | C (scFv) | A (TcdB) |

9NH7 must be the E/B/H extraction, not the raw 25-chain deposit: the raw entry
holds several copies of the binding unit, and an antigen search over all chains
would cross between them. **[decision]** Verified not to matter in practice —
running against the raw deposit with every non-E chain as antigen gives the same
contact set — but the extraction is the correct input in principle.

Predictions: the 100 ESMFold structures per arm per structure, baseline and
ensemble only. AbMPNN is excluded because it was never part of the contact
analysis.

## CDR loop definition

Loops are located by **searching for their amino-acid sequence** in the
reference chain, not by residue index. This matches `compute_RSMD.py` and the
manuscript's statement that for structural analysis the loops were located by
sequence rather than index. The motif table is shared between the two scripts.

Sequence-motif location is deliberate project convention, not the fault behind
gap 3. The actual fault was the domain split, below.

## Contact set (Stage A)

A CDR residue is an antigen contact when **any of its atoms lies within 5.0 Å
of any antigen atom**. Detection uses Biopython's `NeighborSearch`.

- The 5.0 Å cutoff is a pipeline parameter chosen for this analysis. It is
  **not** the contact definition used by Bennett et al. (2025); results are
  conditional on it. Step 9 reports a sensitivity sweep at 4.0 and 4.5 Å.
- Hydrogens are excluded. **[decision]** The deposited cryo-EM models carry
  none, so including predicted hydrogens would shift distances between
  reference and prediction asymmetrically.
- Waters are never contacts.
- Alternate conformers other than A are excluded, matching `load_chain`.
- HETATM antigen groups (glycans, ions) are excluded by default
  (`ANTIGEN_INCLUDE_HETATM = False`). **[decision]** Switchable, and verified
  to change neither contact set.
- Only CDR positions are considered. Framework contacts are out of scope.

### Acceptance checks

Stage A must satisfy all three before Stage B runs:

1. the contact count matches `EXPECTED_CONTACT_COUNT`;
2. loops expected to make no contact make none (9NFU L3, 9NH7 H2);
3. every contact falls inside the Table M1 designed set — 31 positions for
   9NH7, 47 for 9NFU.

A contact outside the designed set would mean the contact analysis and the
sequence design disagree about where the loops are.

Expected counts are **14 for 9NH7 and 14 for 9NFU**, not the 15 and 14 the
manuscript currently reports. No single cutoff produces the published pair; see
the findings log.

## Superposition (Stage B)

For each prediction:

1. Map predicted residues onto reference residues **by sequence**, by global
   Needleman–Wunsch alignment where lengths differ. Same function as
   `compute_RSMD.py`.
2. Superimpose on **framework backbone atoms only** (N, Cα, C), with CDR
   positions excluded from the fit, by the Kabsch algorithm.
3. Fit **one immunoglobulin domain at a time**. 9NFU splits at author residue
   130: VH below, VL at and above. 9NH7 is a single domain.

Per-domain fitting is the correction at the heart of gap 3. The original
pipeline used a sequential heavy/light split, which threw light-chain residues
onto the wrong domain and produced a 5.37 Å framework fit where the RMSD
pipeline gets about 1.0 Å. Fitting per domain also means the contact and RMSD
analyses finally rest on the same geometry.

Fits are skipped if a domain has fewer than 20 mapped framework residues.
Quality flags are recorded and nothing is excluded: framework RMSD above 3.0 Å
(outlier) or 1.5 Å (warn), and framework identity below 0.98.

## Measures

**Geometric preservation.** The Cα displacement of each contact residue from
its position in the deposited complex, after the framework-anchored fit. Scored
as preserved below **3.0 Å** (primary) and **2.0 Å** (secondary). Because the
predictions contain no antigen, this estimates retention of interface geometry,
not preserved binding.

**Sequence conservation.** The fraction of contact positions where the designed
residue is the same amino acid as the reference.

## Output

One row per contact residue per design: structure, method, design id, residue
number, insertion code, loop, domain, reference and designed amino acid, Cα
displacement, preserved at 2 Å and 3 Å, identity conserved, residue pLDDT, and
**the framework RMSD of that design's own fit**.

The framework-RMSD column is the early-warning check. It should sit near
1.0–1.5 Å, matching Table 3. A 9NFU value near 5 Å means the domain split is
wrong again and nothing downstream can be trusted. **[decision]** The original
pipeline carried no such column, which is why its broken fit went unnoticed.

Also written: one row per design, carrying that design's preservation and
conservation rates. This is the unit of analysis for the statistics.

## Statistics (step 7)

Two-sided Mann-Whitney U, per structure, never pooled, n = 100 designs per arm,
on the 3 Å preservation rate and the sequence-conservation rate — four tests.

U is computed with the **baseline first**. The test and the p-value do not
depend on argument order but the sign of U and of every derived effect size
does; the manuscript states this convention and the saved statistics follow it.

These four tests are reported with **uncorrected** p-values, as the manuscript
states for this family. Benjamini–Hochberg q values are printed for reference
only.

The rates are fractions of 14 contact residues, so ties are heavy. The primary
p-value is a 100,000-permutation test over U, with the tie-corrected asymptotic
value beside it — the same handling as the humanness comparisons. Effect sizes:
Hodges–Lehmann shift with a 95% percentile bootstrap interval from 10,000
resamples, the rank-biserial correlation, and the common-language effect size.

At this number of contact positions the Hodges–Lehmann shift can read exactly
zero while the rank-based measures show a clear effect. Read direction from the
rank-biserial correlation and CLES on the conservation tests.