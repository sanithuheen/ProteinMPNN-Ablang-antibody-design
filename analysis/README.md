# Paper figures and verification scripts

Figures for the manuscript, plus the scripts that generate them and the checks that were run
before plotting. Everything reads from the per-design tables already in this repository. No new
designs, predictions or scores were produced.

## Running

    python3 -I scripts/verify.py        <data_dir>
    python3 -I scripts/extract_9nfu.py  <data_dir>
    python3 -I scripts/figs.py          <data_dir> figures/
    python3 -I scripts/fig_mechanism.py <data_dir> figures/

`<data_dir>` is a directory holding the CSV and XLSX files listed below. `extract_9nfu.py` must
run before `figs.py`, because it writes the per-chain 9NFU table the humanness figure needs.

Requires pandas, numpy, matplotlib and openpyxl.

## Inputs

| File | Used for |
|---|---|
| `Oasis_compute/output/oasis_{proteinmpnn,ensemble,abmpnn}_summary.csv` | 9NH7 per-design OASis |
| `Oasis_compute/output/oasis_output_*/9NFU_*_oasis.xlsx`, Overview sheet | 9NFU per-design heavy and light OASis |
| `Oasis_compute/output/oasis_sabdab_natural_summary.csv` | natural-antibody reference line |
| `RSMD_RESULTS/cdr_rmsd_results.csv` | CDR-loop RMSD and low-confidence flags |
| `contact_analysis/contact_analysis/contact_per_design.csv` | per-design contact preservation |
| `contact_analysis/contact_analysis/contact_rows.csv` | per-contact-residue rows, for the per-loop figure |
| `contact_analysis/contact_analysis/contact_statistics.csv` | q values |
| `Ablation_results/*.csv` | ablation checks |

## Verification run before plotting

`verify.py` recomputes the published table values from the raw per-design data. All of the
following reproduce exactly:

- Table 3 CDR-loop RMSD, mean, SD and median, both systems and all arms.
- Framework RMSD per domain.
- Low-confidence CDR-H3 counts: 32/100 and 18/100 for the ensemble, 0 for the baseline, and
  93/100 and 90/100 for AbMPNN.
- All nine Table 1 OASis cells, to four decimal places.
- Table 6 contact preservation: 86.71 to 62.29 on 9NH7, 78.29 to 79.50 on 9NFU.

## One trap worth recording

The three `oasis_*_summary.csv` files give a whole-molecule score for 9NFU: ProteinMPNN 0.6452,
ensemble 0.8335, AbMPNN 0.7074. Those are not the per-chain endpoints reported in Table 1. The
heavy and light values come from the `Heavy OASis Identity` and `Light OASis Identity` columns
of the BioPhi workbook Overview sheets, which is what `extract_9nfu.py` reads. Plotting the
summary CSVs for 9NFU produces a figure that disagrees with Table 1. For 9NH7 the summary CSV is
correct, because a VHH is a single chain.

## Figures

- `fig1_mechanism` -- antigen-contact preservation, aggregate and resolved by CDR loop. On 9NH7,
  96% of the contacts lost under the ensemble are in CDR-H3, which carries 10 of the 14 contact
  residues. On 9NFU no loop degrades.
- `fig1_humanness` -- OASis identity by method, per system and chain, against the SAbDab natural
  median.
- `fig2_rmsd` -- CDR-loop RMSD by loop, with low-confidence folds marked.
- `fig3_contacts` -- aggregate contact preservation against the noninferiority margin. Superseded
  by the top row of `fig1_mechanism` if that figure is adopted.

PNG at 400 dpi for the document, PDF for a LaTeX build.
