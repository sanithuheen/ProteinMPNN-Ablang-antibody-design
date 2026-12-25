# Matched decode-loop OASis comparison

Jacob's four matched FASTA files, scored with BioPhi 1.0.9 OASis on 5 Dec 2026. This is the run
that closes the second main-conference blocker: whether the humanness gain survives when both
arms go through one shared decode loop, rather than the two different loops used for Table 1.

## Result: the gain survives, slightly larger

| Structure | Chain | Published, unmatched | Matched decode loop | Change in the gain |
|---|---|---|---|---|
| 9NH7 | Heavy | 0.5979 to 0.8193, +22.14 pts | 0.5844 to 0.8167, +23.23 pts | +1.09 pts |
| 9NFU | Heavy | 0.6528 to 0.8531, +20.03 pts | 0.6573 to 0.8619, +20.46 pts | +0.43 pts |
| 9NFU | Light | 0.6362 to 0.8104, +17.42 pts | 0.6329 to 0.8135, +18.06 pts | +0.64 pts |

All three gains reproduce within 1.1 points, and all three are slightly larger under matched
decoding. The decode-loop difference does not explain the humanness result.

## Per-chain detail

Means over 100 designs per arm. `matched_oasis_perchain.csv` holds the per-design values.

| Structure | Chain | Arm | Mean | Median | Range | Distinct values |
|---|---|---|---|---|---|---|
| 9NFU | Heavy | baseline | 0.6573 | 0.6549 | 0.6372 to 0.6903 | 7 |
| 9NFU | Heavy | ensemble | 0.8619 | 0.8584 | 0.7699 to 0.9646 | 21 |
| 9NFU | Light | baseline | 0.6329 | 0.6302 | 0.6250 to 0.6771 | 6 |
| 9NFU | Light | ensemble | 0.8135 | 0.8125 | 0.7604 to 0.8646 | 11 |
| 9NH7 | Heavy | baseline | 0.5844 | 0.5794 | 0.5421 to 0.6168 | 8 |
| 9NH7 | Heavy | ensemble | 0.8167 | 0.8131 | 0.7570 to 0.8972 | 12 |

Hodges-Lehmann shifts, ensemble minus baseline: 9NFU heavy +20.35 points, 9NFU light +17.71
points, 9NH7 heavy +23.36 points. The arms do not overlap on any of the three, so the
rank-biserial correlation is +1.000 in each case.

Report the separation and the shift, not the p value. Each OASis identity is a count of human
9-mers over a fixed denominator, so the measure is quantised: the baseline arms take six to eight
distinct values across 100 designs. When two arms do not overlap at all, U is at its extreme by
construction and p restates the separation rather than testing it. The p values here are of order
1e-34 and should not be quoted. This is the same reporting problem as Table 7, and the same fix.

## The environment reproduces the published numbers exactly

The run was built here rather than on the machine that produced Table 1, so it was checked
against the published values before the new numbers were trusted. Re-scoring the team's original
`ensemble_sequences_final_filled/9NFU.fa` through this environment returns 9NFU Ensemble Heavy
mean 0.853097, median 0.858407, range 0.752212 to 0.938053, and Light mean 0.810417, median
0.812500, range 0.760417 to 0.864583. Those match `oasis_9NFU_perchain.csv` to six decimal
places on all eight statistics.

## How it was run

```
python3 prep_matched.py <dir of the four matched fasta files> <input dir>
biophi oasis <input dir>/<file>_biophi.fa --output <out>.xlsx --oasis-db <path to OASis_9mers_v1.db>
python3 analyse_matched.py <output dir>
```

`prep_matched.py` follows the main-arm convention in `Oasis_compute/Oasis_compute_ensemble.py`:
9NFU split at 143 into `<id>_VH` and `<id>_VL`, 9NH7 left uncut, BioPhi defaults otherwise. That
is the split Jacob asked for. Note this is NOT the convention in `Oasis_on_Ablation.py`, which
uses VH 3 to 124 and VL 143 to end and drops the linker. The two give different heavy-chain
inputs, so they are not interchangeable. 9NFU sequences in these files are 247 residues, matching
full chain C, and none of the four files contains an X, so no SEQRES filling was needed.

`prep_ctl.py` is the same thing for the original FASTAs, which reuse one id for all 100 designs
and so need `make_unique_id()` from the main-arm script. Without it BioPhi silently collapses all
100 designs into a single antibody and reports one row.

## Three environment traps, for whoever reproduces this

1. **`--oasis-db` takes a plain filesystem path, not a URI.** The CLI help shows
   `sqlite:////Absolute/path`, but `humanness.py:295` calls `os.path.exists()` on the argument and
   builds the URI itself on the next line. Passing a `sqlite://` URI fails per sequence with
   "The OASis DB path does not exist" while the process still exits 0 and writes no workbook.
2. **BioPhi 1.0.9 needs numpy below 1.24.** `humanness.py:83` calls `curve.astype(np.int)`, and
   `np.int` was removed in numpy 1.24. A fresh bioconda install today gives numpy 1.26.4 and
   fails. Either pin numpy, or change that one line to `astype(int)`, which is what the alias
   meant. This run used the one-line change, which is why the control above matters.
3. **`openpyxl` and `scipy` are not dependencies of `biophi`** but are needed to read the
   workbooks back and run the statistics.
