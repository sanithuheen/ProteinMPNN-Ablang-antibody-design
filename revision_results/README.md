# Revision Results (Item 2 Paired Refold + Item 1 Boltz-1 Antigen-Bound)

All results were generated without modifying any existing file in the repository.

## Contents
- `paired_results/` — Item 2 paired Table S9 structural analysis (`table4_paired.csv`, `esmfold_reproducibility_control.csv`, `cdr_rmsd_paired_inputs.csv`, `cdr_rmsd_paired_framework.csv`).
- `ckpt_item2.zip` — All 403 Item 2 ESMFold files (`tierb_full_baseline`, `tierb_full_ensemble`, and summary/dedup CSVs; `verify: OK, all PDBs present and sequence-exact`).
- `item1_results_9NH7/` — Item 1 Boltz-1 antigen-bound analysis for `9NH7` (72 designs, 216 models; all 6 CSVs + `boltz_ab/` + `contact_pipeline_s{0,1,2}/`).
- `item1_results_9NFU/` — Item 1 Boltz-1 cropped-antigen control analysis for `9NFU` (72 designs, 216 models; all 6 CSVs + `boltz_ab/` + `contact_pipeline_s{0,1,2}/`).

Full Boltz-1 complex PDBs and confidence JSONs live in Google Drive:
`https://drive.google.com/drive/folders/1kTLsPj4HmRm7vvfNzicG1zgx3FLBwqGN?usp=sharing`

## Summary of Verification & RUNBOOK Outcomes

### Item 2 — Paired ESMFold Refolding (`tierb_full_baseline` vs `tierb_full_ensemble`)
- Verification: `OK, all PDBs present and sequence-exact` (363 unique folds covering 400 designs).
- Reproducibility control (new vs old ensemble folds, whole-chain CA RMSD, n=100):
  - `9NH7`: median `0.0111 A`, max `1.3995 A`
  - `9NFU`: median `0.0030 A`, max `0.0778 A`
- Key paired H3 shifts (`all_pairs`, `ensemble - baseline`, margin `1.0 A`):
  - `9NH7 H3`: `0.7495 -> 2.215 A`, HL `+2.1055 [+1.405, +2.4335]`, `inferior_vs_margin = 1`
  - `9NFU H3`: `3.2405 -> 3.0585 A`, HL `-0.25075 [-0.371, -0.135]`, `noninferior_vs_margin = 1`

### Item 1 — Boltz-1 Antigen-Bound Refolding (`9NH7`, 72 designs / 216 models)
- **Validity gate: PASS** (`baseline` sample 0 median `epitope_ca_rmsd = 4.3591 A`, IQR `[3.8937, 5.0259]`, 18/24 < 5 A; median `iptm = 0.8824`).
- **RUNBOOK outcome: `ESMFold artefact`**
  - `preserved_3A_rate` (`ensemble - baseline`): `-3.03 pp` (`[-10.34, +4.26]`, `beyond_margin = 0`)
  - `delta_boltz_minus_esm` (`ensemble - baseline`): `+0.1814` fraction (`+18.14 pp`, CI `[+10.71, +25.32] pp`, positive and excluding 0)
  - `retention_5A` (`ensemble - baseline`): `-11.80 pp` (`[-17.33, -5.60]`)
- Calibration check: `baseline` `86.71%` full vs `86.01%` stratified; `ensemble` `62.29%` full vs `64.84%` stratified.

### Item 1 — Boltz-1 Cropped-Antigen Control (`9NFU`, 72 designs / 216 models)
- **Validity gate: FAIL -> `INCONCLUSIVE`** (`baseline` sample 0 median `epitope_ca_rmsd = 11.1691 A`, IQR `[4.4434, 20.3520]`, 7/24 < 5 A; weighted mean `12.19 A`, CI `[9.11, 15.43]`; median `iptm = 0.7213`).
- Calibration check: `baseline` `78.29%` full vs `77.61%` stratified; `ensemble` `79.50%` full vs `79.24%` stratified.

## Environment & Minimal Workarounds (no edits to repo scripts)
- Installed `boltz` in an isolated Python 3.11 venv via `uv` (Colab default Python 3.13 failed building `dm-tree`).
- Used `.csv` antigen MSAs only (excluding `.a3m` files which triggered `KeyError: '\x00'` in `boltz/data/parse/a3m.py`).
- Passed `--no_kernels` on a copy of `02_run_boltz_colab.py` on A100-SXM4-40GB (`cuequivariance_ops_torch` imported `torch.jit.script`, removed in PyTorch 2.16).
- Script quirks preserved unmodified in CSVs: `abmpnn` `esm_preserved_3A_rate` is negative (`-466.98` for `9NH7`, `-189.02` for `9NFU`), and `delta_boltz_minus_esm` is in fraction units (not multiplied by 100).
