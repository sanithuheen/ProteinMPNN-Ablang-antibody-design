"""
Batch ESMFold runner for the LOOP-GROUP ABLATION arms.

Sibling of ESMFold_on_all.py. Same model, same output layout, same file naming
and the same summary columns, so compute_contacts.py needs only a PREDICTIONS
entry per arm. ESMFold_on_all.py is deliberately left untouched: it produced
the published baseline/ensemble/abmpnn arms and its provenance stays clean.

WHY A SEPARATE SCRIPT: the ablation arms repeat heavily. ESMFold is
deterministic, so folding 100 seeds when an arm holds 11 distinct sequences
wastes 89 folds and produces 89 byte-identical PDBs. This script folds each
DISTINCT sequence once and copies the result to every seed that carries it.
Downstream sees 100 designs per arm exactly as before.

    arm                        seeds   distinct
    9NH7_others_ensemble         100         11
    9NH7_others_only_baseline    100         26
    9NFU_others_ensemble         100        100
    9NFU_others_only_baseline    100        100
    9NH7_cdrh3_ensemble          100         38
    9NH7_cdrh3_only_baseline     100         40
    9NFU_cdrh3_ensemble          100         30
    9NFU_cdrh3_only_baseline     100         36

    others arms only : 237 unique folds, not 400
    all eight arms   : 381 unique folds, not 800

The distinct counts are a REPORTABLE FACT, not just an optimisation: with 11
distinct sequences across 100 seeds, n = 100 is pseudo-replication. The
manifest this script writes carries those counts so they can go in the paper
beside every ablation n.

Two modes:

    python ESMFold_on_Ablation.py --plan
        No GPU, no folding. Reads the FASTAs, writes the dedup manifest and
        prints the fold budget. Run this first, anywhere.

    python ESMFold_on_Ablation.py --fold [--arms others|cdrh3|all]
        Folds on a local GPU. Default --arms others (Tier A). Safe to re-run:
        sequences that already have a PDB are skipped.

Install once:
    python -m pip install transformers accelerate torch
"""

import argparse
import csv
import hashlib
import os
import shutil
import time

# ----------------------------- CONFIG --------------------------------------
# method name -> {structure -> FASTA path}.
# Method names become the esmfold_results/<method>/<structure>/ folders and
# feed straight into PREDICTIONS in contact_analysis/compute_contacts.py.
ABLATION_DIR = "Ablation_results/Ablation_filled_seq"
# Tier B arms, after X-filling. SET THIS to wherever your fill step wrote them.
TIERB_DIR = "Ablation_results/tierb_filled_seq"

FASTAS = {
    # --- Tier A: the arms the reviewer asked for -------------------------
    # Restricted prior: AbLang applied to the non-H3 loops only.
    # NOTE: in this condition CDR-H3 carries its NATIVE deposited sequence in
    # BOTH arms, so absolute preservation rates here are NOT comparable with
    # Table II. Only the matched ensemble-vs-baseline contrast inside the
    # condition is valid. See the ablation plan doc.
    "abl_others_ensemble": {
        "9NH7": f"{ABLATION_DIR}/9NH7_others_ensemble.fasta",
        "9NFU": f"{ABLATION_DIR}/9NFU_others_ensemble.fasta",
    },
    "abl_others_baseline": {
        "9NH7": f"{ABLATION_DIR}/9NH7_others_only_baseline.fasta",
        "9NFU": f"{ABLATION_DIR}/9NFU_others_only_baseline.fasta",
    },
    # --- Completes the 2x2 so the table is symmetric ---------------------
    "abl_cdrh3_ensemble": {
        "9NH7": f"{ABLATION_DIR}/9NH7_cdrh3_ensemble.fasta",
        "9NFU": f"{ABLATION_DIR}/9NFU_cdrh3_ensemble.fasta",
    },
    "abl_cdrh3_baseline": {
        "9NH7": f"{ABLATION_DIR}/9NH7_cdrh3_only_baseline.fasta",
        "9NFU": f"{ABLATION_DIR}/9NFU_cdrh3_only_baseline.fasta",
    },
    # --- Tier B: full-CDR design with the prior suppressed at chosen positions.
    # These arms design every CDR position, so unlike the ablation arms above
    # they ARE directly comparable with Tables I and II.
    "tierb_anchor": {
        "9NH7": f"{TIERB_DIR}/9NH7_anchor.fasta",
        "9NFU": f"{TIERB_DIR}/9NFU_anchor.fasta",
    },
    "tierb_h3prot": {
        "9NH7": f"{TIERB_DIR}/9NH7_h3prot.fasta",
        "9NFU": f"{TIERB_DIR}/9NFU_h3prot.fasta",
    },
    "tierb_full_ensemble": {
        "9NH7": f"{TIERB_DIR}/9NH7_full_ensemble.fasta",
        "9NFU": f"{TIERB_DIR}/9NFU_full_ensemble.fasta",
    },
    "tierb_full_baseline": {
        "9NH7": f"{TIERB_DIR}/9NH7_full_baseline.fasta",
        "9NFU": f"{TIERB_DIR}/9NFU_full_baseline.fasta",
    },
}

ARM_GROUPS = {
    "others": ["abl_others_ensemble", "abl_others_baseline"],
    "cdrh3": ["abl_cdrh3_ensemble", "abl_cdrh3_baseline"],
    "tierb": ["tierb_anchor", "tierb_h3prot",
              "tierb_full_ensemble", "tierb_full_baseline"],
    "all": list(FASTAS),
}

OUTPUT_DIR = "esmfold_results"
SUMMARY_CSV = os.path.join(OUTPUT_DIR, "esmfold_ablation_summary.csv")
MANIFEST_CSV = os.path.join(OUTPUT_DIR, "esmfold_ablation_dedup_manifest.csv")

MODEL_NAME = "facebook/esmfold_v1"
MAX_LEN = 1000
CHUNK_SIZE = 64          # lower (32, 16) on CUDA out-of-memory
USE_FP16 = True
# ---------------------------------------------------------------------------

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

_model = None
_tokenizer = None


def get_model():
    """Load ESMFold once, on first use. Imports torch lazily so --plan needs no GPU."""
    global _model, _tokenizer
    if _model is not None:
        return _tokenizer, _model

    import torch
    from huggingface_hub import snapshot_download
    from huggingface_hub.utils import enable_progress_bars
    from transformers import AutoTokenizer, EsmForProteinFolding

    if not torch.cuda.is_available():
        raise SystemExit(
            "No CUDA device visible to torch. Run --fold on a GPU node "
            "(use --plan to build the manifest without one)."
        )

    print(f"Loading {MODEL_NAME}...", flush=True)
    t0 = time.time()
    enable_progress_bars()
    local_dir = snapshot_download(MODEL_NAME)
    print(f"  weights ready in {local_dir}", flush=True)

    _tokenizer = AutoTokenizer.from_pretrained(local_dir)
    _model = EsmForProteinFolding.from_pretrained(local_dir, low_cpu_mem_usage=True)
    _model = _model.cuda()
    _model.eval()

    torch.backends.cuda.matmul.allow_tf32 = True
    if USE_FP16:
        _model.esm = _model.esm.half()
    _model.trunk.set_chunk_size(CHUNK_SIZE)

    print(f"  model ready on {torch.cuda.get_device_name(0)} ({time.time() - t0:.1f}s)",
          flush=True)
    return _tokenizer, _model


def read_fasta(path):
    """Return list of (id, sequence). ID = the full header line."""
    records, cur_id, cur_seq = [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, "".join(cur_seq)))
                cur_id = line[1:].strip()
                cur_seq = []
            else:
                cur_seq.append(line)
    if cur_id is not None:
        records.append((cur_id, "".join(cur_seq)))
    return records


def fold(sequence):
    """Fold one sequence locally. Returns PDB text, or None on failure."""
    import torch

    tokenizer, model = get_model()
    try:
        inputs = tokenizer(
            [sequence], return_tensors="pt", add_special_tokens=False
        )["input_ids"].cuda()
        with torch.no_grad():
            output = model(inputs)
        return model.output_to_pdb(output)[0]
    except torch.cuda.OutOfMemoryError:
        torch.cuda.empty_cache()
        print(f"    CUDA out of memory at length {len(sequence)} -- "
              f"lower CHUNK_SIZE (currently {CHUNK_SIZE}) and re-run.")
        return None
    except Exception as e:
        print(f"    fold failed: {type(e).__name__}: {e}")
        return None


def mean_plddt(pdb_text):
    """Average B-factor over CA atoms (ESMFold stores pLDDT there, 0-100)."""
    vals = []
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            vals.append(float(line[60:66]))
    return sum(vals) / len(vals) if vals else float("nan")


def seq_key(seq):
    """Short stable fingerprint of a sequence, for grouping and for the manifest."""
    return hashlib.sha256(seq.encode()).hexdigest()[:12]


def build_plan(methods):
    """
    Read every FASTA and group seeds by identical sequence.

    Returns (plan, manifest_rows).

    plan: list of one entry per DISTINCT sequence --
        method, structure, sequence, representative design_id, and the list of
        every design_id that carries it (the representative included).
    """
    plan, manifest_rows = [], []

    for method in methods:
        for structure, fasta in FASTAS[method].items():
            if not os.path.exists(fasta):
                print(f"[skip] {method}/{structure}: {fasta} not found")
                continue

            records = read_fasta(fasta)
            groups = {}          # seq -> list of design_id, in FASTA order
            headers = {}         # design_id -> original FASTA header

            for i, (seq_id, seq) in enumerate(records):
                # Name files by position, exactly as ESMFold_on_all.py does.
                design_id = f"{structure}_{method}_{i:03d}"
                seq = seq.upper().replace("-", "")
                headers[design_id] = seq_id
                groups.setdefault(seq, []).append(design_id)

            for seq, design_ids in groups.items():
                rep = design_ids[0]
                plan.append({
                    "method": method,
                    "structure": structure,
                    "sequence": seq,
                    "representative": rep,
                    "design_ids": design_ids,
                    "header": headers[rep],
                })
                for design_id in design_ids:
                    manifest_rows.append({
                        "method": method,
                        "structure": structure,
                        "design_id": design_id,
                        "fasta_header": headers[design_id],
                        "seq_sha256_12": seq_key(seq),
                        "length": len(seq),
                        "representative": rep,
                        "is_representative": int(design_id == rep),
                        "n_seeds_sharing_sequence": len(design_ids),
                        "n_distinct_in_arm": len(groups),
                    })

            print(f"  {method:24s} {structure}  seeds {len(records):4d}   "
                  f"distinct {len(groups):4d}")

    return plan, manifest_rows


def write_manifest(manifest_rows):
    """
    MERGE into the manifest rather than overwrite it.

    Rows for the methods covered by THIS run replace their old rows; rows for
    every other method are carried through untouched. Without this, running
    --plan on one arm group would wipe the distinct-sequence counts for the
    others, and contact_statistics_ablation.py reads those counts to report
    effective n. An empty result writes nothing at all.
    """
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    fields = ["method", "structure", "design_id", "fasta_header", "seq_sha256_12",
              "length", "representative", "is_representative",
              "n_seeds_sharing_sequence", "n_distinct_in_arm"]

    if not manifest_rows:
        print(f"\n  no sequences found for these arms -- {MANIFEST_CSV} left "
              f"unchanged (check the FASTA paths in FASTAS)")
        return

    kept = []
    touched = {r["method"] for r in manifest_rows}
    if os.path.exists(MANIFEST_CSV):
        with open(MANIFEST_CSV, newline="") as f:
            kept = [r for r in csv.DictReader(f) if r.get("method") not in touched]

    with open(MANIFEST_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(kept + manifest_rows)
    print(f"\n  -> {len(manifest_rows)} rows for {len(touched)} arm(s) written to "
          f"{MANIFEST_CSV}; {len(kept)} rows for other arms kept")


def run_fold(plan):
    """Fold each distinct sequence once, then copy its PDB to every seed sharing it."""
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    rows = {}
    if os.path.exists(SUMMARY_CSV):
        with open(SUMMARY_CSV, newline="") as f:
            for r in csv.DictReader(f):
                rows[(r["method"], r["structure"], r["design_id"])] = r

    fields = ["method", "structure", "design_id", "fasta_header", "length",
              "mean_plddt", "pdb_path", "folded_as", "is_representative"]

    def save_summary():
        with open(SUMMARY_CSV, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows.values())

    failures = []
    total = len(plan)

    for n, item in enumerate(plan, 1):
        method, structure = item["method"], item["structure"]
        seq, rep = item["sequence"], item["representative"]
        out_dir = os.path.join(OUTPUT_DIR, method, structure)
        os.makedirs(out_dir, exist_ok=True)
        rep_path = os.path.join(out_dir, f"{rep}.pdb")

        bad = set(seq) - VALID_AA
        if bad:
            print(f"  [{n}/{total}] {rep}: skipped, non-standard letters {sorted(bad)}")
            continue
        if len(seq) > MAX_LEN:
            print(f"  [{n}/{total}] {rep}: skipped, length {len(seq)} > {MAX_LEN}")
            continue

        if os.path.exists(rep_path):
            print(f"  [{n}/{total}] {rep}: already folded, skipped", flush=True)
            with open(rep_path) as f:
                pdb_text = f.read()
        else:
            print(f"  [{n}/{total}] {rep}: folding (length {len(seq)}, "
                  f"{len(item['design_ids'])} seeds share it)...", flush=True)
            t0 = time.time()
            pdb_text = fold(seq)
            if pdb_text is None:
                print(f"  [{n}/{total}] {rep}: FAILED (re-run to retry)")
                failures.append(f"{method}/{structure}/{rep}")
                continue
            with open(rep_path, "w") as f:
                f.write(pdb_text)
            print(f"  [{n}/{total}] {rep}: ok ({time.time() - t0:.1f}s)", flush=True)

        plddt = f"{mean_plddt(pdb_text):.4f}"

        # Fan the representative's structure out to every seed sharing the sequence.
        for design_id in item["design_ids"]:
            pdb_path = os.path.join(out_dir, f"{design_id}.pdb")
            if design_id != rep and not os.path.exists(pdb_path):
                shutil.copyfile(rep_path, pdb_path)
            rows[(method, structure, design_id)] = {
                "method": method,
                "structure": structure,
                "design_id": design_id,
                "fasta_header": item["header"] if design_id == rep else "",
                "length": len(seq),
                "mean_plddt": plddt,
                "pdb_path": pdb_path,
                "folded_as": rep,
                "is_representative": int(design_id == rep),
            }

        save_summary()

    print(f"\nDone. PDBs in {OUTPUT_DIR}/, summary in {SUMMARY_CSV}")
    if failures:
        print(f"\n{len(failures)} sequence(s) failed -- re-run to retry just these:")
        for f_id in failures:
            print(f"  {f_id}")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--plan", action="store_true",
                   help="write the dedup manifest and print the fold budget; no GPU, no folding")
    p.add_argument("--fold", action="store_true",
                   help="fold the distinct sequences on a local GPU")
    p.add_argument("--arms", choices=sorted(ARM_GROUPS), default="others",
                   help="which arms to process (default: others, i.e. Tier A)")
    args = p.parse_args()

    if not (args.plan or args.fold):
        p.error("choose --plan or --fold")

    methods = ARM_GROUPS[args.arms]
    print(f"=== arms: {args.arms} -> {', '.join(methods)} ===\n")

    plan, manifest_rows = build_plan(methods)
    n_seeds = sum(len(i["design_ids"]) for i in plan)
    print(f"\n  fold budget: {len(plan)} unique folds covering {n_seeds} designs "
          f"({n_seeds - len(plan)} folds saved)")

    write_manifest(manifest_rows)

    if args.fold:
        print()
        run_fold(plan)
    else:
        print("\n  --plan only: nothing folded. Re-run with --fold on a GPU node.")


if __name__ == "__main__":
    main()