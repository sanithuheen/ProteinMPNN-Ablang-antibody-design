"""
Antigen-contact statistics for the LOOP-GROUP ABLATION arms -- PAIRED.

Reads contact_analysis_ablation/contact_per_design.csv (Stage B of
compute_contacts.py --ablation) and compares, within each loop-group
condition, the ensemble arm against its own baseline arm.

WHY A SEPARATE SCRIPT FROM contact_statistics.py
------------------------------------------------
The main arms and the ablation arms have different designs, so they need
different estimators. Reusing the main-arm machinery here would be wrong.

                     Main arms (Table II)        Ablation arms (here)
  design       unpaired, separate runs,     SEED-PAIRED: one shared decode
               no seed correspondence       loop, same residue order, AbLang
                                            zeroed for the baseline arm
  estimator    BCa bootstrap on the         Hodges-Lehmann on the PAIRED
               difference in arm means      per-seed deltas
  test         Mann-Whitney U               none -- see below

WHY NO p VALUE
--------------
Preservation is a count out of 14 contact residues, so every design's value
moves in steps of 100/14 = 7.14 pp and each arm takes few distinct values
across 100 seeds. A signed-rank test over data this heavily tied returns its
extreme value by construction. This is the same coarse-lattice problem the
manuscript already handles for OASis in Results E and Limitation (d), and it
is handled the same way: report the paired deltas, the effect size, the
seed-level agreement counts and the ranges, not a p value. That wording is
already in the paper and the consistency is deliberate.

WHY THE DISTINCT-SEQUENCE COUNTS ARE PRINTED
--------------------------------------------
These arms repeat heavily -- 9NH7 others-ensemble holds 11 distinct sequences
across 100 seeds. n = 100 is therefore pseudo-replication and the effective n
is the distinct count. The counts are read from the dedup manifest written by
ESMFold_on_Ablation.py and carried into the output, because they have to be
reported beside every ablation n. The pairing is what keeps 100 seeds
meaningful despite the repetition.

THE NATIVE-H3 CAVEAT
--------------------
In the *others* condition CDR-H3 carries its NATIVE deposited sequence in BOTH
arms. Two consequences, both enforced below:
  * absolute preservation rates are NOT comparable with Table II, whose arms
    design H3 from scratch;
  * identity conservation at H3 contacts is 100% by construction, so that
    endpoint carries no information for this condition and is reported as
    uninformative rather than as a result.

Requires: numpy, pandas  ->  pip install numpy pandas

Outputs
  contact_analysis_ablation/contact_statistics_ablation.csv   one row per test
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd


# ==========================================================================
# EDIT EVERYTHING IN THIS BLOCK
# ==========================================================================

IN_CSV = "contact_analysis_ablation/contact_per_design.csv"
OUT_CSV = "contact_analysis_ablation/contact_statistics_ablation.csv"
MANIFEST_CSV = "../esmfold_results/esmfold_ablation_dedup_manifest.csv"

# Conditions: label -> (baseline arm, ensemble arm). Deltas are ensemble minus
# baseline throughout, matching the manuscript's convention.
CONDITIONS = {
    "others": ("abl_others_baseline", "abl_others_ensemble"),
    "cdrh3": ("abl_cdrh3_baseline", "abl_cdrh3_ensemble"),
    # Tier B. Deltas are still (second minus first), so:
    #   anchor_vs_ensemble  > 0 means protecting the anchor RECOVERS geometry
    #                          relative to the unprotected ensemble.
    #   anchor_vs_baseline  near 0 means it matches ProteinMPNN alone, which is
    #                          the target: no interface cost left to pay.
    "anchor_vs_ensemble": ("tierb_full_ensemble", "tierb_anchor"),
    "anchor_vs_baseline": ("tierb_full_baseline", "tierb_anchor"),
    "h3prot_vs_ensemble": ("tierb_full_ensemble", "tierb_h3prot"),
    "h3prot_vs_baseline": ("tierb_full_baseline", "tierb_h3prot"),
    "anchor_vs_h3prot": ("tierb_h3prot", "tierb_anchor"),
}

# Measures. "role" controls how the row is reported:
#   primary       -- carries the verdict
#   descriptive   -- reported, not tested (as the 2 A rows in Table S3)
#   uninformative_in_others -- 100% by construction where H3 is native
MEASURES = [
    ("preserved_3A_rate", "Pres. 3 A", "primary", 100.0),
    ("preserved_2A_rate", "Pres. 2 A", "descriptive", 100.0),
    ("identity_conserved_rate", "Ident. cons.", "uninformative_in_others", 100.0),
    ("mean_ca_displacement_angstrom", "Mean CA displ.", "descriptive", 1.0),
]

N_CONTACT_RESIDUES = 14
DELTA = 100.0 / N_CONTACT_RESIDUES      # 7.1429 pp -- unchanged from the paper
CONF_LEVEL = 0.95
# ==========================================================================
# No edits needed below here
# ==========================================================================


def fail(msg):
    print(f"\nFAILED: {msg}")
    sys.exit(1)


def seed_of(design_id):
    """Trailing 3-digit index written by ESMFold_on_Ablation.py."""
    tail = design_id.rsplit("_", 1)[-1]
    if not tail.isdigit():
        fail(f"cannot read a seed index from design_id {design_id!r}")
    return int(tail)


def hodges_lehmann_paired(deltas):
    """
    One-sample Hodges-Lehmann estimate: the median of the Walsh averages
    (d_i + d_j)/2 over all i <= j. This is the paired-sample analogue of the
    two-sample shift the manuscript reports.
    """
    d = np.asarray(deltas, dtype=float)
    i, j = np.triu_indices(len(d), k=0)
    walsh = (d[i] + d[j]) / 2.0
    return float(np.median(walsh)), np.sort(walsh)


def walsh_interval(walsh_sorted, n, conf=CONF_LEVEL):
    """
    Distribution-free interval for the paired HL estimate: the k-th smallest
    and k-th largest Walsh averages, with k from the normal approximation to
    the signed-rank null. Matches the estimator family used for the loop-RMSD
    intervals in Table S1.
    """
    from scipy.stats import norm

    m = n * (n + 1) / 2.0
    z = norm.ppf((1 + conf) / 2.0)
    k = int(np.floor(m / 2.0 - z * np.sqrt(n * (n + 1) * (2 * n + 1) / 24.0)))
    k = max(k, 0)
    lo = float(walsh_sorted[k])
    hi = float(walsh_sorted[len(walsh_sorted) - 1 - k])
    return lo, hi


def verdict(low, high):
    """Against +/- DELTA. Resolved only when the whole interval sits one side."""
    if low >= -DELTA and high <= DELTA:
        return "NONINFERIOR"
    if low > DELTA:
        return "SUPERIOR"
    if high < -DELTA:
        return "INFERIOR"
    return "INDETERMINATE"


def load_distinct_counts():
    """arm -> {structure -> distinct sequence count}, from the dedup manifest."""
    path = Path(MANIFEST_CSV)
    if not path.exists():
        print(f"[note] dedup manifest not found at {path} -- distinct counts "
              f"will be blank. Run ESMFold_on_Ablation.py --plan to write it.")
        return {}
    man = pd.read_csv(path)
    out = {}
    for (method, structure), grp in man.groupby(["method", "structure"]):
        out[(method, structure)] = int(grp["n_distinct_in_arm"].iloc[0])
    return out


def main():
    in_path = Path(IN_CSV)
    if not in_path.exists():
        fail(f"{IN_CSV} not found. Run:\n"
             f"  python ESMFold_on_Ablation.py --fold --arms others\n"
             f"  python compute_contacts.py --stage all --ablation")

    df = pd.read_csv(in_path)
    distinct = load_distinct_counts()

    print("=" * 74)
    print("ABLATION CONTACT STATISTICS -- PAIRED, ensemble minus baseline")
    print(f"margin  delta = {DELTA:.4f} pp (one of {N_CONTACT_RESIDUES} contact "
          f"residues), unchanged from the paper")
    print("no p values: preservation is a count out of 14, ties are heavy "
          "(see header)")
    print("=" * 74)

    rows = []

    for cond, (arm_base, arm_ens) in CONDITIONS.items():
        for structure in sorted(df["structure"].unique()):
            base = df[(df.structure == structure) & (df.method == arm_base)]
            ens = df[(df.structure == structure) & (df.method == arm_ens)]
            if base.empty or ens.empty:
                continue

            base = base.assign(seed=base.design_id.map(seed_of)).set_index("seed")
            ens = ens.assign(seed=ens.design_id.map(seed_of)).set_index("seed")
            seeds = sorted(set(base.index) & set(ens.index))
            if len(seeds) != len(base) or len(seeds) != len(ens):
                fail(f"{cond}/{structure}: seeds do not pair one to one "
                     f"({len(base)} baseline, {len(ens)} ensemble, "
                     f"{len(seeds)} shared)")

            n_base = distinct.get((arm_base, structure), "")
            n_ens = distinct.get((arm_ens, structure), "")
            print(f"\n--- {cond} / {structure} --- {len(seeds)} seed pairs; "
                  f"distinct sequences: baseline {n_base}, ensemble {n_ens}")
            if n_ens != "" and n_ens < len(seeds):
                print(f"    effective n is {n_ens}, not {len(seeds)}: "
                      f"report both.")

            for col, label, role, scale in MEASURES:
                if col not in df.columns:
                    continue

                deltas = (ens.loc[seeds, col].to_numpy(float)
                          - base.loc[seeds, col].to_numpy(float)) * scale
                n = len(deltas)

                hl, walsh = hodges_lehmann_paired(deltas)
                lo, hi = walsh_interval(walsh, n)

                improved = int(np.sum(deltas > 0))
                worsened = int(np.sum(deltas < 0))
                tied = int(np.sum(deltas == 0))

                reported_role = role
                if role == "uninformative_in_others" and cond == "others":
                    reported_role = "UNINFORMATIVE (H3 native in both arms)"
                    v = "n/a"
                elif role == "primary":
                    v = verdict(lo, hi)
                else:
                    v = "descriptive"

                unit = "pp" if scale == 100.0 else "A"
                print(f"    {label:16s} HL {hl:+7.3f} {unit}  "
                      f"95% CI ({lo:+.3f}, {hi:+.3f})  "
                      f"pairs +{improved}/-{worsened}/={tied}  "
                      f"range [{deltas.min():+.3f}, {deltas.max():+.3f}]  {v}")

                rows.append({
                    "condition": cond,
                    "structure": structure,
                    "measure": col,
                    "label": label,
                    "role": reported_role,
                    "n_pairs": n,
                    "n_distinct_baseline": n_base,
                    "n_distinct_ensemble": n_ens,
                    "mean_baseline": round(float(base.loc[seeds, col].mean() * scale), 4),
                    "mean_ensemble": round(float(ens.loc[seeds, col].mean() * scale), 4),
                    "paired_hl_shift": round(hl, 4),
                    "ci_low": round(lo, 4),
                    "ci_high": round(hi, 4),
                    "pairs_improved": improved,
                    "pairs_worsened": worsened,
                    "pairs_tied": tied,
                    "delta_min": round(float(deltas.min()), 4),
                    "delta_max": round(float(deltas.max()), 4),
                    "unit": unit,
                    "margin_pp": round(DELTA, 4) if unit == "pp" else "",
                    "verdict": v,
                })

    if not rows:
        fail("no ablation arms found in the per-design table -- fold them first")

    out_path = Path(OUT_CSV)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out_path, index=False)
    print(f"\n  -> {len(rows)} rows written to {OUT_CSV}")
    print("\nReport the distinct-sequence counts beside every n in the paper, "
          "and state the\nnative-H3 caveat in the subsection, not only in "
          "Limitations.")
    return 0


if __name__ == "__main__":
    sys.exit(main())