"""
Diagnostics for the ablation refold -- the three open questions.

Run after compute_contacts.py --ablation. Reads the per-contact-residue tables
from BOTH the main arms and the ablation arms and answers:

  Q1  WHY IS THE ABSOLUTE LEVEL SO LOW?
      The main 9NH7 baseline preserves 86.71% of contacts; the others-baseline
      preserves 39.71% -- with CDR-H3 carrying its NATIVE sequence, which ought
      to help. Section 1 resolves preservation by loop, and then by individual
      contact residue, across all four arms at once. If the loss sits in H3
      despite the native sequence, the cause is the fold and not the design;
      if it sits in H1, the cause is the redesigned loops.

  Q2  WHY DO 3 A AND 2 A DISAGREE?
      On 9NH7 the ensemble gains +10.7 pp at 3 A and loses 7.1 pp at 2 A.
      Section 2 buckets every contact residue by displacement (<2, 2-3, >3 A)
      per arm, so the migration between bands is visible directly. A gain at
      3 A with a loss at 2 A means residues moved INTO the 2-3 band from both
      sides, which is a real and reportable pattern, not a contradiction.

  Q3  DOES THE VERDICT SURVIVE THE PSEUDO-REPLICATION?
      The 9NH7 others-ensemble arm holds 11 distinct sequences across 100
      seeds, so the nominal n = 100 overstates the evidence. Section 3 redoes
      the paired 3 A comparison with a CLUSTER BOOTSTRAP: resampling distinct
      SEQUENCES rather than seeds, which is the unit that actually varies. If
      the interval still clears the margin, the verdict survives; if it does
      not, the honest report is the point estimate with the effective n.

Nothing here is a new experiment. Every number comes from contact_rows.csv.

Requires: numpy, pandas  ->  pip install numpy pandas

Outputs (in contact_analysis_ablation/)
  diag_by_loop.csv            Q1: per-loop preservation and displacement
  diag_by_residue.csv         Q1: per-contact-residue displacement
  diag_displacement_bands.csv Q2: <2 / 2-3 / >3 A counts per arm per loop
  diag_cluster_bootstrap.csv  Q3: cluster-bootstrap intervals
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd


# ==========================================================================
# EDIT EVERYTHING IN THIS BLOCK
# ==========================================================================

ABLATION_ROWS = "contact_analysis_ablation/contact_rows.csv"
MAIN_ROWS = "contact_analysis/contact_rows.csv"       # for the Q1 comparison
MANIFEST_CSV = "../esmfold_results/esmfold_ablation_dedup_manifest.csv"
OUT_DIR = "contact_analysis_ablation"

# Paired comparison for Q3: (baseline arm, ensemble arm) per condition.
CONDITIONS = {
    "others": ("abl_others_baseline", "abl_others_ensemble"),
    "cdrh3": ("abl_cdrh3_baseline", "abl_cdrh3_ensemble"),
    # Tier B. These matter most for anchor_vs_baseline, whose seed-level
    # interval stops exactly at the margin: if the cluster interval crosses it,
    # "the anchor arm is still inferior" weakens to "indeterminate".
    "anchor_vs_ensemble": ("tierb_full_ensemble", "tierb_anchor"),
    "anchor_vs_baseline": ("tierb_full_baseline", "tierb_anchor"),
    "h3prot_vs_ensemble": ("tierb_full_ensemble", "tierb_h3prot"),
    "h3prot_vs_baseline": ("tierb_full_baseline", "tierb_h3prot"),
    "anchor_vs_h3prot": ("tierb_h3prot", "tierb_anchor"),
}

N_CONTACT_RESIDUES = 14
DELTA = 100.0 / N_CONTACT_RESIDUES      # 7.1429 pp, unchanged from the paper
N_BOOT = 10000
SEED = 20261216
# ==========================================================================
# No edits needed below here
# ==========================================================================


def load_rows():
    """Ablation rows, plus main-arm rows when present, in one frame."""
    abl_path = Path(ABLATION_ROWS)
    if not abl_path.exists():
        print(f"FAILED: {ABLATION_ROWS} not found. Run:\n"
              f"  python compute_contacts.py --stage all --ablation")
        sys.exit(1)

    frames = [pd.read_csv(abl_path).assign(arm_kind="ablation")]

    main_path = Path(MAIN_ROWS)
    if main_path.exists():
        frames.append(pd.read_csv(main_path).assign(arm_kind="main"))
    else:
        print(f"[note] {MAIN_ROWS} not found -- Q1 will show the ablation arms "
              f"only, with no main-arm column to compare against.")

    return pd.concat(frames, ignore_index=True)


def seed_of(design_id):
    tail = str(design_id).rsplit("_", 1)[-1]
    return int(tail) if tail.isdigit() else -1


def section_1_by_loop(df):
    """Q1: preservation and displacement resolved by loop, every arm together."""
    print("=" * 78)
    print("Q1  PRESERVATION BY LOOP -- all arms side by side")
    print("    n = contact residues the loop carries in the deposited complex")
    print("=" * 78)

    g = df.groupby(["structure", "loop", "method"], dropna=False)
    by_loop = g.agg(
        n_contacts=("resnum", "nunique"),
        n_rows=("resnum", "size"),
        preserved_3A_pct=("preserved_3A", lambda s: 100.0 * s.mean()),
        preserved_2A_pct=("preserved_2A", lambda s: 100.0 * s.mean()),
        identity_conserved_pct=("identity_conserved", lambda s: 100.0 * s.mean()),
        mean_displacement=("ca_displacement_angstrom", "mean"),
        median_displacement=("ca_displacement_angstrom", "median"),
    ).reset_index()

    for struct in sorted(by_loop.structure.unique()):
        print(f"\n--- {struct} ---")
        sub = by_loop[by_loop.structure == struct]
        print(f"  {'loop':5s} {'n':>3s}  {'arm':24s} "
              f"{'3A %':>7s} {'2A %':>7s} {'ident %':>8s} "
              f"{'mean disp':>10s} {'median':>8s}")
        for loop in sorted(sub.loop.unique()):
            rows = sub[sub.loop == loop].sort_values("method")
            for _, r in rows.iterrows():
                print(f"  {loop:5s} {r.n_contacts:3d}  {r.method:24s} "
                      f"{r.preserved_3A_pct:7.2f} {r.preserved_2A_pct:7.2f} "
                      f"{r.identity_conserved_pct:8.2f} "
                      f"{r.mean_displacement:10.3f} {r.median_displacement:8.3f}")
            print()

    out = Path(OUT_DIR) / "diag_by_loop.csv"
    by_loop.round(4).to_csv(out, index=False)
    print(f"  -> {out}")
    return by_loop


def section_1b_by_residue(df):
    """Q1 continued: the 14 individual contact residues, per arm."""
    print("\n" + "=" * 78)
    print("Q1b PER-CONTACT-RESIDUE DISPLACEMENT")
    print("    which specific residues move, and whether the designed identity")
    print("    matches the reference (native H3 should show ident = 1.00)")
    print("=" * 78)

    # Grouped WITHOUT ref_aa: it is the reference residue, identical across
    # arms by definition, so including it in the key only risks splitting a
    # residue into two rows if any arm's table spells it differently.
    g = df.groupby(["structure", "loop", "resnum", "method"], dropna=False)
    by_res = g.agg(
        ref_aa=("ref_aa", "first"),
        mean_displacement=("ca_displacement_angstrom", "mean"),
        preserved_3A_pct=("preserved_3A", lambda s: 100.0 * s.mean()),
        identity_conserved=("identity_conserved", "mean"),
        mean_plddt=("residue_plddt", "mean"),
    ).reset_index()

    for struct in sorted(by_res.structure.unique()):
        sub = by_res[by_res.structure == struct]
        arms = sorted(sub.method.unique())
        print(f"\n--- {struct} ---  mean CA displacement (A), by arm")
        header = "  " + f"{'residue':>10s} {'loop':>5s}  " + "".join(
            f"{a[-18:]:>20s}" for a in arms)
        print(header)
        for (loop, resnum), grp in sub.groupby(["loop", "resnum"]):
            label = f"{grp.ref_aa.iloc[0]}{resnum}"
            cells = ""
            for a in arms:
                hit = grp[grp.method == a]
                cells += (f"{hit.mean_displacement.iloc[0]:20.3f}"
                          if len(hit) else f"{'--':>20s}")
            print(f"  {label:>10s} {loop:>5s}  {cells}")

    out = Path(OUT_DIR) / "diag_by_residue.csv"
    by_res.round(4).to_csv(out, index=False)
    print(f"\n  -> {out}")
    return by_res


def section_2_bands(df):
    """Q2: displacement bands, so a 3 A gain with a 2 A loss becomes visible."""
    print("\n" + "=" * 78)
    print("Q2  DISPLACEMENT BANDS -- where the 3 A and 2 A measures diverge")
    print("    preserved at 2 A = band <2 ; preserved at 3 A = bands <2 and 2-3")
    print("=" * 78)

    d = df.copy()
    d["band"] = pd.cut(
        d["ca_displacement_angstrom"],
        bins=[-np.inf, 2.0, 3.0, np.inf],
        labels=["<2A", "2-3A", ">3A"],
    )

    counts = (d.groupby(["structure", "method", "loop", "band"], observed=False)
                .size().rename("n").reset_index())
    totals = counts.groupby(["structure", "method", "loop"], observed=False)["n"].transform("sum")
    counts["pct"] = 100.0 * counts["n"] / totals.replace(0, np.nan)

    for struct in sorted(counts.structure.unique()):
        print(f"\n--- {struct} ---")
        sub = counts[counts.structure == struct]
        print(f"  {'loop':5s} {'arm':24s} {'<2A':>12s} {'2-3A':>12s} {'>3A':>12s}")
        for loop in sorted(sub.loop.unique()):
            for method in sorted(sub[sub.loop == loop].method.unique()):
                row = sub[(sub.loop == loop) & (sub.method == method)]
                cells = ""
                for b in ["<2A", "2-3A", ">3A"]:
                    hit = row[row.band == b]
                    pct = hit.pct.iloc[0] if len(hit) else 0.0
                    n = int(hit.n.iloc[0]) if len(hit) else 0
                    cells += f"{pct:7.1f}% {n:4d}"
                print(f"  {loop:5s} {method:24s} {cells}")
            print()

    out = Path(OUT_DIR) / "diag_displacement_bands.csv"
    counts.round(4).to_csv(out, index=False)
    print(f"  -> {out}")
    return counts


def hodges_lehmann(d):
    d = np.asarray(d, dtype=float)
    i, j = np.triu_indices(len(d), k=0)
    return float(np.median((d[i] + d[j]) / 2.0))


def section_3_cluster_bootstrap(df):
    """
    Q3: resample DISTINCT SEQUENCES, not seeds.

    Each seed pair contributes a delta, but seeds sharing a sequence contribute
    the same prediction, so they are not independent. Clusters are defined by
    the ensemble arm's distinct sequence (the arm with the fewest, hence the
    binding constraint). Resampling clusters with replacement gives an interval
    that respects the effective sample size.
    """
    print("\n" + "=" * 78)
    print("Q3  CLUSTER BOOTSTRAP -- does the verdict survive the repetition?")
    print(f"    resampling distinct sequences, {N_BOOT} resamples, seed {SEED}")
    print(f"    margin delta = {DELTA:.4f} pp")
    print("=" * 78)

    man_path = Path(MANIFEST_CSV)
    if not man_path.exists():
        print(f"\n  SKIPPED: dedup manifest not found at {man_path}.")
        print("  Run: python ../ESMFold_on_Ablation.py --plan --arms all")
        return pd.DataFrame()

    man = pd.read_csv(man_path)
    key = man.set_index(["method", "structure", "design_id"])["seq_sha256_12"]

    # One value per design: the 3 A preservation rate over its 14 contacts.
    per_design = (df.groupby(["structure", "method", "design_id"])["preserved_3A"]
                    .mean().mul(100.0).rename("pres3").reset_index())

    rng = np.random.default_rng(SEED)
    out_rows = []

    for cond, (arm_base, arm_ens) in CONDITIONS.items():
        for struct in sorted(per_design.structure.unique()):
            base = per_design[(per_design.structure == struct)
                              & (per_design.method == arm_base)]
            ens = per_design[(per_design.structure == struct)
                             & (per_design.method == arm_ens)]
            if base.empty or ens.empty:
                continue

            base = base.assign(seed=base.design_id.map(seed_of)).set_index("seed")
            ens = ens.assign(seed=ens.design_id.map(seed_of)).set_index("seed")
            seeds = sorted(set(base.index) & set(ens.index))

            deltas = (ens.loc[seeds, "pres3"].to_numpy(float)
                      - base.loc[seeds, "pres3"].to_numpy(float))

            # Cluster label per seed = the ensemble arm's sequence fingerprint.
            try:
                clusters = np.array([
                    key.loc[(arm_ens, struct, ens.loc[s, "design_id"])]
                    for s in seeds
                ])
            except KeyError:
                print(f"\n  [skip] {cond}/{struct}: design ids not in the manifest")
                continue

            uniq = np.unique(clusters)
            groups = [np.where(clusters == c)[0] for c in uniq]

            point = hodges_lehmann(deltas)

            # Seed-level bootstrap, for contrast: treats all 100 as independent.
            seed_boot = np.array([
                np.mean(deltas[rng.integers(0, len(deltas), len(deltas))])
                for _ in range(N_BOOT)
            ])
            seed_lo, seed_hi = np.percentile(seed_boot, [2.5, 97.5])

            # Cluster bootstrap: resample whole sequence groups.
            clus_boot = np.empty(N_BOOT)
            for b in range(N_BOOT):
                pick = rng.integers(0, len(groups), len(groups))
                idx = np.concatenate([groups[p] for p in pick])
                clus_boot[b] = np.mean(deltas[idx])
            clus_lo, clus_hi = np.percentile(clus_boot, [2.5, 97.5])

            def verdict(lo, hi):
                if lo >= -DELTA and hi <= DELTA:
                    return "NONINFERIOR"
                if lo > DELTA:
                    return "SUPERIOR"
                if hi < -DELTA:
                    return "INFERIOR"
                return "INDETERMINATE"

            v_seed = verdict(seed_lo, seed_hi)
            v_clus = verdict(clus_lo, clus_hi)

            print(f"\n--- {cond} / {struct} ---")
            print(f"    seeds {len(seeds)}, distinct ensemble sequences "
                  f"{len(uniq)}  (effective n)")
            print(f"    paired HL shift        {point:+7.3f} pp")
            print(f"    seed bootstrap    95% CI ({seed_lo:+.3f}, {seed_hi:+.3f})"
                  f"   -> {v_seed}")
            print(f"    CLUSTER bootstrap 95% CI ({clus_lo:+.3f}, {clus_hi:+.3f})"
                  f"   -> {v_clus}")
            if v_seed != v_clus:
                print("    *** THE VERDICT CHANGES once the repetition is "
                      "respected. Report the cluster interval. ***")
            else:
                print("    verdict unchanged -- it survives the repetition.")

            out_rows.append({
                "condition": cond,
                "structure": struct,
                "n_seed_pairs": len(seeds),
                "n_distinct_ensemble": len(uniq),
                "paired_hl_shift_pp": round(point, 4),
                "mean_delta_pp": round(float(np.mean(deltas)), 4),
                "seed_boot_lo": round(float(seed_lo), 4),
                "seed_boot_hi": round(float(seed_hi), 4),
                "seed_boot_verdict": v_seed,
                "cluster_boot_lo": round(float(clus_lo), 4),
                "cluster_boot_hi": round(float(clus_hi), 4),
                "cluster_boot_verdict": v_clus,
                "verdict_changes": int(v_seed != v_clus),
                "margin_pp": round(DELTA, 4),
                "n_boot": N_BOOT,
                "seed": SEED,
            })

    if out_rows:
        out = Path(OUT_DIR) / "diag_cluster_bootstrap.csv"
        pd.DataFrame(out_rows).to_csv(out, index=False)
        print(f"\n  -> {out}")
    return pd.DataFrame(out_rows)


def main():
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    df = load_rows()

    for col in ["preserved_2A", "preserved_3A", "identity_conserved"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["ca_displacement_angstrom"] = pd.to_numeric(
        df["ca_displacement_angstrom"], errors="coerce")

    section_1_by_loop(df)
    section_1b_by_residue(df)
    section_2_bands(df)
    section_3_cluster_bootstrap(df)

    print("\n" + "=" * 78)
    print("HOW TO READ THIS")
    print("=" * 78)
    print("Q1: compare the main baseline's per-loop rates with the others-")
    print("    baseline's. If H3 preservation collapses despite the native")
    print("    sequence, the fold moved the loop, so the low absolute level is")
    print("    a property of refolding this construct, not of the design.")
    print("Q2: if the ensemble's <2A band shrinks while its 2-3A band grows,")
    print("    the 3A gain and the 2A loss are the same movement seen twice.")
    print("Q3: report the cluster interval wherever the two disagree, and give")
    print("    the distinct-sequence count beside every n.")
    return 0


if __name__ == "__main__":
    sys.exit(main())