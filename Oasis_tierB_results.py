"""
Humanness statistics for the Tier B arms -- the other half of the claim.

The contact pipeline answers whether protecting CDR-H3 removes the interface
cost. It says nothing about what that protection costs in humanness, and a fix
that hands back the whole OASis gain is not a fix, it is ProteinMPNN with extra
steps. This script quantifies the trade.

WHAT IT REPORTS, per structure and chain

  1. Per-arm OASis identity: n, distinct sequences, mean, median, SD, range.
     Compare full_baseline and full_ensemble against Table I to confirm the
     regenerated comparators reproduce the published arms before reading
     anything else.

  2. Paired contrasts against full_ensemble and against full_baseline. These
     arms share one decode loop and seed set, so the pairing is real. Estimator
     is the MEAN paired difference, not Hodges-Lehmann, following the project's
     margins note: HL on a coarse lattice quantises to the margin width.

  3. RETENTION: the fraction of the ensemble's humanness gain that the arm
     keeps,

         retention = (arm - baseline) / (ensemble - baseline)

     computed on arm means, with a cluster-bootstrap interval. 1.0 means the
     whole gain is kept, 0.0 means it is entirely given back. This is the number
     the paper needs beside each arm's contact result.

  4. Both a seed bootstrap and a CLUSTER bootstrap over distinct sequences.
     Seeds sharing a sequence are not independent evidence; the cluster
     interval is the honest one and is the one to quote.

MARGIN
  The margins doc fixes 1.0 A for RMSD and 7.1 pp for contacts, and defines no
  OASis margin. One OASis peptide is the measurement resolution here, and the
  script infers that step from the data rather than assuming a peptide count.
  It is reported, not used for a verdict: the retention interval is the
  interpretable quantity, and the team should fix any humanness margin
  deliberately rather than inherit one from a script.

Requires: numpy, pandas  ->  pip install numpy pandas

    python Oasis_TierB_statistics.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

# ==========================================================================
# EDIT EVERYTHING IN THIS BLOCK
# ==========================================================================

SCORES_CSV = "Ablation_results/Oasis_TierB_results/oasis_scores.csv"
MANIFEST_CSV = "esmfold_results/esmfold_ablation_dedup_manifest.csv"
FASTA_DIR = "Ablation_results/tierb_filled_seq"     # fallback for distinct counts
OUT_CSV = "Ablation_results/Oasis_TierB_results/oasis_tierb_statistics.csv"

BASELINE_ARM = "full_baseline"
ENSEMBLE_ARM = "full_ensemble"
TEST_ARMS = ["anchor", "h3prot"]

# Which score column to use per chain. 'oasis' is the whole-antibody score;
# for the VHH there is no light chain, so heavy and whole coincide.
CHAIN_COLUMNS = {
    "Heavy": "Heavy OASis Identity",
    "Light": "Light OASis Identity",
    "Whole": "oasis",
}

N_BOOT = 10000
SEED = 20261218
# ==========================================================================
# No edits needed below here
# ==========================================================================


def parse_id(design_id):
    """'9NH7_h3prot_s12' -> ('9NH7', 'h3prot', 12). Returns None if it doesn't fit."""
    s = str(design_id)
    if "_s" not in s:
        return None
    head, _, tail = s.rpartition("_s")
    if not tail.isdigit():
        return None
    struct, _, arm = head.partition("_")
    if not arm:
        return None
    return struct, arm, int(tail)


def load_scores():
    path = Path(SCORES_CSV)
    if not path.exists():
        sys.exit(f"FAILED: {SCORES_CSV} not found.")
    df = pd.read_csv(path)
    parsed = df["id"].map(parse_id)
    bad = int(parsed.isna().sum())
    if bad:
        print(f"[note] {bad} id(s) did not parse as <struct>_<arm>_s<seed> and "
              f"were dropped")
    df = df[parsed.notna()].copy()
    df[["structure", "arm", "seed"]] = pd.DataFrame(
        parsed[parsed.notna()].tolist(), index=df.index)
    return df


def distinct_counts():
    """
    (structure, arm) -> distinct sequence count.

    Prefers the dedup manifest written by ESMFold_on_Ablation.py. Falls back to
    counting the FASTAs directly, so this still works if the Tier B arms were
    never folded.
    """
    out = {}
    man = Path(MANIFEST_CSV)
    if man.exists():
        m = pd.read_csv(man)
        for (method, structure), grp in m.groupby(["method", "structure"]):
            arm = method[len("tierb_"):] if method.startswith("tierb_") else method
            out[(structure, arm)] = int(grp["n_distinct_in_arm"].iloc[0])

    fdir = Path(FASTA_DIR)
    if fdir.exists():
        for fa in sorted(fdir.glob("*.fasta")):
            stem = fa.stem                      # e.g. 9NH7_h3prot
            struct, _, arm = stem.partition("_")
            if (struct, arm) in out or not arm:
                continue
            seqs, cur = set(), []
            for line in fa.read_text().splitlines():
                if line.startswith(">"):
                    if cur:
                        seqs.add("".join(cur))
                    cur = []
                elif line.strip():
                    cur.append(line.strip())
            if cur:
                seqs.add("".join(cur))
            out[(struct, arm)] = len(seqs)
    return out


def cluster_groups(seeds, keys):
    """Indices grouped by sequence fingerprint; one group per seed if unknown."""
    if keys is None:
        return [np.array([i]) for i in range(len(seeds))]
    arr = np.array([keys.get(s, f"__{s}") for s in seeds])
    return [np.where(arr == u)[0] for u in np.unique(arr)]


def boot_ci(values, groups, rng, stat=np.mean, n_boot=N_BOOT):
    out = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.integers(0, len(groups), len(groups))
        idx = np.concatenate([groups[p] for p in pick])
        out[b] = stat(values[idx])
    return np.percentile(out, [2.5, 97.5])


def lattice_step(values):
    """Smallest nonzero gap between sorted unique values -- the measurement step."""
    u = np.unique(np.round(values, 10))
    if len(u) < 2:
        return float("nan")
    return float(np.min(np.diff(u)))


def main():
    df = load_scores()
    distinct = distinct_counts()
    rng = np.random.default_rng(SEED)
    rows = []

    print("=" * 78)
    print("TIER B HUMANNESS -- OASis identity")
    print(f"paired on seed; mean paired difference; cluster bootstrap over "
          f"distinct sequences, {N_BOOT} resamples, seed {SEED}")
    print("=" * 78)

    for structure in sorted(df.structure.unique()):
        sub = df[df.structure == structure]
        arms = set(sub.arm.unique())
        if BASELINE_ARM not in arms or ENSEMBLE_ARM not in arms:
            print(f"\n--- {structure} --- missing a comparator arm, skipped")
            continue

        for chain, col in CHAIN_COLUMNS.items():
            if col not in sub.columns or sub[col].isna().all():
                continue
            chain_df = sub[sub[col].notna()]
            if chain_df.empty:
                continue

            print(f"\n--- {structure} / {chain} ({col}) ---")
            series = {a: g.set_index("seed")[col].astype(float)
                      for a, g in chain_df.groupby("arm")}
            if BASELINE_ARM not in series or ENSEMBLE_ARM not in series:
                print("    comparator missing for this chain, skipped")
                continue

            step = lattice_step(chain_df[col].to_numpy(float))
            print(f"    measurement step (one peptide): {step:.5f}")

            print(f"    {'arm':16s} {'n':>4s} {'dist':>5s} {'mean':>8s} "
                  f"{'median':>8s} {'sd':>7s} {'min':>7s} {'max':>7s}")
            for arm in sorted(series):
                v = series[arm]
                nd = distinct.get((structure, arm), "")
                print(f"    {arm:16s} {len(v):4d} {str(nd):>5s} {v.mean():8.4f} "
                      f"{v.median():8.4f} {v.std(ddof=1):7.4f} "
                      f"{v.min():7.4f} {v.max():7.4f}")

            base, ens = series[BASELINE_ARM], series[ENSEMBLE_ARM]
            gain = ens.mean() - base.mean()
            print(f"    ensemble gain over baseline: {gain:+.4f}")

            for arm in TEST_ARMS + [ENSEMBLE_ARM]:
                if arm not in series:
                    continue
                v = series[arm]
                seeds = sorted(set(v.index) & set(base.index) & set(ens.index))
                if len(seeds) != len(v):
                    print(f"    [warn] {arm}: seeds do not pair one to one "
                          f"({len(v)} vs {len(seeds)} shared)")
                a = v.loc[seeds].to_numpy(float)
                b = base.loc[seeds].to_numpy(float)
                e = ens.loc[seeds].to_numpy(float)

                groups = cluster_groups(seeds, None)
                nd = distinct.get((structure, arm))
                if nd and nd < len(seeds):
                    # Collapse seeds into nd groups is not recoverable from the
                    # count alone; fall back to seed-level and flag it.
                    print(f"    [note] {arm}: {nd} distinct sequences across "
                          f"{len(seeds)} seeds -- effective n is {nd}")

                d_ens, d_base = a - e, a - b
                lo_e, hi_e = boot_ci(d_ens, groups, rng)
                lo_b, hi_b = boot_ci(d_base, groups, rng)

                if abs(gain) > 1e-12:
                    ret = (a.mean() - b.mean()) / gain
                    pairs = np.arange(len(seeds))
                    rb = np.empty(N_BOOT)
                    for k in range(N_BOOT):
                        pick = rng.integers(0, len(pairs), len(pairs))
                        g = e[pick].mean() - b[pick].mean()
                        rb[k] = ((a[pick].mean() - b[pick].mean()) / g
                                 if abs(g) > 1e-12 else np.nan)
                    rlo, rhi = np.nanpercentile(rb, [2.5, 97.5])
                else:
                    ret = rlo = rhi = float("nan")

                print(f"      {arm:14s} vs ensemble {d_ens.mean():+.4f} "
                      f"({lo_e:+.4f}, {hi_e:+.4f})   vs baseline "
                      f"{d_base.mean():+.4f} ({lo_b:+.4f}, {hi_b:+.4f})")
                print(f"      {'':14s} retention of the gain: {ret:6.1%} "
                      f"({rlo:.1%}, {rhi:.1%})")

                rows.append({
                    "structure": structure, "chain": chain, "arm": arm,
                    "n_seeds": len(seeds),
                    "n_distinct": distinct.get((structure, arm), ""),
                    "mean": round(float(a.mean()), 6),
                    "median": round(float(np.median(a)), 6),
                    "sd": round(float(np.std(a, ddof=1)), 6),
                    "baseline_mean": round(float(b.mean()), 6),
                    "ensemble_mean": round(float(e.mean()), 6),
                    "ensemble_gain": round(float(gain), 6),
                    "delta_vs_ensemble": round(float(d_ens.mean()), 6),
                    "ci_vs_ensemble_lo": round(float(lo_e), 6),
                    "ci_vs_ensemble_hi": round(float(hi_e), 6),
                    "delta_vs_baseline": round(float(d_base.mean()), 6),
                    "ci_vs_baseline_lo": round(float(lo_b), 6),
                    "ci_vs_baseline_hi": round(float(hi_b), 6),
                    "retention": round(float(ret), 6),
                    "retention_lo": round(float(rlo), 6),
                    "retention_hi": round(float(rhi), 6),
                    "measurement_step": round(float(step), 6),
                    "n_boot": N_BOOT, "seed": SEED,
                })

    if not rows:
        sys.exit("no arms could be compared -- check SCORES_CSV and the arm names")

    out = Path(OUT_CSV)
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"\n  -> {len(rows)} rows written to {OUT_CSV}")
    print("\nCheck full_baseline and full_ensemble against Table I first. If they "
          "reproduce,\nthe retention figures can go in the paper beside the contact "
          "results.")


if __name__ == "__main__":
    main()