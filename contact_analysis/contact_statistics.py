"""
STEP 7 -- the four antigen-contact Mann-Whitney tests.

Reads contact_analysis/contact_per_design.csv (written by Stage B of
compute_contacts.py) and runs the four tests the manuscript reports:

    9NH7  3 A preservation rate      baseline vs ensemble
    9NH7  sequence conservation rate  baseline vs ensemble
    9NFU  3 A preservation rate      baseline vs ensemble
    9NFU  sequence conservation rate  baseline vs ensemble

Design decisions, all taken from the manuscript so this script cannot drift
away from what the paper says:

  * Two-sided Mann-Whitney U (Mann & Whitney, 1947), per structure, never
    pooled. n = 100 designs per arm.
  * U is computed with the BASELINE FIRST. The test and the p-value do not
    depend on argument order, but the sign of U and of every derived effect
    size does. The manuscript states this convention and the saved statistics
    (7,758; 7,972; 9,839; 2,414) follow it, so the script prints the
    convention on every run and will not let it flip silently.
  * These four tests are reported with UNCORRECTED p-values and are identified
    as such in the Results. A Benjamini-Hochberg q is printed alongside for
    reference only -- it is not the reported value.
  * The rates are fractions out of 14 contact residues, so they take few
    distinct values and ties are heavy. The primary p-value is therefore a
    100,000-permutation test over U, with the tie-corrected asymptotic value
    reported beside it, matching how the humanness comparisons are handled.
  * Effect sizes: Hodges-Lehmann shift (Hodges & Lehmann, 1963) with a 95%
    percentile bootstrap interval from 10,000 resamples (Efron, 1979), the
    rank-biserial correlation (equal to Cliff's delta) and the common-language
    effect size.

Requires: numpy, scipy, pandas  ->  pip install numpy scipy pandas

Outputs
  contact_analysis/contact_statistics.csv    one row per test
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, rankdata


# ==========================================================================
# EDIT EVERYTHING IN THIS BLOCK
# ==========================================================================

IN_CSV = "contact_analysis/contact_per_design.csv"
OUT_CSV = "contact_analysis/contact_statistics.csv"

# The two arms, in the order U is computed. BASELINE FIRST -- see the header.
ARM_A = "baseline"
ARM_B = "ensemble"

# The measures tested. The 2 A preservation rate is reported descriptively
# only, so it is NOT in this list; add it here only if that changes.
MEASURES = {
    "preserved_3A_rate": "3 A preservation rate",
    "identity_conserved_rate": "sequence conservation rate",
}

N_PERMUTATIONS = 100_000
N_BOOTSTRAP = 10_000
RANDOM_SEED = 0                 # fixed so the run is reproducible

# The four U statistics saved from the original run, for reference. The
# pairing of value to test is not recorded, so the script prints the set and
# leaves the matching to you rather than guessing it.
PUBLISHED_U = (7758, 7972, 9839, 2414)

# ==========================================================================
# No edits needed below here
# ==========================================================================


def hodges_lehmann(a, b):
    """Median of all pairwise differences a_i - b_j (so: ARM_A minus ARM_B)."""
    return float(np.median(a[:, None] - b[None, :]))


def hl_bootstrap_ci(a, b, n_boot, rng, alpha=0.05):
    """Percentile bootstrap interval for the Hodges-Lehmann shift."""
    na, nb = len(a), len(b)
    shifts = np.empty(n_boot)
    for i in range(n_boot):
        shifts[i] = hodges_lehmann(a[rng.integers(0, na, na)],
                                   b[rng.integers(0, nb, nb)])
    lo, hi = np.percentile(shifts, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return float(lo), float(hi)


def permutation_p(a, b, n_perm, rng):
    """
    Two-sided permutation p-value over U, tie-aware.

    Ranks are computed once on the pooled data (so ties are handled exactly as
    the rank-sum test handles them), then group labels are reshuffled. The
    statistic is |U - n1*n2/2|, which is symmetric, giving a two-sided test.
    """
    n1, n2 = len(a), len(b)
    pooled = np.concatenate([a, b])
    ranks = rankdata(pooled)
    centre = n1 * n2 / 2.0

    u_obs = ranks[:n1].sum() - n1 * (n1 + 1) / 2.0
    obs = abs(u_obs - centre)

    n_total = n1 + n2
    n_at_least, chunk = 0, 10_000
    done = 0
    while done < n_perm:
        batch = min(chunk, n_perm - done)
        # one random permutation of the labels per row
        order = np.argsort(rng.random((batch, n_total)), axis=1)
        taken = ranks[order[:, :n1]].sum(axis=1)
        u_perm = taken - n1 * (n1 + 1) / 2.0
        n_at_least += int(np.sum(np.abs(u_perm - centre) >= obs - 1e-9))
        done += batch

    # add-one estimator: never reports an impossible p of exactly zero
    return (n_at_least + 1) / (n_perm + 1), float(u_obs)


def benjamini_hochberg(pvals):
    """BH-adjusted q values, in the input order."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    running = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        running = min(running, p[i] * n / (rank + 1))
        q[i] = running
    return q


def main():
    path = Path(IN_CSV)
    if not path.exists():
        print(f"Cannot find {IN_CSV}. Run compute_contacts.py (Stage B) first.")
        return 1

    df = pd.read_csv(path)
    rng = np.random.default_rng(RANDOM_SEED)

    print("=" * 78)
    print("STEP 7 -- antigen-contact Mann-Whitney tests")
    print("=" * 78)
    print(f"  U is computed with {ARM_A.upper()} FIRST, so U/(n1*n2) reads as")
    print(f"  the probability that a random {ARM_A} design scores above a")
    print(f"  random {ARM_B} design.")
    print(f"  Two-sided. Per structure, never pooled. p-values UNCORRECTED, as")
    print(f"  the manuscript states for this family.")
    print(f"  {N_PERMUTATIONS:,} permutations, {N_BOOTSTRAP:,} bootstrap "
          f"resamples, seed {RANDOM_SEED}.")

    results = []
    for struct in sorted(df["structure"].unique()):
        for col, label in MEASURES.items():
            sub = df[df["structure"] == struct]
            a = sub.loc[sub["method"] == ARM_A, col].to_numpy(dtype=float)
            b = sub.loc[sub["method"] == ARM_B, col].to_numpy(dtype=float)
            if len(a) == 0 or len(b) == 0:
                print(f"\n  [skip] {struct} {label}: one arm missing")
                continue

            n1, n2 = len(a), len(b)

            # scipy, baseline first -- U corresponds to the FIRST argument
            res = mannwhitneyu(a, b, alternative="two-sided",
                               method="asymptotic")
            u_stat, p_asym = float(res.statistic), float(res.pvalue)

            p_perm, u_check = permutation_p(a, b, N_PERMUTATIONS, rng)
            if abs(u_check - u_stat) > 1e-6:
                print(f"  [WARN] U mismatch between scipy ({u_stat}) and the "
                      f"permutation routine ({u_check})")

            hl = hodges_lehmann(a, b)
            lo, hi = hl_bootstrap_ci(a, b, N_BOOTSTRAP, rng)

            cles = u_stat / (n1 * n2)
            r_rb = 2.0 * cles - 1.0

            n_ties = len(a) + len(b) - len(np.unique(np.concatenate([a, b])))

            print(f"\n  --- {struct}  {label} ---")
            print(f"    n: {ARM_A} {n1}, {ARM_B} {n2}"
                  f"   distinct values pooled: "
                  f"{len(np.unique(np.concatenate([a, b])))}")
            print(f"    median: {ARM_A} {np.median(a):.4f}, "
                  f"{ARM_B} {np.median(b):.4f}")
            print(f"    mean:   {ARM_A} {a.mean():.4f}, "
                  f"{ARM_B} {b.mean():.4f}")
            print(f"    U ({ARM_A} first) = {u_stat:,.1f}   of a possible "
                  f"{n1 * n2:,}")
            print(f"    p (permutation, primary) = {p_perm:.2e}")
            print(f"    p (asymptotic, tie-corrected) = {p_asym:.3e}")
            print(f"    Hodges-Lehmann shift ({ARM_A} - {ARM_B}) = "
                  f"{hl:+.4f}  (95% CI {lo:+.4f}, {hi:+.4f})")
            print(f"    rank-biserial r = {r_rb:+.3f}    CLES = {cles:.3f}")

            results.append({
                "structure": struct,
                "measure": col,
                "measure_label": label,
                "u_convention": f"{ARM_A}_first",
                "n_a": n1,
                "n_b": n2,
                "median_a": round(float(np.median(a)), 6),
                "median_b": round(float(np.median(b)), 6),
                "mean_a": round(float(a.mean()), 6),
                "mean_b": round(float(b.mean()), 6),
                "U": round(u_stat, 1),
                "U_max": n1 * n2,
                "p_permutation": p_perm,
                "p_asymptotic_tie_corrected": p_asym,
                "hl_shift_a_minus_b": round(hl, 6),
                "hl_ci_low": round(lo, 6),
                "hl_ci_high": round(hi, 6),
                "rank_biserial_r": round(r_rb, 4),
                "cles": round(cles, 4),
                "n_tied_observations": int(n_ties),
            })

    if not results:
        print("\nNo tests were run.")
        return 1

    # BH q values for reference only -- the paper reports these four uncorrected
    qs = benjamini_hochberg([r["p_permutation"] for r in results])
    for r, q in zip(results, qs):
        r["q_bh_reference_only"] = float(q)

    out = pd.DataFrame(results)
    Path(OUT_CSV).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT_CSV, index=False)

    print("\n" + "=" * 78)
    print("SUMMARY")
    print("=" * 78)
    print(f"  {'structure':9s} {'measure':28s} {'U':>9s} "
          f"{'p (perm)':>11s} {'HL shift':>10s}  direction")
    for r in results:
        direction = (f"{ARM_A} higher" if r["hl_shift_a_minus_b"] > 0
                     else f"{ARM_B} higher" if r["hl_shift_a_minus_b"] < 0
                     else "no shift")
        print(f"  {r['structure']:9s} {r['measure_label']:28s} "
              f"{r['U']:9,.0f} {r['p_permutation']:11.2e} "
              f"{r['hl_shift_a_minus_b']:+10.4f}  {direction}")

    print(f"\n  U statistics from this run: "
          f"{', '.join(f'{r['U']:,.0f}' for r in results)}")
    print(f"  U statistics saved from the original run: "
          f"{', '.join(f'{u:,}' for u in PUBLISHED_U)}")
    print("  The original run did not record which U belongs to which test, so")
    print("  match them yourself before comparing. A U that differs is not")
    print("  automatically an error: the 9NH7 contact set changed from 15 to 14")
    print("  residues, so every rate on that structure has a new denominator.")

    print(f"\n  -> {len(results)} rows written to {OUT_CSV}")
    print("\n  Note for the write-up: the permutation p-value has a floor of")
    print(f"  1/({N_PERMUTATIONS:,}+1) = {1 / (N_PERMUTATIONS + 1):.1e}. A value")
    print("  at that floor is a limit of the resampling budget, not a")
    print("  measurement -- report it as an upper bound, as the humanness")
    print("  comparisons already do.")
    return 0


if __name__ == "__main__":
    sys.exit(main())