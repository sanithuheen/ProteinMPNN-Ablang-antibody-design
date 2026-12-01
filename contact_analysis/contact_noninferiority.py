#!/usr/bin/env python3
"""
Noninferiority intervals for the antigen-contact endpoints.

Estimator : difference in arm means, ensemble minus baseline (percentage points)
Interval  : BCa bootstrap, 10,000 resamples, arms resampled independently
Margin    : Delta = 100/14 = 7.1429 pp (one contact residue out of 14)

Hodges-Lehmann is deliberately NOT used here: per-design rates are multiples of
1/14, so the HL estimator and its interval are quantised at the margin width.

Usage:
    python3 contact_noninferiority.py <input.csv> [-o out.csv]

Edit the CONFIG block to match your column names, then run.
"""

import argparse
import sys
import warnings

import numpy as np
import pandas as pd
from scipy import stats

# ----------------------------------------------------------------------------
# CONFIG 
# ----------------------------------------------------------------------------

INPUT_MODE = "design"

COL_STRUCTURE = "structure"
COL_METHOD    = "method"
COL_DESIGN    = "design_id"

BASELINE_LABEL = "baseline"
ENSEMBLE_LABEL = "ensemble"

ENDPOINTS = {
    "Preserved, 3 A":     "preserved_3A_rate",
    "Preserved, 2 A":     "preserved_2A_rate",
    "Identity conserved": "identity_conserved_rate",
}

STRUCTURES = ["9NH7", "9NFU"]

N_CONTACT_RESIDUES = 14
N_RESAMPLES = 10_000
SEED = 42
CONFIDENCE = 0.95

DELTA = 100.0 / N_CONTACT_RESIDUES  # 7.1429 pp

# Published Table 6 values for the reproduction check (ensemble minus baseline).
PUBLISHED_DIFF = {
    ("9NH7", "Preserved, 3 A"):     -24.42,
    ("9NH7", "Preserved, 2 A"):     -27.36,
    ("9NH7", "Identity conserved"):  +1.22,
    ("9NFU", "Preserved, 3 A"):      +1.21,
    ("9NFU", "Preserved, 2 A"):     +18.79,
    ("9NFU", "Identity conserved"): +17.86,
}

# ----------------------------------------------------------------------------


def fail(msg):
    sys.exit("ERROR: " + msg)


def load(path):
    df = pd.read_csv(path)
    needed = [COL_STRUCTURE, COL_METHOD] + list(ENDPOINTS.values())
    if INPUT_MODE == "residue":
        needed.append(COL_DESIGN)
    missing = [c for c in needed if c not in df.columns]
    if missing:
        fail(
            "columns not found: %s\nColumns present: %s\n"
            "Fix the CONFIG block at the top of this script."
            % (", ".join(missing), ", ".join(df.columns))
        )

    if INPUT_MODE == "residue":
        # Collapse per-residue flags to a per-design percentage.
        grp = df.groupby([COL_STRUCTURE, COL_METHOD, COL_DESIGN], as_index=False)
        df = grp[list(ENDPOINTS.values())].mean()
        for c in ENDPOINTS.values():
            df[c] = df[c] * 100.0
    else:
        # Accept fractions or percentages; normalise to percentages.
        for c in ENDPOINTS.values():
            if df[c].max() <= 1.0:
                df[c] = df[c] * 100.0
    return df


def arm(df, structure, method, col):
    v = df.loc[
        (df[COL_STRUCTURE] == structure) & (df[COL_METHOD] == method), col
    ].to_numpy(dtype=float)
    return v[~np.isnan(v)]


def quantisation_note(values):
    """How many values are NOT multiples of 100/14, within tolerance."""
    steps = values / DELTA
    off = np.abs(steps - np.round(steps)) > 1e-3
    return int(off.sum())


def bca_interval(ens, base):
    def statistic(a, b, axis=-1):
        return np.mean(a, axis=axis) - np.mean(b, axis=axis)

    rng = np.random.default_rng(SEED)
    for method in ("BCa", "percentile"):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                res = stats.bootstrap(
                    (ens, base),
                    statistic,
                    n_resamples=N_RESAMPLES,
                    confidence_level=CONFIDENCE,
                    method=method,
                    vectorized=True,
                    paired=False,
                    random_state=rng,
                )
            return res.confidence_interval.low, res.confidence_interval.high, method
        except Exception as exc:  # degenerate statistic, scipy version, etc.
            last = exc
            rng = np.random.default_rng(SEED)
    fail("bootstrap failed for both BCa and percentile: %s" % last)


def welch_interval(ens, base):
    n1, n2 = len(ens), len(base)
    d = ens.mean() - base.mean()
    se = np.sqrt(ens.var(ddof=1) / n1 + base.var(ddof=1) / n2)
    if se == 0:
        return d, d, np.inf
    dof = se**4 / (
        (ens.var(ddof=1) / n1) ** 2 / (n1 - 1)
        + (base.var(ddof=1) / n2) ** 2 / (n2 - 1)
    )
    t = stats.t.ppf(0.5 + CONFIDENCE / 2, dof)
    return d - t * se, d + t * se, dof


def verdict(low, high):
    """Unfavourable direction is negative: ensemble preserving fewer contacts."""
    if low >= -DELTA and high <= DELTA:
        return "EQUIVALENT"
    if low >= -DELTA:
        return "SUPERIOR" if low > DELTA else "NONINFERIOR"
    if high < -DELTA:
        return "INFERIOR"
    return "INDETERMINATE"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input", help="per-design (or per-residue) contact table CSV")
    ap.add_argument("-o", "--output", default="contact_noninferiority.csv")
    args = ap.parse_args()

    df = load(args.input)
    rows = []

    print("\nDelta = %.4f pp (one residue of %d)   seed = %d   resamples = %d\n"
          % (DELTA, N_CONTACT_RESIDUES, SEED, N_RESAMPLES))

    for structure in STRUCTURES:
        for label, col in ENDPOINTS.items():
            base = arm(df, structure, BASELINE_LABEL, col)
            ens = arm(df, structure, ENSEMBLE_LABEL, col)

            if len(base) == 0 or len(ens) == 0:
                fail("no rows for %s / %s (check BASELINE_LABEL / ENSEMBLE_LABEL "
                     "against the values in your %s column)"
                     % (structure, label, COL_METHOD))
            if len(base) != 100 or len(ens) != 100:
                print("  WARNING %s %s: n = %d baseline, %d ensemble (expected 100 each)"
                      % (structure, label, len(base), len(ens)))

            off = quantisation_note(np.concatenate([base, ens]))
            if off:
                print("  WARNING %s %s: %d values are not multiples of %.4f pp -- "
                      "the contact set may not be %d residues here."
                      % (structure, label, off, DELTA, N_CONTACT_RESIDUES))

            diff = ens.mean() - base.mean()
            lo, hi, method = bca_interval(ens, base)
            wlo, whi, _ = welch_interval(ens, base)

            pub = PUBLISHED_DIFF.get((structure, label))
            drift = abs(diff - pub) if pub is not None else float("nan")

            rows.append(dict(
                structure=structure,
                measure=label,
                n_baseline=len(base),
                n_ensemble=len(ens),
                mean_baseline=round(base.mean(), 4),
                mean_ensemble=round(ens.mean(), 4),
                diff_pp=round(diff, 4),
                ci_low=round(lo, 4),
                ci_high=round(hi, 4),
                ci_method=method,
                welch_low=round(wlo, 4),
                welch_high=round(whi, 4),
                delta_pp=round(DELTA, 4),
                verdict=verdict(lo, hi),
                published_diff_pp=pub,
                drift_vs_published=round(drift, 4) if pub is not None else None,
                nonquantised_values=off,
            ))

    out = pd.DataFrame(rows)
    out.to_csv(args.output, index=False)

    show = out[["structure", "measure", "mean_baseline", "mean_ensemble",
                "diff_pp", "ci_low", "ci_high", "verdict",
                "published_diff_pp", "drift_vs_published"]]
    print(show.to_string(index=False))
    print("\nWrote %s" % args.output)

    bad = out[out["drift_vs_published"].notna() & (out["drift_vs_published"] > 0.5)]
    if len(bad):
        print("\n*** %d row(s) differ from the published Table 6 difference by more "
              "than 0.5 pp. The table being read may not be the one Table 6 was "
              "built from. Resolve before using these intervals." % len(bad))


if __name__ == "__main__":
    main()