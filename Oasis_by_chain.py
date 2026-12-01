"""
Humanness by chain: descriptives + nine-contrast Mann-Whitney with one BH family.

Reads the raw BioPhi workbooks in Oasis_compute/output/, pulls Heavy OASis
Identity (9NH7 + 9NFU) and Light OASis Identity (9NFU only) from the per-design
Overview sheet, and emits Table 1 and Table 2 ready to paste.

The light scores are already in these workbooks: the _VH/_VL suffixes written by
Oasis_compute_*.py follow BioPhi's pairing convention, so BioPhi rescored each
scFv as one paired antibody and returned both chain columns. Only the summary
CSVs dropped them.

Run from the repository root:
    python oasis_by_chain.py

Requires: pandas, numpy, scipy, openpyxl
"""

from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

# ----------------------------------------------------------------- CONFIG ---
OUT_DIR = Path("Oasis_compute/output")

WORKBOOKS = {
    ("9NH7", "ProteinMPNN"): OUT_DIR / "oasis_output_proteinmpnn/9NH7_ProteinMPNN_oasis.xlsx",
    ("9NH7", "Ensemble"):    OUT_DIR / "oasis_output_ensemble/9NH7_ensemble_oasis.xlsx",
    ("9NH7", "AbMPNN"):      OUT_DIR / "oasis_output_abmpnn/9NH7_AbMPNN_oasis.xlsx",
    ("9NFU", "ProteinMPNN"): OUT_DIR / "oasis_output_proteinmpnn/9NFU_ProteinMPNN_oasis.xlsx",
    ("9NFU", "Ensemble"):    OUT_DIR / "oasis_output_ensemble/9NFU_ensemble_oasis.xlsx",
    ("9NFU", "AbMPNN"):      OUT_DIR / "oasis_output_abmpnn/9NFU_AbMPNN_oasis.xlsx",
}

# (structure, chain) -> workbook column
ENDPOINTS = [
    ("9NH7", "Heavy", "Heavy OASis Identity"),
    ("9NFU", "Heavy", "Heavy OASis Identity"),
    ("9NFU", "Light", "Light OASis Identity"),
]

METHODS = ["ProteinMPNN", "Ensemble", "AbMPNN"]
SHEET = "Overview"
N_BOOT = 10_000          # matches the 95% percentile bootstrap stated in Methods
BOOT_SEED = 0            # fixed so the interval is reproducible
EXPECT_N = 100

# Published values, to confirm nothing drifted. Heavy only.
EXPECT_MEDIAN = {
    ("9NH7", "Heavy", "ProteinMPNN"): 0.5981, ("9NH7", "Heavy", "Ensemble"): 0.8131,
    ("9NH7", "Heavy", "AbMPNN"): 0.6262,      ("9NFU", "Heavy", "ProteinMPNN"): 0.6549,
    ("9NFU", "Heavy", "Ensemble"): 0.8584,    ("9NFU", "Heavy", "AbMPNN"): 0.7434,
}


# ------------------------------------------------------------------ LOAD ----
def load_scores():
    """Returns {(structure, chain, method): np.ndarray of per-design scores}."""
    scores = {}
    for (structure, method), path in WORKBOOKS.items():
        if not path.exists():
            raise FileNotFoundError(f"{path} not found - run this from the repo root")
        df = pd.read_excel(path, sheet_name=SHEET)
        for struct_e, chain, column in ENDPOINTS:
            if struct_e != structure:
                continue
            if column not in df.columns:
                raise KeyError(f"{path.name}: no '{column}' column. "
                               f"Found: {list(df.columns)}")
            vals = pd.to_numeric(df[column], errors="coerce").dropna().to_numpy()
            if len(vals) != EXPECT_N:
                raise ValueError(f"{path.name} / {column}: got {len(vals)} scored "
                                 f"designs, expected {EXPECT_N}")
            scores[(structure, chain, method)] = vals
    return scores


# ------------------------------------------------------------ STATISTICS ----
def hodges_lehmann(a, b):
    """Median of all pairwise differences a_i - b_j."""
    return float(np.median(np.subtract.outer(a, b).ravel()))


def hl_bootstrap_ci(a, b, n_boot=N_BOOT, seed=BOOT_SEED, alpha=0.05):
    """Percentile bootstrap interval on the HL shift, resampling both arms."""
    rng = np.random.default_rng(seed)
    shifts = np.empty(n_boot)
    for i in range(n_boot):
        shifts[i] = hodges_lehmann(rng.choice(a, size=len(a), replace=True),
                                   rng.choice(b, size=len(b), replace=True))
    return (float(np.quantile(shifts, alpha / 2)),
            float(np.quantile(shifts, 1 - alpha / 2)))


def benjamini_hochberg(pvals):
    """BH-adjusted q values, order preserved."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.minimum(ranked, 1.0)
    return q


def contrast(a, b):
    """Mann-Whitney U oriented A-vs-B, plus effect sizes. p is tie-corrected
    asymptotic - the estimator tabulated in Table 2."""
    n1, n2 = len(a), len(b)
    u, p = mannwhitneyu(a, b, alternative="two-sided", method="asymptotic")
    cles = u / (n1 * n2)
    return {
        "U": float(u),
        "p": float(p),
        "r": float(2 * cles - 1),          # rank-biserial = Cliff's delta
        "CLES": float(cles),
        "separated": bool(u == n1 * n2 or u == 0),
    }


# ------------------------------------------------------------------ MAIN ----
def main():
    scores = load_scores()

    # ---- Table 1: descriptives
    rows = []
    for structure, chain, _ in ENDPOINTS:
        for method in METHODS:
            v = scores[(structure, chain, method)]
            q1, q3 = np.percentile(v, [25, 75])
            rows.append({
                "Structure": structure, "Chain": chain, "Method": method,
                "n": len(v),
                "Mean": round(float(v.mean()), 4),
                "Median": round(float(np.median(v)), 4),
                "SD": round(float(v.std(ddof=1)), 4),
                "IQR": f"{q1:.4f}-{q3:.4f}",
                "Range": f"{v.min():.4f}-{v.max():.4f}",
            })
    table1 = pd.DataFrame(rows)

    # ---- Table 2: nine contrasts, ONE BH family
    pairs = [("Ensemble", "ProteinMPNN"), ("Ensemble", "AbMPNN"), ("AbMPNN", "ProteinMPNN")]
    rows = []
    for structure, chain, _ in ENDPOINTS:
        for m_a, m_b in pairs:
            a, b = scores[(structure, chain, m_a)], scores[(structure, chain, m_b)]
            st = contrast(a, b)
            lo, hi = hl_bootstrap_ci(a, b)
            rows.append({
                "Structure": structure, "Chain": chain,
                "Comparison": f"{m_a} vs {m_b}",
                "Median (A)": round(float(np.median(a)), 4),
                "Median (B)": round(float(np.median(b)), 4),
                "HL shift": round(hodges_lehmann(a, b), 4),
                "CI low": round(lo, 4), "CI high": round(hi, 4),
                "U": int(st["U"]), "p": st["p"],
                "r": round(st["r"], 3), "CLES": round(st["CLES"], 2),
                "Completely separated": st["separated"],
            })
    table2 = pd.DataFrame(rows)
    table2.insert(table2.columns.get_loc("r"), "q", benjamini_hochberg(table2["p"]))

    # ---- checks
    print("=" * 72)
    print("CHECK 1 - heavy medians against the published Table 1")
    for (structure, chain, method), expected in EXPECT_MEDIAN.items():
        got = float(np.median(scores[(structure, chain, method)]))
        flag = "ok" if abs(got - expected) < 5e-4 else "MISMATCH"
        print(f"  {structure:5s} {chain:5s} {method:12s} got {got:.4f} "
              f"expected {expected:.4f}  [{flag}]")

    n_sep = int(table2["Completely separated"].sum())
    print()
    print("CHECK 2 - completely separated contrasts (U = 10,000 or 0)")
    print(f"  {n_sep} of 9. The paragraph under Table 2 currently says 'four'.")
    for _, r in table2[table2["Completely separated"]].iterrows():
        print(f"    {r['Structure']} {r['Chain']:5s} {r['Comparison']}")
    print()
    print("CHECK 3 - BH family size:", len(table2), "(must be 9)")
    print("=" * 72)
    print()

    with pd.option_context("display.width", 200, "display.max_columns", None):
        print("TABLE 1 - descriptives\n")
        print(table1.to_markdown(index=False))
        print("\n\nTABLE 2 - comparisons (q = BH over all nine)\n")
        print(table2.to_markdown(index=False, floatfmt=".4g"))

    table1.to_csv("oasis_table1_by_chain.csv", index=False)
    table2.to_csv("oasis_table2_by_chain.csv", index=False)
    print("\nWritten: oasis_table1_by_chain.csv, oasis_table2_by_chain.csv")


if __name__ == "__main__":
    main()