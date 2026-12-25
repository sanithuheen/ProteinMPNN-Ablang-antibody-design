"""Summarise the matched decode-loop OASis comparison.

Reporting follows analysis/notes/statistics-review.md: lead with the separation and the
effect size, show how few distinct values the measure takes, and do not lean on a p value
whose precision the data cannot support.
"""
import sys, os, glob
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

OUT = sys.argv[1]

def load(d):
    rows = []
    for p in sorted(glob.glob(os.path.join(d, "*_oasis.xlsx"))):
        b = os.path.basename(p).replace("_oasis.xlsx", "")
        ov = pd.read_excel(p, "Overview")
        struct = b.split("_")[0]
        arm = "ensemble" if "ensemble" in b else "baseline"
        for _, r in ov.iterrows():
            rows.append(dict(file=b, structure=struct, arm=arm,
                             antibody=r["Antibody"],
                             heavy=r.get("Heavy OASis Identity"),
                             light=r.get("Light OASis Identity"),
                             whole=r.get("OASis Identity")))
    return pd.DataFrame(rows)

def hodges_lehmann(a, b):
    return float(np.median(np.subtract.outer(b, a).ravel()))

def report(df, label):
    print("\n" + "=" * 78)
    print(label)
    print("=" * 78)
    for struct in sorted(df.structure.unique()):
        d = df[df.structure == struct]
        chains = ["heavy"] + (["light"] if d["light"].notna().any() else [])
        for ch in chains:
            a = d[d.arm == "baseline"][ch].dropna().values
            b = d[d.arm == "ensemble"][ch].dropna().values
            if len(a) == 0 or len(b) == 0:
                print("  %s %-6s: only one arm present (n_base=%d n_ens=%d)"
                      % (struct, ch, len(a), len(b)))
                continue
            u, p = mannwhitneyu(a, b, alternative="two-sided")
            rb = 2.0 * u / (len(a) * len(b)) - 1.0
            overlap = max(a.min(), b.min()) <= min(a.max(), b.max())
            print("  %s %s" % (struct, ch.upper()))
            print("    baseline n=%-4d mean %.4f  median %.4f  range %.4f-%.4f  %d distinct"
                  % (len(a), a.mean(), np.median(a), a.min(), a.max(), len(set(a))))
            print("    ensemble n=%-4d mean %.4f  median %.4f  range %.4f-%.4f  %d distinct"
                  % (len(b), b.mean(), np.median(b), b.min(), b.max(), len(set(b))))
            print("    shift (Hodges-Lehmann, ensemble - baseline) %+.4f  (%+.2f pts)"
                  % (hodges_lehmann(a, b), 100 * hodges_lehmann(a, b)))
            print("    rank-biserial %+.3f   ranges overlap: %s" % (-rb, overlap))
            print("    Mann-Whitney U=%.1f  p=%.3g  <- see caveat below" % (u, p))

df = load(OUT)
if len(df) == 0:
    print("no workbooks in", OUT); raise SystemExit(1)
print("loaded %d rows from %s: %s" % (len(df), OUT, sorted(df.file.unique())))
report(df, "Matched decode-loop comparison, per chain")
df.to_csv(os.path.join(OUT, "matched_oasis_perchain.csv"), index=False)
print("\nwrote", os.path.join(OUT, "matched_oasis_perchain.csv"))
print("""
Caveat on the p values. Each OASis identity is a count of human 9-mers over a fixed
denominator, so the measure is quantised and takes few distinct values. When the two arms do
not overlap at all, U is at its extreme by construction and the p value only restates the
separation. Report the separation and the shift; treat the p value as a formality.""")
