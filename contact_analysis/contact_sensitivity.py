"""
STEP 9 -- cutoff sensitivity for the antigen-contact analysis.

The 5.0 A contact cutoff is an operational parameter chosen for this analysis,
not the definition used by Bennett et al. (2025). The manuscript already says
results should be read as conditional on it. This script answers the obvious
follow-up: does the conclusion depend on the number?

It re-runs the whole contact pipeline at each cutoff in CUTOFFS and reports,
for every structure and arm, the contact-set size, the 3 A preservation rate,
the sequence-conservation rate, and the Mann-Whitney result. If the ordering of
the arms is the same at every cutoff, the 5.0 A choice is not load-bearing and
that can be stated as a robustness check.

The 5.0 A acceptance checks in compute_contacts.py are specific to that cutoff,
so they are bypassed here -- a different cutoff is expected to give a different
contact count. That is the point of the sweep.

Run compute_contacts.py first: this script reuses its functions and its config,
so the two cannot drift apart.

Requires: numpy, scipy, biopython  ->  pip install numpy scipy biopython

Outputs
  contact_analysis/contact_sensitivity.csv
"""

import contextlib
import csv
import io
import sys
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

import compute_contacts as cc


# ==========================================================================
# EDIT EVERYTHING IN THIS BLOCK
# ==========================================================================

CUTOFFS = (4.0, 4.5, 5.0)       # 5.0 is the value reported in the manuscript
PRIMARY_CUTOFF = 5.0

OUT_CSV = "contact_analysis/contact_sensitivity.csv"

MEASURES = {
    "preserved_3A_rate": "3 A preservation",
    "identity_conserved_rate": "sequence conservation",
}

# ==========================================================================
# No edits needed below here
# ==========================================================================


def run_at_cutoff(cutoff):
    """Full Stage A + Stage B at one cutoff, with the 5.0 A checks bypassed."""
    cc.CONTACT_CUTOFF = cutoff
    rows, per_design, contact_counts = [], [], {}

    for struct in cc.REFERENCE_PDB:
        ctx = cc.reference_context(struct)
        # stage_a prints a full report and applies the 5.0 A acceptance checks;
        # both are suppressed here. Its contact set is all we want.
        with contextlib.redirect_stdout(io.StringIO()):
            contacts, _ = cc.stage_a(ctx)
            r, pd_rows = cc.stage_b(ctx, contacts)
        contact_counts[struct] = len(contacts)
        rows.extend(r)
        per_design.extend(pd_rows)

    return rows, per_design, contact_counts


def main():
    out_rows = []

    for cutoff in CUTOFFS:
        rows, per_design, counts = run_at_cutoff(cutoff)
        tag = "  <- reported" if cutoff == PRIMARY_CUTOFF else ""
        print("\n" + "=" * 74)
        print(f"CUTOFF {cutoff} A{tag}")
        print("=" * 74)
        print("  contact-set size: "
              + ", ".join(f"{s} {n}" for s, n in sorted(counts.items())))

        for struct in sorted(counts):
            sub = [r for r in per_design if r["structure"] == struct]
            print(f"\n  {struct}  (n = {counts[struct]} contact residues)")
            for col, label in MEASURES.items():
                a = np.array([r[col] for r in sub
                              if r["method"] == cc_arm_a()], dtype=float)
                b = np.array([r[col] for r in sub
                              if r["method"] == cc_arm_b()], dtype=float)
                if len(a) == 0 or len(b) == 0:
                    continue
                res = mannwhitneyu(a, b, alternative="two-sided",
                                   method="asymptotic")
                u, p = float(res.statistic), float(res.pvalue)
                if p >= 0.05:
                    direction = "no difference"
                elif a.mean() > b.mean():
                    direction = f"{cc_arm_a()} higher"
                else:
                    direction = f"{cc_arm_b()} higher"

                print(f"    {label:22s} "
                      f"{cc_arm_a()} {100 * a.mean():6.2f}%   "
                      f"{cc_arm_b()} {100 * b.mean():6.2f}%   "
                      f"U {u:8,.0f}  p {p:9.2e}  {direction}")

                out_rows.append({
                    "cutoff_angstrom": cutoff,
                    "structure": struct,
                    "measure": col,
                    "measure_label": label,
                    "n_contact_residues": counts[struct],
                    "mean_a_pct": round(100 * float(a.mean()), 2),
                    "mean_b_pct": round(100 * float(b.mean()), 2),
                    "u_a_first": round(u, 1),
                    "p_asymptotic": p,
                    "significant_at_0.05": int(p < 0.05),
                    "direction": direction,
                })

    Path(OUT_CSV).parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    # --- does the conclusion hold across cutoffs? ---
    print("\n" + "=" * 74)
    print("VERDICT -- is the 5.0 A choice load-bearing?")
    print("=" * 74)
    stable = True
    for struct in sorted({r["structure"] for r in out_rows}):
        for col, label in MEASURES.items():
            seen = [(r["cutoff_angstrom"], r["direction"]) for r in out_rows
                    if r["structure"] == struct and r["measure"] == col]
            directions = {d for _, d in seen}
            ok = len(directions) == 1
            stable &= ok
            detail = ", ".join(f"{c} A: {d}" for c, d in seen)
            print(f"  [{'STABLE' if ok else 'VARIES'}] {struct} {label}")
            if not ok:
                print(f"           {detail}")

    print()
    if stable:
        print("  Every conclusion is the same at 4.0, 4.5 and 5.0 A. The 5.0 A")
        print("  cutoff is not load-bearing, and this can be reported as a")
        print("  robustness check rather than left as an unexamined parameter.")
    else:
        print("  At least one conclusion changes with the cutoff. Report the")
        print("  sweep in the Results and say plainly which findings are")
        print("  conditional on 5.0 A -- do not present them as unqualified.")
    print(f"\n  -> {len(out_rows)} rows written to {OUT_CSV}")
    print("\n  Note: at the smallest cutoffs the contact set shrinks a lot, so")
    print("  each rate is a fraction of very few positions and is coarse. Read")
    print("  the direction, not the exact percentage.")
    return 0


def cc_arm_a():
    return "baseline"


def cc_arm_b():
    return "ensemble"


if __name__ == "__main__":
    sys.exit(main())