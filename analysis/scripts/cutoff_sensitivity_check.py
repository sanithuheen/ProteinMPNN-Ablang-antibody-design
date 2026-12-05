"""Why does 9NFU's preserved-3A U statistic not move across contact cutoffs?

Hypothesis: the contact residues ADDED when the cutoff widens are preserved at
3 A in every design of BOTH arms. Adding the same constant to every design's
numerator while the denominator grows is a strictly monotone transform of each
design's rate, so all ranks and all ties are unchanged, and therefore U and p
are identical. Test: predict the wider-cutoff mean from the narrower one under
that assumption, and compare with the reported mean.
"""
import csv, sys

rows = list(csv.DictReader(open(sys.argv[1])))
S = [r for r in rows if r["measure"] == "preserved_3A_rate"]
by = {}
for r in S:
    by.setdefault(r["structure"], {})[float(r["cutoff_angstrom"])] = r

for struct in ("9NFU", "9NH7"):
    d = by[struct]
    cuts = sorted(d)
    print("=== %s" % struct)
    print("  %-6s %-3s %-9s %-9s %-10s %s" % ("cutoff", "n", "mean_base", "mean_ens", "U", "p"))
    for c in cuts:
        r = d[c]
        print("  %-6.1f %-3s %-9s %-9s %-10s %s" % (
            c, r["n_contact_residues"], r["mean_a_pct"], r["mean_b_pct"],
            r["u_a_first"], "%.3g" % float(r["p_asymptotic"])))
    print("  prediction if every ADDED residue is preserved in every design:")
    for i in range(len(cuts) - 1):
        c0, c1 = cuts[i], cuts[i + 1]
        r0, r1 = d[c0], d[c1]
        n0, n1 = int(r0["n_contact_residues"]), int(r1["n_contact_residues"])
        add = n1 - n0
        for arm, key in (("baseline", "mean_a_pct"), ("ensemble", "mean_b_pct")):
            k0 = float(r0[key]) / 100.0 * n0
            pred = (k0 + add) / n1 * 100.0
            obs = float(r1[key])
            flag = "MATCH" if abs(pred - obs) < 0.05 else "no  (gap %+.2f pts)" % (obs - pred)
            print("    %.1f->%.1f  +%d res  %-9s predicted %6.2f%%  observed %6.2f%%  %s"
                  % (c0, c1, add, arm, pred, obs, flag))
    same = len({r["u_a_first"] for r in d.values()}) == 1
    print("  U identical across all cutoffs: %s" % same)
    print()
