"""
STAGE D -- the last link in the chain, and it is ten lines of real work.

Stage C found that within the 9NH7 ensemble arm the designs split in two:
64 of 100 place CDR-H3 near the baseline, 36 of 100 swing (median rmsd_fw
5.38 A against 1.26 A). The discriminator is anchor 104: deposited 3.79 A
from its framework partners, 3.42 A in the designs that hold, 9.12 A in the
designs that swing, Spearman rho +0.751 against the displacement.

104 is the one CDR-H3 position that touches the camelid hallmark face.

What is still missing is the sequence cause. Stage B reports position 104 as
I -> I with a mean side-chain volume change of -32.8 A^3, which means the
distribution moved even though the modal residue did not. If the designs that
swing are the ones carrying a SMALL residue at 104 -- too short to reach its
partners -- the chain is complete:

    AbLang writes a small residue at 104
      -> the anchor cannot reach the hallmark face
        -> CDR-H3 swings as a body
          -> ten antigen contacts move with it

If the residue at 104 does not separate the two groups, the swing has another
cause and the paper must say the trigger is unidentified.

This is a cross-tabulation, nothing more. Seconds to run.

    python h3_anchor_residue.py --repo /path/to/repo

Requires the Stage C output in the same output directory.
"""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1 as THREE2ONE
from scipy.stats import mannwhitneyu

# Zamyatnin (1972) residue volumes, as used in Stage B.
VOL = dict(A=88.6, C=108.5, D=111.1, E=138.4, F=189.9, G=60.1, H=153.2,
           I=166.7, K=168.6, L=166.7, M=162.9, N=114.1, P=112.7, Q=143.8,
           R=173.4, S=89.0, T=116.1, V=140.0, W=227.8, Y=193.6)

CFG = {
    "9NH7": dict(pdb="baseline_pmpnn_results/9NH7/parse_input/9NH7_EBH.pdb", chain="E",
                 base="baseline_sequences/baseline_sequences_final_filled/9NH7_EBH.fa",
                 ens="ensemble_sequences/ensemble_sequences_final_filled/9NH7.fa",
                 anchors=[97, 98, 104, 111]),
    "9NFU": dict(pdb="RFDiffusion_structures/raw/9NFU.pdb", chain="C",
                 base="baseline_sequences/baseline_sequences_final_filled/9NFU.fa",
                 ens="ensemble_sequences/ensemble_sequences_final_filled/9NFU.fa",
                 anchors=[97, 99, 103, 104, 105, 106, 108]),
}

SWING_CUTOFF = 3.5      # A, the gap between the two modes found in Stage C


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(Path(__file__).resolve().parent.parent))
    ap.add_argument("--out", default=None)
    ap.add_argument("--struct", default="9NH7", choices=list(CFG))
    args = ap.parse_args()

    repo = Path(args.repo).resolve()
    out_dir = Path(args.out) if args.out else Path(__file__).resolve().parent / "output"
    cfg = CFG[args.struct]

    rb = pd.read_csv(out_dir / "h3_rigid_body.csv")
    rb = rb[rb.structure == args.struct]

    # first modelled residue number, for the fasta_index = resnum - first mapping
    res = [r for r in PDBParser(QUIET=True).get_structure(
        "x", repo / cfg["pdb"])[0][cfg["chain"]] if r.id[0] == " "]
    first = res[0].id[1]
    ref = {r.id[1]: THREE2ONE.get(r.get_resname(), "X") for r in res}

    lines = []

    def w(s=""):
        print(s)
        lines.append(s)

    w(f"Anchor residue identity against the CDR-H3 swing  [{args.struct}]")
    w("=" * 72)
    w(f"swing = rmsd_fw > {SWING_CUTOFF} A (the gap between the two Stage C modes)")
    w("")

    for arm, key in (("baseline", "base"), ("ensemble", "ens")):
        seqs = [str(r.seq) for r in SeqIO.parse(repo / cfg[key], "fasta")]
        sub = rb[rb.arm == arm].sort_values("design")
        if len(seqs) != len(sub):
            w(f"  [{arm}] {len(seqs)} sequences but {len(sub)} measured designs -- "
              f"joining on design index; check this if the counts differ")
        swing = (sub.rmsd_fw.values > SWING_CUTOFF)
        w(f"[{arm}]  {swing.sum()} of {len(swing)} designs swing")

        for pos in cfg["anchors"]:
            col = [seqs[i][pos - first] for i in sub.design.values]
            vols = np.array([VOL.get(a, np.nan) for a in col], float)
            held = [c for c, s in zip(col, swing) if not s]
            went = [c for c, s in zip(col, swing) if s]

            def tally(xs):
                if not xs:
                    return "-"
                counts = Counter(xs).most_common(5)
                return " ".join(f"{a}:{n}" for a, n in counts)

            line = (f"   {pos}{ref.get(pos,'?')}  deposited={ref.get(pos,'?')}  "
                    f"held[{len(held)}]: {tally(held)}   swung[{len(went)}]: {tally(went)}")
            w(line)
            if swing.any() and (~swing).any():
                a, b = vols[~swing], vols[swing]
                a, b = a[np.isfinite(a)], b[np.isfinite(b)]
                if len(a) > 1 and len(b) > 1:
                    p = mannwhitneyu(a, b, alternative="two-sided")[1]
                    w(f"        mean volume  held {a.mean():6.1f}  swung {b.mean():6.1f} "
                      f" A^3   diff {b.mean()-a.mean():+6.1f}   p = {p:.3g}")
        w("")

    w("Reading: if the swung designs carry a systematically smaller residue at")
    w("104 than the designs that hold, the sequence cause is identified and the")
    w("mechanism is complete. If the two groups carry the same residues, say so")
    w("in the paper -- the trigger is then unidentified and the claim stops at")
    w("the association Stage C measured.")

    (out_dir / f"h3_anchor_residue_{args.struct}.txt").write_text("\n".join(lines) + "\n")
    print(f"\nWrote {out_dir / f'h3_anchor_residue_{args.struct}.txt'}")


if __name__ == "__main__":
    main()