"""Prepare Jacob's four matched FASTA files for `biophi oasis`.

Convention copied verbatim from Oasis_compute/Oasis_compute_ensemble.py (the
main-arm scripts that produced the Table 1 endpoints), NOT from
Oasis_on_Ablation.py, which uses a different domain layout:
  9NFU: naive split at 143, records named <id>_VH (seq[:143]) and <id>_VL (seq[143:])
  9NH7: left uncut, one record per design
This is what Jacob asked for: "split at the same position as the old 9NFU
baseline/ensemble runs (143, where the light chain starts) so both arms match,
and leave the 9NH7 files uncut".
"""
import os, sys

SPLIT = {"9NFU": 143}

def parse_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:].split()[0], []
        elif line:
            buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs

def main(in_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    for fn in sorted(os.listdir(in_dir)):
        if not fn.endswith(".fasta"):
            continue
        struct = fn.split("_")[0]
        recs = parse_fasta(os.path.join(in_dir, fn))
        out = []
        for sid, seq in recs:
            if struct in SPLIT:
                s = SPLIT[struct]
                out.append((sid + "_VH", seq[:s]))
                out.append((sid + "_VL", seq[s:]))
            else:
                out.append((sid, seq))
        bad = [h for h, s in out if "X" in s]
        op = os.path.join(out_dir, fn.replace(".fasta", "_biophi.fa"))
        with open(op, "w") as f:
            for h, s in out:
                f.write(">%s\n%s\n" % (h, s))
        print("%-32s %3d designs -> %3d chain records  (X in %d)  %s"
              % (fn, len(recs), len(out), len(bad), op))

main(sys.argv[1], sys.argv[2])
