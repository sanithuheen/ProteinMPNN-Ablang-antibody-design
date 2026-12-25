"""Prepare the team's ORIGINAL ensemble FASTAs as a reproduction control.

These headers reuse one id (">9NFU seed=0 ...") for every design, so BioPhi would
collapse all 100 into a single antibody. The main-arm script solves this with
make_unique_id(), which appends seed<NNN> from the seed= field, zero padded. Copied here.
"""
import os, re, sys
SPLIT = {"9NFU": 143}
SEED_RE = re.compile(r"seed=(\d+)")

def make_unique_id(header, index):
    base = header.split()[0] if header.split() else "record%d" % index
    m = SEED_RE.search(header)
    suffix = "seed%03d" % int(m.group(1)) if m else "%03d" % index
    return "%s_%s" % (base, suffix)

def parse(path):
    recs, hdr, buf = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if hdr is not None: recs.append((hdr, "".join(buf)))
            hdr, buf = line[1:], []
        elif line: buf.append(line)
    if hdr is not None: recs.append((hdr, "".join(buf)))
    return recs

in_dir, out_dir = sys.argv[1], sys.argv[2]
os.makedirs(out_dir, exist_ok=True)
for fn in sorted(os.listdir(in_dir)):
    if not fn.endswith(".fasta"): continue
    struct = fn.split("_")[0]
    recs = parse(os.path.join(in_dir, fn))
    out = []
    for i, (hdr, seq) in enumerate(recs):
        sid = make_unique_id(hdr, i)
        if struct in SPLIT:
            s = SPLIT[struct]
            out.append((sid + "_VH", seq[:s])); out.append((sid + "_VL", seq[s:]))
        else:
            out.append((sid, seq))
    assert len({h for h, _ in out}) == len(out), "ids still not unique in " + fn
    op = os.path.join(out_dir, fn.replace(".fasta", "_biophi.fa"))
    with open(op, "w") as f:
        for h, s in out: f.write(">%s\n%s\n" % (h, s))
    print("%-24s %3d designs -> %3d records, %d unique ids" % (fn, len(recs), len(out), len({h for h,_ in out})))
