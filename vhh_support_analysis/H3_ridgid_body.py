"""
STAGE C of the VHH-support analysis.

What this settles
-----------------
Stage B found that the four worst-displaced CDR-H3 antigen contacts on 9NH7
carry essentially the SAME residue in both arms (JS divergence 0.003-0.082)
yet move four-fold further under the ensemble. The reading written into the
findings doc is that "the loop is moving as a body". That is currently an
inference from sequence data. Stage C measures it.

For every design it separates the deviation of CDR-H3 from the deposited
structure into two parts:

  rmsd_fw      backbone RMSD of H3 after fitting the FRAMEWORK of its own Ig
               domain -- the existing convention, reproduces Table S1
  rmsd_shape   backbone RMSD of H3 after fitting H3 ON ITSELF -- how wrong the
               loop's internal conformation is, with placement divided out
  rigid        sqrt(max(0, rmsd_fw^2 - rmsd_shape^2)) -- the part of the
               deviation that is placement rather than shape
  centroid_shift, body_rotation_deg
               the rigid motion itself: how far the loop's centre of mass
               moved and how far it swung, after the framework fit

If the ensemble raises rmsd_fw and centroid_shift while leaving rmsd_shape
roughly where the baseline had it, the loop is correctly folded and wrongly
placed, and the interface cost is a placement effect. If rmsd_shape rises
with it, the loop is being misfolded and the "moves as a body" reading is
wrong and must be dropped from the paper.

It also measures the anchors directly. Stage A found H3's only attachment
points (9NH7: 97, 98, 104, 111). For each anchor-partner pair this script
measures the packing distance in every prediction and compares it with the
deposited distance, per arm. Anchors that detach under the ensemble are the
mechanism stated as a measurement rather than inferred from side-chain volume.

Mean H3 pLDDT per arm is carried alongside, because Limitation (e) applies
here as it does everywhere else in this project: a confidence rise that
tracks the effect is a confound and has to be reported with it.

Reads only. Writes nothing outside its own output directory.

Usage
-----
    python h3_rigid_body.py --repo /path/to/ProteinMPNN-Ablang-antibody-design

Expects Stage A to have run first (it reads h3_support_<STRUCT>.csv for the
anchor definitions). Requires numpy, pandas, scipy, biopython. CPU only;
roughly a minute for all 400 predictions.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1 as THREE2ONE
from Bio.Align import PairwiseAligner
from scipy.stats import mannwhitneyu

# ==========================================================================
# CONFIG -- identical conventions to compute_contacts.py and h3_support.py
# ==========================================================================

CFG = {
    "9NH7": dict(
        ref_pdb="structures/raw/9NH7_EBH.pdb",
        ref_chain="E",
        h3=(97, 111),
        cdrs=[(26, 33), (51, 58), (97, 111)],
        domain_split=None,          # single domain
    ),
    "9NFU": dict(
        ref_pdb="structures/raw/9NFU.pdb",
        ref_chain="C",
        h3=(97, 110),
        cdrs=[(26, 33), (51, 58), (97, 110), (166, 169), (187, 189), (226, 235)],
        domain_split=130,           # VH < 130 <= VL; H3 lives in VH
    ),
}

ARMS = ("baseline", "ensemble")
PRED_DIR = "esmfold_results/{arm}/{struct}"
PRED_NAME = "{struct}_{arm}_{idx:03d}.pdb"
N_DESIGNS = 100

BACKBONE = ("N", "CA", "C")
FRAMEWORK_RMSD_OUTLIER = 3.0        # same flag threshold as compute_contacts.py
MIN_FRAMEWORK_RESIDUES = 20
N_PERM = 10000
RNG = np.random.default_rng(0)


# ==========================================================================
# geometry helpers -- same Kabsch convention as compute_RSMD.py
# ==========================================================================

def kabsch_fit(mobile, target):
    """Rotation R and translation t with (mobile @ R.T + t) ~= target."""
    mc = mobile.mean(axis=0)
    tc = target.mean(axis=0)
    H = (mobile - mc).T @ (target - tc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = tc - R @ mc
    return R, t


def rmsd(a, b):
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def rotation_angle_deg(R):
    """Magnitude of the rotation encoded by R, in degrees."""
    cos = (np.trace(R) - 1.0) / 2.0
    return float(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))


# ==========================================================================
# structure loading
# ==========================================================================

def load_residues(pdb_path, chain_id=None):
    """Standard residues of one chain, in file order."""
    model = PDBParser(QUIET=True).get_structure("s", str(pdb_path))[0]
    chain = model[chain_id] if chain_id is not None else next(iter(model))
    return [r for r in chain if r.id[0] == " "]


def seq_of(residues):
    return "".join(THREE2ONE.get(r.get_resname(), "X") for r in residues)


def map_prediction_to_reference(ref_seq, pred_seq):
    """pred list-index -> ref list-index. Same aligner settings as compute_contacts.py."""
    if len(ref_seq) == len(pred_seq):
        return {i: i for i in range(len(pred_seq))}, "1:1"
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aln = aligner.align(ref_seq, pred_seq)[0]
    mapping = {}
    for (r0, r1), (p0, _) in zip(*aln.aligned):
        for k in range(r1 - r0):
            mapping[p0 + k] = r0 + k
    return mapping, "aligned"


def backbone_coords(residue):
    """(3,3) array of N, CA, C, or None if any is missing."""
    try:
        return np.array([residue[a].coord for a in BACKBONE], dtype=float)
    except KeyError:
        return None


def heavy_coords(residue):
    return np.array([a.coord for a in residue if a.element != "H"], dtype=float)


def min_heavy_distance(res_a, res_b):
    a, b = heavy_coords(res_a), heavy_coords(res_b)
    if len(a) == 0 or len(b) == 0:
        return float("nan")
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def mean_plddt(residues):
    """ESMFold writes pLDDT into the B-factor column, 0-1 scale -> report 0-100."""
    vals = [a.get_bfactor() for r in residues for a in r]
    if not vals:
        return float("nan")
    m = float(np.mean(vals))
    return m * 100.0 if m <= 1.5 else m


# ==========================================================================
# per-structure context
# ==========================================================================

def in_any(resnum, ranges):
    return any(lo <= resnum <= hi for lo, hi in ranges)


def same_domain(resnum, split, h3_lo):
    """True when resnum sits in the same Ig domain as H3."""
    if split is None:
        return True
    return (resnum < split) == (h3_lo < split)


def build_context(repo, struct):
    cfg = CFG[struct]
    ref_res = load_residues(repo / cfg["ref_pdb"], cfg["ref_chain"])
    ref_seq = seq_of(ref_res)
    resnums = [r.id[1] for r in ref_res]
    h3_lo, h3_hi = cfg["h3"]

    h3_idx, fw_idx = [], []
    for i, n in enumerate(resnums):
        if not same_domain(n, cfg["domain_split"], h3_lo):
            continue
        if h3_lo <= n <= h3_hi:
            h3_idx.append(i)
        elif not in_any(n, cfg["cdrs"]):
            fw_idx.append(i)

    if len(fw_idx) < MIN_FRAMEWORK_RESIDUES:
        sys.exit(f"[{struct}] only {len(fw_idx)} framework residues found; check the chain id")

    return dict(cfg=cfg, ref_res=ref_res, ref_seq=ref_seq, resnums=resnums,
                h3_idx=h3_idx, fw_idx=fw_idx, struct=struct)


def read_anchors(out_dir, struct):
    """Anchor positions and their Stage A partners, from h3_support_<STRUCT>.csv."""
    path = out_dir / f"h3_support_{struct}.csv"
    if not path.exists():
        sys.exit(f"missing {path} -- run h3_support.py (Stage A) first")
    df = pd.read_csv(path)
    anchors = []
    for _, row in df[df.has_support == 1].iterrows():
        partners = []
        for col in ("framework_partners", "crossdomain_partners"):
            cell = row.get(col)
            if isinstance(cell, str) and cell.strip():
                for item in cell.split(";"):
                    token = item.split("@")[0].strip()
                    digits = "".join(c for c in token if c.isdigit())
                    if digits:
                        partners.append(int(digits))
        if partners:
            anchors.append((int(row.resnum), str(row.ref_aa), sorted(set(partners))))
    return anchors


# ==========================================================================
# per-design measurement
# ==========================================================================

def measure_design(ctx, pred_path, anchors):
    pred_res = load_residues(pred_path)
    mapping, mode = map_prediction_to_reference(ctx["ref_seq"], seq_of(pred_res))
    ref_to_pred = {r: p for p, r in mapping.items()}

    def paired(idx_list):
        ref_xyz, pred_xyz, used = [], [], []
        for i in idx_list:
            p = ref_to_pred.get(i)
            if p is None:
                continue
            a = backbone_coords(ctx["ref_res"][i])
            b = backbone_coords(pred_res[p])
            if a is None or b is None:
                continue
            ref_xyz.append(a)
            pred_xyz.append(b)
            used.append(i)
        if not used:
            return None, None, []
        return np.vstack(ref_xyz), np.vstack(pred_xyz), used

    fw_ref, fw_pred, fw_used = paired(ctx["fw_idx"])
    h3_ref, h3_pred, h3_used = paired(ctx["h3_idx"])
    if fw_ref is None or h3_ref is None or len(fw_used) < MIN_FRAMEWORK_RESIDUES:
        return None

    # 1. framework fit -- the existing convention
    R_fw, t_fw = kabsch_fit(fw_pred, fw_ref)
    fw_rmsd = rmsd(fw_pred @ R_fw.T + t_fw, fw_ref)
    h3_fw_aligned = h3_pred @ R_fw.T + t_fw
    rmsd_fw = rmsd(h3_fw_aligned, h3_ref)

    # 2. H3 fitted on itself -- shape only, placement divided out
    R_h3, t_h3 = kabsch_fit(h3_pred, h3_ref)
    rmsd_shape = rmsd(h3_pred @ R_h3.T + t_h3, h3_ref)

    # 3. the rigid motion that the framework fit leaves behind
    rigid = float(np.sqrt(max(0.0, rmsd_fw ** 2 - rmsd_shape ** 2)))
    centroid_shift = float(np.linalg.norm(h3_fw_aligned.mean(axis=0) - h3_ref.mean(axis=0)))
    R_body, _ = kabsch_fit(h3_fw_aligned, h3_ref)
    body_rotation = rotation_angle_deg(R_body)

    rec = dict(
        framework_rmsd=fw_rmsd,
        framework_outlier=int(fw_rmsd > FRAMEWORK_RMSD_OUTLIER),
        n_h3_residues=len(h3_used),
        rmsd_fw=rmsd_fw,
        rmsd_shape=rmsd_shape,
        rigid=rigid,
        shape_fraction=float(rmsd_shape / rmsd_fw) if rmsd_fw > 0 else float("nan"),
        centroid_shift=centroid_shift,
        body_rotation_deg=body_rotation,
        h3_plddt=mean_plddt([pred_res[ref_to_pred[i]] for i in h3_used
                             if ref_to_pred.get(i) is not None]),
        map_mode=mode,
    )

    # 4. anchor packing distances, prediction versus deposited
    for anchor_num, _aa, partners in anchors:
        i_anchor = ctx["resnums"].index(anchor_num) if anchor_num in ctx["resnums"] else None
        if i_anchor is None or ref_to_pred.get(i_anchor) is None:
            continue
        dists = []
        for pnum in partners:
            if pnum not in ctx["resnums"]:
                continue
            i_p = ctx["resnums"].index(pnum)
            p_a, p_b = ref_to_pred.get(i_anchor), ref_to_pred.get(i_p)
            if p_a is None or p_b is None:
                continue
            dists.append(min_heavy_distance(pred_res[p_a], pred_res[p_b]))
        dists = [d for d in dists if not np.isnan(d)]
        if dists:
            rec[f"anchor_{anchor_num}_mindist"] = float(np.min(dists))
    return rec


def reference_anchor_distances(ctx, anchors):
    out = {}
    for anchor_num, _aa, partners in anchors:
        if anchor_num not in ctx["resnums"]:
            continue
        ra = ctx["ref_res"][ctx["resnums"].index(anchor_num)]
        dists = [min_heavy_distance(ra, ctx["ref_res"][ctx["resnums"].index(p)])
                 for p in partners if p in ctx["resnums"]]
        dists = [d for d in dists if not np.isnan(d)]
        if dists:
            out[anchor_num] = float(np.min(dists))
    return out


# ==========================================================================
# statistics
# ==========================================================================

def arm_contrast(a, b):
    """Median difference (b - a) with a Mann-Whitney p. Unpaired, as the arms are."""
    a = np.asarray([x for x in a if np.isfinite(x)], float)
    b = np.asarray([x for x in b if np.isfinite(x)], float)
    if len(a) < 2 or len(b) < 2:
        return float("nan"), float("nan"), float("nan"), float("nan")
    try:
        _, p = mannwhitneyu(a, b, alternative="two-sided")
    except ValueError:
        p = float("nan")
    return float(np.median(a)), float(np.median(b)), float(np.median(b) - np.median(a)), float(p)


# ==========================================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(Path(__file__).resolve().parent.parent),
                    help="repository root (default: parent of this script's directory)")
    ap.add_argument("--out", default=None,
                    help="output directory (default: <script dir>/output)")
    args = ap.parse_args()

    repo = Path(args.repo).resolve()
    out_dir = Path(args.out) if args.out else Path(__file__).resolve().parent / "output"
    out_dir.mkdir(parents=True, exist_ok=True)

    rows, lines = [], []

    def w(s=""):
        print(s)
        lines.append(s)

    w("CDR-H3 rigid-body decomposition and anchor detachment")
    w("=" * 72)
    w("rmsd_fw     H3 backbone RMSD after fitting the framework (existing convention)")
    w("rmsd_shape  H3 backbone RMSD after fitting H3 on itself (shape only)")
    w("rigid       sqrt(rmsd_fw^2 - rmsd_shape^2), the placement part")
    w("")

    for struct in CFG:
        ctx = build_context(repo, struct)
        anchors = read_anchors(out_dir, struct)
        ref_dist = reference_anchor_distances(ctx, anchors)
        w(f"[{struct}] {len(ctx['h3_idx'])} modelled H3 positions, "
          f"{len(ctx['fw_idx'])} framework residues in H3's domain")
        w(f"[{struct}] anchors from Stage A: "
          + ", ".join(f"{n}{aa}" for n, aa, _ in anchors))

        for arm in ARMS:
            d = repo / PRED_DIR.format(arm=arm, struct=struct)
            if not d.is_dir():
                sys.exit(f"missing prediction directory {d}")
            n_ok = 0
            for idx in range(N_DESIGNS):
                path = d / PRED_NAME.format(struct=struct, arm=arm, idx=idx)
                if not path.exists():
                    continue
                rec = measure_design(ctx, path, anchors)
                if rec is None:
                    continue
                rec.update(structure=struct, arm=arm, design=idx)
                rows.append(rec)
                n_ok += 1
            w(f"[{struct}] {arm}: {n_ok} predictions measured")
        w("")

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "h3_rigid_body.csv", index=False)

    # ---- validity ----------------------------------------------------
    w("VALIDITY")
    w("-" * 72)
    bad = int(df.framework_outlier.sum())
    w(f"  framework-fit outliers (>{FRAMEWORK_RMSD_OUTLIER} A): {bad} of {len(df)}")
    for struct in CFG:
        s = df[df.structure == struct]
        w(f"  [{struct}] framework RMSD {s.framework_rmsd.mean():.2f} "
          f"+/- {s.framework_rmsd.std():.2f} A")
        w(f"  [{struct}] rmsd_fw by arm (compare with Table S1 medians): "
          + ", ".join(f"{a} {s[s.arm == a].rmsd_fw.median():.3f}" for a in ARMS))
    w("")
    w("  If rmsd_fw does not reproduce the Table S1 CDR-H3 medians (9NH7 0.896 /")
    w("  2.275, 9NFU 2.939 / 3.059) the mapping or the domain split is wrong.")
    w("  Stop and fix that before reading anything below.")
    w("")

    # ---- the decomposition -------------------------------------------
    w("TEST 1 - is the extra deviation placement or shape?")
    w("-" * 72)
    for struct in CFG:
        s = df[df.structure == struct]
        a, b = s[s.arm == "baseline"], s[s.arm == "ensemble"]
        w(f"  [{struct}]")
        for col, unit in (("rmsd_fw", "A"), ("rmsd_shape", "A"), ("rigid", "A"),
                          ("centroid_shift", "A"), ("body_rotation_deg", "deg"),
                          ("h3_plddt", "")):
            m_a, m_b, diff, p = arm_contrast(a[col], b[col])
            w(f"    {col:<18} base {m_a:7.3f}  ens {m_b:7.3f}  "
              f"diff {diff:+7.3f} {unit:<3}  p = {p:.3g}")
        w("")
    w("  Reading: a rise in rmsd_fw and centroid_shift with rmsd_shape roughly")
    w("  unchanged means the loop is folded correctly and placed wrongly, which")
    w("  is the 'moves as a body' claim. If rmsd_shape rises with the rest, the")
    w("  loop is being misfolded and that claim must come out of the paper.")
    w("  Read h3_plddt beside it: a confidence rise that tracks the effect is")
    w("  Limitation (e) and belongs in the same sentence as the result.")
    w("")

    # ---- anchors ------------------------------------------------------
    w("TEST 2 - do the anchors detach?")
    w("-" * 72)
    w("  Minimum heavy-atom distance from each anchor to its Stage A partners.")
    w("  Deposited distance in brackets. A rise means the anchor has let go.")
    w("")
    for struct in CFG:
        s = df[df.structure == struct]
        anchors = read_anchors(out_dir, struct)
        ctx = build_context(repo, struct)
        ref_dist = reference_anchor_distances(ctx, anchors)
        w(f"  [{struct}]")
        for anchor_num, aa, _ in anchors:
            col = f"anchor_{anchor_num}_mindist"
            if col not in s.columns:
                continue
            m_a, m_b, diff, p = arm_contrast(s[s.arm == "baseline"][col],
                                             s[s.arm == "ensemble"][col])
            ref_v = ref_dist.get(anchor_num, float("nan"))
            w(f"    {anchor_num}{aa:<2} [{ref_v:4.2f} A]  base {m_a:6.2f}  "
              f"ens {m_b:6.2f}  diff {diff:+6.2f} A  p = {p:.3g}")
        w("")

    (out_dir / "h3_rigid_body_report.txt").write_text("\n".join(lines) + "\n")
    print(f"\nWrote {out_dir/'h3_rigid_body.csv'} and {out_dir/'h3_rigid_body_report.txt'}")


if __name__ == "__main__":
    main()