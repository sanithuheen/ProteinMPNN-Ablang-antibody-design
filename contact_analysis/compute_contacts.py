"""
Antigen-contact analysis: deposited complexes + ESMFold predictions.

STAGE A -- contact-set extraction. Reads ONLY the reference (deposited)
structures and answers: which CDR residues touch the antigen, and how closely?
A residue is an antigen contact when ANY of its atoms lies within
CONTACT_CUTOFF (5.0 A) of ANY antigen atom, and it sits inside a CDR loop.

STAGE B -- per-design measurement. For every prediction:
  1. map predicted residues onto reference residues (by sequence, not by index)
  2. superimpose on FRAMEWORK backbone atoms of ONE Ig DOMAIN at a time
     (CDRs excluded from the fit)
  3. with that transform fixed, measure for each contact residue of that domain
       - geometric preservation: CA displacement from the reference position,
         scored preserved below 3.0 A (primary) and 2.0 A (secondary)
       - sequence conservation: does the designed residue match the reference?

Why per-domain: in an scFv the VH and VL are joined by a Gly/Ser linker that is
unmodelled in the deposited structure, so the two domains can sit at a slightly
different relative angle in the prediction. Fitting both at once would smear
that domain-orientation error into every loop on both sides. A VHH has one
domain, so nothing changes for it. The ORIGINAL contact pipeline used a
sequential heavy/light split instead, which is the fault this rebuild removes.

Every per-design row carries the framework RMSD of its own fit. That is the
early-warning column: it should sit near 1.0-1.5 A, matching Table 3 of the
manuscript. A 9NFU value near 5 A means the domain split is wrong again --
stop rather than carry on to the statistics.

load_chain(), find_motif(), map_prediction_to_reference(), kabsch_fit() and
the DOMAINS / CDR_MOTIFS config are taken UNCHANGED from compute_RSMD.py on
purpose: the contact and RMSD analyses must rest on the same geometry and the
same loop definitions.

Requires: numpy, biopython  ->  pip install numpy biopython

Outputs (in contact_analysis/)
  contact_set_<STRUCT>.csv        Stage A: one row per CDR contact residue
  contact_set_summary.csv         Stage A: one row per (structure, loop)
  contact_rows.csv                Stage B: one row per (design, contact residue)
  contact_per_design.csv          Stage B: one row per design -- the input to
                                  the Mann-Whitney tests
  contact_summary.csv             Stage B: one row per (structure, method)
"""

import csv
import sys
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB import NeighborSearch, PDBParser


# ==========================================================================
# EDIT EVERYTHING IN THIS BLOCK
# ==========================================================================

# --- Reference structures: the deposited PDB files ---
# 9NH7 MUST be the E/B/H extraction (one VHH + one HA1 + one HA2), not the raw
# 25-chain deposit: the raw entry holds several copies of the binding unit and
# the antigen search would cross between them.
# In the repo the extraction is at
#   baseline_pmpnn_results/9NH7/parse_input/9NH7_EBH.pdb
REFERENCE_PDB = {
    "9NH7": "../structures/raw/9NH7_EBH.pdb",
    "9NFU": "../structures/raw/9NFU.pdb",
}

# Which chain in each file is the antibody.
REFERENCE_CHAIN = {
    "9NH7": "E",        # VHH
    "9NFU": "C",        # scFv
}

# Which chains are the ANTIGEN. Contacts are measured against these only.
ANTIGEN_CHAINS = {
    "9NH7": ("B", "H"),     # haemagglutinin HA1 + HA2
    "9NFU": ("A",),         # TcdB
}

# --- ESMFold predictions: the folder holding each method's *.pdb files ---
# AbMPNN is deliberately absent: it was never part of the contact analysis.
# Add it here only if you decide to extend the comparison to that arm.
PREDICTIONS = {
    "baseline": {
        "9NH7": "../esmfold_results/baseline/9NH7",
        "9NFU": "../esmfold_results/baseline/9NFU",
    },
    "ensemble": {
        "9NH7": "../esmfold_results/ensemble/9NH7",
        "9NFU": "../esmfold_results/ensemble/9NFU",
    },
}

# --- Loop-group ablation arms, folded by ESMFold_on_Ablation.py ---
# Run these with  --ablation : the flag SWAPS these in for PREDICTIONS above
# and redirects output to OUT_DIR_ABLATION, so a main-arm run and an ablation
# run never overwrite each other.
#
# READ BEFORE INTERPRETING: in the *others* condition CDR-H3 carries its NATIVE
# deposited sequence in BOTH arms. Absolute preservation rates from those arms
# are therefore NOT comparable with Table II, whose arms design H3 from
# scratch, and identity conservation at H3 contacts is 100% by construction.
# Only the matched ensemble-vs-baseline contrast WITHIN a condition is valid.
ABLATION_PREDICTIONS = {
    "abl_others_ensemble": {
        "9NH7": "../esmfold_results/abl_others_ensemble/9NH7",
        "9NFU": "../esmfold_results/abl_others_ensemble/9NFU",
    },
    "abl_others_baseline": {
        "9NH7": "../esmfold_results/abl_others_baseline/9NH7",
        "9NFU": "../esmfold_results/abl_others_baseline/9NFU",
    },
    "abl_cdrh3_ensemble": {
        "9NH7": "../esmfold_results/abl_cdrh3_ensemble/9NH7",
        "9NFU": "../esmfold_results/abl_cdrh3_ensemble/9NFU",
    },
    "abl_cdrh3_baseline": {
        "9NH7": "../esmfold_results/abl_cdrh3_baseline/9NH7",
        "9NFU": "../esmfold_results/abl_cdrh3_baseline/9NFU",
    },
    # TIER B: Full-CDR design with the AbLang prior suppressed atchosen positions.
    # Unlike the ablation arms above, these design every CDR position, so they
    # ARE directly comparable withTables I and II.
    "tierb_anchor": {
        "9NH7": "../esmfold_results/tierb_anchor/9NH7",
        "9NFU": "../esmfold_results/tierb_anchor/9NFU",
    },
    "tierb_h3prot": {
        "9NH7": "../esmfold_results/tierb_h3prot/9NH7",
        "9NFU": "../esmfold_results/tierb_h3prot/9NFU",
    },
    "tierb_full_ensemble": {
        "9NH7": "../esmfold_results/tierb_full_ensemble/9NH7",
        "9NFU": "../esmfold_results/tierb_full_ensemble/9NFU",
    },
    "tierb_full_baseline": {
        "9NH7": "../esmfold_results/tierb_full_baseline/9NH7",
        "9NFU": "../esmfold_results/tierb_full_baseline/9NFU",
    },
}

# --- Which stages to run: "A", "B", or both. Override on the command line
#     with  --stage a  /  --stage b  /  --stage all
STAGES = ("A", "B")

# --- Where results go ---
OUT_DIR = "contact_analysis"
OUT_DIR_ABLATION = "contact_analysis_ablation"

# --- Contact definition ---
CONTACT_CUTOFF = 5.0        # Angstrom, any antibody atom to any antigen atom

# --- Geometric preservation (Stage B) ---
# A contact residue counts as preserved when its CA has moved less than the
# threshold from its position in the deposited complex, after the
# framework-anchored fit. 3 A is the primary measure, 2 A the secondary.
PRESERVATION_THRESHOLDS = (2.0, 3.0)
PRIMARY_THRESHOLD = 3.0

# Glycans, ions and other HETATM groups on the antigen side. The deposited
# 9NH7 extraction has its glycans trimmed to the binding unit, so these can
# legitimately sit near the interface. Default False = protein antigen atoms
# only. Flip to True to test how much the contact set depends on this.
ANTIGEN_INCLUDE_HETATM = False

# Residues whose closest approach falls between CONTACT_CUTOFF and
# CONTACT_CUTOFF + this margin are printed as near misses. They are NOT
# contacts; they are listed so that an off-by-one or two contact count can be
# diagnosed quickly.
NEAR_MISS_MARGIN = 1.5

# --- Ig domains, by AUTHOR residue number in the reference chain ---
# Identical to compute_RSMD.py. Not used for geometry in Stage A, only to
# label which domain each contact belongs to.
DOMAINS = {
    "9NH7": {
        "VHH": (None, None),          # nanobody: one domain, whole chain
    },
    "9NFU": {
        "VH": (None, 130),
        "VL": (130, None),
    },
}

# --- CDR loops, given as SEQUENCES (located in the reference at runtime) ---
# Identical to compute_RSMD.py.
CDR_MOTIFS = {
    "9NH7": {                       # chain E, VHH (heavy only)
        "H1": "GKYVNLMS",
        "H2": "ISFDGKKT",
        "H3": "AASVVDSLGVGFYSY",
    },
    "9NFU": {                       # chain C, scFv (VH + linker + VL)
        "H1": "GFSIKNTY",
        "H2": "IWPANGKT",
        "H3": "SRQLDPYNLYGNDV",
        "L1": "SSSY",
        "L2": "RNS",
        "L3": "STMNNDGNLV",
    },
}

# --- Designed-position set, as AUTHOR residue numbers (Table M1) ---
# (lo, hi) inclusive at both ends. Every contact residue must fall in here:
# a contact outside the designed set would mean the contact analysis and the
# sequence design disagree about where the loops are.
DESIGNED_RANGES = {
    "9NH7": [(26, 33), (51, 58), (97, 111)],                 # 31 positions
    "9NFU": [(26, 33), (51, 58), (97, 110),
             (166, 169), (187, 189), (226, 235)],            # 47 positions
}

# --- What the manuscript reports, for the acceptance checks ---
# 9NH7 is 14 here, NOT the 15 reported in the manuscript. At 5.0 A all-atom
# both structures give 14, and no single cutoff yields the published (15, 14)
# pair: 9NH7 reaches 15 only at 5.6 A, by which point 9NFU has also reached 15.
# The original run therefore did not measure the two structures by one rule.
# 9NH7 H2 makes no antigen contact at any plausible cutoff -- its closest
# approach is 7.58 A -- so the missing residue was not in H2.
# See contact_analysis/FINDINGS_contact_count.md.
EXPECTED_CONTACT_COUNT = {"9NH7": 14, "9NFU": 14}
EXPECTED_NO_CONTACT_LOOPS = {"9NH7": ("H2",), "9NFU": ("L3",)}

# --- Published summary values, for the Stage B comparison (percentages) ---
# Reproducing these is NOT the goal; finding out whether they hold is. Where
# the rebuilt pipeline disagrees, the rebuilt pipeline is the one with a spec,
# a manifest and archived code.
PUBLISHED = {
    # (structure, method): (preserved_3A, preserved_2A, identity_conserved)
    ("9NH7", "baseline"): (81.87, 63.53, 15.27),
    ("9NH7", "ensemble"): (53.20, 41.93, 22.00),
    ("9NFU", "baseline"): (75.21, 59.71, 65.50),
    ("9NFU", "ensemble"): (68.86, 48.21, 43.86),
}

# --- QC thresholds for the framework fit (flags only; nothing is dropped) ---
FRAMEWORK_RMSD_OUTLIER = 3.0        # Angstrom -- a badly misaligned model
FRAMEWORK_RMSD_WARN = 1.5           # Angstrom -- worth noticing
MIN_FRAMEWORK_IDENTITY = 0.98       # framework should be untouched by design
MIN_FRAMEWORK_RESIDUES = 20         # per domain, below this the fit is skipped

BACKBONE_ATOMS = ("N", "CA", "C")   # as in compute_RSMD.py; CA is used for displacement
LOW_PLDDT_WARN = 70.0               # on the 0-100 scale; rescaled automatically

# ==========================================================================
# No edits needed below here
# ==========================================================================

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}


# --------------------------------------------------------------------------
# PDB reading -- taken unchanged from compute_RSMD.py
# --------------------------------------------------------------------------

def load_chain(pdb_path, chain=None):
    """
    Read one chain's residues in file order.

    Returns (sequence, backbone coords (L, n_atoms, 3), per-residue B-factor,
             author residue numbers).
    Only residues with a complete backbone are kept, so unmodelled stretches
    simply do not appear -- the sequence alignment handles the gap.
    """
    residues, order = {}, []
    with open(pdb_path) as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            resname = line[17:20].strip()
            if resname not in THREE_TO_ONE:
                continue                               # ligand, water, sugar
            if chain is not None and line[21] != chain:
                continue
            atom = line[12:16].strip()
            if atom not in BACKBONE_ATOMS:
                continue
            if line[16] not in (" ", "A"):             # keep one conformer
                continue
            key = (line[21], line[22:27])              # chain + resseq + icode
            if key not in residues:
                try:
                    resnum = int(line[22:26])
                except ValueError:
                    resnum = None
                residues[key] = {"resname": resname, "resnum": resnum,
                                 "icode": line[26], "atoms": {}, "b": []}
                order.append(key)
            if atom in residues[key]["atoms"]:
                continue
            residues[key]["atoms"][atom] = (
                float(line[30:38]), float(line[38:46]), float(line[46:54])
            )
            try:
                residues[key]["b"].append(float(line[60:66]))
            except ValueError:
                pass

    seq, bb, bfac, resnums, icodes = [], [], [], [], []
    for key in order:
        r = residues[key]
        if any(a not in r["atoms"] for a in BACKBONE_ATOMS):
            continue                                   # incomplete backbone
        seq.append(THREE_TO_ONE[r["resname"]])
        bb.append([r["atoms"][a] for a in BACKBONE_ATOMS])
        bfac.append(float(np.mean(r["b"])) if r["b"] else np.nan)
        resnums.append(r["resnum"])
        icodes.append(r["icode"])

    if not seq:
        raise ValueError(f"No usable residues read from {pdb_path}"
                         + (f" chain {chain}" if chain else ""))

    bfac = np.asarray(bfac, dtype=float)
    finite = bfac[np.isfinite(bfac)]
    if finite.size and finite.max() <= 1.5:
        bfac = bfac * 100.0

    return ("".join(seq), np.asarray(bb, dtype=float), bfac,
            np.asarray([r if r is not None else -9999 for r in resnums], dtype=int),
            icodes)


def find_motif(seq, motif, label):
    """Locate a CDR sequence in the reference chain."""
    hits = [i for i in range(len(seq) - len(motif) + 1)
            if all(s == m or s == "X" for s, m in zip(seq[i:i + len(motif)], motif))]
    if not hits:
        raise ValueError(
            f"CDR {label} ('{motif}') not found in the reference chain.\n"
            f"  Either the loop sequence is wrong, or those residues are "
            f"unmodelled in the deposited structure."
        )
    if len(hits) > 1:
        print(f"    [WARN] CDR {label} matches at {hits}; using the first. "
              f"Short motifs can be ambiguous -- verify this is the real loop.")
    return hits[0], hits[0] + len(motif)


# --------------------------------------------------------------------------
# All-atom reading -- NEW. Contact detection is not backbone-only, so
# load_chain() above cannot be used for it.
# --------------------------------------------------------------------------

def is_hydrogen(atom):
    el = (atom.element or "").strip().upper()
    if el:
        return el == "H"
    return atom.get_name().strip().startswith("H")


def load_model(pdb_path):
    """First model of the structure, via Biopython's parser."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("ref", str(pdb_path))
    return next(structure.get_models())


def antigen_atoms(model, chain_ids, include_hetatm):
    """
    Every antigen atom the contact search may see.

    Hydrogens are dropped (the deposited cryo-EM models carry none, and a
    predicted one would shift distances). Alternate conformers other than A
    are dropped, matching load_chain().
    """
    atoms, n_het_skipped = [], 0
    for chain_id in chain_ids:
        if chain_id not in model:
            raise ValueError(f"Antigen chain {chain_id} not found in the file. "
                             f"Chains present: {[c.id for c in model]}")
        for residue in model[chain_id]:
            het = residue.id[0].strip() != ""
            if het and residue.id[0] == "W":
                continue                               # water, never a contact
            if het and not include_hetatm:
                n_het_skipped += 1
                continue
            for atom in residue:
                if atom.get_altloc() not in (" ", "A"):
                    continue
                if is_hydrogen(atom):
                    continue
                atoms.append(atom)
    return atoms, n_het_skipped


def cdr_residue_atoms(model, chain_id, wanted):
    """
    Atoms of the antibody CDR residues, keyed by (resnum, icode).

    `wanted` is the set of (resnum, icode) keys produced from the motif search,
    so this cannot drift away from the loop definitions used for RMSD.
    """
    if chain_id not in model:
        raise ValueError(f"Antibody chain {chain_id} not found in the file. "
                         f"Chains present: {[c.id for c in model]}")
    found = {}
    for residue in model[chain_id]:
        if residue.id[0].strip() != "":
            continue                                   # hetero/water
        key = (residue.id[1], residue.id[2])
        if key not in wanted:
            continue
        keep = [a for a in residue
                if a.get_altloc() in (" ", "A") and not is_hydrogen(a)]
        if keep:
            found[key] = (residue.get_resname(), keep)
    return found




# --------------------------------------------------------------------------
# Residue mapping + geometry -- taken unchanged from compute_RSMD.py
# --------------------------------------------------------------------------

def map_prediction_to_reference(ref_seq, pred_seq):
    """
    pred_to_ref[i] = reference index for predicted residue i, or -1.

    Equal lengths -> 1:1. Otherwise a global alignment is used, so a reference
    with unmodelled residues still lines up with a full-length ESMFold model.
    """
    if len(ref_seq) == len(pred_seq):
        return np.arange(len(pred_seq)), "one_to_one"

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aln = aligner.align(ref_seq, pred_seq)[0]

    pred_to_ref = np.full(len(pred_seq), -1, dtype=int)
    for (r0, r1), (p0, _) in zip(*aln.aligned):
        for off in range(r1 - r0):
            pred_to_ref[p0 + off] = r0 + off
    return pred_to_ref, "aligned"


def kabsch_fit(mobile, target):
    mc, tc = mobile.mean(axis=0), target.mean(axis=0)
    H = (mobile - mc).T @ (target - tc)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, tc - R @ mc


def rmsd(a, b):
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


# --------------------------------------------------------------------------
# Shared reference context -- used by BOTH stages, so they cannot drift apart
# --------------------------------------------------------------------------

def reference_context(struct):
    """
    Everything both stages need to know about one reference structure:
    its sequence, backbone coordinates, author residue numbers, where the CDR
    loops sit, and which Ig domain each position belongs to.
    """
    chain = REFERENCE_CHAIN[struct]
    ref_seq, ref_bb, _, ref_resnum, ref_icode = load_chain(
        REFERENCE_PDB[struct], chain)

    spans = {name: find_motif(ref_seq, motif, name)
             for name, motif in CDR_MOTIFS[struct].items()}

    cdr_positions = set()
    for start, end in spans.values():
        cdr_positions.update(range(start, end))

    domain_of_pos = {}
    for dom, (lo, hi) in DOMAINS[struct].items():
        for i, rn in enumerate(ref_resnum):
            if (lo is None or rn >= lo) and (hi is None or rn < hi):
                domain_of_pos[i] = dom

    loop_of_pos, cdr_domain = {}, {}
    for name, (start, end) in spans.items():
        doms = {domain_of_pos.get(i) for i in range(start, end)}
        doms.discard(None)
        if len(doms) != 1:
            raise ValueError(
                f"CDR {name} spans domains {doms} -- check the DOMAINS "
                f"residue-number split for {struct}."
            )
        cdr_domain[name] = doms.pop()
        for i in range(start, end):
            loop_of_pos[i] = name

    return {
        "struct": struct,
        "chain": chain,
        "ref_seq": ref_seq,
        "ref_bb": ref_bb,
        "ref_resnum": ref_resnum,
        "ref_icode": ref_icode,
        "spans": spans,
        "cdr_positions": cdr_positions,
        "domain_of_pos": domain_of_pos,
        "loop_of_pos": loop_of_pos,
        "cdr_domain": cdr_domain,
    }


# --------------------------------------------------------------------------
# Stage A
# --------------------------------------------------------------------------

def in_designed_set(resnum, ranges):
    return any(lo <= resnum <= hi for lo, hi in ranges)


CONTACT_FIELDS = [
    "structure", "chain", "ref_index", "resnum", "icode", "loop", "domain",
    "ref_aa", "ref_resname", "min_dist_to_antigen_angstrom",
    "n_antigen_atom_pairs_within_cutoff", "in_designed_set",
]


def stage_a(ctx):
    struct, chain = ctx["struct"], ctx["chain"]
    print(f"\n=== STAGE A: {struct} (antibody chain {chain}, "
          f"antigen {'+'.join(ANTIGEN_CHAINS[struct])}) ===")
    print(f"  reference file: {REFERENCE_PDB[struct]}")
    print(f"  reference: {len(ctx['ref_seq'])} residues with a complete backbone")

    ref_seq, rn, ic = ctx["ref_seq"], ctx["ref_resnum"], ctx["ref_icode"]

    # (resnum, icode) -> reference index, so the all-atom reader and the motif
    # search can be cross-checked against each other
    index_of_key = {}
    for i in ctx["loop_of_pos"]:
        index_of_key[(int(rn[i]), ic[i])] = i

    for name, (start, end) in ctx["spans"].items():
        print(f"  CDR-{name} [{ctx['cdr_domain'][name]}]: reference residues "
              f"{rn[start]}-{rn[end - 1]}  ({CDR_MOTIFS[struct][name]})")

    model = load_model(REFERENCE_PDB[struct])
    ag_atoms, n_het = antigen_atoms(model, ANTIGEN_CHAINS[struct],
                                    ANTIGEN_INCLUDE_HETATM)
    print(f"  antigen: {len(ag_atoms)} atoms"
          + (f" ({n_het} HETATM residues skipped; "
             f"ANTIGEN_INCLUDE_HETATM=False)" if n_het else ""))
    if not ag_atoms:
        raise ValueError("No antigen atoms found -- check ANTIGEN_CHAINS.")

    cdr_atoms = cdr_residue_atoms(model, chain, set(index_of_key))
    missing = set(index_of_key) - set(cdr_atoms)
    if missing:
        raise ValueError(
            f"{len(missing)} CDR residue(s) located by motif search were not "
            f"found by the all-atom reader: {sorted(missing)}. The two readers "
            f"disagree -- do not proceed."
        )
    print(f"  CDR residues read with all atoms: {len(cdr_atoms)}")

    ns = NeighborSearch(ag_atoms)
    search_radius = CONTACT_CUTOFF + NEAR_MISS_MARGIN

    rows, near_misses = [], []
    for key in sorted(cdr_atoms, key=lambda k: (k[0], k[1])):
        resname, atoms = cdr_atoms[key]
        i = index_of_key[key]
        best, n_within = None, 0
        for atom in atoms:
            for partner in ns.search(atom.coord, search_radius, level="A"):
                d = float(np.linalg.norm(atom.coord - partner.coord))
                if best is None or d < best:
                    best = d
                if d <= CONTACT_CUTOFF:
                    n_within += 1
        if best is None:
            continue
        if best <= CONTACT_CUTOFF:
            rows.append({
                "structure": struct,
                "chain": chain,
                "ref_index": i,
                "resnum": key[0],
                "icode": key[1].strip(),
                "loop": ctx["loop_of_pos"][i],
                "domain": ctx["cdr_domain"][ctx["loop_of_pos"][i]],
                "ref_aa": ref_seq[i],
                "ref_resname": resname,
                "min_dist_to_antigen_angstrom": round(best, 3),
                "n_antigen_atom_pairs_within_cutoff": n_within,
                "in_designed_set": int(in_designed_set(
                    key[0], DESIGNED_RANGES[struct])),
            })
        else:
            near_misses.append((key, ctx["loop_of_pos"][i], ref_seq[i], best))

    # ---- report + acceptance checks ----
    print(f"\n  --- contacts at {CONTACT_CUTOFF} A ---")
    by_loop = {}
    for r in rows:
        by_loop.setdefault(r["loop"], []).append(r)
    for name in CDR_MOTIFS[struct]:
        got = by_loop.get(name, [])
        listing = ", ".join(f"{r['ref_aa']}{r['resnum']}{r['icode']}"
                            for r in got) or "none"
        print(f"    {name}: {len(got):2d}  {listing}")

    if near_misses:
        print(f"\n  near misses ({CONTACT_CUTOFF}-{search_radius} A, "
              f"NOT counted as contacts):")
        for key, loop, aa, d in sorted(near_misses, key=lambda x: x[3]):
            print(f"    {loop} {aa}{key[0]}{key[1].strip()}  {d:.2f} A")

    checks = []
    n_expected = EXPECTED_CONTACT_COUNT[struct]
    checks.append((f"contact count = {n_expected}",
                   len(rows) == n_expected, f"got {len(rows)}"))
    for loop in EXPECTED_NO_CONTACT_LOOPS[struct]:
        checks.append((f"no {loop} contact", loop not in by_loop,
                       f"got {len(by_loop.get(loop, []))}"))
    outside = [r for r in rows if not r["in_designed_set"]]
    checks.append(("all contacts inside the Table M1 designed set",
                   not outside,
                   ", ".join(f"{r['ref_aa']}{r['resnum']}" for r in outside)))

    n_designed = sum(hi - lo + 1 for lo, hi in DESIGNED_RANGES[struct])
    print(f"\n  designed-position set: {n_designed} positions")
    print("  checks:")
    all_ok = True
    for label, ok, detail in checks:
        print(f"    [{'PASS' if ok else 'FAIL'}] {label}"
              + ("" if ok else f"  --  {detail}"))
        all_ok &= ok

    return rows, all_ok


# --------------------------------------------------------------------------
# Stage B
# --------------------------------------------------------------------------

CA_INDEX = BACKBONE_ATOMS.index("CA")

ROW_FIELDS = [
    "structure", "method", "design_id", "resnum", "icode", "loop", "domain",
    "ref_aa", "designed_aa", "ca_displacement_angstrom",
    "preserved_2A", "preserved_3A", "identity_conserved", "residue_plddt",
    "framework_rmsd_angstrom", "n_framework_residues", "framework_identity",
    "framework_outlier", "mapping",
]

PER_DESIGN_FIELDS = [
    "structure", "method", "design_id", "n_contacts",
    "preserved_3A_rate", "preserved_2A_rate", "identity_conserved_rate",
    "mean_ca_displacement_angstrom", "max_framework_rmsd_angstrom",
    "framework_outlier", "mapping",
]


def stage_b(ctx, contact_rows):
    """
    Measure every contact residue in every prediction.

    Returns (per-residue rows, per-design rows). The per-design rows are the
    input to the Mann-Whitney tests: one preservation rate and one
    conservation rate per design.
    """
    struct = ctx["struct"]
    ref_seq, ref_bb = ctx["ref_seq"], ctx["ref_bb"]
    domain_of_pos, cdr_positions = ctx["domain_of_pos"], ctx["cdr_positions"]

    # contacts grouped by the Ig domain whose fit they are measured under
    contacts_by_domain = {}
    for r in contact_rows:
        contacts_by_domain.setdefault(r["domain"], []).append(r)

    print(f"\n=== STAGE B: {struct} ===")
    print(f"  {len(contact_rows)} contact residues from Stage A: "
          + ", ".join(f"{d} {len(v)}" for d, v in contacts_by_domain.items()))

    rows, per_design = [], []

    for method, dirs in PREDICTIONS.items():
        pred_dir = Path(dirs[struct]) if dirs.get(struct) else None
        if pred_dir is None or not pred_dir.exists():
            print(f"  [skip] {method}: folder not found ({dirs.get(struct)})")
            continue
        pdb_files = sorted(pred_dir.glob("*.pdb"))
        print(f"  {method}: {len(pdb_files)} predicted structures")

        n_qc = 0
        for pdb_file in pdb_files:
            design_id = pdb_file.stem
            pred_seq, pred_bb, plddt, _, _ = load_chain(pdb_file)
            pred_to_ref, mapping_mode = map_prediction_to_reference(
                ref_seq, pred_seq)

            pred_idx = np.where(pred_to_ref >= 0)[0]
            ref_idx = pred_to_ref[pred_idx]
            ref_to_pred = {int(r): int(p) for p, r in zip(pred_idx, ref_idx)}

            design_rows, fw_values, fw_flagged, fw_ids = [], [], 0, []

            # --- one superposition per Ig domain, exactly as in the RMSD run ---
            for dom, dom_contacts in contacts_by_domain.items():
                fw_ref = [int(r) for r in ref_idx
                          if domain_of_pos.get(int(r)) == dom
                          and int(r) not in cdr_positions]
                if len(fw_ref) < MIN_FRAMEWORK_RESIDUES:
                    print(f"    [WARN] {pdb_file.name} [{dom}]: only "
                          f"{len(fw_ref)} framework residues -- skipping")
                    continue
                fw_pred = [ref_to_pred[r] for r in fw_ref]

                # framework is untouched by design -> identity should be 1.0
                fw_identity = float(np.mean(
                    [pred_seq[p] == ref_seq[r] for p, r in zip(fw_pred, fw_ref)]))

                R, t = kabsch_fit(pred_bb[fw_pred].reshape(-1, 3),
                                  ref_bb[fw_ref].reshape(-1, 3))
                pred_aligned = pred_bb @ R.T + t
                fw_rmsd = rmsd(pred_aligned[fw_pred].reshape(-1, 3),
                               ref_bb[fw_ref].reshape(-1, 3))

                is_outlier = fw_rmsd > FRAMEWORK_RMSD_OUTLIER
                fw_values.append(fw_rmsd)
                if is_outlier or fw_identity < MIN_FRAMEWORK_IDENTITY:
                    fw_flagged += 1
                    n_qc += 1
                    note = [f"framework_rmsd={fw_rmsd:.2f}"]
                    if fw_identity < MIN_FRAMEWORK_IDENTITY:
                        note.append(f"framework_identity={fw_identity:.2f}")
                    print(f"    [QC] {pdb_file.name} [{dom}]: {', '.join(note)}")

                # --- the contact residues of THIS domain, under THIS transform ---
                for c in dom_contacts:
                    i = c["ref_index"]
                    if i not in ref_to_pred:
                        print(f"    [WARN] {pdb_file.name}: contact "
                              f"{c['ref_aa']}{c['resnum']} not mapped -- skipped")
                        continue
                    p = ref_to_pred[i]
                    disp = float(np.linalg.norm(
                        pred_aligned[p][CA_INDEX] - ref_bb[i][CA_INDEX]))
                    res_plddt = (float(plddt[p]) if plddt.size
                                 and np.isfinite(plddt[p]) else np.nan)

                    design_rows.append({
                        "structure": struct,
                        "method": method,
                        "design_id": design_id,
                        "resnum": c["resnum"],
                        "icode": c["icode"],
                        "loop": c["loop"],
                        "domain": dom,
                        "ref_aa": c["ref_aa"],
                        "designed_aa": pred_seq[p],
                        "ca_displacement_angstrom": round(disp, 3),
                        "preserved_2A": int(disp < 2.0),
                        "preserved_3A": int(disp < 3.0),
                        "identity_conserved": int(pred_seq[p] == c["ref_aa"]),
                        "residue_plddt": (round(res_plddt, 2)
                                          if not np.isnan(res_plddt) else ""),
                        "framework_rmsd_angstrom": round(fw_rmsd, 3),
                        "n_framework_residues": len(fw_ref),
                        "framework_identity": round(fw_identity, 4),
                        "framework_outlier": int(is_outlier),
                        "mapping": mapping_mode,
                    })

            if not design_rows:
                continue
            rows.extend(design_rows)

            n = len(design_rows)
            per_design.append({
                "structure": struct,
                "method": method,
                "design_id": design_id,
                "n_contacts": n,
                "preserved_3A_rate": round(
                    sum(r["preserved_3A"] for r in design_rows) / n, 6),
                "preserved_2A_rate": round(
                    sum(r["preserved_2A"] for r in design_rows) / n, 6),
                "identity_conserved_rate": round(
                    sum(r["identity_conserved"] for r in design_rows) / n, 6),
                "mean_ca_displacement_angstrom": round(float(np.mean(
                    [r["ca_displacement_angstrom"] for r in design_rows])), 3),
                "max_framework_rmsd_angstrom": round(max(fw_values), 3)
                    if fw_values else "",
                "framework_outlier": int(fw_flagged > 0),
                "mapping": mapping_mode,
            })

        if n_qc:
            print(f"    ({n_qc} domain fit(s) flagged for {method})")

    return rows, per_design


def framework_check(per_design):
    """
    STEP 5 -- the early-warning check on the framework fit.

    The framework is never redesigned, so it must superimpose tightly. Values
    near 1.0-1.5 A match Table 3 of the manuscript. A 9NFU median near 5 A
    means the domain split is wrong again, and nothing downstream can be
    trusted: that is precisely the fault this rebuild exists to remove.
    """
    print("\n" + "=" * 70)
    print("STEP 5 CHECK -- framework RMSD per design (expect ~1.0-1.5 A)")
    print("=" * 70)

    ok = True
    keys = sorted({(r["structure"], r["method"]) for r in per_design})
    print(f"  {'structure':10s} {'method':10s} {'n':>4s} "
          f"{'median':>8s} {'mean':>8s} {'max':>8s}   verdict")
    for struct, method in keys:
        vals = [r["max_framework_rmsd_angstrom"] for r in per_design
                if r["structure"] == struct and r["method"] == method
                and r["max_framework_rmsd_angstrom"] != ""]
        if not vals:
            continue
        med, mx = float(np.median(vals)), max(vals)
        if med > FRAMEWORK_RMSD_OUTLIER:
            verdict, good = "FAIL -- domain split likely wrong", False
        elif med > FRAMEWORK_RMSD_WARN:
            verdict, good = "WARN -- looser than Table 3", True
        else:
            verdict, good = "OK", True
        ok &= good
        print(f"  {struct:10s} {method:10s} {len(vals):4d} "
              f"{med:8.3f} {float(np.mean(vals)):8.3f} {mx:8.3f}   {verdict}")

    n_out = sum(r["framework_outlier"] for r in per_design)
    print(f"\n  designs with at least one framework outlier "
          f"(>{FRAMEWORK_RMSD_OUTLIER} A): {n_out} of {len(per_design)}")
    if not ok:
        print("\n  A median above the outlier threshold means the framework fit "
              "itself is broken.\n  Fix DOMAINS before reading any contact "
              "number below.")
    return ok


def summarise(rows, per_design):
    """Per (structure, method) rates, next to the published values."""
    print("\n" + "=" * 70)
    print("CONTACT SUMMARY -- rebuilt pipeline vs published values")
    print("=" * 70)

    summary = []
    keys = sorted({(r["structure"], r["method"]) for r in rows})
    print(f"  {'structure':10s} {'method':10s} {'n_rows':>7s}  "
          f"{'3A %':>7s} {'(pub)':>8s}  {'2A %':>7s} {'(pub)':>8s}  "
          f"{'ident %':>8s} {'(pub)':>8s}")
    for struct, method in keys:
        sub = [r for r in rows
               if r["structure"] == struct and r["method"] == method]
        n = len(sub)
        p3 = 100.0 * sum(r["preserved_3A"] for r in sub) / n
        p2 = 100.0 * sum(r["preserved_2A"] for r in sub) / n
        ic = 100.0 * sum(r["identity_conserved"] for r in sub) / n
        pub = PUBLISHED.get((struct, method), (None, None, None))

        def fmt(v):
            return f"{v:8.2f}" if v is not None else f"{'--':>8s}"

        print(f"  {struct:10s} {method:10s} {n:7d}  "
              f"{p3:7.2f} {fmt(pub[0])}  {p2:7.2f} {fmt(pub[1])}  "
              f"{ic:8.2f} {fmt(pub[2])}")

        designs = [r for r in per_design
                   if r["structure"] == struct and r["method"] == method]
        summary.append({
            "structure": struct,
            "method": method,
            "n_designs": len(designs),
            "n_contact_rows": n,
            "preserved_3A_pct": round(p3, 2),
            "preserved_2A_pct": round(p2, 2),
            "identity_conserved_pct": round(ic, 2),
            "published_preserved_3A_pct": pub[0] if pub[0] is not None else "",
            "published_preserved_2A_pct": pub[1] if pub[1] is not None else "",
            "published_identity_conserved_pct": pub[2] if pub[2] is not None else "",
            "median_framework_rmsd_angstrom": round(float(np.median(
                [d["max_framework_rmsd_angstrom"] for d in designs
                 if d["max_framework_rmsd_angstrom"] != ""])), 3)
                if designs else "",
        })

    print("\n  Reproducing the published values is NOT the goal. Where the two "
          "disagree,\n  the rebuilt pipeline is the one with a spec, a manifest "
          "and archived code.\n  Record each difference and its cause before "
          "changing anything in the paper.")
    return summary


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def write_csv(path, fieldnames, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    print(f"  -> {len(rows)} rows written to {path}")


def main(argv=None):
    global PREDICTIONS

    argv = sys.argv[1:] if argv is None else argv
    stages = tuple(s.upper() for s in STAGES)
    if "--stage" in argv:
        want = argv[argv.index("--stage") + 1].lower()
        stages = {"a": ("A",), "b": ("A", "B"), "all": ("A", "B")}[want]
        if want == "b":
            print("[note] Stage B needs Stage A's contact set, so both run.")

    # --ablation: measure the loop-group ablation arms instead of the main
    # arms, writing to a separate folder. Stage A is unchanged either way --
    # same two deposited complexes, same 14 contact residues each.
    out_dir_name = OUT_DIR
    if "--ablation" in argv:
        PREDICTIONS = ABLATION_PREDICTIONS
        out_dir_name = OUT_DIR_ABLATION
        print("[mode] ABLATION arms -> " + out_dir_name)
        print("       Reminder: in the 'others' condition CDR-H3 is NATIVE in "
              "both arms.\n"
              "       Compare ensemble vs baseline WITHIN a condition only; "
              "not against Table II.\n")

    out_dir = Path(out_dir_name)
    out_dir.mkdir(parents=True, exist_ok=True)

    contact_sets, summary_a, stage_a_ok = {}, [], True
    for struct in REFERENCE_PDB:
        ctx = reference_context(struct)
        rows, ok = stage_a(ctx)
        stage_a_ok &= ok
        contact_sets[struct] = (ctx, rows)

        write_csv(out_dir / f"contact_set_{struct}.csv", CONTACT_FIELDS, rows)
        for name in CDR_MOTIFS[struct]:
            got = [r for r in rows if r["loop"] == name]
            summary_a.append({
                "structure": struct,
                "loop": name,
                "domain": got[0]["domain"] if got else "",
                "n_contacts": len(got),
                "contact_residues": ";".join(
                    f"{r['ref_aa']}{r['resnum']}{r['icode']}" for r in got),
            })

    write_csv(out_dir / "contact_set_summary.csv",
              ["structure", "loop", "domain", "n_contacts", "contact_residues"],
              summary_a)

    print(f"\nSTAGE A: {'ALL CHECKS PASSED' if stage_a_ok else 'CHECKS FAILED'}")
    if not stage_a_ok:
        print("A wrong contact set makes every per-design measurement wrong in "
              "the same way.\nResolve the failures above, or update "
              "EXPECTED_CONTACT_COUNT with a recorded reason,\nbefore running "
              "Stage B.")
        if "B" in stages:
            print("\nStage B not run.")
        return 1

    if "B" not in stages:
        return 0

    all_rows, all_per_design = [], []
    for struct in REFERENCE_PDB:
        ctx, contacts = contact_sets[struct]
        rows, per_design = stage_b(ctx, contacts)
        all_rows.extend(rows)
        all_per_design.extend(per_design)

    if not all_rows:
        print("\nNo predictions were read -- check PREDICTIONS paths.")
        return 1

    print()
    write_csv(out_dir / "contact_rows.csv", ROW_FIELDS, all_rows)
    write_csv(out_dir / "contact_per_design.csv", PER_DESIGN_FIELDS,
              all_per_design)

    fw_ok = framework_check(all_per_design)
    summary_b = summarise(all_rows, all_per_design)

    print()
    write_csv(out_dir / "contact_summary.csv",
              list(summary_b[0].keys()), summary_b)

    print(f"\nSTAGE B: {len(all_rows)} contact rows over "
          f"{len(all_per_design)} designs.")
    print("contact_per_design.csv is the input to the four Mann-Whitney tests "
          "(Step 7).")
    if not fw_ok:
        print("\nFramework check FAILED -- do not run the statistics yet.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())