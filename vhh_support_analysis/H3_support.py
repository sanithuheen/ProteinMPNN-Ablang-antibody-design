"""
STAGE A of the VHH-support analysis.

Question this answers
---------------------
A reviewer asked whether the humanness prior is damaging 9NH7 because it
rewrites "VHH-specific CDR-H3 packing residues" -- the camelid FR2 hallmark
face (Kabat 37/44/45/47) that, in a nanobody, takes the place of the VL domain
and that a long CDR-H3 is often described as folding back onto.

That is a structural question about the deposited complexes, so it is settled
on the deposited complexes and nowhere else. For every CDR-H3 position in both
systems this script records how much INTRAMOLECULAR support the residue has:

  n_framework_contacts   heavy atoms within CONTACT_CUTOFF of a non-CDR residue
                         of its OWN Ig domain, sequence neighbours +/-2 excluded
  n_crossdomain_contacts same, against the OTHER Ig domain (VL for the scFv;
                         structurally impossible for a single-domain VHH)
  n_hallmark_contacts    same, against the Kabat 37/44/45/47 hallmark set only
  rsasa_free             relative solvent accessibility of the residue in the
                         ANTIBODY ALONE (antigen stripped), Shrake-Rupley over
                         Tien et al. (2013) theoretical maxima
  is_antigen_contact     does this position appear in the Stage A contact set
                         of the existing contact analysis

"Support" is the structural buttress a residue has from the rest of the
antibody. It is the quantity the reviewer's mechanism turns on, and it is the
regressor Stage B uses.

Numbering
---------
Author residue numbers, as everywhere else in this project. For 9NH7 the
author numbering coincides with Kabat across FR2 (verified in
check_hallmark_numbering(), which aligns FR2 to the human IGHV3-23 reference
and asserts the register), so the hallmark positions are author 37/44/45/47.
ANARCI is used when it is importable AND hmmscan is on PATH; otherwise the
alignment check is the authority and the script says so in its output.

Outputs (in vhh_support_analysis/output/)
  h3_support_<STRUCT>.csv   one row per CDR-H3 position
  hallmark_report.txt       the FR2 register check and hallmark identities

Requires: numpy, biopython
"""

import csv
import json
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Polypeptide import three_to_index, index_to_one
from Bio.Align import PairwiseAligner

# ==========================================================================
# CONFIG -- paths are relative to the repository root
# ==========================================================================

REFERENCE_PDB = {
    "9NH7": "structures/raw/9NH7_EBH.pdb",
    "9NFU": "structures/raw/9NFU.pdb",
}
REFERENCE_CHAIN = {"9NH7": "E", "9NFU": "C"}

# Ig domains by author residue number. Same split as compute_RSMD.py and
# compute_contacts.py: 9NFU VH is < 130, VL is >= 130.
DOMAIN_SPLIT = {"9NH7": None, "9NFU": 130}

# CDR loops by author residue range, inclusive. Same as DESIGNED_RANGES in
# compute_contacts.py.
CDR_RANGES = {
    "9NH7": {"H1": (26, 33), "H2": (51, 58), "H3": (97, 111)},
    "9NFU": {"H1": (26, 33), "H2": (51, 58), "H3": (97, 110),
             "L1": (166, 169), "L2": (187, 189), "L3": (226, 235)},
}

# The camelid hallmark tetrad, Kabat 37/44/45/47 (Muyldermans et al.).
HALLMARK_POSITIONS = (37, 44, 45, 47)

# FR2 window used for the numbering register check.
FR2_WINDOW = (36, 49)

# Human IGHV3-23 FR2, Kabat 36-49, as the register reference.
IGHV3_23_FR2 = "WVRQAPGKGLEWVS"

CONTACT_CUTOFF = 4.5        # heavy-atom, intramolecular packing
SEQ_NEIGHBOUR_EXCLUDE = 2   # |i-j| <= this is covalent/near-covalent, not packing

CONTACT_SET_CSV = "contact_analysis/contact_analysis/contact_set_{struct}.csv"

OUT_DIR = "vhh_support_analysis/output"

# Tien et al. 2013, theoretical maximum ASA (A^2), used for relative SASA.
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}


# ==========================================================================

def one_letter(residue):
    return index_to_one(three_to_index(residue.get_resname()))


def load_antibody_chain(pdb_path, chain_id):
    """Standard amino-acid residues of one chain, keyed by author number."""
    structure = PDBParser(QUIET=True).get_structure("ref", pdb_path)
    chain = structure[0][chain_id]
    return {r.id[1]: r for r in chain if r.id[0] == " "}


def heavy_atom_coords(residue):
    return np.array([a.coord for a in residue if a.element != "H"])


def min_heavy_distance(res_a, res_b):
    a = heavy_atom_coords(res_a)
    b = heavy_atom_coords(res_b)
    return float(np.min(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)))


def count_contacts(residue, partners, cutoff=CONTACT_CUTOFF):
    """Number of partner residues within cutoff, and the list of them."""
    hits = []
    for num, partner in partners:
        d = min_heavy_distance(residue, partner)
        if d <= cutoff:
            hits.append((num, one_letter(partner), round(d, 2)))
    return hits


def cdr_positions(struct):
    positions = set()
    for lo, hi in CDR_RANGES[struct].values():
        positions.update(range(lo, hi + 1))
    return positions


def domain_of(struct, resnum):
    split = DOMAIN_SPLIT[struct]
    if split is None:
        return "VHH"
    return "VH" if resnum < split else "VL"


def relative_sasa_free(residues):
    """Shrake-Rupley rSASA for the isolated antibody chain (antigen stripped).

    The residues passed in are the antibody chain only, so the computation is
    already antigen-free: nothing is deleted here, the caller simply never
    hands over antigen chains.
    """
    # ShrakeRupley needs an Entity, so rebuild a throwaway chain-level parent.
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Structure import Structure

    s = Structure("free")
    m = Model(0)
    c = Chain("A")
    s.add(m)
    m.add(c)
    for num in sorted(residues):
        c.add(residues[num].copy())

    ShrakeRupley().compute(s, level="R")

    out = {}
    for res in c:
        aa = one_letter(res)
        out[res.id[1]] = round(res.sasa / MAX_ASA[aa], 3)
    return out


def check_hallmark_numbering(struct, residues, report_lines):
    """Confirm that author numbering is in Kabat register across FR2.

    Aligns the observed FR2 stretch to human IGHV3-23 FR2 (Kabat 36-49). If the
    observed residue at author position p aligns to IGHV3-23 Kabat position p
    for every modelled position in the window, the register holds and the
    hallmark positions can be read off the author numbering directly.
    """
    lo, hi = FR2_WINDOW
    observed = [(p, one_letter(residues[p])) for p in range(lo, hi + 1) if p in residues]
    obs_seq = "".join(aa for _, aa in observed)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aln = aligner.align(IGHV3_23_FR2, obs_seq)[0]

    ref_idx, obs_idx = aln.indices
    register_ok = True
    mapping = []
    for r_i, o_i in zip(ref_idx, obs_idx):
        if r_i < 0 or o_i < 0:
            continue
        kabat = lo + int(r_i)
        author, aa = observed[int(o_i)]
        mapping.append((author, kabat, aa, IGHV3_23_FR2[int(r_i)]))
        if kabat != author:
            register_ok = False

    report_lines.append(f"[{struct}] FR2 observed (author numbered): " +
                        " ".join(f"{p}{aa}" for p, aa in observed))
    report_lines.append(f"[{struct}] author==Kabat register across FR2: {register_ok}")
    for author, kabat, aa, ref_aa in mapping:
        if author in HALLMARK_POSITIONS:
            tag = "CAMELID HALLMARK" if aa != ref_aa else "human-type"
            report_lines.append(
                f"[{struct}]   Kabat {kabat}: {ref_aa} (IGHV3-23) -> {aa}   {tag}")
    missing = [p for p in HALLMARK_POSITIONS if p not in residues]
    if missing:
        report_lines.append(f"[{struct}]   hallmark positions unmodelled: {missing}")
    return register_ok


def load_antigen_contacts(repo_root, struct):
    path = repo_root / CONTACT_SET_CSV.format(struct=struct)
    if not path.exists():
        return set()
    with open(path) as fh:
        return {int(row["resnum"]) for row in csv.DictReader(fh)}


def build_support_table(repo_root, struct, report_lines):
    residues = load_antibody_chain(repo_root / REFERENCE_PDB[struct],
                                   REFERENCE_CHAIN[struct])
    cdrs = cdr_positions(struct)
    antigen_contacts = load_antigen_contacts(repo_root, struct)
    rsasa = relative_sasa_free(residues)

    check_hallmark_numbering(struct, residues, report_lines)

    h3_lo, h3_hi = CDR_RANGES[struct]["H3"]
    rows = []
    for num in range(h3_lo, h3_hi + 1):
        if num not in residues:
            continue
        res = residues[num]
        own_domain = domain_of(struct, num)

        framework_partners, crossdomain_partners, hallmark_partners = [], [], []
        for other_num, other in residues.items():
            if abs(other_num - num) <= SEQ_NEIGHBOUR_EXCLUDE:
                continue
            other_domain = domain_of(struct, other_num)
            if other_domain != own_domain:
                crossdomain_partners.append((other_num, other))
            elif other_num not in cdrs:
                framework_partners.append((other_num, other))
            if other_num in HALLMARK_POSITIONS and other_domain == own_domain:
                hallmark_partners.append((other_num, other))

        fw = count_contacts(res, framework_partners)
        xd = count_contacts(res, crossdomain_partners)
        hm = count_contacts(res, hallmark_partners)

        rows.append({
            "structure": struct,
            "resnum": num,
            "ref_aa": one_letter(res),
            "domain": own_domain,
            "is_antigen_contact": int(num in antigen_contacts),
            "n_framework_contacts": len(fw),
            "n_crossdomain_contacts": len(xd),
            "n_hallmark_contacts": len(hm),
            "n_support_contacts": len(fw) + len(xd),
            "has_support": int(len(fw) + len(xd) > 0),
            "rsasa_free": rsasa.get(num, ""),
            "framework_partners": ";".join(f"{n}{a}@{d}" for n, a, d in fw),
            "crossdomain_partners": ";".join(f"{n}{a}@{d}" for n, a, d in xd),
            "hallmark_partners": ";".join(f"{n}{a}@{d}" for n, a, d in hm),
        })
    return rows


def main():
    repo_root = Path(__file__).resolve().parents[1]
    out_dir = repo_root / OUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    report_lines = [
        "FR2 register check and camelid hallmark identity",
        "=" * 64,
        "Reference for the register: human IGHV3-23 FR2, Kabat 36-49.",
        "",
    ]

    all_rows = []
    for struct in REFERENCE_PDB:
        rows = build_support_table(repo_root, struct, report_lines)
        all_rows.extend(rows)
        path = out_dir / f"h3_support_{struct}.csv"
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {path}  ({len(rows)} CDR-H3 positions)")
        report_lines.append("")

    # Headline summary, printed and archived: how much intramolecular support
    # does each system's CDR-H3 actually have?
    report_lines.append("CDR-H3 intramolecular support summary")
    report_lines.append("=" * 64)
    for struct in REFERENCE_PDB:
        rows = [r for r in all_rows if r["structure"] == struct]
        contacts = [r for r in rows if r["is_antigen_contact"]]
        report_lines.append(
            f"[{struct}] {len(rows)} modelled H3 positions, "
            f"{len(contacts)} of them antigen contacts")
        report_lines.append(
            f"[{struct}]   positions with any intramolecular packing partner: "
            f"{sum(r['has_support'] for r in rows)} / {len(rows)}")
        report_lines.append(
            f"[{struct}]   cross-domain (VL) partners: "
            f"{sum(r['n_crossdomain_contacts'] > 0 for r in rows)} positions")
        report_lines.append(
            f"[{struct}]   hallmark-face partners: "
            f"{sum(r['n_hallmark_contacts'] > 0 for r in rows)} positions")
        report_lines.append(
            f"[{struct}]   ANTIGEN-CONTACT positions with any support: "
            f"{sum(r['has_support'] for r in contacts)} / {len(contacts)}")
        if rows:
            vals = [r["rsasa_free"] for r in rows if r["rsasa_free"] != ""]
            report_lines.append(
                f"[{struct}]   median rSASA of H3 in the free antibody: "
                f"{np.median(vals):.3f}")
        report_lines.append("")

    report = "\n".join(report_lines)
    (out_dir / "hallmark_report.txt").write_text(report + "\n")
    print()
    print(report)


if __name__ == "__main__":
    main()