"""
Tier B: the H3-protected design arms.

WHY THIS EXISTS
---------------
Stage C established that the interface cost on 9NH7 is not spread across the arm
and is not a substitution at the antigen contacts. It is a bodily displacement of
CDR-H3 in 36 of 100 designs, and which designs swing follows from the residue the
prior writes at ONE position: 104, the only CDR-H3 position that packs against the
camelid hallmark face. Large residue (I/L) -> the loop holds. Small residue (G/S/A)
-> the anchor cannot reach, the loop pivots, and all ten antigen contacts move with
it. 94 of 100 designs are classified by that residue alone.

The Discussion now says, in EDIT 4: "If the damage runs through one anchor, the
position to protect is identifiable in advance from the deposited structure, and
restricting the prior across the whole of CDR-H3 may be more than is needed.
Whether a constraint at a single position would retain the humanness gain is
untested."

This script tests it. It generates design arms in which the AbLang prior is
suppressed at chosen positions while ProteinMPNN still designs them, so the prior
keeps acting everywhere else.

  anchor  AbLang zeroed at the anchor positions only (9NH7: position 104).
          The minimal intervention. If this recovers the geometry while keeping
          the humanness gain, that is the actionable fix the reviewer asked for.

  h3prot  AbLang zeroed across all of CDR-H3. The intervention the Discussion
          originally proposed. Expected to cost more humanness than `anchor`.

  full_ensemble / full_baseline
          Regenerated comparators. OPTIONAL but recommended: the published main
          arms came from a different driver, so regenerating them here puts all
          four arms through ONE decode loop with shared seeds. That makes the
          comparison paired and removes any driver difference as a confound.

CRITICALLY, UNLIKE THE TIER A ABLATION ARMS, these arms design every CDR position
from scratch, exactly as the main arms do. So they ARE directly comparable with
Tables I and II. That is the whole point: Tier A could not be.

SAFETY
------
Position numbering is the thing most likely to go silently wrong here, so the
script refuses to run unless the mapping checks out. Protected positions are given
as PDB RESIDUE NUMBERS, converted with a per-structure offset, and then verified
against the deposited residue letter. A mismatch aborts before any design is made.
The offsets below were derived from two independent loops per structure.

It also counts how many times the gate actually fired and asserts it equals
positions x designs, so a silently inactive gate cannot masquerade as a result.

USAGE
-----
    # mapping checks only, no GPU, no design -- ALWAYS RUN THIS FIRST
    python run_TierB.py --check-only

    # small smoke test
    python run_TierB.py --arms anchor --n-designs 3 --overwrite

    # the real run
    python run_TierB.py --arms anchor h3prot full_ensemble full_baseline --overwrite

Output: Ablation_results/unfilled_x_tierb/<struct>_<arm>.fasta
Then fill the X placeholders exactly as the ablation arms were filled, before
folding.
"""

import argparse
import os
from collections import Counter

import numpy as np
import torch

# The ablation driver imports this module under an older name. Accept either.
try:
    from get_ensemble_sequences import (
        PMPNN_ALPHABET, AbLangEnsembleHelper, load_proteinmpnn, ensemble_design,
        chain_code_map, build_position_bookkeeping, apply_cdr_mask,
    )
except ImportError:
    from ensemble_pmpnn_ablang import (
        PMPNN_ALPHABET, AbLangEnsembleHelper, load_proteinmpnn, ensemble_design,
        chain_code_map, build_position_bookkeeping, apply_cdr_mask,
    )

from protein_mpnn_utils import parse_PDB, tied_featurize

ABLANG_WEIGHTS_DIR = "ABLANG_MODEL_WEIGHTS"   # <-- same folder run_Ablation.py uses

# ---------------------------------------------------------------------------
# Structure settings. Design-position indices are 0-indexed in the concatenated
# sequence and are copied verbatim from run_Ablation.py so the two scripts
# cannot drift apart.
#
# resnum_offset: global_index = pdb_resnum + resnum_offset.
#   9NH7: CDR-H3 resnums 97-111 -> indices 95-109, and CDR-H1 resnums 26-33 ->
#         indices 24-31. Both give -2.
#   9NFU: CDR-H3 resnums 97-110 -> indices 99-112, and CDR-H1 resnums 26-33 ->
#         indices 28-35. Both give +2.
#
# protect_resnums: the anchor positions, as PDB residue numbers, with the
#   deposited residue letter for verification.
#   9NH7 -> 104 L, the single hallmark-face anchor Stage C identified.
#   9NFU -> EMPTY BY DEFAULT. Its anchors are mostly VL-facing, the prior leaves
#   them chemically alone (mean volume change 5.3 vs 19.4 A^3), and 9NFU shows no
#   interface cost to fix. Fill this in from h3_support.csv ONLY if you want the
#   anchor arm on 9NFU as a negative control; with it empty, the 9NFU anchor arm
#   is identical to full_ensemble and the script says so and skips it.
# ---------------------------------------------------------------------------
STRUCTURES = {
    "9NFU": {
        "pdb_path": "structures/raw/9NFU.pdb",
        "masked_chains": ["C"],
        "visible_chains": ["A"],
        "domain_layout": {"C": [(None, 0, 3), ("H", 3, 124), (None, 124, 143),
                                ("L", 143, None)]},
        "ablang_domains": ("H", "L"),
        "cdrh3": list(range(99, 113)),
        "others": (list(range(28, 36)) + list(range(53, 61)) + list(range(168, 172))
                   + list(range(189, 192)) + list(range(228, 238))),
        "resnum_offset": +2,
        "protect_resnums": {},            # e.g. {104: "Y"} -- see note above
    },
    "9NH7": {
        "pdb_path": "structures/raw/9NH7.pdb",
        "masked_chains": ["E"],
        "visible_chains": ["B", "H"],
        "domain_layout": {"E": [("H", 0, None)]},
        "ablang_domains": ("H",),
        "cdrh3": list(range(95, 110)),
        "others": list(range(24, 32)) + list(range(49, 57)),
        "resnum_offset": -2,
        "protect_resnums": {104: "L"},    # the hallmark-face anchor
    },
}

ARMS = ("anchor", "h3prot", "full_ensemble", "full_baseline")


class NoAbLang:
    """Adds nothing -> ensemble_design becomes ProteinMPNN-only."""

    def logits_at_position(self, masked_seq, domain, pos0):
        return np.zeros(20)


class GatedAbLang:
    """
    AbLang everywhere except a blocked set of (domain, domain_local_index).

    ensemble_design calls logits_at_position with the DOMAIN-LOCAL index, so the
    blocked set is built in that space by the caller. Blocked positions return a
    zero vector, which is exactly what the baseline arm passes, so at those
    positions ProteinMPNN alone decides -- while the prior still acts everywhere
    else in the same trajectory.
    """

    def __init__(self, inner, blocked):
        self.inner = inner
        self.blocked = set(blocked)
        self.n_blocked_calls = 0
        self.n_passed_calls = 0

    def logits_at_position(self, masked_seq, domain, pos0):
        if (domain, pos0) in self.blocked:
            self.n_blocked_calls += 1
            return np.zeros(20)
        self.n_passed_calls += 1
        return self.inner.logits_at_position(masked_seq, domain, pos0)


def antibody_chain_seq(S, chain_encoding_all, chain_code):
    idx = (chain_encoding_all[0] == chain_code).nonzero(as_tuple=True)[0]
    return "".join(PMPNN_ALPHABET[int(t)] for t in S[0, idx])


def resolve_protected(sname, cfg, native):
    """
    Turn protect_resnums into global indices, verifying each against the
    deposited residue. Returns [(resnum, global_index, expected_letter)].
    Raises SystemExit on any mismatch -- a wrong offset must not reach a GPU.
    """
    out, problems = [], []
    for resnum, expect in sorted(cfg["protect_resnums"].items()):
        gi = resnum + cfg["resnum_offset"]
        if not (0 <= gi < len(native)):
            problems.append(f"  resnum {resnum} -> index {gi}: outside the chain "
                            f"(length {len(native)})")
            continue
        got = native[gi]
        if got != expect:
            problems.append(f"  resnum {resnum} -> index {gi}: deposited residue is "
                            f"{got!r}, expected {expect!r}")
            continue
        if gi not in set(cfg["cdrh3"]) | set(cfg["others"]):
            problems.append(f"  resnum {resnum} -> index {gi}: not a designed "
                            f"position, so suppressing the prior there changes nothing")
            continue
        out.append((resnum, gi, expect))

    if problems:
        print(f"\n[{sname}] POSITION MAPPING FAILED:")
        for p in problems:
            print(p)
        print("\nNothing was designed. Fix resnum_offset or protect_resnums and "
              "re-run --check-only.")
        raise SystemExit(1)
    return out


def arm_spec(arm, cfg, protected_idx):
    """
    Returns (design_positions, ablang_blocked_global, method).

    Every arm designs the FULL CDR set, which is what makes these arms
    comparable with Tables I and II.
    """
    full_cdr = sorted(set(cfg["cdrh3"]) | set(cfg["others"]))
    if arm == "anchor":
        return full_cdr, sorted(protected_idx), "ensemble"
    if arm == "h3prot":
        return full_cdr, sorted(cfg["cdrh3"]), "ensemble"
    if arm == "full_ensemble":
        return full_cdr, [], "ensemble"
    if arm == "full_baseline":
        return full_cdr, [], "baseline"
    raise ValueError(arm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-designs", type=int, default=100)
    ap.add_argument("--outdir", default="Ablation_results/unfilled_x_tierb")
    ap.add_argument("--checkpoint",
                    default="ProteinMPNN/vanilla_model_weights/v_48_020.pt")
    ap.add_argument("--ablang-weights", default=ABLANG_WEIGHTS_DIR)
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--temperature", type=float, default=0.1)
    ap.add_argument("--structures", nargs="+", default=list(STRUCTURES))
    ap.add_argument("--arms", nargs="+", default=["anchor", "h3prot"], choices=ARMS)
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--check-only", action="store_true",
                    help="verify position mapping and print the plan; no model, no design")
    args = ap.parse_args()

    if not args.check_only:
        os.makedirs(args.outdir, exist_ok=True)
    pmpnn = None

    for sname in args.structures:
        cfg = STRUCTURES[sname]
        masked, visible = cfg["masked_chains"], cfg["visible_chains"]
        print(f"\n=== {sname} ===")

        pdb_dict_list = parse_PDB(cfg["pdb_path"], input_chain_list=masked + visible)
        name = pdb_dict_list[0]["name"]
        chain_id_dict = {name: (masked, visible)}
        (X, S, mask, lengths, chain_M, chain_encoding_all, letter_list, visible_list,
         masked_list, masked_chain_length_list, chain_M_pos, omit_AA_mask, residue_idx,
         dihedral_mask, tied_pos_list_of_lists_list, pssm_coef, pssm_bias,
         pssm_log_odds_all, bias_by_res_all, tied_beta) = tied_featurize(
            [pdb_dict_list[0]], args.device, chain_id_dict)

        code_map = chain_code_map(masked, visible)
        code_to_pdb_chain = {c: letter for letter, c in code_map.items()}
        domain_of_position, domain_local_index, wt_chain_seqs = build_position_bookkeeping(
            S, chain_encoding_all, code_to_pdb_chain, cfg["domain_layout"], chain_M_pos)

        ab_code = code_map[masked[0]]
        native = antibody_chain_seq(S, chain_encoding_all, ab_code)

        protected = resolve_protected(sname, cfg, native)
        protected_idx = [gi for _, gi, _ in protected]
        if protected:
            for resnum, gi, letter in protected:
                print(f"  [ok] protect resnum {resnum} = index {gi} = "
                      f"deposited {letter}  (domain {domain_of_position[gi]}, "
                      f"local {domain_local_index[gi]})")
        else:
            print("  no protected positions configured")

        full_cdr = sorted(set(cfg["cdrh3"]) | set(cfg["others"]))
        print(f"  designed positions: {len(full_cdr)} "
              f"(CDR-H3 {len(cfg['cdrh3'])}, other loops {len(cfg['others'])})")

        if args.check_only:
            for arm in args.arms:
                dp, blocked, method = arm_spec(arm, cfg, protected_idx)
                note = ""
                if arm == "anchor" and not blocked:
                    note = "  <-- identical to full_ensemble, will be SKIPPED"
                print(f"    {arm:14s} design {len(dp):3d}  prior suppressed at "
                      f"{len(blocked):3d}  method {method}{note}")
            continue

        if pmpnn is None:
            pmpnn = load_proteinmpnn(args.checkpoint, device=args.device)

        inner = None
        for arm in args.arms:
            design_pos, blocked_global, method = arm_spec(arm, cfg, protected_idx)

            if arm == "anchor" and not blocked_global:
                print(f"  {arm}: no protected positions for {sname} -- "
                      f"identical to full_ensemble, skipped")
                continue

            path = os.path.join(args.outdir, f"{sname}_{arm}.fasta")
            if os.path.exists(path) and not args.overwrite:
                print(f"  skipping {path} (exists; --overwrite to redo)")
                continue

            if method == "baseline":
                helper = NoAbLang()
            else:
                if inner is None:
                    inner = AbLangEnsembleHelper(
                        device=args.device, domains=cfg["ablang_domains"],
                        weights_dir=args.ablang_weights)
                blocked_pairs = [(domain_of_position[i], domain_local_index[i])
                                 for i in blocked_global]
                helper = GatedAbLang(inner, blocked_pairs)

            model_label = {"anchor": "ProteinMPNN+AbLang(anchor-protected)",
                           "h3prot": "ProteinMPNN+AbLang(H3-protected)",
                           "full_ensemble": "ProteinMPNN+AbLang",
                           "full_baseline": "ProteinMPNN"}[arm]

            print(f"  {arm:14s}: {len(design_pos)} designed, prior suppressed at "
                  f"{len(blocked_global)} -> {path}")

            design_set = set(design_pos)
            at_protected = {resnum: Counter() for resnum, _, _ in protected}

            with open(path, "w") as f:
                for seed in range(args.n_designs):
                    cmp_mask = chain_M_pos.clone()
                    base_seqs = apply_cdr_mask(cmp_mask, domain_of_position,
                                               domain_local_index, wt_chain_seqs,
                                               design_pos)
                    S_design, _ = ensemble_design(
                        pmpnn, helper,
                        X, S, chain_M, cmp_mask, mask, residue_idx, chain_encoding_all,
                        domain_of_position, domain_local_index, dict(base_seqs),
                        temperature=args.temperature, seed=seed)
                    seq = antibody_chain_seq(S_design, chain_encoding_all, ab_code)

                    changed = {i for i, (a, b) in enumerate(zip(seq, native)) if a != b}
                    assert changed <= design_set, (
                        f"{sname} {arm} seed {seed}: changed outside the design set: "
                        f"{sorted(changed - design_set)}")

                    for resnum, gi, _ in protected:
                        at_protected[resnum][seq[gi]] += 1

                    f.write(f">{sname}_{arm}_s{seed} model={model_label} "
                            f"T={args.temperature} n_designed={len(design_pos)} "
                            f"n_prior_suppressed={len(blocked_global)}\n{seq}\n")
                    f.flush()

            # The gate must have fired exactly once per protected position per design.
            if isinstance(helper, GatedAbLang) and blocked_global:
                expect = len(blocked_global) * args.n_designs
                if helper.n_blocked_calls != expect:
                    raise SystemExit(
                        f"  GATE CHECK FAILED for {sname}/{arm}: the prior was "
                        f"suppressed {helper.n_blocked_calls} times, expected {expect}. "
                        f"The arm is NOT what it claims to be -- do not use this file.")
                print(f"    [ok] gate fired {helper.n_blocked_calls} times "
                      f"({helper.n_passed_calls} positions kept the prior)")

            # The immediate read on the mechanism, before any folding.
            for resnum, counts in at_protected.items():
                top = ", ".join(f"{aa}:{n}" for aa, n in counts.most_common())
                print(f"    residue written at resnum {resnum}: {top}")

    if args.check_only:
        print("\nMapping verified. Nothing was designed. Drop --check-only to run.")


if __name__ == "__main__":
    main()