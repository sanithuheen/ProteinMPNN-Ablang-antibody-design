"""
STAGE B of the VHH-support analysis.

Stage A asked, on the deposited structures, which CDR-H3 residues are
buttressed by the rest of the antibody. Stage B asks what the humanness prior
does to those residues, and whether structural support predicts the damage.

Three quantities per CDR-H3 position:

  ref_retention_<arm>   fraction of the 100 designs that keep the deposited
                        residue at this position
  js_divergence         Jensen-Shannon divergence between the baseline and
                        ensemble amino-acid distributions at this position.
                        This is the direct answer to "is AbLang rewriting this
                        residue?" and it needs no reference residue.
  d_displacement        change in mean Calpha displacement, ensemble minus
                        baseline, from the existing per-contact table.
                        Available at antigen-contact positions only.

The test is whether js_divergence and d_displacement track the Stage A
support columns. Read the CONFOUND section of the report before quoting any
pooled number: support is almost perfectly confounded with system here.

Reads only. Writes to vhh_support_analysis/output/.
"""
import json, math, sys
from pathlib import Path
import numpy as np, pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1 as THREE2ONE

REPO = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent / "output"
RNG = np.random.default_rng(0)
N_PERM = 10000
AAS = list("ACDEFGHIKLMNPQRSTVWY")

# Zamyatnin (1972) residue volumes, A^3; Kyte-Doolittle hydropathy.
VOL = dict(A=88.6,C=108.5,D=111.1,E=138.4,F=189.9,G=60.1,H=153.2,I=166.7,
           K=168.6,L=166.7,M=162.9,N=114.1,P=112.7,Q=143.8,R=173.4,S=89.0,
           T=116.1,V=140.0,W=227.8,Y=193.6)
KD = dict(A=1.8,C=2.5,D=-3.5,E=-3.5,F=2.8,G=-0.4,H=-3.2,I=4.5,K=-3.9,L=3.8,
          M=1.9,N=-3.5,P=-1.6,Q=-3.5,R=-4.5,S=-0.8,T=-0.7,V=4.2,W=-0.9,Y=-1.3)
AROMATIC = set("FWY")

CFG = {
    "9NH7": dict(pdb="structures/raw/9NH7_EBH.pdb", chain="E",
                 base="baseline_sequences/baseline_sequences_final_filled/9NH7_EBH.fa",
                 ens="ensemble_sequences/ensemble_sequences_final_filled/9NH7.fa",
                 h3=(97, 111),
                 cdrs=[(26,33),(51,58),(97,111)]),
    "9NFU": dict(pdb="structures/raw/9NFU.pdb", chain="C",
                 base="baseline_sequences/baseline_sequences_final_filled/9NFU.fa",
                 ens="ensemble_sequences/ensemble_sequences_final_filled/9NFU.fa",
                 h3=(97, 110),
                 cdrs=[(26,33),(51,58),(97,110),(166,169),(187,189),(226,235)]),
}


def ref_residues(pdb, chain):
    st = PDBParser(QUIET=True).get_structure("x", REPO / pdb)[0][chain]
    return {r.id[1]: THREE2ONE.get(r.get_resname(), "X") for r in st if r.id[0] == " "}


def load_arm(fasta, first_resnum, positions):
    """Return {resnum: [aa per design]} using fasta_index = resnum - first_resnum.

    The mapping is asserted, not assumed: every framework position of every
    design must equal the deposited residue, and that is checked by the caller.
    """
    seqs = [str(r.seq) for r in SeqIO.parse(REPO / fasta, "fasta")]
    cols = {}
    for n in positions:
        i = n - first_resnum
        cols[n] = [s[i] for s in seqs]
    return cols, len(seqs), len(set(seqs))


def check_mapping(fasta, first_resnum, ref, designed):
    """Framework positions must be untouched. Returns number of mismatches."""
    bad = 0
    for rec in SeqIO.parse(REPO / fasta, "fasta"):
        s = str(rec.seq)
        for n, aa in ref.items():
            if n in designed:
                continue
            if s[n - first_resnum] != aa:
                bad += 1
    return bad


def js_divergence(a, b):
    """Jensen-Shannon divergence in bits between two amino-acid count vectors."""
    p = np.array([a.count(x) for x in AAS], float); p /= p.sum()
    q = np.array([b.count(x) for x in AAS], float); q /= q.sum()
    m = 0.5 * (p + q)

    def kl(u, v):
        mask = u > 0
        return float(np.sum(u[mask] * np.log2(u[mask] / v[mask])))

    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def perm_diff(values, labels, n_perm=N_PERM):
    """Two-group mean difference (label 1 minus label 0) with a permutation p."""
    values, labels = np.asarray(values, float), np.asarray(labels, int)
    if len(set(labels.tolist())) < 2:
        return float("nan"), float("nan"), "degenerate: one group empty"
    obs = values[labels == 1].mean() - values[labels == 0].mean()
    null = np.empty(n_perm)
    for i in range(n_perm):
        pl = RNG.permutation(labels)
        null[i] = values[pl == 1].mean() - values[pl == 0].mean()
    p = float((np.abs(null) >= abs(obs) - 1e-12).mean())
    return float(obs), p, ""


def main():
    contacts = pd.read_csv(REPO / "contact_analysis/contact_analysis/contact_rows.csv")
    rows, prov = [], {}

    for struct, cfg in CFG.items():
        support = pd.read_csv(OUT / f"h3_support_{struct}.csv")
        ref = ref_residues(cfg["pdb"], cfg["chain"])
        first = min(ref)
        h3 = list(range(cfg["h3"][0], cfg["h3"][1] + 1))

        # Full designed set, Table M1: 31 positions for 9NH7, 47 for 9NFU.
        designed = {n for a, b in cfg["cdrs"] for n in range(a, b + 1)}
        assert len(designed) == (31 if struct == "9NH7" else 47), len(designed)

        arms = {}
        for arm, key in (("baseline", "base"), ("ensemble", "ens")):
            bad = check_mapping(cfg[key], first, ref, designed)
            if bad:
                sys.exit(f"FATAL {struct}/{arm}: {bad} framework mismatches; mapping is wrong")
            arms[arm], n, uniq = load_arm(cfg[key], first, h3)
            prov[f"{struct}_{arm}"] = dict(n_designs=n, n_unique=uniq)

        # mean Calpha displacement per contact position per arm
        cs = contacts[(contacts.structure == struct) & (contacts.loop == "H3")]
        disp = (cs.groupby(["resnum", "method"])["ca_displacement_angstrom"]
                  .mean().unstack())

        for n in h3:
            b, e = arms["baseline"][n], arms["ensemble"][n]
            s = support[support.resnum == n].iloc[0]
            rec = dict(
                structure=struct, resnum=n, ref_aa=ref[n],
                is_antigen_contact=int(s.is_antigen_contact),
                n_support_contacts=int(s.n_support_contacts),
                has_support=int(s.has_support),
                n_crossdomain_contacts=int(s.n_crossdomain_contacts),
                n_hallmark_contacts=int(s.n_hallmark_contacts),
                rsasa_free=float(s.rsasa_free),
                ref_retention_baseline=b.count(ref[n]) / len(b),
                ref_retention_ensemble=e.count(ref[n]) / len(e),
                js_divergence=js_divergence(b, e),
                d_volume=np.mean([VOL[x] for x in e]) - np.mean([VOL[x] for x in b]),
                d_hydropathy=np.mean([KD[x] for x in e]) - np.mean([KD[x] for x in b]),
                d_aromatic=np.mean([x in AROMATIC for x in e]) - np.mean([x in AROMATIC for x in b]),
                d_glycine=np.mean([x == "G" for x in e]) - np.mean([x == "G" for x in b]),
                top_baseline=max(set(b), key=b.count),
                top_ensemble=max(set(e), key=e.count),
            )
            if n in disp.index and {"baseline", "ensemble"} <= set(disp.columns):
                rec["disp_baseline"] = float(disp.loc[n, "baseline"])
                rec["disp_ensemble"] = float(disp.loc[n, "ensemble"])
                rec["d_displacement"] = rec["disp_ensemble"] - rec["disp_baseline"]
            rows.append(rec)

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "h3_perturbation.csv", index=False)
    write_report(df, prov)
    print(df.to_string(index=False))


def write_report(df, prov):
    from scipy.stats import spearmanr
    L = []
    w = L.append
    w("CDR-H3 perturbation under the humanness prior, against Stage A support")
    w("=" * 72)
    w("")
    w("Design sets (pseudo-replication check)")
    for k, v in prov.items():
        w(f"  {k:22s} n={v['n_designs']}  distinct={v['n_unique']}")
    w("")

    for struct in df.structure.unique():
        d = df[df.structure == struct]
        c = d[d.is_antigen_contact == 1]
        w(f"[{struct}] {len(d)} H3 positions, {len(c)} antigen contacts")
        w(f"  supported positions         : {int(d.has_support.sum())} / {len(d)}")
        w(f"  supported AMONG contacts    : {int(c.has_support.sum())} / {len(c)}")
        w(f"  mean JS divergence, all H3  : {d.js_divergence.mean():.3f} bits")
        w(f"  mean JS divergence, supported / unsupported : "
          f"{d[d.has_support==1].js_divergence.mean():.3f} / "
          f"{d[d.has_support==0].js_divergence.mean():.3f}")
        if "d_displacement" in d and c.d_displacement.notna().any():
            w(f"  mean d_displacement at contacts : {c.d_displacement.mean():+.2f} A")
        w("")

    w("TEST 1 - within 9NFU, do supported H3 contacts move less?")
    w("-" * 72)
    c = df[(df.structure == "9NFU") & (df.is_antigen_contact == 1)].dropna(subset=["d_displacement"])
    obs, p, note = perm_diff(c.d_displacement, c.has_support)
    w(f"  supported n={int(c.has_support.sum())}, unsupported n={int((1-c.has_support).sum())}")
    w(f"  mean d_displacement, supported minus unsupported = {obs:+.3f} A   perm p = {p:.4f} {note}")
    w("  This is the only within-system test available. n is 7 positions; read it")
    w("  as descriptive.")
    w("")

    w("TEST 2 - does support predict rewriting (JS divergence)?")
    w("-" * 72)
    for struct in df.structure.unique():
        d = df[df.structure == struct]
        obs, p, note = perm_diff(d.js_divergence, d.has_support)
        rho, prho = spearmanr(d.n_support_contacts, d.js_divergence)
        w(f"  [{struct}] supported minus unsupported JS = {obs:+.3f} bits  perm p = {p:.4f} {note}")
        w(f"           Spearman(n_support, JS) rho = {rho:+.3f}  p = {prho:.3f}  (n={len(d)})")
    w("")

    w("TEST 3 - pooled, support vs displacement change at H3 contacts")
    w("-" * 72)
    c = df[(df.is_antigen_contact == 1)].dropna(subset=["d_displacement"])
    obs, p, note = perm_diff(c.d_displacement, c.has_support)
    rho, prho = spearmanr(c.n_support_contacts, c.d_displacement)
    w(f"  pooled n={len(c)} positions; supported minus unsupported = {obs:+.3f} A  perm p = {p:.4f}")
    w(f"  Spearman(n_support, d_displacement) rho = {rho:+.3f}  p = {prho:.3f}")
    w("")
    w("  CONFOUND - read before quoting the pooled number.")
    n7 = df[(df.structure == '9NH7') & (df.is_antigen_contact == 1)]
    w(f"  On 9NH7, {int(n7.has_support.sum())} of {len(n7)} H3 antigen contacts have any support.")
    w("  Support is therefore almost perfectly confounded with system, and the")
    w("  pooled contrast cannot separate 'unsupported' from 'is the nanobody'.")
    w("  Two complexes cannot break that confound. State it; do not test around it.")
    w("")

    w("TEST 4 - is the displacement explained by rewriting the contact residues?")
    w("-" * 72)
    w("  If the prior damaged the interface by substituting the contacting residues,")
    w("  per-position rewriting (JS) and per-position displacement change would track.")
    for struct in df.structure.unique():
        c = df[(df.structure == struct) & (df.is_antigen_contact == 1)].dropna(
            subset=["d_displacement"])
        rho, prho = spearmanr(c.js_divergence, c.d_displacement)
        w(f"  [{struct}] Spearman(JS, d_displacement) rho = {rho:+.3f}  p = {prho:.3f}  (n={len(c)})")
        nc = df[(df.structure == struct) & (df.is_antigen_contact == 0)]
        w(f"           mean JS: contacts {c.js_divergence.mean():.3f} vs "
          f"non-contacts {nc.js_divergence.mean():.3f}")
    w("")
    w("  H3 positions with framework/VL support - the loop's anchors:")
    for struct in df.structure.unique():
        a = df[(df.structure == struct) & (df.has_support == 1)]
        w(f"  [{struct}] {len(a)} anchors, mean JS {a.js_divergence.mean():.3f}, "
          f"mean |d_volume| {a.d_volume.abs().mean():.1f} A^3")
        for _, r in a.iterrows():
            w(f"      {int(r.resnum):>3d}{r.ref_aa}  support={int(r.n_support_contacts)}"
              f" xdom={int(r.n_crossdomain_contacts)} hallmark={int(r.n_hallmark_contacts)}"
              f" rSASA={r.rsasa_free:.2f}  JS={r.js_divergence:.3f}"
              f"  {r.top_baseline}->{r.top_ensemble}  dVol={r.d_volume:+.1f}")
    w("")

    w("Per-position table: output/h3_perturbation.csv")
    (OUT / "h3_perturbation_report.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()