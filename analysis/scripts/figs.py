import sys, os
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

D, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.8,
    "axes.spines.top":False,"axes.spines.right":False,"xtick.direction":"out","ytick.direction":"out",
    "savefig.dpi":400,"figure.dpi":140})
# Okabe-Ito, colourblind safe
C = {"ProteinMPNN":"#0072B2","Ensemble":"#D55E00","AbMPNN":"#009E73","Natural":"#999999"}

def box(ax, data, pos, color, width=0.55):
    bp = ax.boxplot(data, positions=pos, widths=width, patch_artist=True, showfliers=False,
                    medianprops=dict(color="black", lw=1.1), whiskerprops=dict(lw=0.7),
                    capprops=dict(lw=0.7), boxprops=dict(lw=0.7))
    for b in bp["boxes"]:
        b.set_facecolor(color); b.set_alpha(0.55); b.set_edgecolor("black")
    return bp

def strip(ax, vals, x, color, n=100, seed=0):
    rng = np.random.default_rng(seed)
    ax.scatter(x + rng.uniform(-0.17,0.17,len(vals)), vals, s=3.2, color=color,
               alpha=0.5, linewidths=0, zorder=3)

# ---------------- Figure 1: humanness ----------------
pm = pd.read_csv(f"{D}/oasis_proteinmpnn_summary.csv").rename(columns={"oasis_score":"v"})
en = pd.read_csv(f"{D}/oasis_ensemble_summary.csv").rename(columns={"oasis_identity":"v"})
ab = pd.read_csv(f"{D}/oasis_abmpnn_summary.csv").rename(columns={"oasis_score":"v"})
nat = pd.read_csv(f"{D}/oasis_sabdab_natural_summary.csv").rename(columns={"oasis_score":"v"})
nfu = pd.read_csv(f"{D}/oasis_9NFU_perchain.csv")  # per-design heavy/light, from BioPhi workbooks

def series(struct, chain, method):
    """Per-design OASis identity for the endpoint actually reported in Table 1."""
    if struct == "9NH7":                       # VHH: single chain, summary CSV is the heavy endpoint
        s = {"ProteinMPNN":pm,"Ensemble":en,"AbMPNN":ab}[method]
        return s[s.structure=="9NH7"]["v"].values
    sub = nfu[(nfu.method==method)&(nfu.chain==chain)]
    return sub["value"].values

panels = [("9NH7","Heavy","9NH7 (VHH)"),("9NFU","Heavy","9NFU (scFv), heavy"),("9NFU","Light","9NFU (scFv), light")]
methods = ["ProteinMPNN","Ensemble","AbMPNN"]
fig, axes = plt.subplots(1,3, figsize=(7.2,3.1), sharey=True)
for ax,(struct,chain,title) in zip(axes,panels):
    for i,m in enumerate(methods):
        vals = series(struct, chain, m)
        box(ax,[vals],[i],C[m]); strip(ax,vals,i,C[m],seed=i)
    natv = nat[nat.chain==("heavy" if chain=="Heavy" else "light")]["v"]
    ax.axhline(natv.median(), color=C["Natural"], ls="--", lw=1.0, zorder=1)
    ax.set_xticks(range(3)); ax.set_xticklabels(methods, rotation=20, ha="right")
    ax.set_title(title, fontsize=8.5, pad=4)
    ax.grid(axis="y", lw=0.4, alpha=0.3); ax.set_axisbelow(True)
axes[0].set_ylabel("OASis identity")
axes[0].set_ylim(0.55, 0.98)
fig.legend(handles=[Patch(facecolor=C[m],alpha=.55,edgecolor="black",label=m) for m in methods]+
           [plt.Line2D([0],[0],color=C["Natural"],ls="--",label="natural antibodies (SAbDab, median)")],
           loc="lower center", ncol=4, frameon=False, fontsize=7, bbox_to_anchor=(0.5,0.0))
fig.suptitle("Humanness by design method", fontsize=9.5, y=0.985, x=0.012, ha="left", weight="bold")
fig.tight_layout(rect=[0,0.10,1,0.93])
fig.savefig(f"{OUT}/fig1_humanness.png"); fig.savefig(f"{OUT}/fig1_humanness.pdf"); plt.close(fig)

# ---------------- Figure 2: CDR-loop RMSD ----------------
rm = pd.read_csv(f"{D}/cdr_rmsd_results.csv")
rm = rm[rm.method.isin(["baseline","ensemble"])]
lab = {"baseline":"ProteinMPNN","ensemble":"Ensemble"}
fig, axes = plt.subplots(1,2, figsize=(7.2,3.0),
                         gridspec_kw={"width_ratios":[3,6]}, sharey=True)
for ax,(struct,loops) in zip(axes,[("9NH7",["H1","H2","H3"]),("9NFU",["H1","H2","H3","L1","L2","L3"])]):
    for j,loop in enumerate(loops):
        for k,meth in enumerate(["baseline","ensemble"]):
            sub = rm[(rm.structure==struct)&(rm.method==meth)&(rm.cdr==loop)]
            x = j + (k-0.5)*0.36
            box(ax,[sub.rmsd_angstrom.values],[x],C[lab[meth]],width=0.3)
            lo = sub[sub.low_confidence==1]
            if len(lo):
                ax.scatter(np.full(len(lo),x), lo.rmsd_angstrom.values, s=7,
                           facecolors="none", edgecolors="#444", linewidths=0.6, zorder=4)
    ax.set_xticks(range(len(loops))); ax.set_xticklabels(loops)
    ax.set_title(f"{struct} ({'VHH' if struct=='9NH7' else 'scFv'})", fontsize=8.5, pad=4)
    ax.set_xlabel("CDR loop"); ax.grid(axis="y", lw=0.4, alpha=0.3); ax.set_axisbelow(True)
axes[0].set_ylabel("CDR-loop RMSD to experimental structure (Å)")
fig.legend(handles=[Patch(facecolor=C["ProteinMPNN"],alpha=.55,edgecolor="black",label="ProteinMPNN"),
                    Patch(facecolor=C["Ensemble"],alpha=.55,edgecolor="black",label="Ensemble"),
                    plt.Line2D([0],[0],marker="o",color="none",markerfacecolor="none",
                               markeredgecolor="#444",label="low-confidence fold (CDR-H3 pLDDT < 70)")],
           loc="lower center", ncol=3, frameon=False, fontsize=7, bbox_to_anchor=(0.5,-0.03))
fig.suptitle("CDR-loop accuracy after ESMFold refolding", fontsize=9.5, y=0.99, x=0.02, ha="left", weight="bold")
fig.tight_layout(rect=[0,0.08,1,0.94])
fig.savefig(f"{OUT}/fig2_rmsd.png"); fig.savefig(f"{OUT}/fig2_rmsd.pdf"); plt.close(fig)

# ---------------- Figure 3: antigen contacts ----------------
cp = pd.read_csv(f"{D}/contact_per_design.csv")
cs = pd.read_csv(f"{D}/contact_statistics.csv")
fig, axes = plt.subplots(1,2, figsize=(7.2,3.0), sharey=True)
for ax,struct in zip(axes,["9NH7","9NFU"]):
    for k,meth in enumerate(["baseline","ensemble"]):
        v = cp[(cp.structure==struct)&(cp.method==meth)]["preserved_3A_rate"].values*100
        box(ax,[v],[k],C[lab[meth]],width=0.5); strip(ax,v,k,C[lab[meth]],seed=k+7)
    st = cs[(cs.structure==struct)&(cs.measure=="preserved_3A_rate")].iloc[0]
    b = cp[(cp.structure==struct)&(cp.method=="baseline")]["preserved_3A_rate"].mean()*100
    e = cp[(cp.structure==struct)&(cp.method=="ensemble")]["preserved_3A_rate"].mean()*100
    ax.axhline(b-7.1, color="#B00020", ls=":", lw=1.0, zorder=1)
    ax.annotate(f"mean {b:.1f}%", (0,b), textcoords="offset points", xytext=(28,-2), fontsize=7)
    ax.annotate(f"mean {e:.1f}%", (1,e), textcoords="offset points", xytext=(28,-2), fontsize=7)
    ax.set_xticks([0,1]); ax.set_xticklabels(["ProteinMPNN","Ensemble"])
    q = float(st.q_bh_reference_only)
    exp = int(np.floor(np.log10(q))); man = q/10**exp
    qs = f"q = {man:.1f}" + r"$\times10^{%d}$" % exp if exp < -2 else f"q = {q:.3f}"
    ax.set_title(f"{struct} ({'VHH' if struct=='9NH7' else 'scFv'})   {qs}", fontsize=8.5, pad=4)
    ax.grid(axis="y", lw=0.4, alpha=0.3); ax.set_axisbelow(True)
axes[0].set_ylabel("Antigen-contact residues preserved at 3 Å (%)")
fig.legend(handles=[plt.Line2D([0],[0],color="#B00020",ls=":",label="noninferiority margin, Δ = 7.1% below baseline")],
           loc="lower center", frameon=False, fontsize=7, bbox_to_anchor=(0.5,-0.02))
fig.suptitle("Antigen-contact preservation: the humanness versus interface trade-off",
             fontsize=9.5, y=0.99, x=0.02, ha="left", weight="bold")
fig.tight_layout(rect=[0,0.07,1,0.94])
fig.savefig(f"{OUT}/fig3_contacts.png"); fig.savefig(f"{OUT}/fig3_contacts.pdf"); plt.close(fig)
print("wrote figures to", OUT)
