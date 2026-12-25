import sys, os
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
D, OUT = sys.argv[1], sys.argv[2]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.8,
    "axes.spines.top":False,"axes.spines.right":False,"savefig.dpi":400,"figure.dpi":140})
C={"baseline":"#0072B2","ensemble":"#D55E00"}
LAB={"baseline":"ProteinMPNN","ensemble":"Ensemble"}

rows=pd.read_csv(f"{D}/contact_rows.csv"); rows=rows[rows.method.isin(C)]
per=pd.read_csv(f"{D}/contact_per_design.csv"); per=per[per.method.isin(C)]

fig=plt.figure(figsize=(7.2,4.6))
gs=fig.add_gridspec(2,2,height_ratios=[1,1.1],hspace=0.52,wspace=0.28)

# --- Row 1: overall preservation per system
for j,struct in enumerate(["9NH7","9NFU"]):
    ax=fig.add_subplot(gs[0,j])
    for k,m in enumerate(["baseline","ensemble"]):
        v=per[(per.structure==struct)&(per.method==m)].preserved_3A_rate.values*100
        bp=ax.boxplot([v],positions=[k],widths=.5,patch_artist=True,showfliers=False,
                      medianprops=dict(color="black",lw=1.1),whiskerprops=dict(lw=.7),
                      capprops=dict(lw=.7),boxprops=dict(lw=.7))
        bp["boxes"][0].set_facecolor(C[m]); bp["boxes"][0].set_alpha(.55); bp["boxes"][0].set_edgecolor("black")
        rng=np.random.default_rng(k)
        ax.scatter(k+rng.uniform(-.15,.15,len(v)),v,s=3,color=C[m],alpha=.45,linewidths=0,zorder=3)
        ax.annotate(f"{v.mean():.1f}%",(k,v.mean()),xytext=(22,-3),textcoords="offset points",fontsize=7)
    b=per[(per.structure==struct)&(per.method=="baseline")].preserved_3A_rate.mean()*100
    ax.axhline(b-7.1,color="#B00020",ls=":",lw=1.0,zorder=1)
    ax.set_xticks([0,1]); ax.set_xticklabels([LAB[m] for m in C], fontsize=7.5)
    ax.set_xlim(-.6,1.9); ax.set_ylim(20,105)
    ax.set_title(f"{struct} ({'VHH' if struct=='9NH7' else 'scFv'}), all 14 contacts",fontsize=8.5,pad=4)
    ax.grid(axis="y",lw=.4,alpha=.3); ax.set_axisbelow(True)
    if j==0: ax.set_ylabel("contacts preserved\nat 3 Å (%)")

# --- Row 2: per-loop breakdown
for j,struct in enumerate(["9NH7","9NFU"]):
    ax=fig.add_subplot(gs[1,j])
    sub=rows[rows.structure==struct]
    loops=sorted(sub.loop.unique())
    w=.36
    for k,m in enumerate(["baseline","ensemble"]):
        vals=[100*sub[(sub.loop==L)&(sub.method==m)].preserved_3A.mean() for L in loops]
        ax.bar(np.arange(len(loops))+(k-.5)*w, vals, width=w, color=C[m], alpha=.75,
               edgecolor="black", lw=.6, zorder=2)
    for i,L in enumerate(loops):
        n=sub[(sub.method=="baseline")&(sub.loop==L)].resnum.nunique()
        ax.annotate(f"{n} contact" + ("s" if n!=1 else ""),(i,105),ha="center",fontsize=6.5,color="#555")
        d=100*(sub[(sub.loop==L)&(sub.method=="ensemble")].preserved_3A.mean()
              -sub[(sub.loop==L)&(sub.method=="baseline")].preserved_3A.mean())
        ev=100*sub[(sub.loop==L)&(sub.method=="ensemble")].preserved_3A.mean()
        if abs(d)>=3:
            ax.annotate(f"{d:+.0f} pts",(i+w/2,ev+3),ha="center",fontsize=7,weight="bold",
                        color="#B00020" if d<0 else "#1B7837")
    ax.set_xticks(range(len(loops))); ax.set_xticklabels(loops)
    ax.set_ylim(0,118); ax.set_xlabel("CDR loop", labelpad=1)
    ax.set_xlim(-0.75, len(loops)-0.25)
    ax.grid(axis="y",lw=.4,alpha=.3); ax.set_axisbelow(True)
    ax.set_title(f"{struct}, by loop", fontsize=8.5, pad=10)
    if j==0: ax.set_ylabel("contacts preserved\nat 3 Å (%)")
fig.legend(handles=[Patch(facecolor=C[m],alpha=.75,edgecolor="black",label=LAB[m]) for m in C]+
           [plt.Line2D([0],[0],color="#B00020",ls=":",label="noninferiority margin, Δ = 7.1%")],
           loc="lower center",ncol=3,frameon=False,fontsize=7,bbox_to_anchor=(0.5,-0.012))
fig.suptitle("The interface cost falls almost entirely on CDR-H3",
             fontsize=10,y=0.985,x=0.012,ha="left",weight="bold")
fig.subplots_adjust(left=0.105,right=0.985,top=0.895,bottom=0.135)
fig.savefig(f"{OUT}/fig1_mechanism.png"); fig.savefig(f"{OUT}/fig1_mechanism.pdf")
print("ok")
