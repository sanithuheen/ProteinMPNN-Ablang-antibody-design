import sys, pandas as pd, numpy as np
D=sys.argv[1]
d=pd.read_csv(f"{D}/ablation_paired_deltas.csv")
print("=== ablation_paired_deltas: distinct values per condition ===")
r=d.groupby(['struct','cond']).agg(
    n_pairs=('seed','count'),
    uniq_baseline=('baseline','nunique'),
    uniq_ensemble=('ensemble','nunique'),
    uniq_delta=('delta','nunique'),
    min_delta=('delta','min'), max_delta=('delta','max'))
print(r.to_string())
print("\n=== how concentrated? top delta value share ===")
for (s,c),g in d.groupby(['struct','cond']):
    vc=g.delta.value_counts(normalize=True)
    print(f"{s:6s} {c:12s} n={len(g):4d} distinct={g.delta.nunique():3d} "
          f"most-common delta={vc.index[0]:.6f} occurs {100*vc.iloc[0]:.0f}% of pairs")
print("\n=== underlying sequences: oasis_scores.csv ===")
o=pd.read_csv(f"{D}/oasis_scores.csv")
o['grp']=o.id.str.rsplit('_s',n=1).str[0]
g=o.groupby('grp')['Heavy OASis Identity'].agg(['count','nunique','min','max'])
print(g.to_string())
print("\n=== Spearman table: quantisation ===")
sp=pd.read_csv(f"{D}/spearman_oasis_vs_rmsd.csv")
print(sp[['structure','method','n_paired','n_unique_oasis_values','n_unique_sequences','spearman_rho','p_permutation','q_BH_within_E1']].to_string(index=False))
