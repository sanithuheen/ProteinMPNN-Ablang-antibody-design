import sys, pandas as pd
D=sys.argv[1]
d=pd.read_csv(f"{D}/contact_rows.csv")
d=d[d.method.isin(['baseline','ensemble'])]
print("=== contact residues per loop ===")
print(d[d.method=='baseline'].groupby(['structure','loop']).design_id.nunique().rename('designs').to_frame()
      .join(d[d.method=='baseline'].groupby(['structure','loop']).resnum.nunique().rename('contact_residues')).to_string())
print("\n=== 3 A preservation rate by loop and arm (%) ===")
p=(d.groupby(['structure','loop','method']).preserved_3A.mean()*100).unstack().round(1)
p['delta']=(p['ensemble']-p['baseline']).round(1)
print(p.to_string())
print("\n=== mean CA displacement by loop and arm (A) ===")
c=d.groupby(['structure','loop','method']).ca_displacement_angstrom.mean().unstack().round(2)
c['delta']=(c['ensemble']-c['baseline']).round(2)
print(c.to_string())
print("\n=== share of total lost contacts, 9NH7 ===")
for s in ['9NH7','9NFU']:
    sub=d[d.structure==s]
    base=sub[sub.method=='baseline'].groupby('loop').preserved_3A.sum()
    ens=sub[sub.method=='ensemble'].groupby('loop').preserved_3A.sum()
    lost=(base-ens)
    tot=lost.sum()
    print(f"-- {s}: total preserved-contact count lost = {int(tot)}")
    for loop in lost.index:
        n=sub[(sub.method=='baseline')&(sub.loop==loop)].resnum.nunique()
        share = 100*lost[loop]/tot if tot else float('nan')
        print(f"   {loop}: {n} contact residues, net lost {int(lost[loop])} ({share:.0f}% of all loss)")
