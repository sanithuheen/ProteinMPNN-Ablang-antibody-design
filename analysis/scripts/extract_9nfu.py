import sys, pandas as pd
D=sys.argv[1]; rows=[]
for f,m in [('9NFU_ProteinMPNN_oasis.xlsx','ProteinMPNN'),('9NFU_ensemble_oasis.xlsx','Ensemble'),('9NFU_AbMPNN_oasis.xlsx','AbMPNN')]:
    ov=pd.read_excel(f"{D}/{f}", sheet_name='Overview', engine='openpyxl')
    for chain,col in [('Heavy','Heavy OASis Identity'),('Light','Light OASis Identity')]:
        v=pd.to_numeric(ov[col],errors='coerce').dropna()
        rows.append(pd.DataFrame({'structure':'9NFU','method':m,'chain':chain,'value':v.values,
                                  'antibody':ov.loc[v.index,'Antibody'].values}))
out=pd.concat(rows,ignore_index=True)
out.to_csv(f"{D}/oasis_9NFU_perchain.csv",index=False)
print(out.groupby(['method','chain'])['value'].agg(['count','mean','median','std']).round(4).to_string())
