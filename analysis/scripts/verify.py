import sys, csv, statistics as st
from collections import defaultdict
D=sys.argv[1]
def rd(f):
    with open(f"{D}/{f}", newline='') as fh: return list(csv.DictReader(fh))
rm=rd('cdr_rmsd_results.csv')
print("rmsd methods:", sorted({r['method'] for r in rm}), "| structures:", sorted({r['structure'] for r in rm}))
print("cdrs:", sorted({r['cdr'] for r in rm}))
g=defaultdict(list)
for r in rm: g[(r['structure'],r['method'],r['cdr'])].append(float(r['rmsd_angstrom']))
print("\n-- Table 3 check (mean +/- SD (median)) --")
for k in [('9NH7','baseline','H3'),('9NH7','ensemble','H3'),('9NH7','baseline','H2'),('9NH7','ensemble','H2'),('9NFU','baseline','H1'),('9NFU','ensemble','H1')]:
    v=g.get(k,[])
    if v: print(f"{k}: n={len(v)} {st.mean(v):.3f} +/- {st.stdev(v):.3f} ({st.median(v):.3f})")
print("\n-- framework --")
fw=defaultdict(list)
for r in rm:
    if r.get('framework_rmsd_angstrom'): fw[(r['structure'],r['method'],r['domain'])].append(float(r['framework_rmsd_angstrom']))
for k in sorted(fw):
    if k[1] in ('baseline','ensemble'): print(k, f"{st.mean(fw[k]):.3f}")
print("\n-- low confidence designs (unique design_id with low_confidence=1 on H3) --")
lc=defaultdict(set); tot=defaultdict(set)
for r in rm:
    if r['cdr']=='H3':
        tot[(r['structure'],r['method'])].add(r['design_id'])
        if r['low_confidence']=='1': lc[(r['structure'],r['method'])].add(r['design_id'])
for k in sorted(tot): print(k, f"{len(lc[k])}/{len(tot[k])}")
print("\n-- contacts (Table 6) --")
cp=rd('contact_per_design.csv')
c=defaultdict(list)
for r in cp: c[(r['structure'],r['method'])].append(float(r['preserved_3A_rate']))
for k in sorted(c): print(k, f"n={len(c[k])} mean3A={100*st.mean(c[k]):.2f}%")
print("\n-- OASis means (NOTE: for 9NFU these summary files are whole-molecule,")
print("   not the per-chain endpoint in Table 1; see extract_9nfu.py) --")
for f,lab in [('oasis_proteinmpnn_summary.csv','ProteinMPNN'),('oasis_ensemble_summary.csv','ensemble'),('oasis_abmpnn_summary.csv','AbMPNN')]:
    o=rd(f); s=defaultdict(list)
    col='oasis_score' if 'oasis_score' in o[0] else 'oasis_identity'
    for r in o: s[r['structure']].append(float(r[col]))
    for k in sorted(s): print(f"{lab:12s} {k} n={len(s[k])} mean={st.mean(s[k]):.4f}  [{col}]")
