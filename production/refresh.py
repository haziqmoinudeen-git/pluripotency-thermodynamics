from pathlib import Path as P
import shutil,numpy as np,pandas as pd
for n,d in [('legacy','results'),('revised','reports/figure_data'),('recovered','handover_complete/figure_data/recovered')]:
 for dest in (P('source_data')/n).iterdir():
  f=P(d)/dest.name
  if f.exists():shutil.copyfile(f,dest)
p=pd.read_table('reports/figure_data/protein_paired.tsv.gz')
D=P('source_data')
# Numeric views supporting the two scatter layers. No identifiers or links across layers.
pd.DataFrame(dict(log_self=np.log(p.self_rate),log_exit=np.log(p.exit_rate),selected=(p.self_r2>=.7)&(p.exit_r2>=.7),delta=p.delta_per_h)).sort_values('log_self').to_csv(D/'recovered/incorporation.tsv.gz',sep='\t',index=False)
p.groupby(['self_r2','exit_r2']).size().reset_index(name='frequency').to_csv(D/'recovered/quality_counts.tsv.gz',sep='\t',index=False)
s=pd.read_table('research/final_inputs/sharova_s2.tsv.gz');s=s[(s.iloc[:,5:]>0).all(axis=1)]
pd.concat([(s[c]-j*s['LIF+']).value_counts().rename_axis('rate').reset_index(name='frequency').assign(condition=c,paired=j) for j in [0,1] for c in s.columns[2:5] if not j or c!='LIF+']).to_csv(D/'recovered/anchored_ecdf.tsv.gz',sep='\t',index=False)
