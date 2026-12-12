import style
from style import *
start(2,210)
d=read('legacy_umap');assert len(d)==d.cell.nunique()==758
a=ax('A','Endoderm induction   /   758 cells',0,0,105,88,10,10)
for (t,x),c,m in zip(d.groupby('time_h'),T,'os^Dpv'):a.scatter(x.UMAP1,x.UMAP2,s=11,marker=m,color=c,edgecolors='white',lw=.19,label=f'{t:g} h')
a.legend(ncol=2,loc='best',columnspacing=.6,handletextpad=.1);a.set(xticks=[],yticks=[],xlabel='UMAP 1',ylabel='UMAP 2');a.set_aspect('equal',adjustable='datalim')
i=read('information').query("method=='Original'");sc=i[i.assay=='Single cell']
for j,d in enumerate([sc,i[i.assay=='Bulk']]):
 a=ax('B' if not j else '', 'Programme weights',105,j*44,75,44,15,12)
 trajectory(a,d,['Pluripotency','Endoderm'],[S[0],S[3]]);a.set(ylim=(-.03,1.05),ylabel=['Single cell','Bulk'][j])
 if not j:a.set_xlabel('');a.legend(ncol=2,loc='lower center',bbox_to_anchor=(.54,.97),columnspacing=.5)
style.blocks['B'][3]=88
a=ax('C','Single-cell divergence',0,88,94,59)
rain(a,grouped(sc,'divergence'),sorted(sc.time_h.unique()),T);a.set(xlabel='Time (h)',ylabel='KL from 0 h (bits)')
r=read('turnover_rates');assert len(r)==35771
a=ax('D','Apparent RNA half-life',94,88,86,59,17,10)
rain(a,[r[r.state==s.lower().replace('hpsc','hPSC')].half_life for s in states],states,S,True);a.set_ylabel('Half-life (h)')
a=ax('E','Matched RNA   /   5,731 genes',0,147,72,63)
x,y=match('Endoderm');assert len(x)==5731;pair(a,x,y);a.set(xlabel='hPSC (h)',ylabel='Endoderm (h)')
a=ax('F','Shared reference   /   7,745 genes',72,147,108,63)
a.axvline(0,color=grey,lw=.7)
for j,(s,c) in enumerate(zip(states,S)):
 v=read('human_genes').query('state==@s').relative_decline;assert len(v)==7745;ec(a,v,c,f'{s}   {np.subtract(*np.percentile(v,[75,25])):.3f}',i=j)
a.legend(loc='lower right',title='IQR (h⁻¹)');a.set(xlabel='Relative decline'+hour,ylabel='Cumulative fraction')
save()
