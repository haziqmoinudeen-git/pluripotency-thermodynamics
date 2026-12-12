from style import *
import sys
sys.path.insert(0,'scripts')
import itp_lib as lib
import scipy.sparse as sp
def check(a,b):np.testing.assert_allclose(a,b,rtol=1e-6,atol=0)
p=np.array([.5,.5]);q=np.array([.25,.75]);check(lib.shannon_entropy_bits(p),1)
from scipy.stats import entropy
check(entropy(p,q,base=2),.2075187496394)
check(lib.signalling_entropy(np.ones(3),sp.csr_matrix(np.ones((3,3))-np.eye(3))),1)
m=lib.record_model(.15,.45,1000);check([m['p1'],m['R']],[.25,112.5])
d=read('suppression');check(d.per_record_4h,-np.log1p(-d.u)/4);check(d.total_4h,150*d.per_record_4h/(.15+d.per_record_4h))
check(lib.landauer_power(1,310.15),2.968113671e-21);check(lib.atp_energy_j(),8.302695336e-20)
check(lib.fit_decay([0,1,2],[4,2,1])['half_life'],1)
check(read('protein_scenarios').growth_per_h,np.log(2)/np.array([24,30,36]))
if Path('source_data/recovered/incorporation.tsv.gz').exists():
 d=read('protein_paired');assert len(d)==1351 and d.selected.sum()==941
 for j,z in enumerate([d,d[d.selected]]):check([(z.delta_per_h>0).sum(),(z.delta_per_h<0).sum(),(z.delta_per_h==0).sum()],[[585,766,0],[369,572,0]][j])
else:
 print('Checking aggregate protein counts. Individual protein checks require local restoration.')
 f=read('protein_filter_counts').iloc[0]
 check([f.paired,f.paired-f.excluded_by_R2],[1351,941])
 z=read('protein_descriptive').query("quantity == 'delta_per_h'")
 check(z.n,[1351,941])
 check(z.n*z.fraction_increased,[585,369])
d=read('energetics_summary').set_index('state');a=d.loc['hPSC'];b=d.loc['endoderm']
r=a.total_atp_per_cell_h/b.total_atp_per_cell_h;i=a.atp_per_stored_tpm/b.atp_per_stored_tpm
check([r,i],[2.362030,2.269717])
atp=4.6*np.array([111,54])/[.77,.55];check(atp,read('birket').total)
assert len(read('turnover_rates'))==35771 and len(read('legacy_umap'))==758
assert len(read('human_genes'))==7745*4
out=dict(index_ratio=i,conditional_ratio=r,supply_excess=atp[0]/atp[1]-1,translation_excess=32.7/19.2-1,nucleic_excess=18.8/13.5-1)
pd.Series(out).to_csv('results/principal.tsv',sep='\t',header=['value']);print(out)
if 'smoke' in sys.argv:
 for g,n in [('main',4),('supplementary',7),('panels',76)]:
  for fmt in ['png','pdf','svg']:assert len(list(Path('figures',g).glob('*.'+fmt)))==n
 assert len(list(Path('tables/supplementary').glob('S*.tex')))==12
