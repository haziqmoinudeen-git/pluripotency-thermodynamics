from style import *
import style
start(4,183)
d=read('energetics_summary').set_index('state').loc[['hPSC','ectoderm','mesoderm','endoderm']]
for j in range(2):
 a=ax('A' if not j else '','Human RNA   /   conditional maintenance',90*j,0,90,51,25)
 dots(a,d.total_atp_per_cell_h/1e8 if j else d.atp_per_stored_tpm,states);a.set_xlabel(['ATP eq. cell⁻¹ h⁻¹ TPM⁻¹','10⁸ ATP eq. cell⁻¹ h⁻¹'][j])
style.blocks['A'][2]=180
a=ax('B','Mouse RNA   /   kinetic estimator',0,51,98,46,30)
d=read('steinbrecht_summary')
for j,n in enumerate(['Direct','Compartment']):a.scatter(d.scenario_atp_per_cell_h[j::2]/1e8,[j*.22,1+j*.22],s=26,marker='oD'[j],c=K[j+1],label=n)
a.set_yticks([.11,1.11],['Baseline','Time mean']);a.set(xlim=(3,8),ylim=(1.96,-.35),xlabel='10⁸ ATP eq. cell⁻¹ h⁻¹');a.legend(loc='lower center',ncol=2)
a=ax('C','Protein   /   baseline translation',98,51,82,46,17)
d=read('protein_scenarios');dots(a,d.elongation_ATPeq_per_cell_h/1e10,[str(t)+' h' for t in d.doubling_h],[S[0]]*3);a.set_xlabel('10¹⁰ ATP eq. cell⁻¹ h⁻¹')
a=ax('D','ATP supply',0,97,79,49,17)
d=read('birket');a.barh([1,0],d.oxphos,.51,color=K[0],label='Oxidative');a.barh([1,0],d.glycolysis,.51,left=d.oxphos,color='#E8AB54',label='Glycolytic');a.set_yticks([1,0],d.state);a.set(ylim=(-1,1.5),xlabel='pmol min⁻¹ per 10 µg protein');a.legend(ncol=2,loc='lower center',columnspacing=.6)
a=ax('E','Inhibitor-sensitive respiration',79,97,101,49,29)
d=read('birket_table1')[:3]
for j,s in enumerate(['hESC','NSC']):a.errorbar(d[s+'_flux'],np.arange(3)+j*.24,xerr=d[s+'_SEM'],fmt='oD'[j],ms=4,color=S[3*j],capsize=2,label=s)
a.set_yticks([.12,1.12,2.12],['Translation','DNA / RNA','Proteasome']);a.set(xlim=(0,41),ylim=(2.7,-.46),xlabel='pmol O₂ min⁻¹ per 10 µg protein');a.legend(loc='lower right')
a=ax('F','Energy per event',0,146,180,37,32)
d=read('event_energy');a.set_xscale('log');a.set(xlim=(1e-21,1e-14),xlabel='Energy (J)',ylim=(-.5,2.5));a.set_yticks([2,1,0],['Ideal bit reset','ATP hydrolysis','RNA renewal'])
for j,v in enumerate(d.J_per_event):a.hlines(2-j,1e-21,v,color=grey,lw=.7);a.scatter(v,2-j,c=K[j],s=22)
save()
