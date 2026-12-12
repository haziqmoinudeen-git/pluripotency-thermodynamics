from style import *
import re,shutil
P=Path
def out(d,n):d.to_csv('tables/machine_readable/'+n+'.tsv',index=False,sep='\t')
def txt(s):
 if pd.isna(s):return '---'
 if isinstance(s,float):return f'{s:.5g}'
 return str(s).replace('_',' ').replace('&',r'\&').replace('≥',r'$\geq$').replace('%',r'\%')
def tab(n,title,d,head):
 h=head.split('|');assert len(h)==d.shape[1]
 out(d,'S'+str(n)+'_'+re.sub('[^A-Za-z0-9]+','_',title))
 body='\n'.join(' & '.join(map(txt,row))+r' \\' for row in d.itertuples(index=False,name=None))
 t=r'''\par\begingroup\small\setlength{\tabcolsep}{4pt}
\begin{longtable}{@{}l%s@{}}
\multicolumn{%d}{@{}l}{\textbf{%s}}\\*
\toprule %s \\ \midrule\endhead
\bottomrule\endlastfoot
%s
\end{longtable}\endgroup
'''%('r'*(len(h)-1),len(h),title,' & '.join(h),body)
 files[n]+=t;return t
files={i:'' for i in range(1,13)}
out(pd.read_table('config/S1_design.tsv'),'S1_design')
for k,desc in zip('Chu Babarinde Huth Sharova Steinbrecht Alamillo Birket Varum'.split(),['H9, 0/12/24/36/72/96 h, 92/102/66/172/138/188 cells. Three bulk libraries per time from 12 h.','H1, 0/1/8 h. Library counts in hPSC and ecto-, meso- and endoderm are 1/1/1, 2/2/2, 2/2/2 and 2/1/2.','RC9, untreated, 12 h pulse and 3/6 h chase. Two libraries per category per genotype.','MC1, 0/1/2/4/8 h after arrest. The series includes 40 arrays across lines.','Mouse ESCs, 100 samples across fractions and times. Three whole-cell baseline libraries.','AICS-0052-003, self-renewal and the first 24 h of induction.','I6 and H9, process-specific sample sizes in Table S11.','WA01, AE iPS, H7TF and IMR-90. The endpoint panel omits the normalisation unit.']):
 files[1]+=r'\par\citet{'+k+'}. '+desc+'\n'
d=read('information_summary').query("method=='Original'")
for a,g in d.groupby('assay'):
 tab(2,a+' programme distributions (bits for entropy, specificity and divergence)',g[['time_h','quantity','n','median','q25','q75','sd']],'Hour|Quantity|Profiles|Median|Q1|Q3|SD')
tab(3,'Selection by state',read('legacy_human_filters'),'State|Stage|Count')
tab(3,'Apparent rates per hour',read('legacy_human_summary').query("quantity=='k_per_h'").drop(columns='quantity'),'State|Fits|Mean|Median|Q1|Q3|SD')
d=read('energetics_summary');d['baseline_TPM']=d.total_atp_per_cell_h/d.atp_per_stored_tpm
m2=tab(3,'Length-matched RNA maintenance per cell per hour',d[['state','n_genes','baseline_TPM','synth_mol_per_cell_h','total_atp_per_cell_h','atp_per_stored_tpm']],'State|Genes|TPM|Molecules|ATP eq.|ATP eq./TPM')
d=read('human_genes').pivot(index='ENSG_ID',columns='state',values='relative_decline')[states]
tab(4,'Shared-reference Spearman correlations',d.corr('spearman').reset_index(),'State|'+'|'.join(states))
tab(4,'Relative differences per hour (hPSC minus derivative)',read('relative_paired'),'Derivative|Pairs|Median|Mean|Q1|Q3')
d=read('human_classes').query('cutoff==1 and start_h==0 and end_h==8 and n_genes>=100')
m3=tab(5,'Shared-reference excess and centred matched-null limits per hour',d[['class','state','n_genes','excess','null_lo','null_hi','p_upper']],'Class|State|Genes|Excess|Lower|Upper|Empirical $P$')
tab(5,'Regulatory contrasts against derivatives',read('regulator_state_contrasts').query("state!='hPSC'").iloc[:,[0,1,4,5]],'Class|State|Difference per h|Ratio')
tab(5,'Lineage comparisons per hour',read('lineage_resetting').iloc[:,[0,1,2,5,6]],'State|Set|Genes|Excess|Empirical $P$')
d=read('regulators_cross_state')
for c,n in [('legacy_k_per_h_','Apparent rates per hour'),('relative_','Relative decline per hour'),('legacy_t0_tpm_','Baseline TPM for apparent fits')]:
 tab(6,n,d[['gene']+[c+s for s in states]],'Symbol|'+'|'.join(states))
tab(7,'Matched apparent half-lives in hours',read('legacy_matched').iloc[3:,:7],'Study|Control|KO|Pairs|WT|KO|Cliff delta')
tab(7,'Paired retention differences',read('retention_descriptive').query("quantity=='difference'").drop(columns='quantity'),'KO|Time|Pairs|Mean|Median|Q1|Q3|SD')
tab(7,'Median programme changes and coverage',read('nmd_programmes'),'Programme|Smg5 genes|Log ratio (base 2)|Smg6 genes|Log ratio (base 2)')
tab(7,'Huth published means',read('published_context').query("source.str.startswith('Huth')",engine='python').iloc[:,1:4],'Condition|Mean|Unit')
tab(8,'Mouse kinetic weights and flux',read('steinbrecht_summary').iloc[:,:7],'Weight|Fit|Genes|Coverage|Rate/h|Half-life (h)|Stock/flux (h)')
p=read('protein_paired');z=[]
for n,g in [('All',p),('Both fits',p.query('selected'))]:
 v=g.exit_rate-g.self_rate;z.append([n,len(g),(v>0).sum(),(v<0).sum(),(v==0).sum(),g.self_rate.mean(),g.exit_rate.mean()])
tab(9,'Exit versus self-renewal and mean incorporation rates per hour',pd.DataFrame(z,columns='cohort pairs higher lower tied mean_self mean_exit'.split()),'Cohort|Pairs|Higher|Lower|Tied|Self|Exit')
tab(9,'Protein fit availability',read('protein_filter_counts'),'Baseline only|Exit only|Paired|Below fit threshold')
tab(10,'Conditional human RNA sensitivity per cell per hour',read('energetics_assumptions'),'Pool|Synthesis/nt|Removal/nt|ATP eq.|Molecules')
tab(10,'Offset coefficients for total ATP equivalents per cell per hour',read('offset_coefficients'),'State|Genes|Min. rate/h|Intercept|Slope|Minimum|TPM')
tab(10,'Baseline elongation scenarios',read('protein_scenarios'),'Doubling (h)|Growth/h|Proteins|Mass (pg)|ATP eq./cell/h|Below growth')
m4=tab(11,'Oxygen consumption in pmol per minute per 10 micrograms of protein',read('birket_table1').iloc[:,:8],'Process|hESC|SEM|$n$|NSC|SEM|$n$|$P$')
tab(11,'ATP reconstruction per minute per 10 micrograms of protein',read('birket').drop(columns='source'),'State|Coupled OCR|Oxidative share|P/O|Oxidative|Total|Glycolysis')
tab(11,'Varum digitisation and conditional cell-based ATP equivalents per hour',read('varum_cell_basis_scenario').iloc[:,[1,4,6,7]],'Line|Axis units|SEM|ATP eq./cell/h')
d=read('programmes_model');tab(12,'Sweep endpoints (hourly rates and specificity in bits)',d.iloc[[0,239,240,479]],'Scenario|Reset rate|Events/h|Specificity')
r=np.array([.99,.9,.75,.5,.25,.1,.01]);p=(1+r)/2
tab(12,'Binary information at equal writing and reset rates',pd.DataFrame(dict(correlation=r,bits=1+p*np.log2(p)+(1-p)*np.log2(1-p))),'Correlation|Mutual information (bits)')
tab(3,'Bootstrap limits for median apparent half-life and stock before length matching',read('legacy_half_life_bars'),'State|Fits|Median (h)|Lower|Upper|TPM/h|Stock/flux (h)')
tab(4,'Shared-reference interquartile ranges per hour',read('human_spread').query("start_h==0 and end_h==8").drop(columns=['start_h','end_h']),'Input|Threshold|State|Genes|IQR')
tab(5,'Apparent-rate matched classes in hPSC',read('regulator_classes').iloc[:,[0,2,3,4,5,6]],'Class|Genes|Rate/h|Null/h|Excess/h|$P$')
tab(7,'Endpoint-selected apparent half-lives in hours',read('legacy_nmd_summary').query("quantity=='half_life'").drop(columns='quantity'),'Genotype|Chase (h)|Fits|Mean|Median|Q1|Q3|SD')
tab(7,'Median log fold changes, all transcripts',read('nmd_expression_summary').query("quantity=='log2FC'").drop(columns='quantity'),'KO|Genes|Mean|Median|Q1|Q3|SD')
tab(11,'Varum protein-based scenarios in ATP equivalents per cell per hour',read('energy_comparison').dropna(subset=['basal_ocr']).iloc[:,:4],'Line|Protein (pg)|OCR axis units|ATP equivalents')
files[6]+=r'\par Dashes identify unavailable fits or absent shared-reference records.'
files[9]+=r'\par Both fits require $R^2\geq0.7$ in both conditions. The sign comparison uses the supplied rates before rounding.'
files[11]+=r'\par SEM denotes standard error of the mean. Dashes denote unavailable quantities. NS denotes the published non-significant comparison.'
for j,prefix in enumerate(['S1_design','S3_Length','S5_Shared','S11_Oxygen'],1):shutil.copy(next(P('tables/machine_readable').glob(prefix+'*')),f'tables/main/M{j}.tsv')
for n,t in files.items():P(f'tables/supplementary/S{n}.tex').write_text(t)
m1=P('config/supplementary_tables.tex').read_text().split(r'\begin{longtable}',1)[1].split(r'\end{longtable}')[0]
for j,t in enumerate([r'\begin{longtable}'+m1+r'\end{longtable}',m2,m3,m4],1):P(f'tables/main/M{j}.tex').write_text(r'\ReviewTitle{Candidate table '+str(j)+'}\n'+t)
P('main/main_tables.tex').write_text('\n\\clearpage\n'.join(r'\input{tables/main/M%d.tex}'%i for i in range(1,5)))
