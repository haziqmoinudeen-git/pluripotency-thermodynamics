import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt,numpy as np,pandas as pd,sys
from pathlib import Path
from scipy.stats import gaussian_kde
from matplotlib.transforms import Bbox
from matplotlib.ticker import FuncFormatter
ink='#203344';grey='#8496a3';S=['#7055A5','#377FA7','#BD702E','#23816D'];K=['#52697C','#B95737','#00817E'];T=plt.cm.viridis(np.linspace(.06,.82,6));states=['hPSC','Ectoderm','Mesoderm','Endoderm'];G=['WT','Smg5','Smg6'];hour=' (h⁻¹)'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.2,'axes.labelsize':8,'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.55,'axes.edgecolor':grey,'axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2,'ytick.major.size':2,'legend.frameon':False,'legend.fontsize':7,'legend.handlelength':1.3,'legend.borderpad':.2,'pdf.fonttype':42,'svg.fonttype':'none','axes.prop_cycle':mpl.cycler(color=S+K),'lines.linewidth':1.45})
def read(n):
 if n=='protein_paired':
  z=read('incorporation')
  return pd.DataFrame(dict(self_rate=np.exp(z.log_self),exit_rate=np.exp(z.log_exit),selected=z.selected,delta_per_h=z.delta))
 f=sorted(Path('source_data').glob('*/'+n+'.*'))[-1];return pd.read_csv(f,sep=',' if '.csv' in f.name else '\t')
def start(n,h=200):
 global F,H,N,blocks
 H=h;N=str(n);blocks={};F=plt.figure(figsize=(180/25.4,H/25.4),dpi=110)
def ax(l,title,x,y,w,h,left=16,bot=14):
 if l:
  blocks[l]=[x,y,w,h,title];F.text((x+1)/180,1-(y+5)/H,l,size=11,weight='bold');F.text((x+8)/180,1-(y+4.9)/H,title,size=8.6,weight='bold')
 return F.add_axes([(x+left)/180,(H-y-h+bot)/H,(w-left-4)/180,(h-bot-10)/H])
def save():
 name='Figure_'+N;folder='supplementary' if 'S'in N else 'main'
 Path('mappings/'+name+'.tsv').write_text('panel\ttitle\n'+''.join(N+k+'\t'+b[-1]+'\n' for k,b in blocks.items()))
 for ext in (['png'] if 'draft'in sys.argv else ['pdf','svg','png']):
  F.savefig('figures/'+folder+'/'+name+'.'+ext,dpi=360)
  if 'draft' not in sys.argv:
   for l,(x,y,w,h,_) in blocks.items():
    F.savefig('figures/panels/'+name+l+'.'+ext,bbox_inches=Bbox.from_bounds(x/25.4,(H-y-h)/25.4,w/25.4,h/25.4),dpi=360)
 plt.close(F)
def rain(a,groups,labels,colors,log=False):
 for j,(v,c) in enumerate(zip(groups,colors)):
  v=np.array(v);z=np.log10(v) if log else v;t=np.linspace(z.min(),z.max(),400);d=gaussian_kde(z)(t);p=t*0+j
  a.fill_betweenx(10**t if log else t,p-.4*d/d.max(),p,fc=mpl.colors.to_rgba(c,.32),edgecolor=c,lw=.9)
  r=np.random.default_rng(j);u=r.choice(v,min(len(v),400),replace=False);a.scatter(j+r.uniform(.06,.34,len(u)),u,s=1.8,color=c,alpha=.36,lw=0,rasterized=True)
  q,m,b=np.percentile(v,[25,50,75]);a.vlines(j,q,b,color=ink,lw=2.2);a.scatter(j,m,s=13,fc='white',ec=ink,zorder=5)
 a.set_xticks(range(len(labels)),labels);a.set_xlim(-.5,len(labels)-.5)
 if log:a.set_yscale('log');a.yaxis.set_major_formatter(FuncFormatter(lambda x,i:f'{x:g}'))
def ec(a,v,c,label,w=None,i=0):
 v=np.array(v);o=v.argsort();u=np.ones(len(v)) if w is None else np.array(w)[o];a.step(v[o],u.cumsum()/u.sum(),where='post',color=c,label=label,ls=['-','--','-.',':'][i%4])
def pair(a,x,y,quality=None):
 lo=min(x.min(),y.min())*.85;hi=max(x.max(),y.max())*1.15;assert lo>0
 a.plot([lo,hi],[lo,hi],lw=.8,color=grey,ls='--');a.set(xscale='log',yscale='log',xlim=(lo,hi),ylim=(lo,hi));a.set_aspect('equal')
 for axis in [a.xaxis,a.yaxis]:axis.set_major_formatter(FuncFormatter(lambda x,i:f'{x:g}'))
 if quality is None:a.scatter(x,y,s=3,c=S[3],alpha=.22,lw=0,rasterized=True)
 else:
  for m,c in [(~quality,'#bdc6ce'),(quality,S[0])]:a.scatter(x[m],y[m],s=5,color=c,lw=0,alpha=.52,rasterized=True)
def dots(a,v,n,c=S):
 y=np.arange(len(n));a.hlines(y,0,v,color='#c6d3d9',lw=1);a.scatter(v,y,c=c[:len(y)],s=27,zorder=3);a.set_yticks(y,n);a.set_ylim(len(y)-.5,-.5);a.margins(x=.1)
def match(s):
 d=read('turnover_rates').pivot(index='gene',columns='state',values='half_life');return d[['hPSC',s.lower()]].dropna().values.T
def grouped(d,col):return [x[col] for _,x in d.groupby('time_h')]
def trajectory(a,d,cols,colors):
 for j,(col,c) in enumerate(zip(cols,colors)):
  x=d.groupby('time_h')[col].median();a.scatter(d.time_h+j*1.2,d[col],s=7 if len(d)<30 else 2.5,alpha=.6 if len(d)<30 else .19,c=c,lw=0,rasterized=True);a.plot(x.index,x,'o-' if j==0 else 's--',ms=3,c=c,label=col)
 a.set_xticks(sorted(d.time_h.unique()));a.set_xlabel('Time (h)')
