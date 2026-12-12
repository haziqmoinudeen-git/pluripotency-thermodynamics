from style import *
import style
start(1,203)
a=ax('A','Record dynamics   /   theoretical register',0,0,180,40,3,2);a.axis('off');a.set(xlim=(0,100),ylim=(0,3))
for y,label in [(2,'Transient'),(.62,'Persistent')]:
 a.text(0,y,label,va='center',weight='bold')
 for i,x in enumerate([15,32,49,66,83]):
  c=[None,S[0],None,S[3],None][i] if y==2 else (S[0] if i else None)
  for k in range(3):a.add_patch(mpl.patches.Rectangle((x+k*1.9,y-.24),1.65,.48,ec=c or grey,fc=c if c and k==(1 if c==S[0] else 2) else 'white',lw=.8))
  if i<4:
   a.annotate('',(x+16.5,y),(x+5.8,y),arrowprops=dict(arrowstyle='->',color=grey,lw=.8))
   a.text(x+11,y+.15,['Write','Reset','Rewrite','Reset'][i] if y==2 else ('Write' if i==0 else 'Retain'),ha='center')
a.axvline(91,ls='--',lw=.8,c=ink);a.text(92,1.35,'Time\ngate',va='center')
d=read('theory');b=d.beta
a=ax('B','Stationary balance',0,40,90,53)
a.semilogx(b,d.occupancy,c=S[0],label='Occupancy');a.semilogx(b,d.relative_flux,'--',c=S[3],label='Reset flux');a.set(xlabel='Reset rate β'+hour,ylabel='Fraction');a.legend(loc='center right')
def windows(a,x,Y):
 for t,c,m in zip([1,4,8],K,['-','--',':']):a.plot(x,Y(t),m,c=c,label=f'{t} h')
a=ax('C','Uninterrupted survival',90,40,90,53);windows(a,b,lambda t:np.exp(-t*b));a.set(xscale='log',xlabel='Reset rate β'+hour,ylabel='Survival probability');a.legend()
u=np.linspace(0,.999,1000);z=-np.log1p(-u)
for j in range(2):
 a=ax('D' if not j else '','Biochemical expenditure   /   fixed writing capacity',90*j,93,90,54,18)
 windows(a,u,lambda t:150*z/(.15*t+z) if j else z/t);a.set(xlabel='Persistence suppression  1 − s',ylabel=['Per record','Total'][j]+hour)
 if j:a.axhline(150,c=grey,lw=.8,ls='--')
 else:a.legend()
style.blocks['D'][2]=180
a=ax('E','Competing programmes',0,147,90,56)
for j,(n,d) in enumerate(read('programmes_model').groupby('scenario',sort=False)):
 a.plot(d.R,d.specificity,['-','--'][j],color=S[3*j],label=n);a.scatter(d.R.iloc[[0,-1]],d.specificity.iloc[[0,-1]],color=S[3*j],s=14)
a.legend(loc='upper left',bbox_to_anchor=(0,.84));a.set(xlabel='Resets per hour',ylabel='Specificity (bits)')
a=ax('F','Ideal reset cost   /   dimensionless',90,147,90,56)
x,y=np.meshgrid(np.linspace(0,np.log2(3),160),np.linspace(0,.99,180));v=(np.log2(3)-x)*-np.log1p(-y)
pd.DataFrame(dict(bits=x.ravel(),suppression=y.ravel(),cost=v.ravel())).to_csv('source_data/recovered/ideal.tsv.gz',sep='\t',index=False)
F=a.figure;F.colorbar(a.pcolormesh(x,y,v,cmap='magma',rasterized=True),ax=a,pad=.04);a.contour(x,y,v,[.5,1,2,4],colors='white',linewidths=.45);a.set(xlabel='Specificity (bits)',ylabel='Suppression  1 − s')
save()
