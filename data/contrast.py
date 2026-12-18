import pandas as pd,numpy as np
from pathlib import Path
o=Path(__file__).resolve().parent/'environment_results'
d=pd.read_csv(o/'final_classified_paths.csv').query('family=="vacancy" and env!="Unmapped"').copy()
d['upper']=d.H+d.absDE
p=d.groupby(['env','sample','window'])[['H','absDE','upper']].mean().reset_index()
print(p.groupby(['env','window']).upper.agg(['size','mean']),p.groupby(['env','window']).absDE.mean())
rng=np.random.default_rng(1214)
a,b,c=[p[p.env==g].upper.values for g in ['FCC-like','Transition','L1₂-like']]
print([x.mean() for x in [a,b,c]])
diff=rng.choice(c,(20000,len(c))).mean(1)-rng.choice(a,(20000,len(a))).mean(1)
print(c.mean()-a.mean(),np.quantile(diff,[.025,.975]))
p.to_csv(o/'upper_parent.csv',index=False)
import matplotlib.pyplot as plt
fig,axs=plt.subplots(1,2,figsize=(7.1,3.15),layout='constrained')
for ax,key,title in zip(axs,['upper','absDE'],['a    Barrier from lower state','b    Endpoint energy gap']):
 for j,(w,clr) in enumerate(zip(['low','intermediate','high','high'],['#4477AA','#BB7711','#BB7711','#228877'])):
  x=p[(p.window==w)&((p.env=='L1₂-like')==(j==3))][key].sort_values().values
  ax.scatter(x,j+np.linspace(-.16,.16,len(x)),s=17,color=clr,alpha=.6)
  ax.scatter(x.mean(),j,marker='D',s=38,color=clr,edgecolor='black',linewidth=.7)
 ax.set_yticks(range(4),['FCC-like (11)','T · mid (9)','T · high (6)','L1₂-like (10)'] if ax==axs[0] else ['']*4,fontsize=8)
 ax.invert_yaxis();ax.set_xlabel('Energy (eV)',fontsize=9);ax.set_title(title,loc='left',fontsize=10,fontweight='bold');ax.spines[['right','top']].set_visible(False);ax.tick_params(labelsize=8)
for ext in ['png','pdf']:fig.savefig(o.parents[1]/'figures'/('Figure_S6.'+ext),dpi=600)
