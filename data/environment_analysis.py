from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'environment_results'; OUT.mkdir(exist_ok=True); FIG=ROOT.parent/'figures';FIG.mkdir(exist_ok=True)
A=ROOT/'analysis'; S=ROOT/'source_data'; G=['FCC-like','Transition','L1₂-like']; C=['#4477AA','#CC8844','#228877']; E=['Ti','Ta','Al','Cr','Fe','Ni','Co']; rng=np.random.default_rng(20261210)
m=pd.read_csv(A/'parent_metadata.csv'); m['D']=(4*m.B_alpha-m.B_count)/81; m['env']=np.select([(m.window=='FCC')&(m.order=='not_resolved'),(m.window=='L12')&(m.order=='enriched'),m.D.notna()],[G[0],G[2],G[1]],default='Unmapped'); m.to_csv(OUT/'parent_classification.csv',index=False)
d=pd.read_csv(S/'路径分类与能量明细.csv'); v=pd.read_csv(S/'空位_形成能激活能_路径分类与能量明细.csv'); i=pd.read_csv(S/'间隙_形成能激活能_路径分类与能量明细.csv'); d=d.merge(pd.concat([v,i])[['family','path_id','formation_path_eV','activation_path_eV','formation_reference_class']],on=['family','path_id'],validate='one_to_one').merge(m[['sample','env','D']],on='sample',how='left',validate='many_to_one'); assert d.final_set.sum()==827; d['B']=(d.migration_forward_eV+d.migration_reverse_eV)/2;d['dE']=d.migration_forward_eV-d.migration_reverse_eV;d['H']=d[['migration_forward_eV','migration_reverse_eV']].min(axis=1);d['absDE']=d.dE.abs();d['f']=d.migration_forward_eV;d['r']=d.migration_reverse_eV;d['Ef']=d.formation_path_eV;d['Q']=d.activation_path_eV;d['N']=d.peak_from_start_effective;d['Nend']=d.endpoint_eff;d.loc[d.family=='interstitial',['Ef','Q']]=np.nan
assert (d[d.final_set].groupby('family').size().to_dict()=={'interstitial':170,'vacancy':657}); assert np.allclose(d.B,d.H+d.absDE/2,equal_nan=True); z=d[d.final_set].copy(); z.to_csv(OUT/'final_classified_paths.csv',index=False); stats=[]
for (family,g),x in z.groupby(['family','env']):
 for metric in ['f','r','B','H','dE','absDE','Ef','Q','N','Nend']:
  p=x.groupby('sample')[metric].mean().dropna().to_numpy();
  if len(p):
   b=rng.choice(p,(20000,len(p)),replace=True).mean(axis=1);stats.append([family,g,metric,len(x),len(p),p.mean(),*np.quantile(b,[.025,.975])])
summary=pd.DataFrame(stats,columns=['family','env','metric','paths','parents','mean','lo','hi']);summary.to_csv(OUT/'environment_summary.csv',index=False)
counts=d.groupby(['family','env']).agg(original=('path_id','size'),retained=('final_set','sum')); counts.to_csv(OUT/'retention.csv')
# parent/species within-group statistics and breadth (>=3 paths, only matched parent/species/removed groups would be too sparse)
rows=[]; widths=[]
for (g,e),x in z.query("family=='vacancy'").groupby(['env','element']):
 for metric in ['f','B','dE','absDE','H']:
  p=x.groupby('sample')[metric].mean().to_numpy(); b=rng.choice(p,(20000,len(p)),replace=True).mean(axis=1);rows.append([g,e,metric,len(x),len(p),p.mean(),*np.quantile(b,[.025,.975])]);
 for parent,y in x.groupby('sample'):
  if len(y)>=3: widths.append([g,e,parent,len(y),y.B.quantile(.75)-y.B.quantile(.25),y.dE.quantile(.75)-y.dE.quantile(.25)])
es=pd.DataFrame(rows,columns=['env','element','metric','paths','parents','mean','lo','hi']);es.to_csv(OUT/'element_environment.csv',index=False);w=pd.DataFrame(widths,columns=['env','element','sample','paths','B_IQR','dE_IQR']);w.to_csv(OUT/'within_parent_species_spread.csv',index=False)
# formation by removed element
fs=z.query("family=='vacancy'").groupby(['env','removed_element','sample']).Ef.mean().groupby(level=[0,1]).agg(['mean','size']);fs.to_csv(OUT/'formation_by_environment_removed_species.csv')
# oriented paths from audited subset; independently verify
q=z.query("family=='vacancy' and quality_ok==True and alpha_ties==1 and element in ['Ti','Ta','Al'] and abs(delta_D_B)>0.001").copy();q['oriented']=np.sign(q.delta_D_B)*q.dE;q['inc']=np.where(q.delta_D_B>0,q.f,q.r);q['dec']=np.where(q.delta_D_B>0,q.r,q.f);assert len(q)==116; assert (q.oriented<0).sum()==102;q.to_csv(OUT/'directional_paths.csv',index=False)
qp=q.groupby(['env','sample'])[['oriented','inc','dec']].mean().reset_index();qp.to_csv(OUT/'directional_parent_means.csv',index=False)
qr=[]
for g,x in q.groupby('env'):
 p=qp[qp.env==g].oriented.to_numpy();b=rng.choice(p,(20000,len(p)),replace=True).mean(axis=1);qr.append([g,len(x),len(p),(x.oriented<0).sum(),p.mean(),*np.quantile(b,[.025,.975]),qp[qp.env==g].inc.mean(),qp[qp.env==g].dec.mean()])
qr=pd.DataFrame(qr,columns=['env','paths','parents','negative','mean','lo','hi','inc','dec']);qr.to_csv(OUT/'directional_summary.csv',index=False)
# high minus low, T vs F, L vs T; parent independent across groups
ct=[]
for fam in ['vacancy','interstitial']:
 x=z[z.family==fam]
 for met in ['f','B','dE','absDE','H','Ef','Q']:
  p=x.groupby(['env','sample'])[met].mean().dropna();
  for g1,g0 in [(G[1],G[0]),(G[2],G[0]),(G[2],G[1])]:
   if g1 not in p.index.get_level_values(0) or g0 not in p.index.get_level_values(0):continue
   u=p.loc[g1].to_numpy();v0=p.loc[g0].to_numpy(); b=rng.choice(u,(20000,len(u)),replace=True).mean(axis=1)-rng.choice(v0,(20000,len(v0)),replace=True).mean(axis=1);ct.append([fam,met,g1,g0,u.mean()-v0.mean(),*np.quantile(b,[.025,.975])])
pd.DataFrame(ct,columns=['family','metric','group1','group0','difference','lo','hi']).to_csv(OUT/'environment_contrasts.csv',index=False)
paired=pd.read_csv(A/'paired_defect_parents.csv').merge(m[['sample','env']],on='sample');paired.to_csv(OUT/'paired_by_environment.csv',index=False)
pairs=pd.read_csv(A/'shared_start_final.csv').merge(m[['sample','env']],left_on='parent',right_on='sample');pairs.to_csv(OUT/'competition_by_environment.csv',index=False)
# sensitivity to enrichment criterion and windows, keep data available
z.groupby(['family','window','ordering_class']).agg(paths=('path_id','size'),parents=('sample','nunique')).to_csv(OUT/'composition_order_crosswalk.csv')
metlist=['f','B','H','dE','absDE','Ef','Q']; vvv=z.query("family=='vacancy' and env!='Unmapped'")
strata=vvv.groupby(['window','ordering_class','sample'])[metlist].mean(); strata.groupby(level=[0,1]).agg(['mean','size']).to_csv(OUT/'composition_order_strata.csv');
standard=vvv.groupby(['env','element','sample'])[['B','H','absDE','dE','f']].mean().groupby(level=[0,1]).mean().groupby(level=0).mean(); standard.to_csv(OUT/'equal_species_sensitivity.csv');
complete=[]
for g,x in vvv.groupby('env'):
 mat=x.groupby(['sample','element'])[['B','H','absDE','dE','f']].mean().unstack().dropna(); row=mat.T.groupby(level=0).mean().T.mean().to_dict(); row.update(env=g,parents=len(mat));complete.append(row)
pd.DataFrame(complete).to_csv(OUT/'complete_species_parent_sensitivity.csv',index=False)
rr=[]
for g1,g0 in [(G[1],G[0]),(G[2],G[0]),(G[2],G[1])]:
 u=qp[qp.env==g1].oriented.to_numpy();v0=qp[qp.env==g0].oriented.to_numpy();b=rng.choice(u,(20000,len(u)),replace=True).mean(1)-rng.choice(v0,(20000,len(v0)),replace=True).mean(1);rr.append([g1,g0,u.mean()-v0.mean(),*np.quantile(b,[.025,.975])])
pd.DataFrame(rr,columns=['group1','group0','difference','lo','hi']).to_csv(OUT/'directional_contrasts.csv',index=False)
# plots
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8.5,'axes.titlesize':9,'axes.titleweight':'semibold','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'xtick.major.width':.7,'ytick.major.width':.7,'legend.fontsize':7.5,'pdf.fonttype':42,'savefig.facecolor':'white'})
def save(fig,n):
 fig.savefig(FIG/f'{n}.png',dpi=600,bbox_inches='tight',pad_inches=.08);fig.savefig(FIG/f'{n}.pdf',bbox_inches='tight',pad_inches=.08);plt.close(fig)
def lab(ax,l): ax.text(-.10,1.045,l,transform=ax.transAxes,fontsize=11,fontweight='bold',va='bottom')
def group_axis(ax):ax.set_xticks(range(3),G);ax.tick_params(axis='x',length=0)
def point_summary(ax,data,metric,family=None,zero=False):
 for j,g in enumerate(G):
  x=data[data.env==g]; p=x.groupby('sample')[metric].mean().dropna();
  if not len(p):continue
  jit=np.linspace(-.16,.16,len(p)); ax.scatter(j+jit,p,s=13,color=C[j],alpha=.55,edgecolors='none',zorder=2)
  b=rng.choice(p.to_numpy(),(20000,len(p)),replace=True).mean(axis=1);lo,hi=np.quantile(b,[.025,.975]);ax.errorbar(j,p.mean(),yerr=[[p.mean()-lo],[hi-p.mean()]],fmt='D',ms=5,color=C[j],mec='white',mew=.6,elinewidth=1.2,capsize=3,zorder=4)
 if zero:ax.axhline(0,c='#888888',lw=.7,ls='--',zorder=0)
 group_axis(ax)
# Fig. 1: direct comparisons of reversal-invariant energies. Use exact tabulated intervals.
vv=z.query("family=='vacancy' and env!='Unmapped'"); ii=z.query("family=='interstitial' and env!='Unmapped'")
fig,axs=plt.subplots(2,2,figsize=(7.25,4.9),layout='constrained')
for ax,dat,met,title,letter in zip(axs.flat,[vv,vv,vv,ii],['B','H','absDE','B'],['Vacancy: symmetric barrier','Vacancy: lower directional barrier','Vacancy: endpoint asymmetry','Interstitial: symmetric barrier'],['a','b','c','d']):
 fam=dat.family.iloc[0]
 for k,g in enumerate(G):
  vals=dat[dat.env==g].groupby('sample')[met].mean().sort_values(); r0=summary[(summary.family==fam)&(summary.env==g)&(summary.metric==met)].iloc[0]
  ax.scatter(k+np.linspace(-.16,.16,len(vals)),vals,s=19,color=C[k],alpha=.64,edgecolors='white',linewidth=.25)
  ax.errorbar(k,r0['mean'],yerr=[[r0['mean']-r0.lo],[r0.hi-r0['mean']]],fmt='D',ms=6,color=C[k],mec='#25323a',mew=.55,capsize=3,lw=1.2,zorder=5)
  ax.text(k,.98,f'n = {len(vals)}',transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=7.5,color='#394750')
 ax.set_ylim(0,max(dat.groupby('sample')[met].mean().max()*1.24,.55));group_axis(ax);ax.set_ylabel('Energy (eV)');ax.set_title(title);lab(ax,letter)
 if met=='absDE':ax.text(.03,.78,'|ΔE| = |Eₘ⁺ − Eₘ⁻|',transform=ax.transAxes,fontsize=8)
 if met=='H':ax.text(.03,.78,'H = min(Eₘ⁺, Eₘ⁻)',transform=ax.transAxes,fontsize=8)
save(fig,'Figure_1')
# Supplemental classification, model descriptors only (no experimental data).
fig,axs=plt.subplots(1,2,figsize=(7.25,3.15),layout='constrained');ax=axs[0]
for k,g in enumerate(G):
 x=m[m.env==g];ax.scatter(x.B_count,x.D,c=C[k],marker=['o','s','^'][k],s=28,edgecolor='white',lw=.4,label=g)
for x in [8.5,12.5]:ax.axvline(x,c='#9ba4ab',ls='--',lw=.7)
ax.set(xlabel='Ti + Ta + Al atoms per parent',ylabel='Parent occupancy contrast, D',title='Computational environment classification');ax.legend(frameon=False,loc='upper left');lab(ax,'a')
ax=axs[1]
for k,g in enumerate(G):
 for t,(fam,alpha) in enumerate([('vacancy',1),('interstitial',.48)]):
  n=len(z[(z.env==g)&(z.family==fam)]); ax.bar(k+(t-.5)*.34,n,width=.29,color=C[k],alpha=alpha);ax.text(k+(t-.5)*.34,n+7,str(n),ha='center',fontsize=8)
group_axis(ax);ax.set_ylim(0,310);ax.set_ylabel('Retained paths');ax.set_title('Path coverage');ax.legend(handles=[mpl.patches.Patch(color='#555',label='Vacancy'),mpl.patches.Patch(color='#aaa',label='Interstitial')],frameon=False);lab(ax,'b');save(fig,'Figure_S4')
# Supplementary formation and activation (same final vacancy paths, same parent weighting).
fig,axs=plt.subplots(1,3,figsize=(8.1,3.1),layout='constrained')
for ax,met,title,letter in zip(axs,['Ef','f','Q'],['Vacancy formation','Archived-forward migration','Path activation'],['a','b','c']):
 point_summary(ax,vv,met);ax.set_ylabel('Energy (eV)');ax.set_title(title);ax.tick_params(axis='x',rotation=24);lab(ax,letter)
save(fig,'Figure_S5')
# 3 element maps and within parent spread as separate plot
fig,axs=plt.subplots(1,3,figsize=(8.0,4.0),gridspec_kw={'width_ratios':[1,1,1]},layout='constrained')
for ax,met,title,cmap,norm,letter in zip(axs,['B','dE','f'],['Symmetric barrier, B','Endpoint difference, ΔE','Forward barrier'],['Blues','RdBu_r','YlGn'],[mpl.colors.Normalize(.2,1.2),TwoSlopeNorm(vmin=-.45,vcenter=0,vmax=.45),mpl.colors.Normalize(.2,1.2)],['a','b','c']):
 x=es[es.metric==met].set_index(['element','env']);mat=np.array([[x.loc[(e,g),'mean'] if (e,g) in x.index else np.nan for g in G] for e in E]);im=ax.imshow(mat,cmap=cmap,norm=norm,aspect='auto');ax.set_xticks(range(3),['FCC-like','Transition','L1₂-like'],rotation=32,ha='right');ax.set_yticks(range(7),E);ax.set_title(title);ax.tick_params(length=0)
 for j,e in enumerate(E):
  for k,g in enumerate(G):
   if np.isfinite(mat[j,k]):
    n=x.loc[(e,g),'parents']; color='white' if (met!='dE' and norm(mat[j,k])>.68) or (met=='dE' and abs(mat[j,k])>.31) else '#17252c';ax.text(k,j,f'{mat[j,k]:.2f}\n(n={n})',ha='center',va='center',fontsize=7,color=color)
 for sp in ax.spines.values():sp.set_visible(False)
 fig.colorbar(im,ax=ax,orientation='horizontal',shrink=.9,pad=.12,label='eV');lab(ax,letter)
save(fig,'Figure_2')
# 4 environment and within parent species spread
fig,axs=plt.subplots(2,2,figsize=(7.25,5.0),layout='constrained');axs=axs.ravel()
p=vv.groupby(['sample','env'])[['D','B','H','dE','absDE']].mean().reset_index()
p["D"]=p["sample"].map(m.set_index("sample").D)
for ax,met,title,l in zip(axs[:3],['B','H','absDE'],['Symmetric barrier scale','Lower directional barrier','Endpoint-energy asymmetry'],['a','b','c']):
 for j,g in enumerate(G):
  x=p[p.env==g];ax.scatter(x.D,x[met],c=C[j],s=23,marker=['o','s','^'][j],edgecolor='white',lw=.4,label=g)
 xx=p.dropna(subset=['D']);rho=spearmanr(xx.D,xx[met]).statistic;ax.text(.04,.95,f'ρ = {rho:.2f}; n = {len(xx)}',transform=ax.transAxes,va='top');ax.set(xlabel='Parent contrast, D',ylabel=({'B':'B','H':'H','absDE':'|ΔE|'}[met]+' (eV)'),title=title);lab(ax,l)
axs[0].legend(frameon=False,loc='lower right')
# per parent median IQR over species with >=3 paths, no pooled group domination
for j,g in enumerate(G):
 p2=w[w.env==g].groupby('sample').B_IQR.median();axs[3].scatter(j+np.linspace(-.14,.14,len(p2)),p2,c=C[j],alpha=.65,s=17);axs[3].scatter(j,p2.median(),c=C[j],marker='D',s=45,edgecolor='black',lw=.6);axs[3].text(j,.97,f'n={len(p2)}',transform=axs[3].get_xaxis_transform(),ha='center',va='top',fontsize=7)
group_axis(axs[3]);axs[3].set(ylabel='Median within-species B IQR (eV)',title='Local-path variability');lab(axs[3],'d');save(fig,'Figure_3')
# 5 directional energy actual across joint groups
fig,axs=plt.subplots(1,3,figsize=(8.1,3.05),gridspec_kw={'width_ratios':[.9,1.1,1.1]},layout='constrained');ax=axs[0];ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off');ax.set_title('Define the transfer');lab(ax,'a');
for y,l,occ in [(0.72,'Lower D',[False,True]),(.25,'Higher D',[True,False])]:
 for x,filled,sl in zip([.30,.70],occ,['α','β']):
  ax.scatter(x,y,s=360,facecolor='#228877' if filled else 'white',edgecolor='#334155',lw=1.1);ax.text(x,y-.10,sl,ha='center',fontsize=9)
 ax.text(.5,y+.13,l,ha='center')
ax.annotate('',(.5,.43),(.5,.57),arrowprops=dict(arrowstyle='->',lw=1.2,color='#444'));ax.text(.5,.06,'ΔD = +4/81',ha='center',color='#228877',weight='bold')
ax=axs[1];
for j,g in enumerate(G):
 x=q[q.env==g].sort_values('oriented'); pp=qp[qp.env==g];
 if len(x):ax.scatter(np.full(len(x),j)+np.linspace(-.17,.17,len(x)),x.oriented,c=C[j],s=9,alpha=.35); row=qr[qr.env==g].iloc[0];ax.errorbar(j,row['mean'],yerr=[[row['mean']-row.lo],[row.hi-row['mean']]],fmt='D',color=C[j],mec='black',mew=.5,capsize=3,ms=6);ax.text(j,.98,f'{row.negative}/{row.paths}',transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=7)
ax.axhline(0,ls='--',lw=.7,c='#888');group_axis(ax);ax.tick_params(axis='x',rotation=25);ax.set(ylabel='Higher-D minus lower-D energy (eV)',title='Directional endpoint preference');lab(ax,'b')
ax=axs[2];
for j,g in enumerate(G):
 x=qr[qr.env==g];
 if x.empty:continue
 row=x.iloc[0];a=j-.19;b=j+.19;ax.plot([a,b],[row.inc,row.dec],c=C[j],lw=1.8);ax.scatter([a],[row.inc],marker='o',c=C[j],s=35);ax.scatter([b],[row.dec],marker='s',c=C[j],s=35)
group_axis(ax);ax.tick_params(axis='x',rotation=25);ax.set(ylabel='Mean barrier (eV)',title='Paired exchange directions');ax.legend(handles=[Line2D([],[],marker='o',ls='',c='#444',label='Increase D'),Line2D([],[],marker='s',ls='',c='#444',label='Decrease D')],frameon=False,loc='upper left');lab(ax,'c');save(fig,'Figure_4')
# 6 shared-parent defect comparison per class
fig,axs=plt.subplots(1,3,figsize=(8.1,3.0),layout='constrained')
for ax,met,title,letter in zip(axs,['B','N','Nend'],['Migration energy','Peak displacement','Final displacement'],['a','b','c']):
 for j,g in enumerate(G):
  x=paired[paired.env==g];p=x[f'{met}_I']-x[f'{met}_V'];ax.scatter(j+np.linspace(-.15,.15,len(p)),p,c=C[j],s=17,alpha=.65);bb=rng.choice(p.to_numpy(),(20000,len(p)),replace=True).mean(axis=1);lo,hi=np.quantile(bb,[.025,.975]);ax.errorbar(j,p.mean(),yerr=[[p.mean()-lo],[hi-p.mean()]],fmt='D',c=C[j],mec='black',mew=.5,capsize=3);ax.text(j,.97,f'n={len(p)}',transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=7,bbox=dict(facecolor='white',edgecolor='none',pad=.5))
 ax.axhline(0,c='#888',ls='--',lw=.7);ax.margins(y=.18);group_axis(ax);ax.tick_params(axis='x',rotation=25);ax.set(title=title,ylabel='Interstitial − vacancy '+('(eV)' if met=='B' else '(effective atoms)'));lab(ax,letter)
save(fig,'Figure_5')
# supplementary: original window vs class, common-start, element distributions, site control
fig,axs=plt.subplots(1,2,figsize=(7.25,3.2),layout='constrained')
for ax,met,l in zip(axs,['B','dE'],['a','b']):
 for j,e in enumerate(E):
  for k,g in enumerate(G):
   p=vv[(vv.env==g)&(vv.element==e)].groupby('sample')[met].mean();y=j+(k-1)*.22;ax.scatter(p,np.full(len(p),y)+np.linspace(-.055,.055,len(p)),c=C[k],s=9,alpha=.5);row=es[(es.env==g)&(es.element==e)&(es.metric==met)];
   if len(row):r0=row.iloc[0];ax.errorbar(r0['mean'],y,xerr=[[r0['mean']-r0.lo],[r0.hi-r0['mean']]],fmt='D',ms=3,c=C[k],capsize=2,lw=.8)
 ax.set_yticks(range(7),E);ax.invert_yaxis();ax.set_xlabel(('Symmetric barrier B' if met=='B' else 'Archived-forward ΔE')+' (eV)');lab(ax,l)
 if met=='dE':ax.axvline(0,c='#888',lw=.7,ls='--')
axs[0].legend(handles=[Line2D([],[],marker='o',ls='',c=C[j],label=g) for j,g in enumerate(G)],frameon=False,loc='lower right');save(fig,'Figure_S1')
fig,axs=plt.subplots(1,2,figsize=(7.25,3),layout='constrained');ax=axs[0]
for j,g in enumerate(G):
 x=pairs[pairs.env==g];ax.scatter(x.barrier_advantage,x.faster_minus_slower_endpoint,c=C[j],s=22,marker=['o','s','^'][j],label=g,alpha=.85)
ax.axhline(0,c='#888',ls='--',lw=.7);ax.set(xlabel='Forward-barrier advantage (eV)',ylabel='Lower-barrier endpoint minus other (eV)',title='Shared initial vacancy');ax.legend(frameon=False);lab(ax,'a');ax=axs[1];
for j,g in enumerate(G):
 x=pairs[pairs.env==g];n=len(x);k=x.discordant.sum();ax.bar(j,k,color=C[j]);ax.bar(j,n-k,bottom=k,color=C[j],alpha=.30);ax.text(j,n+.3,f'{k}/{n}',ha='center',fontsize=8)
group_axis(ax);ax.tick_params(axis='x',rotation=25);ax.set(ylabel='Audited pairs',title='Higher endpoint for lower barrier');lab(ax,'b');save(fig,'Figure_S2')
fig,axs=plt.subplots(1,3,figsize=(8.1,3.1),layout='constrained'); strata_labels=[('low','not_resolved'),('intermediate','not_resolved'),('intermediate','enriched'),('high','not_resolved'),('high','enriched')]; ticks=['Low\nNR','Mid\nNR','Mid\nE','High\nNR','High\nE']
for ax,met,title,letter in zip(axs,['B','H','absDE'],['Symmetric barrier','Lower directional barrier','Absolute endpoint difference'],['a','b','c']):
 for j,(win,ordr) in enumerate(strata_labels):
  p0=strata.loc[(win,ordr),met]; col=C[0] if win=='low' else (C[2] if win=='high' and ordr=='enriched' else C[1]);ax.scatter(j+np.linspace(-.13,.13,len(p0)),p0,c=col,s=14,alpha=.6);ax.scatter(j,p0.mean(),c=col,s=40,marker='D',edgecolor='black',lw=.5);ax.text(j,.98,str(len(p0)),transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=7)
 ax.margins(y=.22);ax.set_xticks(range(5),ticks);ax.set(title=title,ylabel='Energy (eV)');lab(ax,letter)
save(fig,'Figure_S3')
print('COUNTS\n',counts.to_string());print('SUMMARY\n',summary[summary.metric.isin(['Ef','Q','f','B','dE','absDE'])].round(3).to_string(index=False));print('DIRECTION\n',qr.round(3).to_string(index=False));print('ELEMENT\n',es[es.metric.isin(['B','dE','f'])].pivot_table(index=['element','metric'],columns='env',values='mean').round(3).to_string());print('WIDTH\n',w.groupby(['env','sample']).B_IQR.median().groupby('env').agg(['median','size']).to_string());print('PAIRED\n',paired.groupby('env').apply(lambda x:pd.Series({'n':len(x),'B':(x.B_I-x.B_V).mean(),'N':(x.N_I-x.N_V).mean(),'Nend':(x.Nend_I-x.Nend_V).mean()}),include_groups=False)); print('PAIRS\n',pairs.groupby('env').discordant.agg(['sum','size']));print('CONTRASTS\n',pd.read_csv(OUT/'environment_contrasts.csv').round(3).to_string(index=False))
