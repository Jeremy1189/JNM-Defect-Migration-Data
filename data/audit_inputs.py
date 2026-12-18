from pathlib import Path
import pandas as pd
import numpy as np
R=Path(__file__).resolve().parent; S=R/'source_data'
a=pd.read_csv(S/'路径分类与能量明细.csv')
b=pd.concat([pd.read_csv(S/'空位_形成能激活能_路径分类与能量明细.csv'),pd.read_csv(S/'间隙_形成能激活能_路径分类与能量明细.csv')])
x=a.merge(b,on=['family','path_id'],suffixes=('_m','_f'),validate='one_to_one')
assert len(x)==len(a)==len(b)==947
assert (x.final_set_m==x.final_set_f).all()
for c in ['migration_forward_eV','migration_reverse_eV']:
    assert np.allclose(x[c+'_m'],x[c+'_f'],equal_nan=True,rtol=0,atol=1e-10)
q=x[x.final_set_m]; assert q.family.value_counts().to_dict()=={'vacancy':657,'interstitial':170}
v=q[q.family=='vacancy']; assert np.max(abs(v.activation_path_eV-v.formation_path_eV-v.migration_forward_eV_m))<1e-6
z=pd.read_csv(R/'environment_results/final_classified_paths.csv')
assert np.allclose(z.B,z.H+z.absDE/2)
y=z[z.D.notna()]; assert np.allclose(y.D,y.D_B,atol=1e-10)
p=z.groupby(['family','sample']).agg(B=('B','mean'),N=('N','median'),Nend=('Nend','median')).unstack(0).dropna()
assert len(p)==35; assert (p.B.vacancy>p.B.interstitial).all(); assert (p.N.vacancy<p.N.interstitial).all(); assert (p.Nend.vacancy<p.Nend.interstitial).all()
w=z.query("family=='vacancy' and quality_ok==True and alpha_ties==1 and element in ['Ti','Ta','Al'] and abs(delta_D_B)>0.001")
assert len(w)==116 and ((np.sign(w.delta_D_B)*w.dE)<0).sum()==102
print('PASS: raw joins, final flags, energy identities, mapped occupancy, directional counts, paired-parent comparison.')
