from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata, pearsonr
ROOT=Path(__file__).resolve().parent
d=pd.read_csv(ROOT/"environment_results"/"final_classified_paths.csv")
def partial(p,x,y,c):
 X=np.column_stack([np.ones(len(p)),rankdata(p[c])]); rx,ry=rankdata(p[x]),rankdata(p[y])
 bx=np.linalg.lstsq(X,rx,rcond=None)[0]; by=np.linalg.lstsq(X,ry,rcond=None)[0]
 return float(pearsonr(rx-X@bx,ry-X@by).statistic)
def one(fam,metric):
 q=d.query("family == @fam and env != 'Unmapped'").dropna(subset=["D",metric,"B_count"])
 p=q.groupby("sample")[["D",metric,"B_count"]].mean().reset_index(); p["D"]=p["sample"].map(q.groupby("sample").D.first()); rho,pv=spearmanr(p.D,p[metric])
 loo=[spearmanr(p.drop(i).D,p.drop(i)[metric]).statistic for i in p.index]
 return {"family_metric":f"{fam}_{metric}","parents":len(p),"spearman_rho":rho,"spearman_p_descriptive":pv,"partial_rank_rho_controlling_group_count":partial(p,"D",metric,"B_count"),"leave_one_parent_out_min":min(loo),"leave_one_parent_out_max":max(loo)}
rows=[one("vacancy",m) for m in ["B","H","dE","absDE"]]+[one("interstitial",m) for m in ["B","dE","absDE"]]
pd.DataFrame(rows).to_csv(ROOT/"environment_results"/"parent_correlation_diagnostics.csv",index=False)
print(ROOT/"environment_results"/"parent_correlation_diagnostics.csv")
