"""Dose-response for the single step: each signature s(t) = (1-t) u_MODZ + t u_CD (both centred, unit length), pair mean, score.
Reports the lead at each t and the crossover t* where the lead reaches zero, with crossed bootstrap."""
import os
import numpy as np, pandas as pd
from pathlib import Path
O=Path(os.environ.get("SINGLE_STEP_OUT","single_step_out")); O.mkdir(exist_ok=True); S=Path(os.environ["REPO_SOURCE_DATA"]); S1=Path(__file__).resolve().parents[2]/"csv"
rng=np.random.default_rng(20261216); NB=2000
M=pd.read_csv(O/"eval_signatures.csv"); Xb=np.load(O/"sig_beta2020_modz_978.npy").astype(float); Xd=np.load(O/"sig_dcic2021_cd_978.npy").astype(float)
ok=M.groupby("row").dcic_readable.all(); rows=np.array(sorted(ok[ok].index)); k=M.row.isin(rows).values; M=M[k].reset_index(drop=True); Xb,Xd=Xb[k],Xd[k]
unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
ub,ud=unit(Xb),unit(Xd)
pb=unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_beta_trained_11275x978.npy").astype(float))[rows]
pdc=unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_dcic_trained_11275x978.npy").astype(float))[rows]
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"]).iloc[rows].reset_index(drop=True)
pos=pd.Series(np.arange(len(rows)),index=rows)[M.row.values].values
s30=pd.read_csv(next(S1.glob("* - S30_*.csv"))); ho=idx.drug.isin(set(s30.loc[s30.stratum=="adaptation_holdout","drug"])).values
def pairref(X):
    acc=np.zeros((len(rows),978)); np.add.at(acc,pos,X); return acc
T=np.round(np.linspace(0,1,21),3); L=[]
for t in T:
    r=unit(pairref((1-t)*ub+t*ud)); L.append(((pb-pdc)*r).sum(1))
L=np.array(L)   # t x records
out=[]; summ=[]
for nm,mask in [("all_readable",np.ones(len(rows),bool)),("adaptation_holdout",ho)]:
    d=idx.drug.values[mask]; dc=pd.factorize(d)[0]; cc=pd.factorize(idx.cell.values[mask])[0]; nd,nc=dc.max()+1,cc.max()+1
    def curve(w):
        f=pd.DataFrame(L[:,mask].T*w[:,None]); f["d"]=d; f["w"]=w; g=f.groupby("d").sum(); g=g[g.w>0]; return (g.drop(columns="w").div(g.w,axis=0)).mean().values
    def tstar(c):
        j=np.where(np.diff(np.sign(c))!=0)[0]
        if len(j)==0: return np.nan
        j=j[0]; return T[j]+(T[j+1]-T[j])*c[j]/(c[j]-c[j+1])
    c0=curve(np.ones(mask.sum())); bt=[]
    for _ in range(NB):
        w=(np.bincount(rng.integers(0,nd,nd),minlength=nd)[dc]*np.bincount(rng.integers(0,nc,nc),minlength=nc)[cc]).astype(float); bt.append(curve(w))
    bt=np.array(bt); ts=np.array([tstar(c) for c in bt])
    for i,t in enumerate(T): out.append(dict(record_set=nm,t=t,lead=c0[i],lo95=np.percentile(bt[:,i],2.5),hi95=np.percentile(bt[:,i],97.5)))
    # per-drug crossover
    f=pd.DataFrame(L[:,mask].T); f["d"]=d; pdg=f.groupby("d").mean().values; tsd=np.array([tstar(c) for c in pdg])
    summ.append(dict(record_set=nm,n_pairs=int(mask.sum()),n_drugs=len(tsd),t_star=tstar(c0),t_star_lo95=np.nanpercentile(ts,2.5),t_star_hi95=np.nanpercentile(ts,97.5),drugs_reversing_within_mixture=int(np.isfinite(tsd).sum()),drug_t_star_median=np.nanmedian(tsd),drug_t_star_q25=np.nanpercentile(tsd,25),drug_t_star_q75=np.nanpercentile(tsd,75)))
    print(nm,"t*=%.3f [%.3f, %.3f]"%(tstar(c0),np.nanpercentile(ts,2.5),np.nanpercentile(ts,97.5)),"lead t=0 %.3f, t=0.5 %.3f, t=1 %.3f"%(c0[0],c0[10],c0[-1]),
          "| drugs %d, drugs reversing within sweep %d, per-drug t* median %.3f IQR %.3f-%.3f"%(len(tsd),np.isfinite(tsd).sum(),np.nanmedian(tsd),np.nanpercentile(tsd,25),np.nanpercentile(tsd,75)))
pd.DataFrame(out).round(6).to_csv(O/"sweep_modz_to_cd.csv",index=False,lineterminator="\r\n"); pd.DataFrame(summ).round(6).to_csv(O/"sweep_summary.csv",index=False,lineterminator="\r\n")

