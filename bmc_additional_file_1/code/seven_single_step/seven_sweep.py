"""MODZ->CD mixture (unit signatures, 21 values of t) for the seven published predictors: drug-mean score, rank, and
the t at which MultiDCP's lead over each other model reaches zero (paired drug bootstrap, 2,000 draws)."""
import os
import numpy as np, pandas as pd
from pathlib import Path
O=Path(os.environ.get("SEVEN_SS_OUT","seven_single_step_out")); O.mkdir(exist_ok=True); SS=Path(os.environ["SINGLE_STEP_OUT"])
MODELS=sorted(["CIGER","DeepCE","MultiDCP","PRnet","PertDiT","TranSiGen","XPert"])
ids=pd.read_csv(O/"ids_MultiDCP.csv"); rows=ids.row.values
unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
P={m:unit(np.load(O/f"pred_{m}.npy").astype(float)) for m in MODELS}
M=pd.read_csv(SS/"eval_signatures.csv"); ok=M.groupby("row").dcic_readable.all(); keep=np.isin(rows,ok[ok].index.values)
rows=rows[keep]; ids=ids[keep].reset_index(drop=True); P={m:v[keep] for m,v in P.items()}
k=M.row.isin(rows).values; pos=pd.Series(np.arange(len(rows)),index=rows)[M[k].row.values].values
ub=unit(np.load(SS/"sig_beta2020_modz_978.npy")[k].astype(float)); ud=unit(np.load(SS/"sig_dcic2021_cd_978.npy")[k].astype(float))
T=np.round(np.linspace(0,1,21),3); dc=pd.factorize(ids.drug)[0]; nd=dc.max()+1
S=np.zeros((len(T),len(MODELS),nd))
for a,t in enumerate(T):
    acc=np.zeros((len(rows),978)); np.add.at(acc,pos,(1-t)*ub+t*ud); U=unit(acc)
    for b,m in enumerate(MODELS): S[a,b]=np.bincount(dc,(P[m]*U).sum(1),nd)/np.bincount(dc,minlength=nd)
mu=S.mean(2); rank=(-mu).argsort(1).argsort(1)+1
def tstar(c):
    j=np.where(np.diff(np.sign(c))!=0)[0]
    if len(j)==0: return np.nan
    j=j[0]; return T[j]+(T[j+1]-T[j])*c[j]/(c[j]-c[j+1])
rng=np.random.default_rng(20261216); BI=rng.integers(0,nd,(2000,nd)); im=MODELS.index("MultiDCP"); out=[]
for b,m in enumerate(MODELS):
    if b==im: continue
    L=S[:,im]-S[:,b]; c0=L.mean(1); bt=np.array([tstar(L[:,i].mean(1)) for i in BI])
    out.append(dict(comparator=m,lead_t0=c0[0],lead_t1=c0[-1],t_star=tstar(c0),t_star_lo95=np.nanpercentile(bt,2.5),t_star_hi95=np.nanpercentile(bt,97.5),boot_without_crossing=int(np.isnan(bt).sum())))
R=pd.DataFrame(out); print(R.round(4).to_string())
cur=pd.DataFrame(mu,columns=[m+"_mean" for m in MODELS]).join(pd.DataFrame(rank,columns=[m+"_rank" for m in MODELS])); cur.insert(0,"t",T)
print(cur[["t"]+[m+"_rank" for m in MODELS]].to_string(index=False))
cur.round(6).to_csv(O/"S49_seven_model_modz_cd_mixture.csv",index=False,lineterminator="\r\n"); R.round(6).to_csv(O/"S49b_multidcp_crossover_t.csv",index=False,lineterminator="\r\n")
