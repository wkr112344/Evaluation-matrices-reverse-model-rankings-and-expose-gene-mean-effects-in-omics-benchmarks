"""Table S51f: bootstrap intervals for the shared-response exchange gains of the seven published predictors.
Reuses the split of shared_response.py (leave-one-out cell-line mean of unit reference profiles), asserts that it
reproduces Table S51b, then resamples drugs (2,000 draws, seed 20261216). Run after extract.py; needs SINGLE_STEP_OUT."""
import os
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
SS=Path(os.environ["SINGLE_STEP_OUT"])
O=Path(os.environ.get("SEVEN_SS_OUT","seven_single_step_out"))
OUT=O
S51B=next((Path(__file__).resolve().parents[2]/"csv").glob("* - S51b_*.csv"))
unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
M=pd.read_csv(SS/"eval_signatures.csv"); ok=M.groupby("row").dcic_readable.all(); good=ok[ok].index.values
Xb=np.load(SS/"sig_beta2020_modz_978.npy").astype(float); Xd=np.load(SS/"sig_dcic2021_cd_978.npy").astype(float)
def refs(rows):
    k=M.row.isin(rows).values; pos=pd.Series(np.arange(len(rows)),index=rows)[M[k].row.values].values
    out={}
    for nm,X in [("MODZ",Xb[k]),("CD",Xd[k])]:
        acc=np.zeros((len(rows),978)); np.add.at(acc,pos,X); out[nm]=unit(acc)
    return out
def split(R,cells):
    s=np.empty_like(R)
    for c in np.unique(cells):
        ix=np.where(cells==c)[0]; tot=R[ix].sum(0); s[ix]=(tot-R[ix])/(len(ix)-1)
    return s,R-s
ids=pd.read_csv(O/"ids_MultiDCP.csv"); MODELS=sorted(["CIGER","DeepCE","MultiDCP","PRnet","PertDiT","TranSiGen","XPert"])
P={m:unit(np.load(O/f"pred_{m}.npy").astype(float)) for m in MODELS}
keep=np.isin(ids.row.values,good)&(ids.cell.map(ids.cell.value_counts()).values>=20); ids=ids[keep].reset_index(drop=True); P={m:v[keep] for m,v in P.items()}
for m in MODELS: assert (pd.read_csv(O/f"ids_{m}.csv").row.values[keep]==ids.row.values).all(), m
R=refs(ids.row.values); cells=ids.cell.values
sb,eb=split(R["MODZ"],cells); sd,ed=split(R["CD"],cells)
arms={"MODZ":R["MODZ"],"CD":R["CD"],"MODZ remainder + CD shared":eb+sd,"CD remainder + MODZ shared":ed+sb}
dc=pd.factorize(ids.drug.values)[0]; nd=dc.max()+1; cnt=np.bincount(dc,minlength=nd)
per={a:np.stack([np.bincount(dc,(P[m]*unit(Y)).sum(1),nd)/cnt for m in MODELS]) for a,Y in arms.items()}
ref=pd.read_csv(S51B,index_col=0).loc[MODELS]
for a in arms: np.testing.assert_allclose(per[a].mean(1),ref[a].values,atol=5e-7)
print("records",len(ids),"drugs",nd,"cells",len(np.unique(cells)),"S51b reproduced")
gain={"fixed MODZ remainder":per["MODZ"]-per["MODZ remainder + CD shared"],"fixed CD remainder":per["CD remainder + MODZ shared"]-per["CD"]}
rng=np.random.default_rng(20261216); BI=rng.integers(0,nd,(2000,nd))
iM=MODELS.index("MultiDCP"); iT=MODELS.index("TranSiGen")
rows=[]; boot={}
for g,G in gain.items():
    bt=G[:,BI].mean(2); boot[g]=bt
    for i,m in enumerate(MODELS):
        rows.append(dict(residual=g,model=m,gain=G[i].mean(),lo95=np.percentile(bt[i],2.5),hi95=np.percentile(bt[i],97.5)))
    r=bt[iM]/bt[iT]; rows.append(dict(residual=g,model="MultiDCP/TranSiGen ratio",gain=G[iM].mean()/G[iT].mean(),lo95=np.percentile(r,2.5),hi95=np.percentile(r,97.5)))
    others=np.delete(bt,iM,0); d=bt[iM]-others.max(0)
    rows.append(dict(residual=g,model="MultiDCP minus largest other",gain=G[iM].mean()-np.delete(G.mean(1),iM).max(),lo95=np.percentile(d,2.5),hi95=np.percentile(d,97.5)))
T=pd.DataFrame(rows)
rho=np.array([spearmanr(boot["fixed MODZ remainder"][:,b],boot["fixed CD remainder"][:,b])[0] for b in range(2000)])
same=np.mean([(np.argsort(-boot["fixed MODZ remainder"][:,b])==np.argsort(-boot["fixed CD remainder"][:,b])).all() for b in range(2000)])
pos=np.mean([(boot[g]>0).all(0).mean() for g in boot])
obs_rho=spearmanr(gain["fixed MODZ remainder"].mean(1),gain["fixed CD remainder"].mean(1))[0]
summary=pd.DataFrame([dict(statistic="Spearman rho of gains across residual backgrounds",value=obs_rho,lo95=np.percentile(rho,2.5),hi95=np.percentile(rho,97.5)),
    dict(statistic="share of draws with identical model order in both backgrounds",value=same,lo95=np.nan,hi95=np.nan),
    dict(statistic="share of draws with all 7 gains positive",value=pos,lo95=np.nan,hi95=np.nan)])
pd.concat([T.assign(part="gains"),summary.rename(columns={"statistic":"model","value":"gain"}).assign(residual="both",part="summary")])[["part","residual","model","gain","lo95","hi95"]].round(6).to_csv(OUT/"S51f_shared_response_exchange_gains.csv",index=False,lineterminator="\r\n")
print(T.round(4).to_string(index=False)); print(summary.round(4).to_string(index=False))
