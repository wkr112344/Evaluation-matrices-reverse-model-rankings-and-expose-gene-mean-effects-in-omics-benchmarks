"""Shared-response cosine of the GSE92742 MODZ reference, same records and method as S51 (seven-model records in cells with >=20 records)."""
import os,numpy as np,pandas as pd
from pathlib import Path
O=Path(os.environ.get("SEVEN_SS_OUT","seven_single_step_out")); SS=Path(os.environ["SINGLE_STEP_OUT"]); S=Path(os.environ["REPO_SOURCE_DATA"])
unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
M=pd.read_csv(SS/"eval_signatures.csv"); ok=M.groupby("row").dcic_readable.all(); good=ok[ok].index.values
ids=pd.read_csv(O/"ids_MultiDCP.csv"); ids=ids[np.isin(ids.row.values,good)].reset_index(drop=True)
n=ids.cell.value_counts(); ids=ids[ids.cell.isin(n[n>=20].index)].reset_index(drop=True)
rows=ids.row.values; cells=ids.cell.values; dc=pd.factorize(ids.drug)[0]; nd=dc.max()+1
k=M.row.isin(rows).values; pos=pd.Series(np.arange(len(rows)),index=rows)[M[k].row.values].values
Xb=np.load(SS/"sig_beta2020_modz_978.npy")[k].astype(float); Xd=np.load(SS/"sig_dcic2021_cd_978.npy")[k].astype(float)
def pm(X): acc=np.zeros((len(rows),978)); np.add.at(acc,pos,X); return unit(acc)
R={"MODZ":pm(Xb),"CD":pm(Xd),"GSE92742_MODZ":unit(np.load(SS/"Y_gse92742_11275x978.npy").astype(float)[rows])}
BI=np.random.default_rng(20261216).integers(0,nd,(2000,nd)); out=[]
for nm,X in R.items():
    s=np.empty_like(X)
    for c in np.unique(cells):
        ix=np.where(cells==c)[0]; s[ix]=(X[ix].sum(0)-X[ix])/(len(ix)-1)
    cos=(X*unit(s)).sum(1); g=np.bincount(dc,cos,nd)/np.bincount(dc,minlength=nd)
    out.append(dict(record_set="seven_model_records",reference=nm,records=len(rows),drugs=nd,mean_cos_with_shared=g.mean(),lo95=np.percentile(g[BI].mean(1),2.5),hi95=np.percentile(g[BI].mean(1),97.5)))
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"]); r2=np.array(sorted(good)); sel=idx.set_index("row").loc[r2]; c=sel.cell.map(sel.cell.value_counts()).values>=20; r2=r2[c]; sel=sel[c]
rows,cells=r2,sel.cell.values; dc=pd.factorize(sel.drug)[0]; nd=dc.max()+1
k=M.row.isin(rows).values; pos=pd.Series(np.arange(len(rows)),index=rows)[M[k].row.values].values
Xb=np.load(SS/"sig_beta2020_modz_978.npy")[k].astype(float); Xd=np.load(SS/"sig_dcic2021_cd_978.npy")[k].astype(float)
R={"MODZ":pm(Xb),"CD":pm(Xd),"GSE92742_MODZ":unit(np.load(SS/"Y_gse92742_11275x978.npy").astype(float)[rows])}
BI=np.random.default_rng(20261216).integers(0,nd,(2000,nd))
for nm,X in R.items():
    s=np.empty_like(X)
    for cc in np.unique(cells):
        ix=np.where(cells==cc)[0]; s[ix]=(X[ix].sum(0)-X[ix])/(len(ix)-1)
    cos=(X*unit(s)).sum(1); g=np.bincount(dc,cos,nd)/np.bincount(dc,minlength=nd)
    out.append(dict(record_set="g2cp_pairs",reference=nm,records=len(rows),drugs=nd,mean_cos_with_shared=g.mean(),lo95=np.percentile(g[BI].mean(1),2.5),hi95=np.percentile(g[BI].mean(1),97.5)))
T=pd.DataFrame(out).round(6); print(T.to_string(index=False)); T.to_csv(O/"S51e_shared_response_gse92742.csv",index=False,lineterminator="\r\n")

