"""A1 (MODZ->CD only) on every pair whose signatures are all readable in both raw files; also the 192 adaptation-holdout drugs."""
import os
import numpy as np, pandas as pd
from pathlib import Path
O=Path(os.environ.get("SINGLE_STEP_OUT","single_step_out")); O.mkdir(exist_ok=True); S=Path(os.environ["REPO_SOURCE_DATA"]); S1=Path(__file__).resolve().parents[2]
rng=np.random.default_rng(20261216); NB=2000
M=pd.read_csv(O/"eval_signatures.csv"); Xb=np.load(O/"sig_beta2020_modz_978.npy").astype(float); Xd=np.load(O/"sig_dcic2021_cd_978.npy").astype(float)
ok=M.groupby("row").dcic_readable.all(); rows=np.array(sorted(ok[ok].index)); k=M.row.isin(rows).values; M=M[k].reset_index(drop=True); Xb,Xd=Xb[k],Xd[k]
assert not np.isnan(Xd).any()
unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
pb=unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_beta_trained_11275x978.npy").astype(float))
pdc=unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_dcic_trained_11275x978.npy").astype(float))
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"])
s30=pd.read_csv(next((S1/"csv").glob("* - S30_*.csv"))); ho=set(s30.loc[s30.stratum=="adaptation_holdout","drug"]); assert len(ho)==192
def ref(X):
    acc=np.zeros((11275,978)); np.add.at(acc,M.row.values,X); return acc/np.maximum(np.bincount(M.row.values,minlength=11275),1)[:,None]
Yfrozen={t:np.load(S/f"lincs_reference_matrices/Y_{t}_11275x978.npy").astype(float) for t in ["beta2020","dcic2021"]}
Y={"A0 raw MODZ mean":ref(Xb),"A1 raw CD mean (only change)":ref(Xd),"frozen Y_beta2020":Yfrozen["beta2020"],"frozen Y_dcic2021":Yfrozen["dcic2021"]}
out=[]
for nm,mask in [("all_readable",np.isin(np.arange(11275),rows)),("adaptation_holdout",np.isin(np.arange(11275),rows)&idx.drug.isin(ho).values)]:
    d=idx.drug.values[mask]; dc=pd.factorize(d)[0]; cc=pd.factorize(idx.cell.values[mask])[0]; nd,nc=dc.max()+1,cc.max()+1
    W=[(np.bincount(rng.integers(0,nd,nd),minlength=nd)[dc]*np.bincount(rng.integers(0,nc,nc),minlength=nc)[cc]).astype(float) for _ in range(NB)]
    for an,Yr in Y.items():
        r=unit(Yr[mask]); sb=(pb[mask]*r).sum(1); sd=(pdc[mask]*r).sum(1); D=sb-sd
        def dm(v,w=None):
            f=pd.DataFrame({"d":d,"v":v*(1 if w is None else w),"w":1.0 if w is None else w}).groupby("d").sum(); f=f[f.w>0]; return (f.v/f.w)
        bt=[dm(D,w).mean() for w in W]; per=dm(D)
        rec=dict(record_set=nm,arm=an,n_pairs=int(mask.sum()),n_drugs=len(per),score_beta_trained=dm(sb).mean(),score_dcic_trained=dm(sd).mean(),lead=per.mean(),lead_lo95=np.percentile(bt,2.5),lead_hi95=np.percentile(bt,97.5),frac_drugs_beta_lead=(per>0).mean())
        out.append(rec); print(nm,an,{kk:round(float(v),4) for kk,v in rec.items() if kk not in("record_set","arm")},flush=True)
pd.DataFrame(out).round(6).to_csv(O/"single_step_A1_full.csv",index=False,lineterminator="\r\n")
