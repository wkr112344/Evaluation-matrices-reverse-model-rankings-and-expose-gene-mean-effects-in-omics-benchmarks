"""Single-step interventions on the LINCS reference, holding the evaluated pairs, signatures and frozen predictions fixed.
Each arm changes exactly one processing step relative to the beta2020 baseline (MODZ, all signatures, plain mean)."""
import os
import numpy as np, pandas as pd, time
from pathlib import Path
O=Path(os.environ.get("SINGLE_STEP_OUT","single_step_out")); O.mkdir(exist_ok=True); S=Path(os.environ["REPO_SOURCE_DATA"])
rng=np.random.default_rng(20261216); NB=2000
M=pd.read_csv(O/"eval_signatures.csv"); Xb=np.load(O/"sig_beta2020_modz_978.npy").astype(float); Xd=np.load(O/"sig_dcic2021_cd_978.npy").astype(float)
def unit(X):
    X=X-X.mean(1,keepdims=True); return X/np.linalg.norm(X,axis=1,keepdims=True)
pb=unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_beta_trained_11275x978.npy").astype(float))
pdc=unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_dcic_trained_11275x978.npy").astype(float))
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"])
# common pair set: every beta signature has a readable dcic counterpart (identical membership)
ok=M.groupby("row").dcic_readable.all(); rows=np.array(sorted(ok[ok].index)); M=M[M.row.isin(rows)].reset_index(drop=True)
Xb=Xb[M.index] if False else Xb[pd.read_csv(O/"eval_signatures.csv").row.isin(rows).values]; Xd=Xd[pd.read_csv(O/"eval_signatures.csv").row.isin(rows).values]
assert len(Xb)==len(M) and not np.isnan(Xd).any()
tm=M.pert_time.astype(str).str.split().str[0]; dz=pd.to_numeric(M.pert_dose,errors="coerce")
def ref(X,keep,w=None):
    w=np.ones(len(M)) if w is None else w; g=M.row.values[keep]; acc=np.zeros((11275,978)); np.add.at(acc,g,X[keep]*w[keep,None]); n=np.bincount(g,weights=w[keep],minlength=11275); return acc/np.where(n>0,n,1)[:,None],n>0
uz=lambda X:X/np.linalg.norm(X,axis=1,keepdims=True)
ALL=np.ones(len(M),bool); T24=(tm=="24").values; D10=(dz==10).values; ns=M.nsample.astype(float).values
arms={"A0 beta2020 baseline (MODZ, all signatures, mean)":(Xb,ALL,None),
 "A1 signature statistic MODZ->CD (only change)":(Xd,ALL,None),
 "A2 time filter: 24 h signatures only":(Xb,T24,None),
 "A3 dose filter: 10 uM signatures only":(Xb,D10,None),
 "A4 per-signature unit scaling before mean":(uz(Xb),ALL,None),
 "A5 replicate-count weighting (nsample)":(Xb,ALL,ns),
 "A6 MODZ->CD within 24 h, 10 uM signatures":(Xd,T24&D10,None),
 "A6b beta2020 within 24 h, 10 uM signatures":(Xb,T24&D10,None)}
R={k:ref(*v) for k,v in arms.items()}
_g=np.load(O/"Y_gse92742_11275x978.npy").astype(float); R["A7 release: GSE92742 MODZ (2017)"]=(np.nan_to_num(_g),~np.isnan(_g).any(1))
common=np.ones(11275,bool)
for k in ["A0","A1","A2","A3","A4","A5"]:
    common&=[v for kk,v in R.items() if kk.startswith(k+" ")][0][1]
common[~np.isin(np.arange(11275),rows)]=False
c624=R["A6 MODZ->CD within 24 h, 10 uM signatures"][1]&np.isin(np.arange(11275),rows)
dr=idx.drug.values; ce=idx.cell.values
def scores(Y,mask):
    r=unit(Y[mask]); sb=(pb[mask]*r).sum(1); sd=(pdc[mask]*r).sum(1); return sb,sd
def drugmean(v,d,w=None):
    s=pd.DataFrame({"d":d,"v":v,"w":1.0 if w is None else w}); s["vw"]=s.v*s.w; g=s.groupby("d"); return (g.vw.sum()/g.w.sum())
out=[];
for setname,mask in [("common",common),("24h_10uM",c624)]:
    d=dr[mask]; c=ce[mask]; dcode=pd.factorize(d)[0]; ccode=pd.factorize(c)[0]; nd,nc=dcode.max()+1,ccode.max()+1
    W=[np.bincount(rng.integers(0,nd,nd),minlength=nd)[dcode]*np.bincount(rng.integers(0,nc,nc),minlength=nc)[ccode] for _ in range(NB)]
    base=None
    for k,(Y,_) in R.items():
        if setname=="24h_10uM" and not k.startswith("A6"): continue
        if setname=="common" and k.startswith("A6"): continue
        sb,sd=scores(Y,mask); D=sb-sd
        boot=[]; 
        for w in W:
            w=w.astype(float); keep=w>0; boot.append(drugmean(D[keep],d[keep],w[keep]).mean())
        dm=drugmean(D,d); 
        rec=dict(record_set=setname,arm=k,n_pairs=int(mask.sum()),n_drugs=len(dm),score_beta_trained=drugmean(sb,d).mean(),score_dcic_trained=drugmean(sd,d).mean(),
             lead_beta_minus_dcic=dm.mean(),lead_lo95=np.percentile(boot,2.5),lead_hi95=np.percentile(boot,97.5),drugs_with_beta_lead=float((dm>0).mean()))
        out.append(rec); print({kk:(round(v,4) if isinstance(v,float) else v) for kk,v in rec.items()},flush=True)
pd.DataFrame(out).round(6).to_csv(O/"single_step_arms.csv",index=False,lineterminator="\r\n")
np.save(O/"_common_mask.npy",common); np.save(O/"_c624_mask.npy",c624)

