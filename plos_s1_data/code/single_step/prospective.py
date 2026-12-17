"""Prospective test on references not used to define anything.
Pre-stated predictions (from the single-step result: the statistic, not the release, drives the reversal):
 P1 beta2020 -> GSE92742 (same MODZ statistic, 2017 release): G2CP lead keeps its sign.
 P2 rule 'report a lead only if it holds under both MODZ (beta2020) and CD (dcic2021)': drugs passing it keep the lead on
    unseen products (GSE92742 MODZ, SDST raw log-count difference) more often than drugs that pass on beta2020 alone."""
import os
import json, numpy as np, pandas as pd, h5py
from pathlib import Path
O=Path(os.environ.get("SINGLE_STEP_OUT","single_step_out")); O.mkdir(exist_ok=True); S=Path(os.environ["REPO_SOURCE_DATA"]); S1=Path(__file__).resolve().parents[2]/"csv"
H=os.environ["SDST_H5AD"]
rng=np.random.default_rng(20261216); NB=2000
unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
pb=unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_beta_trained_11275x978.npy").astype(float))
pdc=unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_dcic_trained_11275x978.npy").astype(float))
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"])
refs={"beta2020 (MODZ, 2020)":np.load(S/"lincs_reference_matrices/Y_beta2020_11275x978.npy"),"dcic2021 (CD)":np.load(S/"lincs_reference_matrices/Y_dcic2021_11275x978.npy"),
      "GSE92742 (MODZ, 2017)":np.load(O/"Y_gse92742_11275x978.npy")}
# SDST: X_pert - X_ctl on log2 counts, 24 h / 10 uM, averaged per (cell, drug)
f=h5py.File(H,"r")
def col(k):
    g=f["obs"][k]; c=np.array([x.decode() if isinstance(x,bytes) else x for x in g["categories"][:]],dtype=object); return c[g["codes"][:]]
cell=col("cell_iname"); drug=col("pert_id")
X=f["X"][:]; Xc=f["obsm"]["X_ctl"][:]
vs=f["var"]; vk=[k for k in vs.keys() if "symbol" in k]; 
def vcol(k):
    g=vs[k]; 
    if isinstance(g,h5py.Group): c=np.array([x.decode() for x in g["categories"][:]],dtype=object); return c[g["codes"][:]]
    return np.array([x.decode() if isinstance(x,bytes) else x for x in g[:]],dtype=object)
sym=vcol("gene_symbol"); lm=json.load(open(S/"lincs_index/93_gene_map_12328_to_978.json",encoding="utf-8"))["landmark_symbols"]
assert list(sym)==lm
key=pd.DataFrame({"cell":cell,"drug":drug}).merge(idx.reset_index(),on=["cell","drug"],how="left")["row"].values
m=~np.isnan(key); k=key[m].astype(int); acc=np.zeros((11275,978)); np.add.at(acc,k,(X-Xc)[m]); n=np.bincount(k,minlength=11275)
Ys=np.where(n[:,None]>0,acc/np.maximum(n,1)[:,None],np.nan); refs["SDST (raw log-count difference)"]=Ys
print("SDST covers pairs",(n>0).sum())
cover=~np.isnan(Ys).any(1)
s30=pd.read_csv(next(S1.glob("* - S30_*.csv"))); ho=set(s30.loc[s30.stratum=="adaptation_holdout","drug"])
rows=[]; per={}
for setname,mask in [("all pairs",np.ones(11275,bool)),("SDST-covered pairs",cover)]:
    d=idx.drug.values[mask]; dc=pd.factorize(d)[0]; cc=pd.factorize(idx.cell.values[mask])[0]; nd,nc=dc.max()+1,cc.max()+1
    W=[(np.bincount(rng.integers(0,nd,nd),minlength=nd)[dc]*np.bincount(rng.integers(0,nc,nc),minlength=nc)[cc]).astype(float) for _ in range(NB)]
    for nm,Y in refs.items():
        if np.isnan(Y[mask]).any(): continue
        r=unit(Y[mask].astype(float)); D=((pb[mask]-pdc[mask])*r).sum(1)
        dm=lambda w:(lambda g:(g.v/g.w)[g.w>0])(pd.DataFrame({"d":d,"v":D*w,"w":w}).groupby("d").sum())
        p=dm(np.ones(len(D))); bt=[dm(w).mean() for w in W]; per[(setname,nm)]=p
        rows.append(dict(record_set=setname,reference=nm,n_pairs=int(mask.sum()),n_drugs=len(p),lead=p.mean(),lo95=np.percentile(bt,2.5),hi95=np.percentile(bt,97.5),frac_drugs_beta_lead=(p>0).mean()))
        print(rows[-1],flush=True)
pd.DataFrame(rows).round(6).to_csv(O/"prospective_leads.csv",index=False,lineterminator="\r\n")
# P2: rule evaluation at drug level on SDST-covered pairs
for setname in ["SDST-covered pairs","all pairs"]:
    b=per[(setname,"beta2020 (MODZ, 2020)")]; c=per[(setname,"dcic2021 (CD)")]
    for tgt in ["GSE92742 (MODZ, 2017)","SDST (raw log-count difference)"]:
        if (setname,tgt) not in per: continue
        t=per[(setname,tgt)]
        one=b>0; both=(b>0)&(c>0)
        for lab,sel in [("lead on beta2020 only",one&~both),("lead on beta2020 (any)",one),("lead on both MODZ and CD",both)]:
            print(setname,"| target",tgt,"|",lab,"n=%d keep-lead=%.3f"%(sel.sum(),(t[sel]>0).mean()))
