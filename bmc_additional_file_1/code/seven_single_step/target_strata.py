"""Does proximity of the training target to MODZ explain the seven-model reversal?
Stratify the 3,602 records by delta = r(target, MODZ) - r(target, CD); within each stratum score the fixed predictions
against the rebuilt MODZ mean and the rebuilt CD mean (only change). Also score against the benchmark target itself.
Drug-mean leads of MultiDCP over each model, paired drug bootstrap 2,000 (seed 20261216)."""
import os, zipfile,io,numpy as np,pandas as pd
from pathlib import Path
O=Path(os.environ.get("SEVEN_SS_OUT","seven_single_step_out")); O.mkdir(exist_ok=True); SS=Path(os.environ["SINGLE_STEP_OUT"])
z=zipfile.ZipFile(os.environ["BENCH_PRED_ZIP"]); a=pd.read_csv(io.BytesIO(z.read('benchmark_predictions/asset_index.csv')))
MODELS=sorted(["CIGER","DeepCE","MultiDCP","PRnet","PertDiT","TranSiGen","XPert"])
ids=pd.read_csv(O/"ids_MultiDCP.csv"); unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
P={m:unit(np.load(O/f"pred_{m}.npy").astype(float)) for m in MODELS}
# benchmark target (canonical delta) aligned to ids order
G=[]
for fo in range(5):
    r=f"MultiDCP_Full_split131419_seed343_fold{fo}"; ti=pd.read_csv(io.BytesIO(z.read(a[(a.run_id==r)&(a.role=="test_identities")].path.iloc[0])))
    g=np.load(io.BytesIO(z.read(a[(a.run_id==r)&(a.role=="ground_truth")].path.iloc[0]))); G.append(pd.DataFrame({"fold":fo,"sample_id":ti.sample_id}).assign(i=np.arange(len(ti)),f=fo)); G[-1]["vec"]=list(g)
G=pd.concat(G); m=ids.merge(G,on=["fold","sample_id"],how="left"); assert m.vec.notna().all() and len(m)==len(ids)
Tg=unit(np.stack(m.vec.values).astype(float))
M=pd.read_csv(SS/"eval_signatures.csv"); ok=M.groupby("row").dcic_readable.all(); keep=np.isin(ids.row.values,ok[ok].index.values)
rows=ids.row.values[keep]; ids=ids[keep].reset_index(drop=True); Tg=Tg[keep]; P={k:v[keep] for k,v in P.items()}
k=M.row.isin(rows).values; pos=pd.Series(np.arange(len(rows)),index=rows)[M[k].row.values].values
def pm(X): acc=np.zeros((len(rows),978)); np.add.at(acc,pos,X); return unit(acc)
Rb=pm(np.load(SS/"sig_beta2020_modz_978.npy")[k].astype(float)); Rd=pm(np.load(SS/"sig_dcic2021_cd_978.npy")[k].astype(float))
target_modz=(Tg*Rb).sum(1)
target_cd=(Tg*Rd).sum(1)
dlt=target_modz-target_cd
detail=ids[['fold','sample_id','cell','drug']].assign(r_target_MODZ=target_modz,r_target_CD=target_cd,delta=dlt)
detail.to_csv(O/'S50_target_correlations.csv',index=False)
print('records',len(detail),'medians',np.median(target_modz),np.median(target_cd),'closer to CD',sum(dlt<0),'ties',sum(dlt==0))
rng=np.random.default_rng(20261216)
def summarize(mask,label):
    d=ids.drug.values[mask]; dc=pd.factorize(d)[0]; nd=dc.max()+1; BI=rng.integers(0,nd,(2000,nd))
    res={}
    for nm,R in [("target",Tg),("MODZ",Rb),("CD",Rd)]:
        S=np.array([np.bincount(dc,(P[mm][mask]*R[mask]).sum(1),nd)/np.bincount(dc,minlength=nd) for mm in MODELS])
        res[nm]=S
    row=dict(stratum=label,records=int(mask.sum()),drugs=nd,median_delta=float(np.median(dlt[mask])))
    for nm,S in res.items():
        mu=S.mean(1); rk=(-mu).argsort().argsort()+1; row[f"MultiDCP_rank_{nm}"]=int(rk[MODELS.index("MultiDCP")]); row[f"MultiDCP_score_{nm}"]=float(mu[MODELS.index("MultiDCP")])
    im=MODELS.index("MultiDCP")
    for nm in ["MODZ","CD"]:
        S=res[nm]; L=S[im]-np.delete(S,im,0)   # 6 x drugs
        lead=L.mean(1); bt=np.array([L[:,b].mean(1) for b in BI])
        row[f"pairs_MultiDCP_ahead_CI_{nm}"]=int((np.percentile(bt,2.5,0)>0).sum()); row[f"pairs_MultiDCP_behind_CI_{nm}"]=int((np.percentile(bt,97.5,0)<0).sum())
    return row
qs=np.quantile(dlt,[0,.25,.5,.75,1]); out=[summarize(np.ones(len(rows),bool),"all")]
for j in range(4): out.append(summarize((dlt>=qs[j])&(dlt<=qs[j+1]) if j==0 else (dlt>qs[j])&(dlt<=qs[j+1]),f"delta Q{j+1}"))
out.append(summarize(dlt<0,"target closer to CD (delta<0)"))
R=pd.DataFrame(out); pd.set_option("display.width",250); print(R.round(4).to_string(index=False))
R.round(6).to_csv(O/"target_strata.csv",index=False,lineterminator="\r\n")
