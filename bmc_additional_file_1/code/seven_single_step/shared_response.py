"""Why does MODZ->CD reorder models? Split each reference profile into the response shared by the other drugs in the
same cell line (leave-one-out mean of unit profiles, s) and the remainder (e = r - s). Swap components between MODZ
and CD and rescore: seven published predictors (3,492 records in cells with >=20 records) and the two G2CP versions."""
import os, numpy as np,pandas as pd
from pathlib import Path
O=Path(os.environ.get("SEVEN_SS_OUT","seven_single_step_out")); O.mkdir(exist_ok=True); SS=Path(os.environ["SINGLE_STEP_OUT"]); S=Path(os.environ["REPO_SOURCE_DATA"])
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
def summarize(P,R,cells,drugs,models):
    sb,eb=split(R["MODZ"],cells); sd,ed=split(R["CD"],cells)
    arms={"MODZ":R["MODZ"],"CD":R["CD"],"MODZ shared only":sb,"CD shared only":sd,"MODZ without shared":eb,"CD without shared":ed,
          "MODZ remainder + CD shared":eb+sd,"CD remainder + MODZ shared":ed+sb}
    dc=pd.factorize(drugs)[0]; nd=dc.max()+1; dm=lambda v:(np.bincount(dc,v,nd)/np.bincount(dc,minlength=nd)).mean()
    T=pd.DataFrame({a:{m:dm((P[m]*unit(Y)).sum(1)) for m in models} for a,Y in arms.items()})
    rng=np.random.default_rng(20261216); BI=rng.integers(0,nd,(2000,nd)); per={a:np.stack([np.bincount(dc,(P[m]*unit(Y)).sum(1),nd)/np.bincount(dc,minlength=nd) for m in models]) for a,Y in arms.items()}
    CI={}
    for a,S in per.items():
        bt=S[:,BI].mean(2)
        for i,m in enumerate(models): CI[(a,m)]=(np.percentile(bt[i],2.5),np.percentile(bt[i],97.5))
        if "MultiDCP" in models:
            im=models.index("MultiDCP"); L=S[im]-np.delete(S,im,0); lb=L[:,BI].mean(2); CI[(a,"MultiDCP_ahead")]=int((np.percentile(lb,2.5,1)>0).sum()); CI[(a,"MultiDCP_behind")]=int((np.percentile(lb,97.5,1)<0).sum())
        else:
            L=S[0]-S[1]; lb=L[BI].mean(1); CI[(a,"lead")]=(L.mean(),np.percentile(lb,2.5),np.percentile(lb,97.5))
    summarize.CI=CI
    cs={nm:np.sum(unit(s)*Rr,1) for nm,s,Rr in [("MODZ",sb,R["MODZ"]),("CD",sd,R["CD"])]}
    for nm,v in cs.items(): g=np.bincount(dc,v,nd)/np.bincount(dc,minlength=nd); CI[("share",nm)]=(g.mean(),np.percentile(g[BI].mean(1),2.5),np.percentile(g[BI].mean(1),97.5))
    share=pd.Series({nm:np.mean(np.sum(unit(s)*Rr,1)) for nm,s,Rr in [("MODZ",sb,R["MODZ"]),("CD",sd,R["CD"])]})
    return T,share
# seven models
ids=pd.read_csv(O/"ids_MultiDCP.csv"); MODELS=sorted(["CIGER","DeepCE","MultiDCP","PRnet","PertDiT","TranSiGen","XPert"])
P={m:unit(np.load(O/f"pred_{m}.npy").astype(float)) for m in MODELS}
keep=np.isin(ids.row.values,good)&(ids.cell.map(ids.cell.value_counts()).values>=20); ids=ids[keep].reset_index(drop=True); P={m:v[keep] for m,v in P.items()}
T,share=summarize(P,refs(ids.row.values),ids.cell.values,ids.drug.values,MODELS)
print("seven models: records",len(ids),"cells",ids.cell.nunique()); print("mean cos(reference, shared response of other drugs):",share.round(3).to_dict())
print(T.round(4).to_string()); print((-T).rank().astype(int).loc["MultiDCP"].to_string())
C7=summarize.CI; [print(k,np.round(v,4) if not isinstance(v,int) else v) for k,v in C7.items() if k[1] in ("MultiDCP_ahead","MultiDCP_behind") or k[0]=="share"]
T.round(6).to_csv(O/"S51b_shared_response_seven_scores.csv",lineterminator="\r\n")
pd.DataFrame([dict(arm=a,MultiDCP_rank=int((-T[a]).rank()["MultiDCP"]),MultiDCP_score=T.loc["MultiDCP",a],pairs_MultiDCP_ahead_CI=C7[(a,"MultiDCP_ahead")],pairs_MultiDCP_behind_CI=C7[(a,"MultiDCP_behind")]) for a in T.columns]).round(6).to_csv(O/"S51c_shared_response_multidcp_rank.csv",index=False,lineterminator="\r\n")
# G2CP versions
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"]); rows=np.array(sorted(good))
sel=idx.set_index("row").loc[rows]; c=sel.cell.map(sel.cell.value_counts()).values>=20; rows=rows[c]; sel=sel[c]
G={"beta-adapted":unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_beta_trained_11275x978.npy").astype(float))[rows],"dcic-adapted":unit(np.load(S/"frozen_prediction_matrices/frozen_pred_matrix_dcic_trained_11275x978.npy").astype(float))[rows]}
T2,share2=summarize(G,refs(rows),sel.cell.values,sel.drug.values,list(G))
print("G2CP: pairs",len(rows),"cells",sel.cell.nunique()); print("shared cos:",share2.round(3).to_dict()); L=(T2.loc["beta-adapted"]-T2.loc["dcic-adapted"]).rename("lead beta-adapted minus dcic-adapted"); print(L.round(4).to_string())
C2=summarize.CI; [print(k,np.round(v,4)) for k,v in C2.items() if k[1]=="lead" or k[0]=="share"]
pd.DataFrame([dict(arm=a,lead=C2[(a,"lead")][0],lo95=C2[(a,"lead")][1],hi95=C2[(a,"lead")][2]) for a in T2.columns]).round(6).to_csv(O/"S51d_shared_response_g2cp_lead.csv",index=False,lineterminator="\r\n")
pd.DataFrame([dict(record_set=s,reference=nm,mean_cos_with_shared=v[0],lo95=v[1],hi95=v[2]) for s,C in [("seven_model_records",C7),("g2cp_pairs",C2)] for nm in ("MODZ","CD") for v in [C[("share",nm)]]]).round(6).to_csv(O/"S51_shared_response_fraction.csv",index=False,lineterminator="\r\n")


