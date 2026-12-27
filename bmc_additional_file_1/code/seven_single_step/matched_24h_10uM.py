"""Seven published predictors, fixed archived predictions, single-step references.
Simultaneous 95% intervals as in S34 (paired drug resampling, 20,000 draws, max-|t| over all 21 pairs x references in a draw)."""
import os
import numpy as np, pandas as pd, itertools
from pathlib import Path
O=Path(os.environ.get("SEVEN_SS_OUT","seven_single_step_out")); O.mkdir(exist_ok=True); SS=Path(os.environ["SINGLE_STEP_OUT"]); S=Path(os.environ["REPO_SOURCE_DATA"])
MODELS=sorted(["CIGER","DeepCE","MultiDCP","PRnet","PertDiT","TranSiGen","XPert"])
ids=pd.read_csv(O/"ids_MultiDCP.csv"); rows=ids.row.values
unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
P={m:unit(np.load(O/f"pred_{m}.npy").astype(float)) for m in MODELS}
M=pd.read_csv(SS/"eval_signatures.csv"); ok=M.groupby("row").dcic_readable.all(); good=ok[ok].index.values
keep=np.isin(rows,good); rows=rows[keep]; ids=ids[keep].reset_index(drop=True); P={m:v[keep] for m,v in P.items()}
k=M.row.isin(rows).values; Ms=M[k]; pos=pd.Series(np.arange(len(rows)),index=rows)[Ms.row.values].values
Xb=np.load(SS/"sig_beta2020_modz_978.npy")[k].astype(float); Xd=np.load(SS/"sig_dcic2021_cd_978.npy")[k].astype(float)
def pm(X): acc=np.zeros((len(rows),978)); np.add.at(acc,pos,X); return acc
mt=((Ms.pert_time.astype(float)==24)&(np.isclose(Ms.pert_dose.astype(float),10))).values
def pmm(X,msk):
    acc=np.zeros((len(rows),978)); np.add.at(acc,pos[msk],X[msk]); return acc
cov=np.bincount(pos[mt],minlength=len(rows))
print("records",len(rows),"with >=1 24h/10uM signature",(cov>0).sum(),"matched signatures",int(mt.sum()))
REF={"MODZ_all":pm(Xb),"CD_all":pm(Xd),"MODZ_24h10uM":pmm(Xb,mt),"CD_24h10uM":pmm(Xd,mt)}
names=list(REF); df=pd.DataFrame({"drug":ids.drug})
for a,Y in REF.items():
    U=unit(Y)
    for m in MODELS: df[f"{m}|{a}"]=(P[m]*U).sum(1)
detail=ids[['fold','sample_id','cell','drug']].assign(n_all=np.bincount(pos,minlength=len(rows)),n_matched=cov)
scores=[detail.assign(model=model,**{ref:df[f'{model}|{ref}'] for ref in names}) for model in MODELS]
pd.concat(scores,ignore_index=True).to_csv(O/'S55_record_scores.csv',index=False)
v=df.groupby("drug").mean(); nd=len(v)
x=np.stack([v[[f"{m}|{a}" for m in MODELS]].to_numpy() for a in names],axis=-1)
mu=x.mean(0); B=20000; rng=np.random.default_rng(np.random.SeedSequence([20261217,55]))
boot=np.vstack([x.reshape(nd,-1)[rng.integers(0,nd,(250,nd))].mean(1) for _ in range(B//250)]).reshape(B,len(MODELS),len(names))
i,j=np.array(list(itertools.combinations(range(len(MODELS)),2))).T
diff=mu[i]-mu[j]; draw=boot[:,i,:]-boot[:,j,:]; se=draw.std(0,ddof=1)
crit=np.quantile(np.max(np.abs((draw-diff)/se),axis=(1,2)),0.95); lo,hi=diff-crit*se,diff+crit*se
sg=lambda k:np.where(lo[:,k]>0,1,np.where(hi[:,k]<0,-1,0))
rank=pd.DataFrame((-mu).argsort(0).argsort(0)+1,index=MODELS,columns=names); means=pd.DataFrame(mu,index=MODELS,columns=names)
print("critical %.4f over %d contrasts, drugs %d"%(crit,diff.size,nd)); print(means.round(4).to_string()); print(rank.to_string())
out=[]
for a,b in [("MODZ_all","CD_all"),("MODZ_24h10uM","CD_24h10uM")]:
    sa,sb=sg(names.index(a)),sg(names.index(b)); op=(sa!=0)&(sb!=0)&(sa!=sb); sm=(sa!=0)&(sb!=0)&(sa==sb)
    pr=[f"{MODELS[x]}-{MODELS[y]}" for x,y,k in zip(i,j,op) if k]
    print(a,"vs",b,"opposite",op.sum(),"same",sm.sum(),"includes_zero",21-op.sum()-sm.sum(),pr)
    out.append(dict(comparison=f"{a} vs {b}",records=len(rows),drugs=nd,critical=round(float(crit),4),opposite=int(op.sum()),same=int(sm.sum()),includes_zero=int(21-op.sum()-sm.sum()),opposite_pairs=";".join(pr),MultiDCP_rank_MODZ=int(rank.loc["MultiDCP",a]),MultiDCP_rank_CD=int(rank.loc["MultiDCP",b])))
pr=pd.DataFrame({"model_A":np.array(MODELS)[i],"model_B":np.array(MODELS)[j]})
for k,a in enumerate(names): pr[a+"_A_minus_B"]=diff[:,k]; pr[a+"_lo95"]=lo[:,k]; pr[a+"_hi95"]=hi[:,k]
m=means.add_suffix("_mean").join(rank.add_suffix("_rank")); m.index.name="model"
# Export one rectangular CSV. Each part has its own fields, as in S54.
tables = [pd.DataFrame(out), m.round(6).reset_index(), pr.round(6)]
combined = pd.concat([t.astype(str).assign(part=k) for t,k in zip(tables,("summary","ranks","contrasts"))],ignore_index=True)
combined = combined[["part"]+[c for c in combined if c!="part"]]
combined.to_csv(O/"S55_matched_24h_10uM.csv",index=False,lineterminator="\n")
