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
REF={"beta2020":np.load(S/"lincs_reference_matrices/Y_beta2020_11275x978.npy").astype(float)[rows],
     "rebuilt_MODZ":pm(Xb),"GSE92742_MODZ":np.load(SS/"Y_gse92742_11275x978.npy").astype(float)[rows],
     "rebuilt_CD_only_change":pm(Xd),"dcic2021":np.load(S/"lincs_reference_matrices/Y_dcic2021_11275x978.npy").astype(float)[rows]}
for t in (0.25,0.5,0.75): REF[f"mixture_t{t}"]=pm((1-t)*unit(Xb)+t*unit(Xd))
names=list(REF)
df=pd.DataFrame({"drug":ids.drug})
for a,Y in REF.items():
    U=unit(Y)
    for m in MODELS: df[f"{m}|{a}"]=(P[m]*U).sum(1)
v=df.groupby("drug").mean(); nd=len(v)
x=np.stack([v[[f"{m}|{a}" for m in MODELS]].to_numpy() for a in names],axis=-1)   # drugs x models x refs
mu=x.mean(0); B=20000; rng=np.random.default_rng(np.random.SeedSequence([20261214,48]))
boot=np.vstack([x.reshape(nd,-1)[rng.integers(0,nd,(250,nd))].mean(1) for _ in range(B//250)]).reshape(B,len(MODELS),len(names))
i,j=np.array(list(itertools.combinations(range(len(MODELS)),2))).T
diff=mu[i]-mu[j]; draw=boot[:,i,:]-boot[:,j,:]; se=draw.std(0,ddof=1)
main=[names.index(a) for a in ["beta2020","GSE92742_MODZ","rebuilt_CD_only_change","dcic2021"]]
crit=np.quantile(np.max(np.abs((draw-diff)/se)[:,:,main],axis=(1,2)),0.95)
lo,hi=diff-crit*se,diff+crit*se
rank=pd.DataFrame((-mu).argsort(0).argsort(0)+1,index=MODELS,columns=names); means=pd.DataFrame(mu,index=MODELS,columns=names)
out=pd.DataFrame({"model_A":np.array(MODELS)[i],"model_B":np.array(MODELS)[j]})
for kk,a in enumerate(names):
    out[a+"_A_minus_B"]=diff[:,kk]; out[a+"_lo95"]=lo[:,kk]; out[a+"_hi95"]=hi[:,kk]
    out[a+"_sign"]=np.where(lo[:,kk]>0,1,np.where(hi[:,kk]<0,-1,0))
def cls(a,b):
    sa,sb=out[a+"_sign"],out[b+"_sign"]; return np.where((sa!=0)&(sb!=0)&(sa!=sb),"opposite_directions",np.where((sa!=0)&(sb!=0),"same_direction","at_least_one_interval_includes_zero"))
for a in ["GSE92742_MODZ","rebuilt_CD_only_change","dcic2021"]: out["class_beta2020_vs_"+a]=cls("beta2020",a)
print("pairs",len(rows),"drugs",nd,"critical %.4f"%crit)
print(means[["beta2020","rebuilt_MODZ","GSE92742_MODZ","mixture_t0.25","mixture_t0.5","mixture_t0.75","rebuilt_CD_only_change","dcic2021"]].round(4).to_string())
print(rank[["beta2020","rebuilt_MODZ","GSE92742_MODZ","mixture_t0.25","mixture_t0.5","mixture_t0.75","rebuilt_CD_only_change","dcic2021"]].to_string())
for c in [c for c in out if c.startswith("class_")]: print(c,out[c].value_counts().to_dict())
op=out[out["class_beta2020_vs_rebuilt_CD_only_change"]=="opposite_directions"]; print(op[["model_A","model_B","beta2020_A_minus_B","rebuilt_CD_only_change_A_minus_B"]].round(4).to_string())
print("same pairs as dcic2021 opposite:",set(map(tuple,op[["model_A","model_B"]].values))==set(map(tuple,out[out.class_beta2020_vs_dcic2021=="opposite_directions"][["model_A","model_B"]].values)))
print("classes CD==dcic2021:",(out.class_beta2020_vs_rebuilt_CD_only_change==out.class_beta2020_vs_dcic2021).all(),"| GSE92742 signs==beta2020:",(out.GSE92742_MODZ_sign==out.beta2020_sign).all())
print("max|CD-dcic2021| drug-mean score: %.2e"%np.abs(means.rebuilt_CD_only_change-means.dcic2021).max())
out.round(6).to_csv(O/"S48_seven_model_single_step_pairs.csv",index=False,lineterminator="\r\n")
m=means.add_suffix("_mean").join(rank.add_suffix("_rank")); m.index.name="model"; m.round(6).to_csv(O/"S48b_seven_model_single_step_ranks.csv",lineterminator="\r\n")
