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
def fam(sel):
    c=np.quantile(np.max(np.abs((draw-diff)/se)[:,:,sel],axis=(1,2)),0.95); return c,diff-c*se,diff+c*se
def sg(lo,hi,k): return np.where(lo[:,k]>0,1,np.where(hi[:,k]<0,-1,0))
def classes(lo,hi,a,b):
    sa,sb=sg(lo,hi,names.index(a)),sg(lo,hi,names.index(b))
    return np.where((sa!=0)&(sb!=0)&(sa!=sb),"opposite",np.where((sa!=0)&(sb!=0),"same","includes_zero"))
F5=[names.index(a) for a in ["beta2020","rebuilt_MODZ","GSE92742_MODZ","rebuilt_CD_only_change","dcic2021"]]
F2=[names.index(a) for a in ["rebuilt_MODZ","rebuilt_CD_only_change"]]
rows_out=[]
for tag,sel,pairs in [("105_contrasts_5_refs",F5,[("beta2020","rebuilt_CD_only_change"),("rebuilt_MODZ","rebuilt_CD_only_change"),("beta2020","dcic2021"),("beta2020","GSE92742_MODZ")]),("42_contrasts_rebuilt_MODZ_vs_CD",F2,[("rebuilt_MODZ","rebuilt_CD_only_change")])]:
    c,lo,hi=fam(sel)
    for a,b in pairs:
        cl=classes(lo,hi,a,b); op=[f"{MODELS[x]}-{MODELS[y]}" for x,y,k in zip(i,j,cl) if k=="opposite"]
        r=dict(family=tag,critical=round(float(c),4),comparison=f"{a} vs {b}",opposite=int((cl=="opposite").sum()),same=int((cl=="same").sum()),includes_zero=int((cl=="includes_zero").sum()),opposite_pairs=";".join(op))
        rows_out.append(r); print(r)
pd.DataFrame(rows_out).to_csv(O/"S48c_simultaneous_family_check.csv",index=False,lineterminator="\r\n")
