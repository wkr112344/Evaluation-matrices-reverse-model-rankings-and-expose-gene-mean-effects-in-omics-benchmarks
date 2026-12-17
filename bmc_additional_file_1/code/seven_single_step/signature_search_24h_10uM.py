"""Table S52c: signature search with libraries rebuilt from signatures at 24 h and 10 uM only.
Same 3,462 records and 12 cell lines as S52. Each library profile and each benchmark reference uses only the matched
signatures of that record; records without a matched signature drop out of that arm. The all-signature arm reproduces
S52b. Drug bootstrap (2,000, seed 20261216) for score-retrieval Spearman and the hit-rate gap of the first choice.
Run after extract.py; needs SINGLE_STEP_OUT."""
import os, numpy as np, pandas as pd
from pathlib import Path
spearman=lambda a,b:np.corrcoef(pd.Series(a).rank().values,pd.Series(b).rank().values)[0,1]
O=Path(os.environ.get("SEVEN_SS_OUT","seven_single_step_out")); SS=Path(os.environ["SINGLE_STEP_OUT"])
MODELS=sorted(["CIGER","DeepCE","MultiDCP","PRnet","PertDiT","TranSiGen","XPert"])
unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
ids=pd.read_csv(O/"ids_MultiDCP.csv"); P={m:unit(np.load(O/f"pred_{m}.npy").astype(float)) for m in MODELS}
M=pd.read_csv(SS/"eval_signatures.csv"); ok=M.groupby("row").dcic_readable.all(); keep=np.isin(ids.row.values,ok[ok].index.values)
rows=ids.row.values[keep]; ids=ids[keep].reset_index(drop=True); P={k:v[keep] for k,v in P.items()}
k=M.row.isin(rows).values; Ms=M[k]; pos=pd.Series(np.arange(len(rows)),index=rows)[Ms.row.values].values
Xb=np.load(SS/"sig_beta2020_modz_978.npy")[k].astype(float); Xd=np.load(SS/"sig_dcic2021_cd_978.npy")[k].astype(float)
mt=((Ms.pert_time.astype(float)==24)&np.isclose(Ms.pert_dose.astype(float),10)).values
def pm(X,msk):
    acc=np.zeros((len(rows),978)); np.add.at(acc,pos[msk],X[msk]); return acc
vc=ids.cell.map(ids.cell.value_counts()).values>=20
ids=ids[vc].reset_index(drop=True); P={a:b[vc] for a,b in P.items()}
cov=np.bincount(pos[mt],minlength=len(rows))[vc]>0
assert len(ids)==3462 and ids.cell.nunique()==12
S52B=next((Path(__file__).resolve().parents[2]/"csv").glob("* - S52b_*.csv"))
out=[];models_out=[]
for arm,msk in [("all signatures",np.ones(len(Ms),bool)),("24 h and 10 uM only",mt)]:
    sel=np.ones(len(ids),bool) if arm=="all signatures" else cov
    d=ids[sel].reset_index(drop=True); cells=d.cell.values; dc=pd.factorize(d.drug)[0]; nd=dc.max()+1
    Pm={a:b[sel] for a,b in P.items()}
    REF={"MODZ":unit(pm(Xb,msk)[vc][sel]),"CD":unit(pm(Xd,msk)[vc][sel])}
    def loo(R):
        s=np.empty_like(R)
        for c in np.unique(cells): ix=np.where(cells==c)[0]; s[ix]=(R[ix].sum(0)-R[ix])/(len(ix)-1)
        return s
    BENCH=dict(REF); BENCH["MODZ without shared"]=unit(REF["MODZ"]-loo(REF["MODZ"]))
    corr={r:np.array([(Pm[m]*R).sum(1) for m in MODELS]) for r,R in BENCH.items()}
    hit={}
    for r,R in REF.items():
        H=np.zeros((len(MODELS),len(d)))
        for c in np.unique(cells):
            ix=np.where(cells==c)[0]
            for j,m in enumerate(MODELS):
                S=Pm[m][ix]@R[ix].T; rk=(S>np.diag(S)[:,None]).sum(1); H[j,ix]=(rk/(len(ix)-1))<=0.05
        hit[r]=H
    dmean=lambda X,w:(np.stack([np.bincount(dc,x,nd) for x in X])/np.bincount(dc,minlength=nd))@w/w.sum()
    rng=np.random.default_rng(20261216); W=[np.ones(nd)]+[np.bincount(rng.integers(0,nd,nd),minlength=nd).astype(float) for _ in range(2000)]
    T=pd.DataFrame({f"corr_{r}":dmean(corr[r],W[0]) for r in BENCH}|{f"top5_{r}":dmean(hit[r],W[0]) for r in REF},index=MODELS)
    if arm=="all signatures":
        ref=pd.read_csv(S52B,index_col=0).loc[MODELS]
        np.testing.assert_allclose(T[ref.columns].to_numpy(),ref.to_numpy(),atol=1e-6)
    models_out.append(T.assign(arm=arm,records=len(d),drugs=nd,cells=len(np.unique(cells))))
    for bench in BENCH:
        for lib in REF:
            sp=[];gap=[]
            for w in W:
                b=dmean(corr[bench],w); t=dmean(hit[lib],w); f=int(np.argmax(b)); sp.append(spearman(b,t)); gap.append(t.max()-t[f])
            sp,gap=np.array(sp),np.array(gap); t0=dmean(hit[lib],W[0])
            out.append(dict(arm=arm,records=len(d),drugs=nd,benchmark_reference=bench,search_library=lib,
                benchmark_first_choice=MODELS[int(np.argmax(dmean(corr[bench],W[0])))],task_best=MODELS[int(np.argmax(t0))],
                spearman=sp[0],spearman_lo95=np.percentile(sp[1:],2.5),spearman_hi95=np.percentile(sp[1:],97.5),
                task_loss_of_first_choice=gap[0],loss_lo95=np.percentile(gap[1:],2.5),loss_hi95=np.percentile(gap[1:],97.5)))
R=pd.DataFrame(out); T=pd.concat(models_out).rename_axis("model").reset_index()
pd.set_option("display.width",250); print(R.round(4).to_string(index=False)); print(T.round(4).to_string(index=False))
pd.concat([R.assign(part="choice"),T.assign(part="models")])[["part"]+[c for c in pd.concat([R,T]).columns if c!="part"]].round(6).to_csv(O/"S52c_signature_search_24h_10uM.csv",index=False,lineterminator="\r\n")
