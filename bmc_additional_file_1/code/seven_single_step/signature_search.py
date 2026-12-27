"""Decision consequence: does the benchmark ranking (drug-mean Pearson against MODZ or CD) pick the model that works
for the downstream task the models were published for, signature search? Downstream task: within each cell line
(>=20 records), rank the true drug among all evaluated drugs by cosine between the prediction and each library profile
(MODZ library = CLUE-style, CD library = SigCom LINCS-style). Benchmark rankings: MODZ, CD and MODZ without the response shared by the other drugs of the cell line (leave-one-out mean, as in shared_response.py); metric = fraction with true drug in the top 5%.
Drug bootstrap (2,000, seed 20261216) for: Spearman between benchmark ranking and task ranking; task difference
between the benchmark's first choice and the best task model; P(benchmark first choice is task-worst)."""
import os, numpy as np,pandas as pd
from pathlib import Path
spearman=lambda a,b:np.corrcoef(pd.Series(a).rank().values,pd.Series(b).rank().values)[0,1]
O=Path(os.environ.get("SEVEN_SS_OUT","seven_single_step_out")); O.mkdir(exist_ok=True); SS=Path(os.environ["SINGLE_STEP_OUT"])
MODELS=sorted(["CIGER","DeepCE","MultiDCP","PRnet","PertDiT","TranSiGen","XPert"])
ids=pd.read_csv(O/"ids_MultiDCP.csv"); unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
P={m:unit(np.load(O/f"pred_{m}.npy").astype(float)) for m in MODELS}
M=pd.read_csv(SS/"eval_signatures.csv"); ok=M.groupby("row").dcic_readable.all(); keep=np.isin(ids.row.values,ok[ok].index.values)
rows=ids.row.values[keep]; ids=ids[keep].reset_index(drop=True); P={k:v[keep] for k,v in P.items()}
k=M.row.isin(rows).values; pos=pd.Series(np.arange(len(rows)),index=rows)[M[k].row.values].values
def pm(X): acc=np.zeros((len(rows),978)); np.add.at(acc,pos,X); return unit(acc)
REF={"MODZ":pm(np.load(SS/"sig_beta2020_modz_978.npy")[k].astype(float)),"CD":pm(np.load(SS/"sig_dcic2021_cd_978.npy")[k].astype(float))}
vc=ids.cell.map(ids.cell.value_counts()).values>=20; ids=ids[vc].reset_index(drop=True); P={a:b[vc] for a,b in P.items()}; REF={a:b[vc] for a,b in REF.items()}
cells=ids.cell.values; dc=pd.factorize(ids.drug)[0]; nd=dc.max()+1
def loo(R):
    s=np.empty_like(R)
    for c in np.unique(cells): ix=np.where(cells==c)[0]; s[ix]=(R[ix].sum(0)-R[ix])/(len(ix)-1)
    return s
BENCH=dict(REF); BENCH["MODZ without shared"]=unit(REF["MODZ"]-loo(REF["MODZ"]))
corr={r:np.array([(P[m]*R).sum(1) for m in MODELS]) for r,R in BENCH.items()}            # models x records
hit={}
records=[]
for r,R in REF.items():
    H=np.zeros((len(MODELS),len(ids)))
    for c in np.unique(cells):
        ix=np.where(cells==c)[0]
        for j,m in enumerate(MODELS):
            S=P[m][ix]@R[ix].T; rk=(S>np.diag(S)[:,None]).sum(1); H[j,ix]=(rk/(len(ix)-1))<=0.05
            tied=(S==np.diag(S)[:,None]).sum(1)-1
            records.append(ids.loc[ix,['fold','sample_id','cell','drug']].assign(model=m,library=r,candidates=len(ix),rank=rk+1,tied_others=tied,hit_top5pct=H[j,ix].astype(int)))
    hit[r]=H
pd.concat(records,ignore_index=True).to_csv(O/'S52_retrieval_records.csv',index=False)
dmean=lambda X,w:(np.stack([np.bincount(dc,x,nd) for x in X])/np.bincount(dc,minlength=nd))@w/w.sum()
rng=np.random.default_rng(20261216); W=[np.ones(nd)]+[np.bincount(rng.integers(0,nd,nd),minlength=nd).astype(float) for _ in range(2000)]
rows_out=[]
for bench in ["MODZ","CD","MODZ without shared"]:
    for lib in ["MODZ","CD"]:
        sp=[];gap=[];worst=[];firsts=[]
        for w in W:
            b=dmean(corr[bench],w); t=dmean(hit[lib],w); f=int(np.argmax(b))
            sp.append(spearman(b,t)); gap.append(t.max()-t[f]); worst.append(t[f]==t.min()); firsts.append(MODELS[f])
        sp,gap=np.array(sp),np.array(gap)
        rows_out.append(dict(benchmark_reference=bench,search_library=lib,benchmark_first_choice=firsts[0],task_best=MODELS[int(np.argmax(dmean(hit[lib],W[0])))],
            spearman=sp[0],spearman_lo95=np.percentile(sp[1:],2.5),spearman_hi95=np.percentile(sp[1:],97.5),
            task_loss_of_first_choice=gap[0],loss_lo95=np.percentile(gap[1:],2.5),loss_hi95=np.percentile(gap[1:],97.5),
            p_first_choice_is_task_worst=np.mean(worst[1:])))
R=pd.DataFrame(rows_out); pd.set_option("display.width",250); print(R.round(4).to_string(index=False))
T=pd.DataFrame({f"corr_{r}":dmean(corr[r],W[0]) for r in BENCH}|{f"top5_{r}":dmean(hit[r],W[0]) for r in REF},index=MODELS); print(T.round(4).to_string())
print("records",len(ids),"cells",len(np.unique(cells)),"drugs",nd)
R.round(6).to_csv(O/"S52_signature_search_choice.csv",index=False,lineterminator="\r\n"); T.round(6).to_csv(O/"S52b_signature_search_models.csv",lineterminator="\r\n")



