"""Extract Full-condition test predictions of the seven published models from benchmark_predictions.zip for the
11,275 frozen evaluation pairs; verify against S31 (record Pearson vs beta2020/dcic2021)."""
import os
import zipfile,io,numpy as np,pandas as pd
from pathlib import Path
O=Path(os.environ.get("SEVEN_SS_OUT","seven_single_step_out")); O.mkdir(exist_ok=True); S=Path(os.environ["REPO_SOURCE_DATA"]); S1=Path(__file__).resolve().parents[2]/"csv"
z=zipfile.ZipFile(os.environ["BENCH_PRED_ZIP"])
a=pd.read_csv(io.BytesIO(z.read('benchmark_predictions/asset_index.csv')))
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"])
Yb=np.load(S/"lincs_reference_matrices/Y_beta2020_11275x978.npy").astype(float); Yd=np.load(S/"lincs_reference_matrices/Y_dcic2021_11275x978.npy").astype(float)
pr=lambda x,y:((x-x.mean(1,keepdims=True))*(y-y.mean(1,keepdims=True))).sum(1)/np.sqrt(((x-x.mean(1,keepdims=True))**2).sum(1)*((y-y.mean(1,keepdims=True))**2).sum(1))
s31=pd.read_csv(next(S1.glob("* - S31_*.csv")))
run_index=pd.read_csv(io.BytesIO(z.read('benchmark_predictions/run_index.csv')))
primary=run_index.cohorts.fillna('').str.split('|').apply(lambda groups:'primary' in groups)
selected=run_index[primary & (run_index.condition=='Full') & (run_index.split_seed==131419) & run_index.model.isin(s31.model.unique())]
assert len(selected)==35 and selected.groupby(['model','fold']).size().eq(1).all()
runs=sorted(selected.run_id)
ld=lambda run,role:z.read(a[(a.run_id==run)&(a.role==role)].path.iloc[0])
out={}
for run in runs:
    m=run.split("_")[0]; fo=int(run[-1]); seed=run.split("_")[3]
    ids=pd.read_csv(io.BytesIO(ld(run,"test_identities"))); P=np.load(io.BytesIO(ld(run,"predictions")))
    assert len(ids)==len(P)
    ids["i"]=np.arange(len(ids)); ids[["cell","drug"]]=ids.sample_id.str.split(":",expand=True)[[0,1]]
    t=ids.merge(idx,on=["cell","drug"])
    rec=pd.DataFrame({"model":m,"seed":seed,"fold":fo,"sample_id":t.sample_id,"cell":t.cell,"drug":t.drug,"row":t.row,"b":pr(P[t.i].astype(float),Yb[t.row]),"d":pr(P[t.i].astype(float),Yd[t.row])})
    c=rec.merge(s31,on=["model","fold","sample_id","cell","drug"])
    err=max(np.abs(c.b-c.pearson_beta2020).max(),np.abs(c.d-c.pearson_dcic2021).max()) if len(c) else np.nan
    print(run,len(ids),"frozen",len(t),"S31",len(c),"maxerr %.1e"%err,flush=True)
    out.setdefault((m,"" if m=="TranSiGen" else seed),[]).append((rec,P[t.i].astype(np.float32),len(c),err))
keep=[]
for (m,seed),L in out.items():
    n=sum(x[2] for x in L); err=np.nanmax([x[3] for x in L])
    assert n==3603 and err<1e-6, (m,seed,n,err)
    R=pd.concat([x[0] for x in L]); P=np.concatenate([x[1] for x in L])
    assert R.row.is_unique, (m,"dup rows")
    o=np.argsort(R.row.values); R=R.iloc[o]; P=P[o]
    np.save(O/f"pred_{m}.npy",P); R[["model","seed","fold","sample_id","cell","drug","row"]].to_csv(O/f"ids_{m}.csv",index=False); keep.append((m,seed,len(R),n,err))
print(pd.DataFrame(keep,columns=["model","seed","n_frozen","n_S31_matched","max_abs_err"]).to_string())

