"""Third reference: GEO GSE92742 level-5 MODZ (2017 pipeline) for the 11,275 evaluation pairs. Pair mean over matching signatures."""
import os
import gzip, json, time, numpy as np, pandas as pd, h5py
from pathlib import Path
O=Path(os.environ.get("SINGLE_STEP_OUT","single_step_out")); O.mkdir(exist_ok=True); S=Path(os.environ["REPO_SOURCE_DATA"])
G=Path(os.environ["GSE92742_GCTX"])
SI=Path(os.environ["GSE92742_SIGINFO"])
t0=time.time(); log=lambda m:print("[%4.0fs] %s"%(time.time()-t0,m),flush=True)
dec=lambda a:np.array([x.decode() for x in a],dtype=object)
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"])
si=pd.read_csv(SI,sep="\t",dtype=str); si=si[si.pert_type=="trt_cp"]
lm=json.load(open(S/"lincs_index/93_gene_map_12328_to_978.json",encoding="utf-8"))["landmark_symbols"]
gi=pd.read_csv(S/"lincs_index/geneinfo_beta.txt",sep="\t"); e2s=dict(zip(gi.gene_id.astype(str),gi.gene_symbol))
f=h5py.File(G,"r"); ds=f["/0/DATA/0/matrix"]; log("shape %s chunks %s"%(ds.shape,ds.chunks))
cid=pd.DataFrame({"sig_id":dec(f["/0/META/COL/id"][:])}); cid["grow"]=np.arange(len(cid))
pos={e2s.get(e):i for i,e in enumerate(dec(f["/0/META/ROW/id"][:]))}; col=np.array([pos[g] for g in lm])
A={"AG062632":"AG06263_2","AG06840A":"AG06840_A","AG078N11":"AG078N1_1","H1563":"NCIH1563","H1781":"NCIH1781","H2110":"NCIH2110","ND347327":"ND34732_7","U266":"U266B1"}
rev={v:k for k,v in A.items()}; si["cell"]=si.cell_id.map(lambda c:rev.get(c,c))
M=si.rename(columns={"pert_id":"drug"}).merge(idx,on=["cell","drug"]).merge(cid,on="sig_id")
log("GSE92742 sigs on eval pairs %d, pairs %d"%(len(M),M.row.nunique()))
X=np.empty((len(M),978),np.float32); gr=M.grow.values; o=np.argsort(gr)
for k in range(0,len(o),2000):
    j=o[k:k+2000]
    try: X[j]=ds[gr[j],:][:,col]
    except OSError:
        for jj in j:
            try: X[jj]=ds[gr[jj],:][col]
            except OSError: X[jj]=np.nan
log("read; unreadable sigs %d"%np.isnan(X).any(1).sum())
ok=~np.isnan(X).any(1); acc=np.zeros((11275,978)); np.add.at(acc,M.row.values[ok],X[ok]); n=np.bincount(M.row.values[ok],minlength=11275)
Y=np.where(n[:,None]>0,acc/np.maximum(n,1)[:,None],np.nan).astype(np.float32); np.save(O/"Y_gse92742_11275x978.npy",Y)
M[["sig_id","row","cell","drug","pert_dose","pert_time"]].assign(readable=ok).to_csv(O/"gse92742_signatures.csv",index=False)
Yb=np.load(S/"lincs_reference_matrices/Y_beta2020_11275x978.npy"); m=n>0
c=lambda a,b:((a-a.mean(1,keepdims=True))*(b-b.mean(1,keepdims=True))).sum(1)/np.sqrt(((a-a.mean(1,keepdims=True))**2).sum(1)*((b-b.mean(1,keepdims=True))**2).sum(1))
log("pairs covered %d; row r(GSE92742, beta2020) median %.3f q10 %.3f"%(m.sum(),np.median(c(Y[m],Yb[m])),np.quantile(c(Y[m],Yb[m]),.1)))
