"""Extract signature-level 978-landmark vectors for the 11,275 evaluation pairs from the two raw products.
beta2020: level5_beta_trt_cp (MODZ, Entrez rows); dcic2021: cp_coeff_mat (CD coefficients, symbol rows).
Checks that pair means reproduce the frozen Y_beta2020 / Y_dcic2021 matrices."""
import os
import json, time, numpy as np, pandas as pd, h5py
from pathlib import Path
E=Path(os.environ["LINCS_RAW"]); S=Path(os.environ["REPO_SOURCE_DATA"]); O=Path(os.environ.get("SINGLE_STEP_OUT","single_step_out")); O.mkdir(exist_ok=True)
SIGINFO=os.environ["LINCS_SIGINFO"]
t0=time.time(); log=lambda m:print("[%5.0fs] %s"%(time.time()-t0,m),flush=True)
dec=lambda a:np.array([x.decode() for x in a],dtype=object)
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"])
lm=json.load(open(S/"lincs_index/93_gene_map_12328_to_978.json",encoding="utf-8"))["landmark_symbols"]
A={"AG062632":"AG06263_2","AG06840A":"AG06840_A","AG078N11":"AG078N1_1","H1563":"NCIH1563","H1781":"NCIH1781","H2110":"NCIH2110","ND347327":"ND34732_7","U266":"U266B1"}
rev={v:k for k,v in A.items()}
fd=h5py.File(E/"cp_coeff_mat.gctx","r"); col=fd["/0/META/COL"]
D=pd.DataFrame({"sig":dec(col["id"][:]),"cell":[rev.get(c,c) for c in dec(col["cell_line"][:])],"drug":dec(col["pert_id"][:])}); D["drow"]=np.arange(len(D))
cells=set(idx.cell)
s=pd.read_csv(SIGINFO,sep="\t",usecols=["sig_id","pert_id","pert_type","cell_iname","cell_mfc_name","pert_dose","pert_time","nsample"],dtype=str)
s=s[s.pert_type=="trt_cp"].copy(); s["cell"]=np.where(s.cell_mfc_name.isin(cells),s.cell_mfc_name,s.cell_iname)
fb=h5py.File(E/os.environ.get("LINCS_BETA_GCTX","level5_beta_trt_cp_n720216x12328.gctx"),"r")
B=pd.DataFrame({"sig":dec(fb["/0/META/COL/id"][:])}); B["brow"]=np.arange(len(B))
M=s.rename(columns={"sig_id":"sig","pert_id":"drug"}).merge(idx,on=["cell","drug"]).merge(B,on="sig",how="left").merge(D[["sig","drow"]],on="sig",how="left")
assert M.brow.notna().all(); log("beta sigs %d, with dcic counterpart %d"%(len(M),M.drow.notna().sum()))
gi=pd.read_csv(S/"lincs_index/geneinfo_beta.txt",sep="\t"); e2s=dict(zip(gi.gene_id.astype(str),gi.gene_symbol))
bpos={e2s.get(e):i for i,e in enumerate(dec(fb["/0/META/ROW/id"][:]))}; bcol=np.array([bpos[g] for g in lm])
dpos={g:i for i,g in enumerate(dec(fd["/0/META/ROW/id"][:]))}; dcol=np.array([dpos[g] for g in lm])
# beta: contiguous dataset, sorted row batches
ds=fb["/0/DATA/0/matrix"]; br=M.brow.astype(int).values; o=np.argsort(br); Xb=np.empty((len(M),978),np.float32)
for k in range(0,len(o),2000):
    j=o[k:k+2000]; Xb[j]=ds[br[j],:][:,bcol]
log("beta read")
# dcic: chunked (2805 rows), stream blocks that contain needed rows
ds=fd["/0/DATA/0/matrix"]; m=M.drow.notna().values; dr=M.drow[m].astype(int).values; Xd=np.full((len(M),978),np.nan,np.float32); tgt=np.where(m)[0]
CH=ds.chunks[0]
for blk in np.unique(dr//CH):
    sel=dr//CH==blk; a=blk*CH; b=min(a+CH,ds.shape[0])
    try: X=ds[a:b,:]
    except OSError:  # damaged chunks in the archived copy: read column chunks one by one, leave unreadable ones as NaN
        X=np.full((b-a,ds.shape[1]),np.nan,np.float32); CW=ds.chunks[1]
        for c in range(0,ds.shape[1],CW):
            try: X[:,c:c+CW]=ds[a:b,c:c+CW]
            except OSError: log("unreadable dcic chunk rows %d-%d cols %d-%d"%(a,b-1,c,min(c+CW,ds.shape[1])-1))
    Xd[tgt[sel]]=X[dr[sel]-a][:,dcol]
m=m&~np.isnan(Xd).any(1); M["dcic_readable"]=m; log("dcic read; readable sigs %d, unreadable %d"%(m.sum(),(M.drow.notna()&~m).sum()))
M=M.reset_index(drop=True); M.to_csv(O/"eval_signatures.csv",index=False); np.save(O/"sig_beta2020_modz_978.npy",Xb); np.save(O/"sig_dcic2021_cd_978.npy",Xd)
# reproduce the frozen pair-level matrices
def pairmean(X,keep):
    g=M.row.values[keep]; acc=np.zeros((11275,978)); np.add.at(acc,g,X[keep]); n=np.bincount(g,minlength=11275); return acc/np.maximum(n,1)[:,None],n
def rowr(a,b):
    a=a-a.mean(1,keepdims=True); b=b-b.mean(1,keepdims=True); return (a*b).sum(1)/np.sqrt((a*a).sum(1)*(b*b).sum(1))
for tag,X,keep in [("beta2020",Xb,np.ones(len(M),bool)),("dcic2021",Xd,m)]:
    Y=np.load(S/f"lincs_reference_matrices/Y_{tag}_11275x978.npy"); P,n=pairmean(X,keep); ok=n>0; r=rowr(P[ok],Y[ok])
    log("%s: pairs %d, row r with frozen Y min %.6f median %.6f, n(r<0.9999)=%d, max|diff| %.2e"%(tag,ok.sum(),r.min(),np.median(r),(r<0.9999).sum(),np.abs(P[ok]-Y[ok]).max()))

