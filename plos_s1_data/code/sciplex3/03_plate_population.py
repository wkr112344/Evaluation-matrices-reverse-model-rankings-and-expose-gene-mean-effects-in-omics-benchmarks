"""Adds the CMap level 4 construction to the sci-Plex3 test: pseudo-bulk per well (mean log-normalized expression of its
cells), robust z-score of each well against the median and MAD of all wells on the same culture plate (population
control, ZSPC), and the same z-score against the vehicle wells of the plate. Same predictors and scoring as 02."""
import os,numpy as np,pandas as pd,scipy.sparse as sp
E=os.environ["SCIPLEX3_DIR"]; MINC=20
X=sp.load_npz(E+os.sep+r"landmark_counts_csr.npz").tocsr()
p=pd.read_csv(E+os.sep+r"GSM4150378_sciPlex3_pData.txt.gz",sep=" ",usecols=["cell","cell_type","replicate","time_point","dose","vehicle","product_name","n.umi","culture_plate","Combo"]).reset_index(drop=True)
X=sp.diags(1e4/p["n.umi"].values.astype(np.float32))@X; X.data=np.log1p(X.data)
p=p[p.time_point==24].copy(); p["cond"]=np.where(p.vehicle,"VEH",p.product_name+"|"+p.dose.astype(int).astype(str))
p["well"]=pd.factorize(p.Combo)[0]
W=p.groupby("well").agg(cell=("cell_type","first"),rep=("replicate","first"),plate=("culture_plate","first"),cond=("cond","first"),n=("cell","size"))
A=sp.csr_matrix((np.ones(len(p)),(p.well.values,np.arange(len(p)))),shape=(len(W),len(p)))
M=np.asarray((A@X[p.index.values]).todense())/W.n.values[:,None]
print("wells",len(W),"wells per plate",W.groupby(["plate","cell","rep"]).size().describe().round(1).to_dict())
Z={};ZV={}
for (pl,cl,rep),g in W.groupby(["plate","cell","rep"]):
    ix=g.index.values; med=np.median(M[ix],0); mad=1.4826*np.median(np.abs(M[ix]-med),0)+1e-3
    v=ix[(g.cond=="VEH").values]
    for w in ix:
        Z[w]=(M[w]-med)/mad
        if len(v): ZV[w]=(M[w]-M[v].mean(0))/mad
SIG={}
for (cl,rep,cond),g in W[(W.cond!="VEH")].groupby(["cell","rep","cond"]):
    if g.n.sum()<MINC: continue
    SIG[(cl,rep,cond)]={"z_plate_population":np.mean([Z[w] for w in g.index],0)}
    if all(w in ZV for w in g.index): SIG[(cl,rep,cond)]["z_plate_vehicle"]=np.mean([ZV[w] for w in g.index],0)
R0=pd.read_csv(E+os.sep+r"sciplex3_records_lam0.5.csv")
raw={}
for (cl,rep),g in p.groupby(["cell_type","replicate"]):
    ix=g.index.values; Xb=X[ix]; veh=(g.cond=="VEH").values; mv=np.asarray(Xb[veh].mean(0)).ravel()
    for cond,h in g[~veh].groupby("cond"):
        if len(h)>=MINC: raw[(cl,rep,cond)]=np.asarray(X[h.index.values].mean(0)).ravel()-mv
unit=lambda v:(v-v.mean())/np.linalg.norm(v-v.mean())
K=R0[["cell","rep","cond","drug","dose"]]; other={"rep1":"rep2","rep2":"rep1"}; rows=[]
for cl,rep,cond,drug,dose in K.values:
    rec=dict(cell=cl,rep=rep,cond=cond,drug=drug,dose=dose)
    same=K[(K.cell==cl)&(K.rep==rep)&(K.cond!=cond)]; po=K[(K.cell==cl)&(K.rep==other[rep])&(K.cond!=cond)]
    shared=unit(np.mean([raw[(c,other[rep],q)] for c,q in po[["cell","cond"]].values],0))
    transfer=unit(np.mean([raw[(c,other[rep],cond)] for c in K.cell.unique() if c!=cl and (c,other[rep],cond) in raw],0))
    for a in ["z_plate_population","z_plate_vehicle"]:
        if (cl,rep,cond) not in SIG or a not in SIG[(cl,rep,cond)]: continue
        r=unit(SIG[(cl,rep,cond)][a]); loo=np.mean([SIG[(c,rp,q)][a] for c,rp,q in same[["cell","rep","cond"]].values if (c,rp,q) in SIG and a in SIG[(c,rp,q)]],0)
        rec["shared_cos_"+a]=float(r@unit(loo)); rec["SHARED_"+a]=float(shared@r); rec["TRANSFER_"+a]=float(transfer@r)
    rows.append(rec)
R=pd.DataFrame(rows); R.to_csv(E+os.sep+r"sciplex3_records_plate.csv",index=False)
out=[]
for a in ["z_plate_population","z_plate_vehicle"]:
    Rm=R.dropna(subset=["shared_cos_"+a]); dc=pd.factorize(Rm.drug)[0]; nd=dc.max()+1; BI=np.random.default_rng(20261216).integers(0,nd,(2000,nd))
    for nm,v in [("shared_cos",Rm["shared_cos_"+a]),("SHARED",Rm["SHARED_"+a]),("TRANSFER",Rm["TRANSFER_"+a]),("lead_SHARED_minus_TRANSFER",Rm["SHARED_"+a]-Rm["TRANSFER_"+a])]:
        g=np.bincount(dc,v.values,nd)/np.bincount(dc,minlength=nd); b=g[BI].mean(1)
        out.append(dict(subset="all doses",signature=a,quantity=nm,estimate=g.mean(),lo95=np.percentile(b,2.5),hi95=np.percentile(b,97.5),records=len(Rm),drugs=nd))
O=pd.DataFrame(out).round(6); O.to_csv(E+os.sep+r"sciplex3_summary_plate.csv",index=False,lineterminator="\r\n"); print(O.to_string(index=False))
