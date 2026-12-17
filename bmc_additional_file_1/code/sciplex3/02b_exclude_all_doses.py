"""External test in sci-Plex3 (Srivatsan et al. 2020; A549, K562, MCF7; 188 compounds x 4 doses; 24 h; two replicates).
Signatures over 970 LINCS landmark genes from the same single cells, in a 2 x 2 single-step design:
  algorithm  = standardized mean difference ("z", per-gene (mean_treated - mean_group)/sd_group, MODZ-like)
               or characteristic direction ("CD", shrunk-covariance-adjusted difference, unit length);
  comparison = vehicle cells of the same cell line and replicate, or all other cells of that batch (SigCom-style).
1) Shared response: cosine of each signature with the leave-one-out mean of the other conditions in its batch.
2) Model order: two fixed predictors built from the other replicate as raw differences against its vehicle cells
   (the form the benchmark models were trained on): SHARED = mean difference of all other compounds in that cell line;
   TRANSFER = difference for the same compound and dose in the other two cell lines. Both scored by Pearson against
   the four signature types; condition-level, drug bootstrap 2,000, seed 20261216. Both replicate directions averaged."""
import os,numpy as np,pandas as pd,scipy.sparse as sp,json,sys
E=os.environ["SCIPLEX3_DIR"]; LAM=float(sys.argv[1]) if len(sys.argv)>1 else 0.5; MINC=20
X=sp.load_npz(E+os.sep+r"landmark_counts_csr.npz").tocsr()
p=pd.read_csv(E+os.sep+r"GSM4150378_sciPlex3_pData.txt.gz",sep=" ",usecols=["cell","cell_type","replicate","time_point","dose","vehicle","product_name","n.umi"])
X=sp.diags(1e4/p["n.umi"].values.astype(np.float32))@X; X.data=np.log1p(X.data)
p=p.reset_index(drop=True); p=p[p.time_point==24].copy(); p["cond"]=np.where(p.vehicle,"VEH",p.product_name+"|"+p.dose.astype(int).astype(str))
SIG={};RAW={}
for (cl,rep),g in p.groupby(["cell_type","replicate"]):
    ix=g.index.values; Xb=X[ix]; n=len(ix); sb=np.asarray(Xb.sum(0)).ravel()
    veh=(g.cond=="VEH").values; Xv=Xb[veh].toarray(); mv=Xv.mean(0)
    mb=sb/n; Cb=(Xb.T@Xb).toarray()/n-np.outer(mb,mb); Cv=np.cov(Xv,rowvar=False)
    inv={}
    for nm,C in [("veh",Cv),("batch",Cb)]:
        S=(1-LAM)*C+LAM*np.mean(np.diag(C))*np.eye(len(C)); inv[nm]=np.linalg.inv(S)
    sdv=np.sqrt(np.diag(Cv))+1e-3; sdb=np.sqrt(np.diag(Cb))+1e-3
    for cond,h in g[~veh].groupby("cond"):
        if len(h)<MINC: continue
        k=np.searchsorted(ix,h.index.values); st=np.asarray(Xb[k].sum(0)).ravel(); mt=st/len(k)
        mo=(sb-st)/(n-len(k))
        dv=mt-mv; do=mt-mo
        cdv=inv["veh"]@dv; cdo=inv["batch"]@do
        SIG[(cl,rep,cond)]={"z_vehicle":dv/sdv,"z_batch":do/sdb,"CD_vehicle":cdv/np.linalg.norm(cdv),"CD_batch":cdo/np.linalg.norm(cdo)}
        RAW[(cl,rep,cond)]=dv
    print(cl,rep,n,"vehicle cells",veh.sum(),flush=True)
unit=lambda v:(v-v.mean())/np.linalg.norm(v-v.mean())
ARMS=["z_vehicle","CD_vehicle","z_batch","CD_batch"]
keys=[k for k in SIG if (k[0],{"rep1":"rep2","rep2":"rep1"}[k[1]],k[2]) in SIG]
K=pd.DataFrame(keys,columns=["cell","rep","cond"]); K["drug"]=K.cond.str.split("|").str[0]; K["dose"]=K.cond.str.split("|").str[1].astype(int)
print("conditions with both replicates",len(K)//2,"drugs",K.drug.nunique())
rows=[]
for i,(cl,rep,cond,drug,dose) in K.iterrows():
    other={"rep1":"rep2","rep2":"rep1"}[rep]
    same=K[(K.cell==cl)&(K.rep==rep)&(K.drug!=drug)]
    rec=dict(cell=cl,rep=rep,cond=cond,drug=drug,dose=dose)
    for a in ARMS:
        loo=np.mean([SIG[(c,r,q)][a] for c,r,q in same[["cell","rep","cond"]].values],0)
        rec["shared_cos_"+a]=float(unit(SIG[(cl,rep,cond)][a])@unit(loo))
    po=K[(K.cell==cl)&(K.rep==other)&(K.drug!=drug)]
    shared=np.mean([RAW[(c,r,q)] for c,r,q in po[["cell","rep","cond"]].values],0)
    tr=[RAW[(c,other,cond)] for c in K.cell.unique() if c!=cl and (c,other,cond) in RAW]
    if not tr: continue
    transfer=np.mean(tr,0)
    for a in ARMS:
        r=unit(SIG[(cl,rep,cond)][a]); rec["SHARED_"+a]=float(unit(shared)@r); rec["TRANSFER_"+a]=float(unit(transfer)@r)
    rows.append(rec)
R=pd.DataFrame(rows); R.to_csv(E+os.sep+rf"sciplex3_records_lam{LAM}_exdrug.csv",index=False)
dc=pd.factorize(R.drug)[0]; nd=dc.max()+1; rng=np.random.default_rng(20261216); BI=rng.integers(0,nd,(2000,nd))
def dm(v): g=np.bincount(dc,v,nd)/np.bincount(dc,minlength=nd); return g.mean(),np.percentile(g[BI].mean(1),2.5),np.percentile(g[BI].mean(1),97.5)
out=[]
for sub,msk in [("all doses",np.ones(len(R),bool)),("10 uM",R.dose.values==10000)]:
    dc=pd.factorize(R.drug[msk])[0]; nd=dc.max()+1; BI=np.random.default_rng(20261216).integers(0,nd,(2000,nd))
    for a in ARMS:
        Rm=R[msk]
        for nm,v in [("shared_cos",Rm["shared_cos_"+a]),("SHARED",Rm["SHARED_"+a]),("TRANSFER",Rm["TRANSFER_"+a]),("lead_SHARED_minus_TRANSFER",Rm["SHARED_"+a]-Rm["TRANSFER_"+a])]:
            m,lo,hi=dm(v.values); out.append(dict(subset=sub,signature=a,quantity=nm,estimate=m,lo95=lo,hi95=hi,records=int(msk.sum()),drugs=nd))
O=pd.DataFrame(out).round(6); O.to_csv(E+os.sep+rf"sciplex3_summary_lam{LAM}_exdrug.csv",index=False,lineterminator="\r\n")
pd.set_option("display.width",200); print(O.to_string(index=False))


