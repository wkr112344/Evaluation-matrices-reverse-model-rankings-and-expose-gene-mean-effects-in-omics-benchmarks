"""Exploratory post hoc analysis of reference disagreement and model-order reversals.
Writes tables S40-S42 and the plotting data for the reference-geometry figure.
Usage: python make_geometry_tables.py --source <zenodo/source_data> --s1data <S1 Data dir> --out <dir>
Every number quoted in the manuscript is asserted."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np, pandas as pd
ap=ArgumentParser(description=__doc__)
ap.add_argument("--source",type=Path,required=True); ap.add_argument("--s1data",type=Path,required=True); ap.add_argument("--out",type=Path,default=Path("geometry_out"))
args=ap.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
SEED,B=20261216,2000
rng=np.random.default_rng(SEED)
def unit(M):
    X=M-M.mean(1,keepdims=True); return X/np.linalg.norm(X,axis=1,keepdims=True)
def ld(p): return unit(np.load(args.source/p).astype(float))
pb=ld("frozen_prediction_matrices/frozen_pred_matrix_beta_trained_11275x978.npy"); pdc=ld("frozen_prediction_matrices/frozen_pred_matrix_dcic_trained_11275x978.npy")
rb=ld("lincs_reference_matrices/Y_beta2020_11275x978.npy"); rd=ld("lincs_reference_matrices/Y_dcic2021_11275x978.npy")
idx=pd.read_csv(args.source/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv")
def tab(n):
    h=list((args.s1data/"csv").glob(f"* - {n}_*.csv")); assert len(h)==1,(n,h); return pd.read_csv(h[0])
s30,s31,s39=tab("S30"),tab("S31"),tab("S39")
aud=pd.read_csv(args.s1data/"detail"/"Supplementary Material - S23_signature_pair_audit.csv")
ho=set(s30.loc[s30.stratum=="adaptation_holdout","drug"]); assert len(ho)==192
# ---------------- S40: record-level geometry ----------------
dp,dr=pb-pdc,rb-rd
R=pd.DataFrame({"row":idx.row,"cell":idx.cell,"drug":idx.drug,"rho":(rb*rd).sum(1),
  "D_beta2020":(dp*rb).sum(1),"D_dcic2021":(dp*rd).sum(1),
  "prediction_separation":np.linalg.norm(dp,axis=1),"reference_separation":np.linalg.norm(dr,axis=1)})
R["interaction"]=R.D_beta2020-R.D_dcic2021
R["directional_alignment"]=R.interaction/(R.prediction_separation*R.reference_separation)
assert np.allclose(R.interaction,(dp*dr).sum(1))
assert np.allclose(R.reference_separation,np.sqrt(2*(1-R.rho)))
assert np.allclose(R.interaction,R.prediction_separation*R.reference_separation*R.directional_alignment)
R["specified_crossover"]=(R.D_beta2020>0)&(R.D_dcic2021<0)
R["opposite_crossover"]=(R.D_beta2020<0)&(R.D_dcic2021>0)
R=R.merge(aud[["cell","drug","relation"]].rename(columns={"relation":"signature_relation"}),on=["cell","drug"],how="left",validate="1:1")
R["adaptation_holdout"]=R.drug.isin(ho)
EDG=R.rho.quantile([0,.25,.5,.75,1]).values.copy(); EDG[0]-=1e-12; EDG[-1]+=1e-12
R["rho_quartile"]=pd.cut(R.rho,EDG,labels=[1,2,3,4]).astype(int)
assert len(R)==11275 and R.adaptation_holdout.sum()==1033 and (R.signature_relation=="identical").sum()==11217
assert round(R.rho.median(),4)==0.4057
# drug means reproduce the published four scores
sc=pd.DataFrame({"drug":idx.drug,"bb":(pb*rb).sum(1),"bd":(pb*rd).sum(1),"db":(pdc*rb).sum(1),"dd":(pdc*rd).sum(1)}).groupby("drug").mean().mean()
assert [round(v,4) for v in sc]==[0.3680,0.0724,0.1705,0.1534]
SETS={"all":R,"adaptation_holdout":R[R.adaptation_holdout],"identical_signatures":R[R.signature_relation=="identical"],
      "holdout_identical_signatures":R[R.adaptation_holdout&(R.signature_relation=="identical")]}
def cw(sub):
    """crossed drug x cell-line bootstrap multiplicity weights."""
    d=sub.drug.astype("category").cat.codes.values; c=sub.cell.astype("category").cat.codes.values
    nd,nc=d.max()+1,c.max()+1
    return lambda: np.bincount(rng.integers(0,nd,nd),minlength=nd)[d]*np.bincount(rng.integers(0,nc,nc),minlength=nc)[c]
def wmedian(x,w):
    o=np.argsort(x); c=np.cumsum(w[o]); return x[o][np.searchsorted(c,c[-1]/2)]
def logit(X,y,w):
    b=np.zeros(X.shape[1])
    for _ in range(30):
        p=1/(1+np.exp(-X@b)); H=(X*(w*p*(1-p))[:,None]).T@X; b+=np.linalg.solve(H,X.T@(w*(y-p)))
    return b[1]
def shares(lI,parts,w):
    """covariance allocation: Cov(part, log I)/Var(log I); parts sum to log I, so shares sum to 1."""
    m=np.average(lI,weights=w); v=np.average((lI-m)**2,weights=w)
    return [np.average((p-np.average(p,weights=w))*(lI-m),weights=w)/v for p in parts]
def parts_of(s,absI):
    I=s.interaction.values; keep=I!=0 if absI else I>0
    lI=np.log(np.abs(I[keep])); ps=[np.log(s.prediction_separation.values[keep]),np.log(s.reference_separation.values[keep]),np.log(np.abs(s.directional_alignment.values[keep]))]
    assert np.allclose(lI,ps[0]+ps[1]+ps[2]); return keep,lI,ps
q_rows,d_rows=[],[]
for name,sub in SETS.items():
    sub=sub.reset_index(drop=True); draw=cw(sub); q=sub.rho_quartile.values; x=sub.specified_crossover.values.astype(float); I=sub.interaction.values
    X=np.c_[np.ones(len(sub)),sub.rho.values]
    kp,lIp,pp=parts_of(sub,False); ka,lIa,pa=parts_of(sub,True)
    est_sh=shares(lIp,pp,np.ones(len(lIp))); est_sha=shares(lIa,pa,np.ones(len(lIa)))
    assert abs(sum(est_sh)-1)<1e-9 and abs(sum(est_sha)-1)<1e-9
    bq=np.empty((B,4,2)); bsl=np.empty(B); bsh=np.empty((B,3)); bsha=np.empty((B,3))
    for b in range(B):
        w=draw().astype(float)
        for k in range(4):
            m=(q==k+1)&(w>0); bq[b,k,0]=np.average(x[m],weights=w[m]); bq[b,k,1]=wmedian(I[m],w[m])
        bsl[b]=logit(X,x,w)
        bsh[b]=shares(lIp,pp,w[kp]); bsha[b]=shares(lIa,pa,w[ka])
    sl=logit(X,x,np.ones(len(sub)))
    for k in range(4):
        s=sub[q==k+1]
        q_rows.append(dict(record_set=name,rho_quartile=k+1,n_records=len(s),n_drugs=s.drug.nunique(),n_cell_lines=s.cell.nunique(),
            rho_min=s.rho.min(),rho_median=s.rho.median(),rho_max=s.rho.max(),
            crossover_rate=s.specified_crossover.mean(),crossover_lo95=np.percentile(bq[:,k,0],2.5),crossover_hi95=np.percentile(bq[:,k,0],97.5),
            interaction_median=np.median(s.interaction),interaction_lo95=np.percentile(bq[:,k,1],2.5),interaction_hi95=np.percentile(bq[:,k,1],97.5),
            D_beta2020_median=s.D_beta2020.median(),prediction_separation_median=s.prediction_separation.median(),
            reference_separation_median=s.reference_separation.median(),directional_alignment_median=s.directional_alignment.median()))
    d=bq[:,0,:]-bq[:,3,:]
    sq=[r for r in q_rows if r["record_set"]==name]
    d_rows.append(dict(record_set=name,n_records=len(sub),n_drugs=sub.drug.nunique(),
        q1_minus_q4_crossover=sq[0]["crossover_rate"]-sq[3]["crossover_rate"],q1_minus_q4_crossover_lo95=np.percentile(d[:,0],2.5),q1_minus_q4_crossover_hi95=np.percentile(d[:,0],97.5),
        q1_minus_q4_interaction=sq[0]["interaction_median"]-sq[3]["interaction_median"],q1_minus_q4_interaction_lo95=np.percentile(d[:,1],2.5),q1_minus_q4_interaction_hi95=np.percentile(d[:,1],97.5),
        logit_slope_rho=sl,logit_slope_lo95=np.percentile(bsl,2.5),logit_slope_hi95=np.percentile(bsl,97.5),
        n_positive_interaction=int(kp.sum()),n_nonpositive_interaction=int((~kp).sum()),
        **{f"share_{n}":v for n,v in zip(["prediction_separation","reference_separation","directional_alignment"],est_sh)},
        **{f"share_{n}_lo95":np.percentile(bsh[:,i],2.5) for i,n in enumerate(["prediction_separation","reference_separation","directional_alignment"])},
        **{f"share_{n}_hi95":np.percentile(bsh[:,i],97.5) for i,n in enumerate(["prediction_separation","reference_separation","directional_alignment"])},
        **{f"abs_share_{n}":v for n,v in zip(["prediction_separation","reference_separation","directional_alignment"],est_sha)},
        **{f"abs_share_{n}_lo95":np.percentile(bsha[:,i],2.5) for i,n in enumerate(["prediction_separation","reference_separation","directional_alignment"])},
        **{f"abs_share_{n}_hi95":np.percentile(bsha[:,i],97.5) for i,n in enumerate(["prediction_separation","reference_separation","directional_alignment"])}))
    print("done",name)
Q=pd.DataFrame(q_rows); D=pd.DataFrame(d_rows)
R.round(6).to_csv(args.out/"Supplementary Material - S40_lincs_record_geometry.csv",index=False,lineterminator="\r\n")
Q.round(6).to_csv(args.out/"Supplementary Material - S41_reference_agreement_quartiles.csv",index=False,lineterminator="\r\n")
D.round(6).to_csv(args.out/"Supplementary Material - S41b_reference_agreement_summary.csv",index=False,lineterminator="\r\n")
R.to_pickle(args.out/"_R.pkl"); Q.to_pickle(args.out/"_Q.pkl"); D.to_pickle(args.out/"_D.pkl")
# ---------------- S42: seven-model pairs by reference agreement ----------------
key=["fold","sample_id","cell","drug"]
w7=s31.pivot_table(index=key,columns="model",values=["pearson_beta2020","pearson_dcic2021"]); w7.columns=[f"{a}|{b}" for a,b in w7.columns]; w7=w7.reset_index()
w7=w7.merge(R[["cell","drug","rho","rho_quartile"]],on=["cell","drug"],how="left",validate="m:1"); assert w7.rho.notna().all() and len(w7)==3603
draw7=cw(w7); q7=w7.rho_quartile.values; W7=np.array([draw7() for _ in range(B)],dtype=float)
rows=[]
for _,p in s39.iterrows():
    a,b=p.beta2020_leader,p.comparator
    Db=(w7[f"pearson_beta2020|{a}"]-w7[f"pearson_beta2020|{b}"]).values; Dd=(w7[f"pearson_dcic2021|{a}"]-w7[f"pearson_dcic2021|{b}"]).values
    x=((Db>0)&(Dd<0)).astype(float)
    est=[x[q7==k].mean() for k in (1,2,3,4)]
    bs=np.array([[np.average(x[q7==k],weights=W7[i][q7==k]) for k in (1,2,3,4)] for i in range(B)])
    r=dict(beta2020_leader=a,comparator=b,evidence_class=p.evidence_class,n_records=len(w7),record_crossover_rate=x.mean())
    for k in range(4):
        r[f"crossover_q{k+1}"]=est[k]; r[f"crossover_q{k+1}_lo95"]=np.percentile(bs[:,k],2.5); r[f"crossover_q{k+1}_hi95"]=np.percentile(bs[:,k],97.5)
        r[f"D_dcic2021_mean_q{k+1}"]=Dd[q7==k+1].mean()
    dd=bs[:,0]-bs[:,3]; r.update(q1_minus_q4=est[0]-est[3],q1_minus_q4_lo95=np.percentile(dd,2.5),q1_minus_q4_hi95=np.percentile(dd,97.5))
    rows.append(r)
S42=pd.DataFrame(rows)
for k in (1,2,3,4): S42[f"n_records_q{k}"]=int((q7==k).sum())
S42.round(6).to_csv(args.out/"Supplementary Material - S42_seven_model_reference_agreement.csv",index=False,lineterminator="\r\n")
# ---------------- plotting data for the new figure ----------------
F=args.out
R[["row","cell","drug","rho","rho_quartile","interaction","directional_alignment","prediction_separation","reference_separation","D_beta2020","D_dcic2021","specified_crossover","adaptation_holdout"]].round(6).to_csv(F/"figdata_A_C_records.csv",index=False,lineterminator="\r\n")
Q.round(6).to_csv(F/"figdata_B_quartiles.csv",index=False,lineterminator="\r\n")
for name,sub in [("all",R),("adaptation_holdout",R[R.adaptation_holdout])]:
    rt=pd.qcut(sub.rho,3,labels=["low","mid","high"]); ct=pd.qcut(sub.directional_alignment,3,labels=["low","mid","high"])
    g=sub.groupby([rt.rename("rho_tertile"),ct.rename("alignment_tertile")],observed=True).agg(n_records=("row","size"),crossover_rate=("specified_crossover","mean"),interaction_median=("interaction","median")).reset_index()
    g.insert(0,"record_set",name); g.round(6).to_csv(F/f"figdata_D_heatmap_{name}.csv",index=False,lineterminator="\r\n")
cases=R[((R.cell=="A375")&(R.drug=="BRD-K46469693"))|((R.cell=="HT29")&(R.drug=="BRD-A76490030"))].copy()
cases["case"]=np.where(cases.cell=="A375","E_low_agreement_no_reversal","F_high_agreement_reversal")
cases.round(6).to_csv(F/"figdata_E_F_cases.csv",index=False,lineterminator="\r\n")
vec=[]
for _,c in cases.iterrows():
    i=int(c.row); vec.append(pd.DataFrame({"case":c.case,"gene_index":np.arange(978),"pred_diff":dp[i],"ref_diff":dr[i],"r_beta2020":rb[i],"r_dcic2021":rd[i]}))
pd.concat(vec).round(6).to_csv(F/"figdata_E_F_case_vectors.csv",index=False,lineterminator="\r\n")
# ---------------- assertions for the manuscript ----------------
qa=Q[Q.record_set=="all"].set_index("rho_quartile")
assert np.allclose(qa.crossover_rate,[0.8716,0.8432,0.8070,0.7645],atol=5e-5)
assert np.allclose(qa.interaction_median,[0.3180,0.2832,0.2468,0.2138],atol=5e-5)
assert np.allclose(qa.rho_median,[0.2992,0.3759,0.4366,0.5216],atol=5e-5)
da=D.set_index("record_set")
assert da.loc["all","q1_minus_q4_crossover_lo95"]>0 and da.loc["all","q1_minus_q4_interaction_lo95"]>0 and da.loc["all","logit_slope_hi95"]<0
assert da.loc["adaptation_holdout","q1_minus_q4_interaction_lo95"]>0 and da.loc["adaptation_holdout","logit_slope_lo95"]<0<da.loc["adaptation_holdout","logit_slope_hi95"]
assert da.loc["all","n_nonpositive_interaction"]==int((R.interaction<=0).sum())==80 and da.loc["adaptation_holdout","n_nonpositive_interaction"]==14
assert 0.80<da.loc["all","share_directional_alignment_lo95"] and 0.75<da.loc["adaptation_holdout","share_directional_alignment_lo95"]
hi=R.rho>=R.rho.median()
assert (int((~hi&R.specified_crossover).sum()),int((~hi&~R.specified_crossover).sum()),int((hi&R.specified_crossover).sum()),int((hi&~R.specified_crossover).sum()))==(4833,804,4430,1208)
c=cases.set_index("cell")
assert round(c.loc["HT29","rho"],3)==0.806 and round(c.loc["HT29","directional_alignment"],3)==0.419 and c.loc["HT29","specified_crossover"]
assert round(c.loc["A375","rho"],3)==0.176 and round(c.loc["A375","directional_alignment"],3)==0.046 and not c.loc["A375","specified_crossover"]
assert (S42.q1_minus_q4>0).all() and len(S42)==21
pd.set_option("display.width",250)
print(D.T.round(4).to_string()); print(S42[["beta2020_leader","comparator","evidence_class","crossover_q1","crossover_q4","q1_minus_q4","q1_minus_q4_lo95","q1_minus_q4_hi95"]].round(3).to_string())
print("S42 pairs with Q1-Q4 CI above zero:",int((S42.q1_minus_q4_lo95>0).sum()),"/21; records per quartile",[int((q7==k).sum()) for k in (1,2,3,4)])
print("ALL ASSERTIONS PASSED")
