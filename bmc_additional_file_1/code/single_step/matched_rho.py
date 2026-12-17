"""At matched reference disagreement rho, does the reversal rate depend on whether the swap changes the signature statistic?
Swap S: beta2020 MODZ -> GSE92742 MODZ (same statistic). Swap C: beta2020 MODZ -> dcic2021 CD. Records with beta lead > 0."""
import os
import numpy as np, pandas as pd
from pathlib import Path
O=Path(os.environ.get("SINGLE_STEP_OUT","single_step_out")); O.mkdir(exist_ok=True); S=Path(os.environ["REPO_SOURCE_DATA"])
rng=np.random.default_rng(20261216); NB=2000
unit=lambda X:(lambda Z:Z/np.linalg.norm(Z,axis=1,keepdims=True))(X-X.mean(1,keepdims=True))
L=lambda p:unit(np.load(p).astype(float))
pb=L(S/"frozen_prediction_matrices/frozen_pred_matrix_beta_trained_11275x978.npy"); pdc=L(S/"frozen_prediction_matrices/frozen_pred_matrix_dcic_trained_11275x978.npy")
rb=L(S/"lincs_reference_matrices/Y_beta2020_11275x978.npy"); rd=L(S/"lincs_reference_matrices/Y_dcic2021_11275x978.npy"); rg=L(O/"Y_gse92742_11275x978.npy")
idx=pd.read_csv(S/"frozen_prediction_matrices/frozen_perrow_three_metrics.csv",usecols=["row","cell","drug"])
dp=pb-pdc; DA=(dp*rb).sum(1)
rows=[]
for sw,r in [("same statistic (GSE92742 MODZ)",rg),("statistic changed (dcic2021 CD)",rd)]:
    rho=(rb*r).sum(1); I=(dp*(rb-r)).sum(1); nrm=np.linalg.norm(rb-r,axis=1); cos=np.where(nrm>1e-9,I/(np.linalg.norm(dp,axis=1)*np.maximum(nrm,1e-12)),np.nan)
    rows.append(pd.DataFrame(dict(row=idx.row,cell=idx.cell,drug=idx.drug,swap=sw,rho=rho,cos=cos,I=I,DA=DA,flip=(DA>0)&(DA-I<0))))
R=pd.concat(rows); R=R[(R.DA>0)&(R.rho<0.99)]
bins=[-1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.99]; R["bin"]=pd.cut(R.rho,bins)
T=R.groupby(["bin","swap"],observed=True).agg(n=("flip","size"),crossover=("flip","mean"),cos_median=("cos","median")).unstack("swap"); print(T.round(3).to_string())
# matched-rho contrast: reweight CD-swap records to the rho distribution of the same-statistic swap
g=R[R.swap.str.startswith("same")]; c=R[R.swap.str.startswith("stat")]
w=g.bin.value_counts(normalize=True); cw=c.bin.map(w/c.bin.value_counts(normalize=True)).astype(float)
def est(gw,cww): return np.average(c.flip,weights=cww)-np.average(g.flip,weights=gw)
dd=pd.factorize(pd.concat([g.drug,c.drug]))[0]; gd,cd=dd[:len(g)],dd[len(g):]; ce=pd.factorize(pd.concat([g.cell,c.cell]))[0]; gc,cc=ce[:len(g)],ce[len(g):]
nd,nc=dd.max()+1,ce.max()+1; bt=[]
for _ in range(NB):
    a=np.bincount(rng.integers(0,nd,nd),minlength=nd); b=np.bincount(rng.integers(0,nc,nc),minlength=nc)
    gw=(a[gd]*b[gc]).astype(float); cww=cw.values*a[cd]*b[cc]
    if gw.sum()>0 and cww.sum()>0: bt.append(est(gw,cww))
print("records: same-statistic %d (median rho %.3f), changed %d"%(len(g),g.rho.median(),len(c)))
print("crossover same-statistic %.3f; changed statistic reweighted to same rho distribution %.3f; difference %.3f [%.3f, %.3f]"%(g.flip.mean(),np.average(c.flip,weights=cw),est(np.ones(len(g)),cw.values),np.percentile(bt,2.5),np.percentile(bt,97.5)))
print("median cos: same %.3f, changed %.3f"%(g.cos.median(),c.cos.median()))
T.round(6).to_csv(O/"matched_rho_table.csv",lineterminator="\r\n")
pd.DataFrame([dict(records_same_statistic=len(g),records_changed_statistic=len(c),median_rho_same=g.rho.median(),crossover_same_statistic=g.flip.mean(),crossover_changed_reweighted=np.average(c.flip,weights=cw),difference=est(np.ones(len(g)),cw.values),lo95=np.percentile(bt,2.5),hi95=np.percentile(bt,97.5),median_cos_same=g.cos.median(),median_cos_changed=c.cos.median())]).round(6).to_csv(O/"matched_rho_summary.csv",index=False,lineterminator="\r\n")

