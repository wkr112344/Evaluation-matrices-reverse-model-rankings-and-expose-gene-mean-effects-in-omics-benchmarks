"""Non-trivial version of the prospective test: only pairs where GSE92742 MODZ differs from beta2020 MODZ.
Compare the reference change beta2020->GSE92742 (same statistic) with beta2020->dcic2021 (different statistic) on the same pairs."""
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
rho_g=(rb*rg).sum(1); rho_d=(rb*rd).sum(1); dp=pb-pdc
out=[]
for thr in [0.99,0.9,0.8]:
    m=rho_g<thr; d=idx.drug.values[m]; dc=pd.factorize(d)[0]; cc=pd.factorize(idx.cell.values[m])[0]; nd,nc=dc.max()+1,cc.max()+1
    W=[(np.bincount(rng.integers(0,nd,nd),minlength=nd)[dc]*np.bincount(rng.integers(0,nc,nc),minlength=nc)[cc]).astype(float) for _ in range(NB)]
    for nm,r in [("beta2020",rb),("GSE92742",rg),("dcic2021",rd)]:
        D=(dp[m]*r[m]).sum(1)
        dm=lambda w:(lambda g:(g.v/g.w)[g.w>0])(pd.DataFrame({"d":d,"v":D*w,"w":w}).groupby("d").sum())
        p=dm(np.ones(m.sum())); bt=[dm(w).mean() for w in W]
        out.append(dict(subset=f"rho(beta2020,GSE92742)<{thr}",n_pairs=int(m.sum()),n_drugs=len(p),median_rho_to_beta=float(np.median((rb[m]*r[m]).sum(1))),reference=nm,lead=p.mean(),lo95=np.percentile(bt,2.5),hi95=np.percentile(bt,97.5),record_crossover=float(((dp[m]*rb[m]).sum(1)>0).__and__(D<0).mean())))
        print({k:(round(v,4) if isinstance(v,float) else v) for k,v in out[-1].items()},flush=True)
pd.DataFrame(out).round(6).to_csv(O/"prospective_differing.csv",index=False,lineterminator="\r\n")
