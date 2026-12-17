"""Pre-stated rule, tested on a reference not used to classify pairs.
Classification (S39, from beta2020 MODZ and dcic2021 CD only): same_direction / opposite_directions / unresolved.
Test reference: the benchmark's own SDST ground truth (pcc_saved per run in run_index.csv, Full condition, split131419, 5 folds).
Rule: only 'same_direction' pairs may be reported as a ranking; prediction = their order holds on SDST."""
import os
import numpy as np, pandas as pd
from pathlib import Path
O=Path(os.environ.get("SINGLE_STEP_OUT","single_step_out")); O.mkdir(exist_ok=True); S1=Path(__file__).resolve().parents[2]/"csv"
ri=pd.read_csv(os.environ["BENCH_RUN_INDEX"])
f=ri[(ri.condition=="Full")&(ri.split_seed==131419)]
sd=f.groupby(["model","training_seed"]).agg(pcc=("pcc_saved","mean"),folds=("fold","nunique")).reset_index()
print(sd.to_string())
sd=f.groupby(["model","fold"]).pcc_saved.mean().groupby("model").agg(["mean","min","max","count"]); print(sd)
s39=pd.read_csv(next(S1.glob("* - S39_*.csv")))
s39["sdst_leader_minus_comp"]=[sd.loc[a,"mean"]-sd.loc[b,"mean"] for a,b in zip(s39.beta2020_leader,s39.comparator)]
s39["sdst_folds_leader_ahead"]=[int((f[f.model==a].groupby("fold").pcc_saved.mean()-f[f.model==b].groupby("fold").pcc_saved.mean()>0).sum()) for a,b in zip(s39.beta2020_leader,s39.comparator)]
s39["holds_beta_order_on_sdst"]=s39.sdst_leader_minus_comp>0
s39["dcic_order_on_sdst"]=np.sign(s39.sdst_leader_minus_comp)==np.sign(s39.dcic2021_difference)
print(s39[["beta2020_leader","comparator","evidence_class","beta2020_difference","dcic2021_difference","sdst_leader_minus_comp","sdst_folds_leader_ahead"]].round(4).to_string())
print(s39.groupby("evidence_class").agg(n=("holds_beta_order_on_sdst","size"),beta_order_holds=("holds_beta_order_on_sdst","sum"),dcic_order_holds=("dcic_order_on_sdst","sum")))
s39.round(6).to_csv(O/"prospective_sdst_pairs.csv",index=False,lineterminator="\r\n")

