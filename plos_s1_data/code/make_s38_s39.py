"""Recompute tables S38 and S39 (post hoc classifications) from S20, S30, S33 and S34 in the extracted S1 Data archive.
Usage: python code/make_s38_s39.py [--out reproduced]. Every number quoted in the manuscript is asserted."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np, pandas as pd
ap = ArgumentParser(description=__doc__)
ap.add_argument("--out", type=Path, default=Path("reproduced"))
args = ap.parse_args(); args.out.mkdir(parents=True, exist_ok=True)
root = Path(__file__).resolve().parents[1]
def rd(n):
    hits = list((root/"csv").glob(f"* - {n}_*.csv")); assert len(hits) == 1, (n, hits); return pd.read_csv(hits[0])
s20, s30, s33, s34 = rd("S20"), rd("S30"), rd("S33"), rd("S34")
ho = sorted(s30.loc[s30.stratum=="adaptation_holdout", "drug"]); assert len(ho) == 192
def wide(an):
    w=s20[(s20.predictor=="controlled_model")&(s20.analysis==an)].pivot_table(index="drug",columns=["arm","reference"],values="pearson").loc[ho]
    w.columns=["bb","bd","db","dd"]; return w
w,wc=wide("raw"),wide("residualized")
t=pd.DataFrame({"drug":ho,"beta_trained_beta2020":w.bb.values,"beta_trained_dcic2021":w.bd.values,"dcic_trained_beta2020":w.db.values,"dcic_trained_dcic2021":w.dd.values})
t["D_beta2020"]=w.bb.values-w.db.values; t["D_dcic2021"]=w.bd.values-w.dd.values; t["interaction"]=t.D_beta2020-t.D_dcic2021
cb,cd=w.bd.values-w.bb.values,w.dd.values-w.db.values
t["score_change_class"]=np.select([(cb<0)&(cd<0),(cb<0)&(cd>=0),(cb>=0)&(cd>=0)],["both_lower","beta_lower_dcic_higher","both_higher"],"beta_higher_dcic_lower")
t["specified_crossover"]=(t.D_beta2020>0)&(t.D_dcic2021<0)
t["opposite_crossover"]=(t.D_beta2020<0)&(t.D_dcic2021>0)
Dbc,Ddc=wc.bb.values-wc.db.values,wc.bd.values-wc.dd.values
t["specified_crossover_centered"]=(Dbc>0)&(Ddc<0)
ct=pd.crosstab(t.score_change_class,t.specified_crossover)
assert (ct.loc["both_lower",True],ct.loc["both_lower",False])==(114,25)
assert (ct.loc["beta_lower_dcic_higher",True],ct.loc["beta_lower_dcic_higher",False])==(44,8)
assert ct.loc["both_higher",True]==1 and "beta_higher_dcic_lower" not in ct.index
assert t.specified_crossover.sum()==159 and t.opposite_crossover.sum()==0 and (t.interaction>0).all()
nc=(t.score_change_class=="both_lower")&~t.specified_crossover
assert (nc&(t.D_beta2020<=0)).sum()==1 and (nc&(t.D_beta2020>0)&(t.interaction<=t.D_beta2020)).sum()==24
k,c=t.specified_crossover,t.specified_crossover_centered
assert ((k&c).sum(),(k&~c).sum(),(~k&c).sum())==(126,33,15)
m=w.mean(); mc=wc.mean()
assert [round(v,4) for v in (m.bb,m.bd,m.db,m.dd)]==[0.3598,0.0757,0.1600,0.1210]
assert round(m.bb-m.db,4)==0.1998 and round(m.bd-m.dd,4)==-0.0453 and round((m.bb-m.bd)-(m.db-m.dd),4)==0.2451
assert round(m.bb-m.bd,4)==0.2842 and round(m.db-m.dd,4)==0.0390
assert round(mc.bb-mc.db,4)==0.1388 and round(mc.bd-mc.dd,4)==-0.0293
t.round(6).to_csv(args.out/"Supplementary Material - S38_g2cp_holdout_drug_classes.csv",index=False,lineterminator="\r\n")
rows=[]
for _,r in s34.iterrows():
    sg=1 if r.beta2020_A_minus_B>0 else -1
    lead,other=(r.model_A,r.model_B) if sg>0 else (r.model_B,r.model_A)
    b=sg*r.beta2020_A_minus_B; bl,bh=sorted(sg*np.array([r.beta2020_simultaneous_lo95,r.beta2020_simultaneous_hi95]))
    d=sg*r.dcic2021_A_minus_B; dl,dh=sorted(sg*np.array([r.dcic2021_simultaneous_lo95,r.dcic2021_simultaneous_hi95]))
    sb=0 if bl<=0<=bh else np.sign(bl); sd=0 if dl<=0<=dh else np.sign(dl)
    cls="opposite_directions" if sb and sd and sb!=sd else "same_direction" if sb and sd else "at_least_one_interval_includes_zero"
    rows.append(dict(beta2020_leader=lead,comparator=other,beta2020_difference=b,beta2020_lo95=bl,beta2020_hi95=bh,dcic2021_difference=d,dcic2021_lo95=dl,dcic2021_hi95=dh,point_order_reversed=d<0,evidence_class=cls))
p=pd.DataFrame(rows)
assert p.evidence_class.value_counts().to_dict()=={"at_least_one_interval_includes_zero":9,"opposite_directions":6,"same_direction":6}
assert p.point_order_reversed.sum()==9 and (p[p.evidence_class=="opposite_directions"].beta2020_leader=="MultiDCP").all()
assert p[p.evidence_class=="at_least_one_interval_includes_zero"].point_order_reversed.sum()==3
tp=p[(p.beta2020_leader=="TranSiGen")&(p.comparator=="PertDiT")].iloc[0]
assert round(tp.beta2020_difference,4)==0.0452 and round(tp.dcic2021_difference,4)==0.0196 and tp.evidence_class=="same_direction"
assert round(s33.dcic2021_PCC.min(),4)==-0.0091 and round(s33.dcic2021_PCC.max(),4)==0.0175
order={"opposite_directions":0,"same_direction":1,"at_least_one_interval_includes_zero":2}
p=p.assign(o=p.evidence_class.map(order)).sort_values(["o","beta2020_difference"],ascending=[True,False]).drop(columns="o")
p.round(6).to_csv(args.out/"Supplementary Material - S39_seven_model_pair_classes.csv",index=False,lineterminator="\r\n")
print("S38 and S39 written to", args.out)
