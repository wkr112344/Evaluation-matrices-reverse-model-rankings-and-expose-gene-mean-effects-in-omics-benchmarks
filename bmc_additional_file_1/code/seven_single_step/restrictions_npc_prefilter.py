"""Table S36b: the seven-model contrasts after excluding the NPC cell line, the drugs of the S36 prefilter list, or both.
Same estimator as S34 and S39: paired drug resampling, 20,000 draws, one critical value over 21 model pairs x 2 references.
The run on all records must reproduce the evidence classes of S39 (checked below).
Usage: python restrictions_npc_prefilter.py --af1-root <unpacked Additional file 1> --out <folder>"""
import argparse, itertools
from pathlib import Path
import numpy as np, pandas as pd
ap=argparse.ArgumentParser(); ap.add_argument('--af1-root',required=True,type=Path); ap.add_argument('--out',required=True,type=Path); a=ap.parse_args()
rd=lambda d,pat:pd.read_csv(next((a.af1_root/d).glob(pat)),encoding='utf-8-sig')
S31=rd('csv','* - S31_*.csv'); PREF=rd('detail','* - S36_prefilter_drugs.csv'); S39=rd('csv','* - S39_*.csv')
MODELS=sorted(S31.model.unique()); I,J=np.array(list(itertools.combinations(range(len(MODELS)),2))).T
def run(df,seed,B=20000):
    v=df.groupby(['drug','model'])[['pearson_beta2020','pearson_dcic2021']].mean().unstack('model')
    x=np.stack([v['pearson_beta2020'][MODELS].to_numpy(),v['pearson_dcic2021'][MODELS].to_numpy()],axis=-1); nd=len(x); mu=x.mean(0)
    rng=np.random.default_rng(np.random.SeedSequence([20261218,seed]))
    boot=np.vstack([x.reshape(nd,-1)[rng.integers(0,nd,(250,nd))].mean(1) for _ in range(B//250)]).reshape(B,len(MODELS),2)
    diff=mu[I]-mu[J]; draw=boot[:,I,:]-boot[:,J,:]; se=draw.std(0,ddof=1); crit=np.quantile(np.max(np.abs((draw-diff)/se),axis=(1,2)),.95)
    lo,hi=diff-crit*se,diff+crit*se; rows=[]
    for k in range(len(I)):
        A,Bm=MODELS[I[k]],MODELS[J[k]]; d,l,h=diff[k],lo[k],hi[k]
        if d[0]<0: A,Bm,d,l,h=Bm,A,-d,-h,-l
        s0=1 if l[0]>0 else (-1 if h[0]<0 else 0); s1=1 if l[1]>0 else (-1 if h[1]<0 else 0)
        cl='opposite_directions' if (s0*s1==-1) else ('same_direction' if s0*s1==1 else 'at_least_one_interval_includes_zero')
        rows.append(dict(beta2020_leader=A,comparator=Bm,beta2020_difference=d[0],beta2020_lo95=l[0],beta2020_hi95=h[0],dcic2021_difference=d[1],dcic2021_lo95=l[1],dcic2021_hi95=h[1],point_order_reversed=bool(d[0]>0 and d[1]<0),evidence_class=cl))
    return pd.DataFrame(rows),crit,nd
npc=S31.cell=='NPC'; prefilter=S31.drug.isin(set(PREF.drug))
subsets={'all':S31,'exclude_NPC':S31[~npc],'exclude_prefilter_drugs':S31[~prefilter],'exclude_NPC_and_prefilter_drugs':S31[~npc&~prefilter]}
pub=S39.set_index(['beta2020_leader','comparator']).evidence_class; out=[]
for k,(name,df) in enumerate(subsets.items()):
    r,crit,nd=run(df,k); n=len(df)//len(MODELS)
    if name=='all':
        ri=r.set_index(['beta2020_leader','comparator']); assert (ri.evidence_class==pub.loc[ri.index]).all(),'S39 not reproduced'; print('all records reproduce the S39 classes')
    else:
        r.insert(0,'critical_value',crit); r.insert(0,'n_drugs',nd); r.insert(0,'n_records_per_model',n); r.insert(0,'subset',name); out.append(r)
    ops=set(map(tuple,r[r.evidence_class=='opposite_directions'][['beta2020_leader','comparator']].values))
    print(name,n,'records',nd,'drugs','point reversals',int(r.point_order_reversed.sum()),'supported',len(ops),'all S39 reversals kept',set(pub[pub=='opposite_directions'].index)<=ops)
a.out.mkdir(parents=True,exist_ok=True)
pd.concat(out,ignore_index=True).round(6).to_csv(a.out/'Supplementary Material - S36b_record_restriction_contrasts.csv',index=False,lineterminator='\r\n')
