"""Recompute the post hoc summaries from the CSV files in the extracted S1 Data archive.
Usage from any directory: python code/recheck.py [--out reproduced]
The input tables are in csv/ and detail/ next to code/. No network access or training required.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

p = ArgumentParser(description=__doc__)
root = Path(__file__).resolve().parents[1]
p.add_argument('--out', type=Path, default=Path('reproduced'))
args = p.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
B, SEED = 20000, 20261214
refs = ['beta2020', 'dcic2021']
arms = ['beta-trained', 'dcic-trained']

def read_table(number):
    hits = list((root / "csv").glob(f"* - S{number}_*.csv"))
    if len(hits) != 1:
        raise ValueError(f"Expected a single S{number} CSV, found {len(hits)}")
    return pd.read_csv(hits[0])

def detail(name):
    return pd.read_csv(root/"detail"/("Supplementary Material - "+name+".csv"))

def save(df, name):
    df.to_csv(args.out / (name+'.csv'), index=False, float_format='%.9f', encoding='utf-8-sig')

def resample_means(x, stream):
    # x rows are drugs. Each draw uses one shared list of drugs for all columns.
    rng = np.random.default_rng(np.random.SeedSequence([SEED,stream]))
    n = len(x)
    return np.vstack([x[rng.integers(0,n,(250,n))].mean(axis=1) for _ in range(B//250)])

def interval_stats(labels, x, boot):
    q = np.quantile(boot,[.025, .975],axis=0)
    return {f'{a}_{b}':v for a,m,l,h in zip(labels,x.mean(0),*q)
            for b,v in zip(['estimate','lo95','hi95'],[m,l,h])}

s20,s30,s31 = [read_table(i) for i in (20,30,31)]
s23 = detail("S23_signature_pair_audit")
s26 = detail("S26_per_row_pearson")
# Check that the two training states and the two evaluation products use identical drug IDs.
u = s30.set_index('drug',verify_integrity=True).sort_index()
assert len(u) == 2037
all_masks = {'all': np.ones(len(u),dtype=bool),
             'adaptation_holdout': u.stratum.eq('adaptation_holdout').to_numpy(),
             'holdout_no_identical_fingerprint': (u.stratum.eq('adaptation_holdout') &
                 u.no_identical_fingerprint_in_adaptation_training.eq(1)).to_numpy()}
assert [m.sum() for m in all_masks.values()] == [2037,192,55]
rows = []
for scale in ('raw','residualized'):
    # Centering already done by the authors using other evaluation drugs. Do not refit on subsets.
    d = s20[(s20.predictor=='controlled_model') & (s20.analysis==scale)]
    w = d.pivot(index='drug',columns=['arm','reference'],values='pearson').sort_index()
    assert w.index.equals(u.index) and w.shape[1]==4 and not w.isna().values.any()
    if scale == 'raw':
        for r in refs:
            np.testing.assert_allclose(w[arms[0],r],u['pcc_'+r+'_978'],rtol=0,atol=5.1e-7)
    for j,(label,m) in enumerate(all_masks.items()):
        b1,b2,d1,d2 = (w.loc[m,(a,r)].to_numpy() for a in arms for r in refs)
        a,b = b1-d1, b2-d2
        x = np.column_stack((a,b,a-b))
        rows.append(dict(scale=scale,subset=label,drugs=len(a),
                         beta_trained_on_beta=b1.mean(),beta_trained_on_dcic=b2.mean(),
                         dcic_trained_on_beta=d1.mean(),dcic_trained_on_dcic=d2.mean(),
                         n_beta_wins_beta_and_dcic_wins_dcic=int(((a>0)&(b<0)).sum()),
                         n_reverse_direction=int(((a<0)&(b>0)).sum()),
                         **interval_stats(['D_beta','D_dcic','interaction'],x,resample_means(x,j))))
save(pd.DataFrame(rows),'S32_G2CP')

# Validate S31 coverage using all four identifying fields, then average within drug.
key = ['fold','sample_id','cell','drug']
models = sorted(s31.model.unique())
assert len(models)==7 and not s31.duplicated(['model',*key]).any()
n = s31.groupby(key).model.nunique()
assert len(n)==3603 and n.eq(7).all() and len(s31)==7*len(n)
assert s31.groupby('drug').fold.nunique().eq(1).all()
assert not s31.duplicated(['model','cell','drug']).any()
assert s31.sample_id.str.split(':').str[1].eq(s31.drug).all()
assert s31.sample_id.str.split(':').str[0].eq(s31.cell).all()
cols = ['pearson_'+r for r in refs]
assert np.isfinite(s31[cols].to_numpy()).all()
v = s31.groupby(['drug','model'])[cols].mean().unstack('model')
assert len(v)==686 and not v.isna().values.any()
x = np.stack([v[c][models].to_numpy() for c in cols],axis=-1)
mu = x.mean(axis=0)
boot = resample_means(x.reshape(len(x),-1), 10).reshape(B,len(models),2)
rank = (-mu).argsort(axis=0).argsort(axis=0)+1
rank_boot = (-boot).argsort(axis=1).argsort(axis=1)+1
ranks = pd.DataFrame({'model':models})
for k,r in enumerate(refs):
    ranks[r+'_PCC'] = mu[:,k]
    ranks[r+'_rank'] = rank[:,k]
    ranks[r+'_first_fraction'] = (rank_boot[:,:,k]==1).mean(0)
    ranks[r+'_last_fraction'] = (rank_boot[:,:,k]==len(models)).mean(0)
save(ranks.sort_values(refs[0]+'_rank'),'S33_seven_models')

# Approximate simultaneous confidence bands for all 21 pairs x 2 matrices.
# Use the maximum standardized, centered absolute error in each paired bootstrap draw.
i,j = np.array(list(combinations(range(len(models)),2))).T
diff = mu[i]-mu[j]
draw = boot[:,i,:]-boot[:,j,:]
se = draw.std(0,ddof=1)
assert (se>0).all()
critical = np.quantile(np.max(np.abs((draw-diff)/se),axis=(1,2)),0.95)
lo,hi = diff-critical*se,diff+critical*se
out = pd.DataFrame({'model_A':np.array(models)[i],'model_B':np.array(models)[j]})
for k,r in enumerate(refs):
    out[r+'_A_minus_B'] = diff[:,k]
    out[r+'_simultaneous_lo95'] = lo[:,k]
    out[r+'_simultaneous_hi95'] = hi[:,k]
out['reversed_point_order'] = diff[:,0]*diff[:,1]<0
out['opposite_signs_supported_by_bands'] = ((lo[:,0]>0)&(hi[:,1]<0)) | ((hi[:,0]<0)&(lo[:,1]>0))
save(out,'S34_paired_contrasts')
print('n =',len(x),'drugs. Simultaneous critical value:',round(critical,5))
print(out[['reversed_point_order','opposite_signs_supported_by_bands']].sum())
print('Python dependencies:',np.__version__,pd.__version__)

# Descriptive stress tests. Dropping a cell line can remove a drug's only observation.
sensitivity = []
for field in ['fold','cell']:
    for value in sorted(s31[field].unique()):
        part = s31[s31[field]!=value]
        per_drug = part.groupby(['drug','model'])[cols].mean().unstack('model')
        assert not per_drug.isna().values.any()
        means = np.stack([per_drug[c][models].mean().to_numpy() for c in cols],axis=-1)
        ranks_sub = (-means).argsort(axis=0).argsort(axis=0)+1
        m,t = models.index('MultiDCP'),models.index('TranSiGen')
        sensitivity.append(dict(excluded_group=field,excluded_value=value,drugs=len(per_drug),
              MultiDCP_rank_beta=int(ranks_sub[m,0]),MultiDCP_rank_dcic=int(ranks_sub[m,1]),
              MultiDCP_minus_TranSiGen_beta=means[m,0]-means[t,0],
              MultiDCP_minus_TranSiGen_dcic=means[m,1]-means[t,1]))
save(pd.DataFrame(sensitivity),'S35_omission_checks')


# Check reference membership independently within S31. Do not combine S26 scores with S31.
joined = s31.merge(s23, on=['cell','drug'], how='left', validate='many_to_one')
assert joined.relation.notna().all()
assert len(joined)==len(s31) and (joined.relation=='identical').sum()==7*3546
same = joined.relation.eq('identical')
disjoint = ~joined.drug.isin(s26.drug)
stats = []
for label,mask in [('all',same|~same),('identical',same),('exclude_S26_drugs',disjoint),
                   ('identical_and_exclude_S26_drugs',same & disjoint)]:
    part = joined[mask]
    per_drug = part.groupby(['model','drug'])[cols].mean().groupby('model').mean()
    for model,vals in per_drug.iterrows():
        stats.append(dict(subset=label, n_records_per_model=len(part)//7, n_drugs=part.drug.nunique(),
                          model=model, beta2020=vals.iloc[0], dcic2021=vals.iloc[1],
                          rank_beta2020=int((per_drug[cols[0]]>vals.iloc[0]).sum()+1),
                          rank_dcic2021=int((per_drug[cols[1]]>vals.iloc[1]).sum()+1)))
save(pd.DataFrame(stats),'S36_record_restrictions')
