"""Post hoc audit of released-product scores. Run with Python 3.10+, numpy and pandas.
Usage: python restriction_24h_10uM.py Additional_file_1.zip output_directory
All tests use the existing S31 scores. No signatures or predictions are recomputed.
Intervals are simultaneous within each subset, not across subsets.
"""
from pathlib import Path
import sys, itertools, zipfile
import pandas as pd
import numpy as np

def main(archive, destination):
    out=Path(destination)
    out.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(archive) as z:
        def load(folder,number):
            key,=[n for n in z.namelist() if n.startswith(folder+'/') and f' - S{number}_' in n]
            with z.open(key) as f: return pd.read_csv(f)
        scores=load('csv',31)
        membership=load('detail',23)
        with z.open('detail/Supplementary Material - S43_signature_identifiers.csv') as source:
            sig=pd.read_csv(source)
    keys=['cell','drug']
    sig['matched']=(pd.to_numeric(sig.pert_time,errors='raise')==24)&(pd.to_numeric(sig.pert_dose,errors='raise')==10)
    assert sig.dcic_readable.dtype==bool
    flag=sig.groupby(keys,as_index=False).agg(readable=('dcic_readable','all'),only_24h_10uM=('matched','all'))
    df=scores.merge(membership,on=keys,validate='many_to_one').merge(flag,on=keys,validate='many_to_one')
    assert len(df)==len(scores) and not df.duplicated(keys+['model']).any()
    assert df.groupby(keys).model.nunique().eq(7).all()
    models=sorted(df.model.unique())
    same=df.relation.eq('identical') & df.readable
    masks={'all':np.ones(len(df),dtype=bool),'identical_readable':same,
           'identical_readable_only_24h_10uM':same & df.only_24h_10uM}
    refs=['beta2020','dcic2021']
    ranks=[]; contrasts=[]
    for label,mask in masks.items():
        sub=df.loc[mask]
        per=sub.groupby(['drug','model'])[['pearson_'+r for r in refs]].mean().unstack('model')
        X=np.stack([per['pearson_'+r][models].to_numpy() for r in refs],axis=-1)
        n=len(X)
        assert np.isfinite(X).all()
        mu=X.mean(axis=0)
        rank=(-mu).argsort(axis=0).argsort(axis=0)+1
        generator=np.random.default_rng(20261217)
        draws=np.concatenate([X[generator.integers(n,size=(100,n))].mean(axis=1) for _ in range(200)])
        i,j=np.array(list(itertools.combinations(range(len(models)),2))).T
        dif=mu[i]-mu[j]
        boot=draws[:,i]-draws[:,j]
        se=boot.std(axis=0,ddof=1)
        crit=np.quantile(np.max(np.abs((boot-dif)/se),axis=(1,2)),.95)
        low,high=dif-crit*se,dif+crit*se
        signs=(low>0).astype(int)-(high<0).astype(int)
        supported=signs.prod(axis=1)==-1
        info=dict(subset=label,records_per_model=len(sub)//len(models),drugs=n,cell_lines=sub.cell.nunique())
        print(info, 'supported:',int(supported.sum()),'max-t:',crit)
        for k,model in enumerate(models):
            ranks.append({**info,'model':model,**{r+'_mean':mu[k,u] for u,r in enumerate(refs)},**{r+'_rank':rank[k,u] for u,r in enumerate(refs)}})
        for k,(a,b) in enumerate(zip(i,j)):
            row={**info,'model_A':models[a],'model_B':models[b],'critical':crit,'point_reversal':dif[k].prod()<0,'supported_reversal':supported[k]}
            for u,r in enumerate(refs):
                row.update({r+'_A_minus_B':dif[k,u],r+'_lo':low[k,u],r+'_hi':high[k,u]})
            contrasts.append(row)
    pd.DataFrame(ranks).to_csv(out/'ranks.csv',index=False)
    pd.DataFrame(contrasts).to_csv(out/'contrasts.csv',index=False)
    a=df.loc[df.readable&(df.model=='MultiDCP'),keys].copy()
    a['N']=a.groupby('cell').drug.transform('size')
    a=a[a.N>=20].copy()
    a['null_no_ties']=(1+(a.N-1)//20)/a.N
    print('Fixed candidate sets, uniform ranks without ties, drug-weighted hit probability:',a.groupby('drug').null_no_ties.mean().mean())
    a.groupby('cell',as_index=False)[['N','null_no_ties']].first().to_csv(out/'chance.csv',index=False)

if __name__=='__main__':
    main(*sys.argv[1:])
