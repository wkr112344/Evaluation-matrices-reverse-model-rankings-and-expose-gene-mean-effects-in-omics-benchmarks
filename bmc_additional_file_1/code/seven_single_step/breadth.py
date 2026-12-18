"""Tables S56a and S56b. Run python code/seven_single_step/breadth.py Additional_file_1.zip --out results
Needs NumPy and pandas. Post hoc analyses of the archived scores in Table S31: MultiDCP versus TranSiGen within each of
the 12 cell lines of S52 (simultaneous intervals over 504 contrasts) and changes in score gaps between beta2020 and
dcic2021 for all 21 model pairs in three overlapping record sets (63 contrasts). 20,000 paired drug draws, seed 20261217.
Writes cell_lines.csv and cell_pairs.csv (S56a) and pair_changes.csv (S56b)."""
from pathlib import Path
import argparse, io, zipfile
import pandas as pd
import numpy as np
from itertools import combinations

def read(z, folder, tag):
    key, = [k for k in z.namelist() if k.startswith(folder+'/') and f' - S{tag}_' in k]
    return pd.read_csv(io.BytesIO(z.read(key)))

def bands(obs, draws):
    se = draws.std(axis=0, ddof=1)
    assert np.all(se > 0)
    critical = np.quantile(np.max(np.abs((draws-obs)/se),axis=1),.95)
    return obs-critical*se, obs+critical*se, critical

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('--out',type=Path,default=Path('results'))
    a=p.parse_args()
    a.out.mkdir(exist_ok=False,parents=True)
    with zipfile.ZipFile(a.archive) as z:
        s=read(z,'csv',31)
        meta=pd.read_csv(io.BytesIO(z.read('detail/Supplementary Material - S43_signature_identifiers.csv')))
        ident=read(z,'detail',23)
        s54=read(z,'csv',54)
    keys=['cell','drug']
    assert meta.dcic_readable.dtype==bool
    meta['matched']=(meta.pert_time==24)&(meta.pert_dose==10)
    flags=meta.groupby(keys)[['dcic_readable','matched']].all().join(ident.set_index(keys).relation)
    models=sorted(s.model.unique())
    b=s.pivot(index=keys,columns='model',values='pearson_beta2020')[models]
    d=s.pivot(index=keys,columns='model',values='pearson_dcic2021')[models]
    assert b.shape==d.shape==(3603,7) and b.index.equals(d.index)
    assert np.isfinite(b).all().all() and np.isfinite(d).all().all()
    f=flags.loc[b.index]
    assert f.notna().all().all()
    strict=f.dcic_readable & f.matched & f.relation.eq('identical')
    panel=f.dcic_readable & (f.dcic_readable.groupby(level='cell').transform('sum')>=20)
    assert strict.sum()==590 and panel.sum()==3492
    ids=b.index.get_level_values('drug').unique().sort_values()
    pairs=list(combinations(models,2))
    ia,ib=np.array([(models.index(x),models.index(y)) for x,y in pairs]).T
    subsets={'full_S31':np.ones(len(b),bool),'panel_S52':panel,'strict_S54':strict}
    X=[]; denominators=[];rows=[]
    for subset,mask in subsets.items():
        bs,ds=[tab.loc[mask].groupby(level='drug').mean() for tab in [b,d]]
        if subset!='panel_S52':
            label='all' if subset=='full_S31' else 'identical_readable_only_24h_10uM'
            check=s54[(s54.part=='ranks') & (s54.subset==label)].set_index('model').loc[models]
            np.testing.assert_allclose(check.beta2020_mean,bs.mean(),atol=1e-10)
            np.testing.assert_allclose(check.dcic2021_mean,ds.mean(),atol=1e-10)
        x=(bs-ds).reindex(ids,fill_value=0).to_numpy()
        X.append(x[:,ia]-x[:,ib])
        denominators.append(ids.isin(bs.index))
        for i,j in pairs:
            u=bs[i].mean()-bs[j].mean()
            v=ds[i].mean()-ds[j].mean()
            rows.append([subset,int(mask.sum()),len(bs),i,j,'MultiDCP' in (i,j),u,v,u*v<0,u-v])
    out=pd.DataFrame(rows,columns=['subset','records','drugs','A','B','with_MultiDCP','gap_beta','gap_dcic','point_flip','gap_change'])
    X=np.column_stack(X)
    den=np.column_stack(denominators).astype(float)
    obs=out.gap_change.to_numpy()
    np.testing.assert_allclose(obs,X.sum(0)/np.repeat(den.sum(0),21),atol=1e-12)
    # The second family covers every model pair within each cell and reference.
    cells=b.loc[panel].index.get_level_values('cell').unique()
    assert len(cells)==12
    crows=[];Y=[];available=[]
    for c in cells:
        cb,cd=[tab.loc[panel].loc[c] for tab in (b,d)]
        u,v=cb.mean(),cd.mean()
        other=[m for m in models if m!='MultiDCP']
        g,h=[tab.MultiDCP-tab.TranSiGen for tab in (cb,cd)]
        crows.append([c,len(cb),u.idxmax(),v.idxmax(),u[other].idxmax(),v[other].idxmax(),g.mean(),h.mean()])
        Y.extend([w.reindex(ids,fill_value=0).to_numpy() for w in (cb,cd)])
        available.append(ids.isin(cb.index))
    tab=pd.DataFrame(crows,columns=['cell','n_drugs','top_beta','top_dcic','top_beta_no_M','top_dcic_no_M','MT_beta','MT_dcic'])
    Y=np.column_stack(Y)
    ok=np.column_stack(available).astype(float)
    def pairwise(x):
        m=x.reshape(-1,len(cells),2,len(models))
        return (m[:,:,:,ia]-m[:,:,:,ib]).reshape(len(x),-1)
    cellobs=pairwise(Y.sum(0,keepdims=True)/np.repeat(ok.sum(0),2*len(models)))[0]
    rng=np.random.default_rng(20261217)
    A=[];C=[]
    for _ in range(100):
        # Paired multinomial sampling of drugs, shared across subsets and cells.
        w=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=200).astype(float)
        nd=w@den
        nc=w@ok
        assert np.all(nd>0) and np.all(nc>0)
        A.append((w@X)/np.repeat(nd,21,axis=1))
        C.append(pairwise((w@Y)/np.repeat(nc,2*len(models),axis=1)))
    lo,hi,crit=bands(obs,np.vstack(A))
    out['lo95'],out['hi95'],out['critical63']=lo,hi,crit
    out['change_supported']=(lo>0)|(hi<0)
    lo,hi,crit=bands(cellobs,np.vstack(C))
    allcells=pd.DataFrame([(c,i,j) for c in cells for i,j in pairs],columns=['cell','A','B'])
    for label,values in [('gap',cellobs),('lo',lo),('hi',hi)]:
        for k,ref in enumerate(['beta','dcic']):
            allcells[ref+'_'+label]=values.reshape(len(cells),2,len(pairs))[:,k,:].ravel()
    allcells['supported_flip']=((allcells.beta_lo>0)&(allcells.dcic_hi<0))|((allcells.beta_hi<0)&(allcells.dcic_lo>0))
    allcells['critical504']=crit
    allcells.to_csv(a.out/'cell_pairs.csv',index=False)
    mt=allcells[(allcells.A=='MultiDCP')&(allcells.B=='TranSiGen')].set_index('cell').loc[tab.cell]
    np.testing.assert_allclose(mt.beta_gap,tab.MT_beta,atol=1e-12)
    np.testing.assert_allclose(mt.dcic_gap,tab.MT_dcic,atol=1e-12)
    for k in ['beta_lo','beta_hi','dcic_lo','dcic_hi','critical504']:
        tab[k]=mt[k].to_numpy()
    tab['MT_point_flip']=tab.MT_beta*tab.MT_dcic<0
    tab['MT_supported_flip']=((tab.beta_lo>0)&(tab.dcic_hi<0))|((tab.beta_hi<0)&(tab.dcic_lo>0))
    out.to_csv(a.out/'pair_changes.csv',index=False)
    tab.to_csv(a.out/'cell_lines.csv',index=False)
    print(out.groupby(['subset','with_MultiDCP'])[['point_flip','change_supported']].sum())
    print(tab.round(4).to_string(index=False))
    print(allcells[allcells.supported_flip].groupby(["A","B"]).size())
if __name__=='__main__':
    main()
