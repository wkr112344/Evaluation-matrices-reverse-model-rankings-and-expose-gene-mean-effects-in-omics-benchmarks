"""Create a new input directory with archived eligibility flags. Keeps row order."""
import sys, shutil
from pathlib import Path
import numpy as np
import pandas as pd
def main(root,src,dest):
    key=['row','cell','drug','sig']
    old=pd.read_csv(next((root/'detail').glob('* - S43_*.csv'))).set_index(key)
    d=pd.read_csv(src/'eval_signatures.csv')
    assert len(d)==len(old)==31008 and old.index.is_unique and not d.duplicated(key).any()
    orig=old.loc[pd.MultiIndex.from_frame(d[key])]
    for col in ['pert_time','pert_dose','nsample']:
        np.testing.assert_allclose(orig[col],d[col],rtol=0,atol=1e-9)
    assert orig.dcic_readable.dtype==bool and d.dcic_readable.dtype==bool
    used=orig.dcic_readable.to_numpy()
    assert d.dcic_readable.to_numpy()[used].all(),'Current input is missing rows required for exact replication.'
    d['dcic_readable']=used
    assert d.groupby('row').dcic_readable.all().sum()==11236
    files=['sig_beta2020_modz_978.npy','sig_dcic2021_cd_978.npy','Y_gse92742_11275x978.npy']
    for f in files:
        x=np.load(src/f,mmap_mode='r')
        assert x.shape==((11275 if f.startswith('Y_') else 31008),978)
        assert np.isfinite(x if f.startswith('Y_') else x[used]).all()
    dest.mkdir(parents=True,exist_ok=False)
    d.to_csv(dest/'eval_signatures.csv',index=False)
    for f in files:shutil.copyfile(src/f,dest/f)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
