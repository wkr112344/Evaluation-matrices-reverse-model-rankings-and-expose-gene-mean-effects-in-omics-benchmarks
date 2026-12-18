"""Rerun affected G2CP analyses with the multiplicity correction on a frozen set."""
import argparse, os, subprocess, sys
from pathlib import Path
import pandas as pd
import numpy as np
here=Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['af1_root','repo_source_data','single_step_out','sdst_h5ad','review_out']:
        p.add_argument('--'+k.replace('_','-'),required=True,type=Path)
    args=p.parse_args()
    env=os.environ.copy()
    env.update({k.upper():str(v.resolve()) for k,v in vars(args).items()})
    env['OPENBLAS_NUM_THREADS']='1'
    env['MKL_NUM_THREADS']='1'
    root=args.af1_root
    src=args.single_step_out
    out=args.review_out
    key=['row','cell','drug','sig']
    meta=pd.read_csv(src/'eval_signatures.csv')
    orig=pd.read_csv(next((root/'detail').glob('* - S43_signature_identifiers.csv')))
    assert len(orig)==len(meta)==31008
    for f in (orig,meta):
        assert not f.duplicated(key).any()
        assert f.dcic_readable.dtype==bool
    flags=orig.set_index(key).dcic_readable.loc[pd.MultiIndex.from_frame(meta[key])].to_numpy()
    if not np.array_equal(flags,meta.dcic_readable.to_numpy()):
        raise ValueError('Readability differs from the S43 archive. Follow the instructions for the frozen mask first.')
    assert meta.groupby('row').dcic_readable.all().sum()==11274
    for filename in ['sig_beta2020_modz_978.npy','sig_dcic2021_cd_978.npy','Y_gse92742_11275x978.npy']:
        assert (src/filename).is_file(),filename
    assert args.sdst_h5ad.is_file() and args.repo_source_data.is_dir()
    out.mkdir(parents=True,exist_ok=False)
    for name in ['single_step_full','single_step','sweep','prospective','prospective_differing']:
        subprocess.run([sys.executable,str(here/(name+'.py'))],env=env,check=True)
    def get(f):return pd.read_csv(out/(f+'.csv'))
    base=get('single_step_A1_full')
    first=base[base.arm.str.startswith(('A0 ','A1 '))].rename(columns={'lead':'lead_beta_minus_dcic','frac_drugs_beta_lead':'drugs_with_beta_lead'})
    s43=pd.concat([first,get('single_step_arms')],ignore_index=True)
    tables={'43':s43,'44':get('sweep_modz_to_cd'),'44b':get('sweep_summary'),'45':get('prospective_leads'),'45b':get('prospective_differing')}
    for tag,new in tables.items():
        old=pd.read_csv(next((root/'csv').glob('* - S'+tag+'_*.csv')))
        assert set(old)==set(new) and len(new)==len(old),(tag,new.columns,old.columns)
        for c in old:
            if 'lo95' in c or 'hi95' in c: continue
            if c=='arm':
                assert old[c].str.split().str[0].equals(new[c].str.split().str[0])
                new[c]=old[c]
            elif pd.api.types.is_numeric_dtype(old[c]):
                np.testing.assert_allclose(old[c],new[c],rtol=0,atol=1.1e-6,err_msg=tag+' '+c)
            else: assert old[c].equals(new[c]),(tag,c)
    for tag,new in tables.items():
        old=next((root/'csv').glob('* - S'+tag+'_*.csv'))
        new[pd.read_csv(old,nrows=0).columns].to_csv(out/old.name,index=False)
    print('Point estimates match the archived tables; tables with recomputed intervals are in',out)
if __name__=='__main__':main()
