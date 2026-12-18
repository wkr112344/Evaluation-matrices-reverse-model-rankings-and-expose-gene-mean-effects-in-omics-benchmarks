"""Build the input directory for the earlier frozen-subset analyses (Table S58).

The complete matrix (S43 detail) carries 31,002 readable signatures over 11,274 of
11,275 pairs. The earlier frozen subset keeps the archived eligibility flags: 30,647
readable signatures over 11,236 pairs. This script reads the archived frozen mask
(Supplementary Material - S43_signature_identifiers_frozen.csv) and applies it to an
extraction of the complete repaired matrix. It does not change the complete-matrix
workflow and asserts both sets of counts.
"""
import sys, shutil
from pathlib import Path
import numpy as np
import pandas as pd

ROWS, FULL_READABLE, FULL_PAIRS, FROZEN_READABLE, FROZEN_PAIRS = 31008, 31002, 11274, 30647, 11236


def main(root, src, dest):
    key = ['row', 'cell', 'drug', 'sig']
    full = pd.read_csv(root / 'detail' / 'Supplementary Material - S43_signature_identifiers.csv').set_index(key)
    frozen = pd.read_csv(root / 'detail' / 'Supplementary Material - S43_signature_identifiers_frozen.csv').set_index(key)
    d = pd.read_csv(src / 'eval_signatures.csv')
    assert len(d) == len(full) == len(frozen) == ROWS
    assert full.index.is_unique and frozen.index.is_unique and not d.duplicated(key).any()
    assert full.dcic_readable.dtype == bool and frozen.dcic_readable.dtype == bool and d.dcic_readable.dtype == bool
    assert int(full.dcic_readable.sum()) == FULL_READABLE and int(frozen.dcic_readable.sum()) == FROZEN_READABLE
    assert int(full.groupby(level='row').dcic_readable.all().sum()) == FULL_PAIRS
    assert int(frozen.groupby(level='row').dcic_readable.all().sum()) == FROZEN_PAIRS
    frozen = frozen.loc[full.index]
    d = d.set_index(key).loc[full.index].reset_index()
    for col in ['pert_time', 'pert_dose', 'nsample']:
        np.testing.assert_allclose(frozen[col].to_numpy(), full[col].to_numpy(), rtol=0, atol=1e-9)
        np.testing.assert_allclose(full[col].to_numpy(), d[col].to_numpy(), rtol=0, atol=1e-9)
    used = frozen.dcic_readable.to_numpy()
    assert not (used & ~full.dcic_readable.to_numpy()).any(), 'Frozen mask is not a subset of the complete-matrix mask.'
    assert d.dcic_readable.to_numpy()[used].all(), 'Current input is missing rows required for exact replication.'
    d['dcic_readable'] = used
    assert int(d.groupby('row').dcic_readable.all().sum()) == FROZEN_PAIRS
    files = ['sig_beta2020_modz_978.npy', 'sig_dcic2021_cd_978.npy', 'Y_gse92742_11275x978.npy']
    for f in files:
        x = np.load(src / f, mmap_mode='r')
        assert x.shape == ((11275 if f.startswith('Y_') else ROWS), 978)
        assert np.isfinite(x if f.startswith('Y_') else x[used]).all()
    dest.mkdir(parents=True, exist_ok=False)
    d.to_csv(dest / 'eval_signatures.csv', index=False)
    for f in files:
        shutil.copyfile(src / f, dest / f)
    print('frozen mask written:', int(d.dcic_readable.sum()), 'readable signatures,', FROZEN_PAIRS, 'pairs')


if __name__ == '__main__':
    main(*map(Path, sys.argv[1:]))
