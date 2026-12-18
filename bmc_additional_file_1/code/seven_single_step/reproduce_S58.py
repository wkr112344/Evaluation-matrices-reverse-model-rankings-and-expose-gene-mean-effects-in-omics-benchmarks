#!/usr/bin/env python3
"""Reproduce/verify the S58 complete-CD-matrix sensitivity records.

Usage:
  python code/seven_single_step/reproduce_S58.py --af1-root <unpacked Additional_file_1> \
      [--repaired-gctx <repaired cp_coeff_mat.gctx>] [--scan]

Checks performed:
  1. S58 detail tables (integrity manifest, full model scores, full pairwise contrasts,
     S48c row counts and S48 seven-model record counts).
  2. S58 summary rows against the archived S43, S44b and S48c tables.
  3. If --repaired-gctx is given: file size, MD5 and SHA256 against the manifest
     (streamed read; a 36 GB file takes a few minutes).
  4. If --scan is also given (requires h5py): every 2,805-row HDF5 block reads without
     a "wrong B-tree signature" error (257 bands expected).

The repaired file is a local working copy; it is not redistributed. The public source
object and the two repaired byte ranges are recorded in the manifest.
"""
import argparse
import csv
import hashlib
import io
import os
import sys

import numpy as np
import pandas as pd


def read(af1, sub, part):
    hits = [n for n in os.listdir(os.path.join(af1, sub)) if part in n]
    assert len(hits) == 1, (part, hits)
    return pd.read_csv(os.path.join(af1, sub, hits[0]), encoding='utf-8-sig')


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 26), b''):
            h.update(chunk)
    return h.hexdigest()


def md5_file(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 26), b''):
            h.update(chunk)
    return h.hexdigest()


def verify(af1, repaired=None, scan=False):
    s58 = read(af1, 'csv', 'S58_')
    assert len(s58) == 22, len(s58)
    s58['n_pairs'] = s58['n_pairs'].astype(int)
    # S48c rows use the seven-model record counts
    s48c = s58[s58.comparison == 'S48c_family_check']
    assert len(s48c) == 6
    assert set(s48c.loc[s48c.dataset == 'frozen', 'n_pairs']) == {3569}
    assert set(s48c.loc[s48c.dataset == 'full_matrix', 'n_pairs']) == {3602}
    assert set(s48c['n_drugs']) == {686}
    # S48 rows use the seven-model record counts
    s48rows = s58[s58.comparison == 'S48_seven_model']
    assert set(s48rows.loc[s48rows.dataset == 'frozen', 'n_pairs']) == {3569}
    assert set(s48rows.loc[s48rows.dataset == 'full_matrix', 'n_pairs']) == {3602}
    assert set(s48rows['n_drugs']) == {686}
    # S43/S44b rows use the G2CP pair counts
    for comp in ['S43_two_model_arms', 'S44b_mixture_crossover']:
        sel = s58[s58.comparison == comp]
        allr = sel[sel.record_set == 'all_readable']
        hold = sel[sel.record_set == 'adaptation_holdout']
        assert set(allr.loc[allr.dataset == 'frozen', 'n_pairs']) == {11236}
        assert set(allr.loc[allr.dataset == 'full_matrix', 'n_pairs']) == {11274}
        assert set(hold.loc[hold.dataset == 'frozen', 'n_pairs']) == {1027}
        assert set(hold.loc[hold.dataset == 'full_matrix', 'n_pairs']) == {1033}
        assert set(sel[sel.record_set == 'all_readable']['n_drugs']) == {2037}
        assert set(sel[sel.record_set == 'adaptation_holdout']['n_drugs']) == {192}

    # S43 arms table: complete-matrix full values
    s43 = read(af1, 'csv', 'S43_')
    a0 = s43[(s43.record_set == 'all_readable') & s43.arm.str.startswith('A0 ')].iloc[0]
    a1 = s43[(s43.record_set == 'all_readable') & s43.arm.str.startswith('A1 ')].iloc[0]
    assert (a0.n_pairs, a1.n_pairs) == (11274, 11274)
    r = s58[(s58.comparison == 'S43_two_model_arms') & (s58.dataset == 'full_matrix') & (s58.record_set == 'all_readable')]
    assert np.allclose(r[r.metric == 'lead_beta_minus_dcic_A0_MODZ'].value.astype(float), a0.lead_beta_minus_dcic)
    assert np.allclose(r[r.metric == 'lead_beta_minus_dcic_A1_CD'].value.astype(float), a1.lead_beta_minus_dcic)

    # S44b crossover table
    s44b = read(af1, 'csv', 'S44b_')
    assert list(s44b.n_pairs.astype(int)) == [11274, 1033]
    r = s58[(s58.comparison == 'S44b_mixture_crossover') & (s58.dataset == 'full_matrix')]
    assert np.allclose(r[r.record_set == 'all_readable'].value.astype(float), s44b.loc[0, 't_star'])
    assert np.allclose(r[r.record_set == 'adaptation_holdout'].value.astype(float), s44b.loc[1, 't_star'])

    # S48c counts
    s48c_tab = read(af1, 'csv', 'S48c_')
    row = s48c_tab.iloc[0]
    assert (int(row.opposite), int(row['same']), int(row.includes_zero)) == (6, 6, 9)

    # S58 detail files
    ms = read(af1, 'detail', 'S58_CD_integrity_manifest')
    man = dict(zip(ms.key, ms.value.astype(str)))
    assert man['repaired_copy_bytes'] == '36084518760'
    assert man['repaired_md5'] == '5015a9c2dd48c99367f087877a6f5df1'
    assert man['repaired_sha256'] == '1b8de78bff65654f7d1236c4e569b7c84c787e437a91c5065b6059afeaacfe90'
    assert man['differing_bytes_outside_two_spans'] == '0'
    fm = read(af1, 'detail', 'S58_full_model_scores')
    assert len(fm) == 56 and fm.model.nunique() == 7
    pw = read(af1, 'detail', 'S58_full_pairwise_contrasts')
    assert len(pw) == 21
    s48 = read(af1, 'csv', 'S48_')
    assert pw.shape == s48.shape and list(pw.columns) == list(s48.columns)

    if repaired:
        assert os.path.getsize(repaired) == int(man['repaired_copy_bytes'])
        assert md5_file(repaired) == man['repaired_md5'], 'MD5 mismatch'
        assert sha256_file(repaired) == man['repaired_sha256'], 'SHA256 mismatch'
        print('repaired file hash: OK')
        if scan:
            import h5py
            with h5py.File(repaired, 'r') as f:
                ds = f['0/DATA/0/matrix']
                assert tuple(ds.chunks) == (2805, 49) and ds.shape == (718157, 12327)
                n = 0
                for a in range(0, ds.shape[0], 2805):
                    b = min(a + 2805, ds.shape[0])
                    _ = ds[a:b, :]
                    n += 1
            assert n == 257, n
            print('HDF5 band scan: %d/257 blocks readable' % n)

    print('S58 consistency checks: PASS')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--af1-root', required=True)
    ap.add_argument('--repaired-gctx', default=None)
    ap.add_argument('--scan', action='store_true')
    a = ap.parse_args()
    verify(a.af1_root, a.repaired_gctx, a.scan)
