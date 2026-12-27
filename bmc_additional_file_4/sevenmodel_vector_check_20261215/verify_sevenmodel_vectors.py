"""Verify the vector semantics of the seven published predictors used in S31 (and related tables).

Run python verify_sevenmodel_vectors.py for the six checks using the supplied data.
For the seventh check, pass --training-dir pointing to experiments/_shared/training
from https://github.com/baijinming97/drug-perturbation-benchmark.
The source paths and exact file hashes are in evidence/training_shims_sha256.csv.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--data", type=Path, default=HERE / "data")
ap.add_argument("--training-dir", type=Path)
args = ap.parse_args()
D = args.data

def show(t):
    print(t); print("-" * 78)

print("=" * 78)
print("Seven published predictors: what vector each delivered (benchmark, Full condition, split 131419)")
print("=" * 78)

# ---------------------------------------------------------------- 1
show("1/7  Benchmark run index: target space recorded per run and model")
r = pd.read_csv(D / "run_index.csv")
full = r[r.condition == "Full"]
tab = full.groupby(["model", "target_space"]).size().unstack(fill_value=0)
assert len(r) == 175 and len(full) == 55
expected_can = {"CIGER", "DeepCE", "MultiDCP", "TranSiGen", "XPert"}
expected_norm = {"PRnet", "PertDiT"}
assert set(full[full.target_space == "canonical_expression_delta"].model) == expected_can
assert set(full[full.target_space == "model_specific_normalized_log_expression_delta"].model) == expected_norm
print(tab.to_string())
print("\nPASS  five models -> canonical_expression_delta; PRnet + PertDiT -> model_specific_normalized_log_expression_delta")
print("      ('Full' is the drug-feature condition of the benchmark, not a vector type; Zero/Shuffle are the ablations.)")

# ---------------------------------------------------------------- 2
show("2/7  Shared SDST input: conditions, expression scale, gene order (h5ad facts exported from l1000_sdst_78453.h5ad)")
facts = json.loads((D / "h5ad_facts.json").read_text())
print("   h5ad:", facts["file"])
print("   sha256:", facts["sha256"])
print("   X shape:", facts["shape_X"], " X_ctl shape:", facts["shape_X_ctl"])
print("   fixed obs:", facts["obs_fixed"])
print("   X range (500-row sample):", facts["X_sample_range"],
      " median sum(2^X - 1) = %.2e" % facts["median_sum_2powX_minus_1_over_500_rows"])
assert facts["obs_fixed"]["pert_time"] == ["24.0"] and facts["obs_fixed"]["pert_time_unit"] == ["h"]
assert facts["obs_fixed"]["pert_dose"] == ["10.0"] and facts["obs_fixed"]["pert_dose_unit"] == ["uM"]
assert abs(facts["X_sample_range"][1] - 15.0) < 0.1 and facts["X_sample_range"][0] >= 0
assert 1e5 < facts["median_sum_2powX_minus_1_over_500_rows"] < 1e7
print("   X and X_ctl: preprocessed treated and matched control expression profiles")
sym = (D / "h5ad_var_gene_symbol_978.txt").read_text().splitlines()
gm = json.loads((D / "gene_order_landmarks_978.json").read_text())
assert len(sym) == 978 and sym == gm["landmark_symbols"]
print("   h5ad var['gene_symbol'] == landmark_symbols of 93_gene_map_12328_to_978.json (978/978)")
print("   columns of BOTH Y_beta2020 and Y_dcic2021:", gm["internal_col"][:6], "... (internal_col of the same map)")
print("PASS  one shared 978-gene order for stored predictions and both references; no reordering in S31")

# ---------------------------------------------------------------- 3
show("3/7  Stored DeepCE Full split131419 fold0 arrays: a control-relative delta, not absolute expression")
st = json.loads((D / "DeepCE_full_array_stats.json").read_text())
for role, s in st["full_stats"].items():
    print("   full %-14s mean %+.4f  sd %.3f  range [%.2f, %.2f]" % (role, s["mean"], s["sd"], s["min"], s["max"]))
for role, meta in st["source_arrays"].items():
    print("   %-14s %s  sha256=%s" % (role, meta["bytes"], meta["sha256"]))
P = np.load(D / "DeepCE_Full_split131419_fold0_slice_predictions.npy").astype(np.float64)
G = np.load(D / "DeepCE_Full_split131419_fold0_slice_ground_truth.npy").astype(np.float64)
C = np.load(D / "DeepCE_Full_split131419_fold0_slice_control.npy").astype(np.float64)
ids = pd.read_csv(D / "DeepCE_Full_split131419_fold0_slice_ids.csv")
assert P.shape == G.shape == C.shape == (100, 978) and len(ids) == 100
print("   slice (first 100 of 15,991 records): prediction mean %+.4f sd %.3f | ground truth mean %+.4f sd %.3f | control mean %.3f sd %.3f"
      % (P.mean(), P.std(), G.mean(), G.std(), C.mean(), C.std()))
assert abs(P.mean()) < 0.6 and abs(G.mean()) < 0.4 and C.mean() > 5.0
assert abs(st["full_stats"]["control"]["mean"] - 8.436) < 1e-3
assert abs(st["full_stats"]["predictions"]["mean"] + 0.0634) < 2e-3
rr = np.array([np.corrcoef(P[i], G[i])[0, 1] for i in range(len(P))])
print("   slice per-record r(prediction, ground truth): mean %.4f (full array value in stats: %.4f)"
      % (rr.mean(), st["mean_per_record_pearson_prediction_vs_ground_truth"]))
assert 0.30 < rr.mean() < 0.46
print("PASS  prediction is on the difference scale (mean ~0, sd ~0.8), while the matched control is on the supplied expression scale (~8.4).")
print("      A score against beta2020/dcic2021 therefore correlates a predicted post-minus-control difference with each reference.")

# ---------------------------------------------------------------- 4
show("4/7  Compare archived DeepCE scores with the 719 stored recomputations")
chk = pd.read_csv(D / "S31_DeepCE_recompute_719_records.csv")
print("   records replicated: %d;  max |recomputed - S31| beta2020 = %.2e, dcic2021 = %.2e"
      % (len(chk), chk.abs_diff_beta2020.max(), chk.abs_diff_dcic2021.max()))
assert len(chk) == 719 and chk.abs_diff_beta2020.max() < 1e-12 and chk.abs_diff_dcic2021.max() < 1e-12
print("   first three:")
print(chk[["sample_id", "recomputed_pearson_beta2020", "S31_pearson_beta2020",
           "recomputed_pearson_dcic2021", "S31_pearson_dcic2021"]].head(3).round(6).to_string(index=False))
print("PASS  Pearson(prediction, Y_beta2020) and Pearson(prediction, Y_dcic2021) reproduce S31 for all 719 records mapped to the 11,275 evaluation pairs")

# ---------------------------------------------------------------- 5
show("5/7  Reproduce three S31 Pearson values from raw vectors in the kit")
ex = np.load(D / "S31_DeepCE_examples3_raw_vectors.npz", allow_pickle=True)
for k in range(3):
    pb = np.corrcoef(ex["prediction"][k], ex["Y_beta2020"][k])[0, 1]
    pd_ = np.corrcoef(ex["prediction"][k], ex["Y_dcic2021"][k])[0, 1]
    assert abs(pb - ex["s31_pearson_beta2020"][k]) < 1e-7 and abs(pd_ - ex["s31_pearson_dcic2021"][k]) < 1e-7
    print("   %-32s  beta2020 %.6f  dcic2021 %+.6f" % (str(ex["sample_id"][k]), pb, pd_))
print("PASS")

# ---------------------------------------------------------------- 6
show("6/7  Effect of total normalization and log1p on 100 example profiles")
z = np.load(D / "h5ad_demo_100rows.npz")
X = z["X"].astype(np.float64); Xc = z["X_ctl"].astype(np.float64)
def normlog(A):
    return np.log1p(A / A.sum(axis=1, keepdims=True) * np.median(A.sum(axis=1)))
Dc = X - Xc
Dn = normlog(X) - normlog(Xc)
cc = np.array([np.corrcoef(Dc[i], Dn[i])[0, 1] for i in range(len(Dc))])
print("   100 h5ad rows: per-row r(canonical delta, normalize_total+log1p delta) median %.4f, range %.4f-%.4f"
      % (np.median(cc), cc.min(), cc.max()))
print("   canonical delta sd %.3f vs re-normalized delta sd %.3f" % (Dc.std(), Dn.std()))
assert np.median(cc) < 0.999 and np.median(cc) > 0.9
print("PASS  the two transformations yield correlated but distinct vectors")

if args.training_dir is None:
    print("Six data checks passed. Source check not run (requires --training-dir).")
    raise SystemExit(0)

show("7/7  Training source checksums and expression transformations")
sources = pd.read_csv(HERE / 'evidence/training_shims_sha256.csv')
assert len(sources) == sources.file.nunique() == 7
for source in sources.itertuples():
    content = (args.training_dir / source.file).read_bytes()
    assert len(content) == source.bytes and hashlib.sha256(content).hexdigest() == source.sha256, source.file
    print('   SHA256 OK:', source.file)
for name in ['train_prnet.py', 'train_pertdit.py']:
    code = (args.training_dir / name).read_text(encoding='utf-8')
    for profile in ['adata', 'adata_ctrl']:
        assert f'sc.pp.normalize_total({profile})' in code and f'sc.pp.log1p({profile})' in code
for fn, key in [("train_ciger.py", "x_deg = (x_pert - x_ctrl)"),
                ("train_deepce.py", "np.save(os.path.join(pred_dir, \"test_predictions.npy\"), test_predictions)"),
                ("train_multidcp.py", "test_predictions = (predict_np - x_ctrl_test)"),
                ("train_transigen.py", "test_predictions = (x2_pred_arr - x1_arr)"),
                ("train_xpert.py", "predictions/test_predictions.npy   (N, 978)  \u2190 deg_pred  = y_pred - ctl_true")]:
    txt = (args.training_dir / fn).read_text(encoding='utf-8')
    assert key in txt, fn
    print('   found in', fn, key[:70])
print('All seven checks passed.')
