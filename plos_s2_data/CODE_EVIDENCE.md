# Code evidence: what vector each predictor produced

Copies of the seven training shims are in `evidence/training_shims/` (SHA-256 in `evidence/training_shims_sha256.csv`). They come from the benchmark repository `baijinming97/drug-perturbation-benchmark`, file path `experiments/_shared/training/`, and are the code that generated the stored predictions indexed by `data/asset_index.csv`. All seven read the same `l1000_sdst_78453.h5ad` (`H5AD_DEFAULT` in each shim).

| model | commit in `run_index.csv` | target space in `run_index.csv` | lines showing the target |
|---|---|---|---|
| CIGER | 81c16f1 | canonical_expression_delta | `x_pert = adata.X` (142), `x_ctrl = adata.obsm['X_ctl']` (145), `x_deg = (x_pert - x_ctrl)` (148) |
| DeepCE | 9b0d04f | canonical_expression_delta | reads X and `obsm['X_ctl']` (178–183); `test_predictions = (predict_np - x_ctrl_test)` (541), ground truth `lb_np - x_ctrl_test` (542) |
| MultiDCP | 36ecdef | canonical_expression_delta | reads X and `obsm['X_ctl']` (423–429); `test_predictions = (predict_np - x_ctrl_test)` (928) |
| TranSiGen | 8ec2218 | canonical_expression_delta | reads X and `obsm['X_ctl']` (109–113); `test_predictions = (x2_pred_arr - x1_arr)` (233), ground truth `(x2_arr - x1_arr)` (234) |
| XPert | d53ff49 | canonical_expression_delta | output documentation (144–147): `deg_pred = y_pred - ctl_true`, `deg_true = y_true - ctl_true`, with `y_true / y_pred / ctl_true` the raw perturbed/control expression |
| PRnet | f19174b | model_specific_normalized_log_expression_delta | **before** reading x_pert and x_ctrl: `sc.pp.normalize_total(adata); sc.pp.log1p(adata)` (122–123) and the same on the control matrix (131–132); `test_predictions = (x_pred_test - x_ctrl_test)` (383) |
| PertDiT | 596d681 | model_specific_normalized_log_expression_delta | `adata.X = np.clip(adata.X, 0, 1e3)` (147), `normalize_total` + `log1p` (148–149); control clipped (156) and normalised/logged (158–159); `test_predictions = (x_pred_test - x_ctrl_test)` (438) |

Key excerpts:

```python
# train_ciger.py 142-148  (same pattern in DeepCE / MultiDCP / TranSiGen / XPert)
x_pert = adata.X
x_ctrl = adata.obsm['X_ctl']
x_deg = (x_pert - x_ctrl).astype(np.float32)

# train_prnet.py 121-132
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)
...
adata_ctrl = anndata.AnnData(X=ctrl_raw.copy())
sc.pp.normalize_total(adata_ctrl)
sc.pp.log1p(adata_ctrl)

# train_pertdit.py 147-159
adata.X = np.clip(adata.X, 0, 1e3)
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)
...
ctrl_raw = np.clip(ctrl_raw, 0, 1e3)
...
sc.pp.normalize_total(adata_ctrl)
sc.pp.log1p(adata_ctrl)
```

At the end of each shim the saved files are `test_predictions.npy` (= model output minus the matched control in that model's own space), `test_ground_truth.npy`, `test_ctrl.npy`; the same names appear in `asset_index.csv` for every run.

`asset_index.csv` also shows the difference in ground-truth identity files:

- CIGER, DeepCE, MultiDCP: `canonical_split131419_fold0_test_ground_truth.npy` (SHA-256 `f91f2fea…`);
- PRnet, PertDiT: `PRnet_split131419_fold0_test_ground_truth.npy` (SHA-256 `ffd7a529…`), i.e. the target in the model-specific normalised space;
- TranSiGen, XPert: their own `test_ground_truth.npy` files (SHA-256 `902c59a3…`); their shims show they are built as `x_pert - x_ctl` in the canonical h5ad.

## Why this matters for S31

The seven-model scores are Pearson correlations between a stored difference vector (978 genes) and the same two reference vectors (`Y_beta2020`, `Y_dcic2021`). For the five canonical models the subtraction and scale are common. For PRnet and PertDiT the stored vector is a difference between two log1p-normalised profiles, a non-linear transform of the canonical profile (per-row correlation with the canonical difference: median 0.978, range 0.887–0.987 on 100 rows). Their seven-model scores are therefore not directly exchangeable with the five canonical models and should be read as an exploratory comparison of the published outputs, as the manuscript states for the seven-model panel.
