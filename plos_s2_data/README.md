# Seven-model vector check (S31)

This folder is a self-contained check for the question: **what kind of vector did the seven published predictors deliver, and was S31 really computed from those vectors?** Everything needed to run the check is in `data/` and `evidence/`; no network access is used.

Run (Python ≥ 3.9; only numpy and pandas):

```
python verify_sevenmodel_vectors.py
```

Expected last line: `ALL CHECKS PASSED`. The last run is saved in `verify_output.txt`.

## Result in one paragraph

All seven predictors deliver **per-record differential expression vectors** over the 978 landmark genes (one value per gene for one cell line–drug record at 24 h and 10 μM). They do **not** deliver absolute expression profiles, and none delivers a MODZ-z-scored or characteristic-direction signature. Five models (CIGER, DeepCE, MultiDCP, TranSiGen, XPert) use the benchmark's common difference `X_pert − X_ctl` from `l1000_sdst_78453.h5ad`; in that file X behaves like `log2(raw well count + 1)` (values 0–15; median row sum of `2^X − 1` ≈ 1.07 million) and is not library-size normalised. The other two (PRnet, PertDiT) first apply their original per-profile preprocessing — Scanpy `normalize_total` followed by `log1p` to both the perturbed and the control matrix (PertDiT additionally clips both at 1,000) — and only then subtract the control. Their stored "delta" is therefore on a **model-specific normalised-log scale**, not the canonical one. All seven use the same matched control `obsm['X_ctl']`, and the 978-gene order is identical for the stored predictions and for both references (columns of `Y_beta2020` and `Y_dcic2021` are the same `internal_col` of the 978-gene map).

## What the script checks (all are asserted)

1. **Run index.** `run_index.csv` (175 runs) records `target_space` per run. In the `Full` condition, CIGER / DeepCE / MultiDCP / TranSiGen / XPert are `canonical_expression_delta` (45 runs), PRnet / PertDiT are `model_specific_normalized_log_expression_delta` (10 runs). `Full` is the benchmark's drug-feature condition (the ablations are `Zero` / `Shuffle`), not a vector type.
2. **Input file facts.** `h5ad_facts.json` was exported from `l1000_sdst_78453.h5ad`: shape 78,453 × 978; `pert_time=24.0 h`, `pert_dose=10.0 uM`, `pert_type=trt_cp`; X range and count-scale; `h5ad_var_gene_symbol_978.txt` equals `landmark_symbols` of the 978-gene map, which is the column list of both reference matrices.
3. **Stored arrays, DeepCE Full split131419 fold0.** The predictions (`4d806…npy`, 15,991 × 978) have mean −0.063 and SD 0.82; ground truth has mean −0.008 and SD 0.71; the matched control has mean 8.436 and SD 2.21. So the stored prediction is a difference, not absolute expression. Mean per-record Pearson with ground truth = 0.3967 (`run_index` `pcc_saved` 0.3980).
4. **S31 recomputation.** For the 719 DeepCE fold-0 records that map onto the 11,275 common evaluation pairs, Pearson correlations of the stored prediction with `Y_beta2020` / `Y_dcic2021` reproduce S31 to ≤ 1e-16 (`S31_DeepCE_recompute_719_records.csv`).
5. **Raw-vector examples.** `S31_DeepCE_examples3_raw_vectors.npz` contains three prediction rows and their two reference rows; the script recomputes the three S31 values from these vectors and matches them.
6. **PRnet/PertDiT normalization changes the vector.** On 100 h5ad rows, the canonical delta and the `normalize_total + log1p` delta have per-row Pearson median 0.9776 (0.887–0.987) and very different SDs (0.71 vs 0.08): strongly related but not the same quantity.
7. **Code copies.** The seven training shims are in `evidence/training_shims/` with SHA-256 values in `evidence/training_shims_sha256.csv`. `CODE_EVIDENCE.md` quotes the relevant lines: five subtract `x_ctrl` from raw `X`; `train_prnet.py` (lines ~121–140, 383–385) and `train_pertdit.py` (~147–165, 438–440) call `normalize_total` + `log1p` before the subtraction. XPert's saved vector is documented as `deg_pred = y_pred - ctl_true` (line 144).

## What is not in this folder, and how to check it from the public archive

The full prediction archive is about 9.3 GB and is not duplicated here. It is the benchmark release `benchmark_predictions.zip` (Zenodo, DOI 10.5281/zenodo.22095049) of Bai, Prince and Nitschke, *Deep learning models for chemical perturbation prediction do not yet utilise drug molecular features* (bioRxiv 2026.05.13.724458; code: `github.com/baijinming97/drug-perturbation-benchmark`). `asset_index.csv` lists, for every run, the archive-internal path, byte size and SHA-256 of `predictions`, `ground_truth`, `control`, `test_identities` and `train_perturbed_mean`.

To redo the array-level checks for PRnet/PertDiT after extracting `benchmark_predictions.zip`:

- use `asset_index.csv` to locate the `Full`, split 131419 fold `test_predictions.npy` and `test_identities.csv` for the model;
- its `ground_truth` is named `PRnet_split131419_fold0_test_ground_truth.npy` (SHA-256 starts `ffd7a529`), not the shared `canonical_…` file used by the five canonical models: an independent flag that these two runs were evaluated in a different target space;
- for a check of the target itself, compute `log1p(normalize_total(X)) − log1p(normalize_total(X_ctl))` from `data/…h5ad` and compare with that ground-truth file (PertDiT also applies a `[0, 1000]` clip first); it should match instead of `X − X_ctl`.

The submission's S31 values by themselves (Pearson numbers only) do not show which vector was scored. This kit supplies the missing link for one model at raw-array level and records the source-level facts for all seven.

## Files

| file | content |
|---|---|
| `verify_sevenmodel_vectors.py` | portable check, exits 0 only if all pass |
| `data/run_index.csv` | 175 benchmark runs with `condition`, `target_space`, seeds, upstream commit |
| `data/asset_index.csv` | archive paths and SHA-256 of predictions/ground truth/control/identities per run |
| `data/h5ad_facts.json` | shape, fixed conditions, sampled X scale, SHA-256 of `l1000_sdst_78453.h5ad` |
| `data/gene_order_landmarks_978.json` | the 978 landmark map (`landmark_symbols`, `internal_col`) |
| `data/h5ad_var_gene_symbol_978.txt` | gene symbols exactly as stored in h5ad `var` |
| `data/h5ad_demo_100rows.npz` | 100 h5ad `X` and `X_ctl` rows for the normalization illustration |
| `data/DeepCE_Full_split131419_fold0_slice_*.npy` | first 100 predictions / ground truth / control rows of that run |
| `data/DeepCE_full_array_stats.json` | full-array statistics and SHA-256 of the four source arrays |
| `data/S31_DeepCE_recompute_719_records.csv` | per-record recomputation vs S31 |
| `data/S31_DeepCE_examples3_raw_vectors.npz` | three raw prediction/reference vectors and their S31 values |
| `evidence/training_shims/` | copies of the seven training shims |
| `evidence/training_shims_sha256.csv` | SHA-256 and sizes of the copies |
| `CODE_EVIDENCE.md` | quoted lines and interpretation |

## Suggested wording for the manuscript (Methods, with the seven-predictor sentence)

> The seven predictors delivered per-record differential vectors over the 978 landmark genes, not absolute expression profiles or processed signatures. For CIGER, DeepCE, MultiDCP, TranSiGen and XPert the stored vector is X_pert − X_ctl, where X is log2(raw L1000 count + 1) in the common SDST file (24 h, 10 μM) and X_ctl is the matched control. PRnet and PertDiT applied their own preprocessing (normalize_total followed by log1p to both profiles; PertDiT also clipped at 1,000) before subtracting the control, so their vectors are on a model-specific normalised-log scale. The 978-gene order is identical between the stored predictions and both reference matrices; the subtracted baseline is the same matched control in all seven models. Because the two scales differ nonlinearly, the seven-model comparison is reported as an exploratory stress test of published outputs and is not used to recommend one architecture over another.
