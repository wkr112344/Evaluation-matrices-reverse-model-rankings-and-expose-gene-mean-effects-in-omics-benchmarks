# 七模型向量核验包（对应 S31）

用途：让别人在**不联网**的情况下核对「七个模型交出来的到底是哪种向量、S31 是否确实由这些向量算得」。所需文件都在 `data/` 与 `evidence/`。

运行（Python ≥ 3.9，只需 numpy、pandas）：

```
python verify_sevenmodel_vectors.py
```

最后一行应为 `ALL CHECKS PASSED`；上次运行输出存 `verify_output.txt`。

## 一句话结论

七个模型交付的都是**逐记录的 978 个 landmark 基因的差值向量**（一个细胞系–药物记录、24 h、10 µM 下每个基因一个数），不是绝对表达谱，也不是 MODZ/CD 签名。CIGER、DeepCE、MultiDCP、TranSiGen、XPert 五个用共同坐标 `X_pert − X_ctl`（`l1000_sdst_78453.h5ad`；X 的量级与 `log2(原始孔计数+1)` 一致，0–15，`2^X−1` 行和中位 1.07e6，未按文库大小归一化）；**PRnet、PertDiT 两个先按各自原预处理对处理组和对照组都做 `normalize_total` + `log1p`**（PertDiT 还先裁到 [0,1000]）再相减，所以它们的差值在**模型自定义的归一化对数尺度**上。七个模型减去的是同一行的 `obsm['X_ctl']`；978 基因序在 h5ad 与两份参考矩阵列之间完全一致。

## 脚本检查项（每项有断言）

1. `run_index.csv`：175 个 run；`Full` 条件里 5 个 canonical、2 个 model-specific（全表及分组打印）。
2. `h5ad_facts.json` + `h5ad_var_gene_symbol_978.txt` + `gene_order_landmarks_978.json`：24 h、10 µM；X 量级；基因序 978/978 相同。
3. DeepCE Full split131419 fold0 的 100 行切片：预测 mean −0.07、sd 0.81；真值 mean −0.02、sd 0.71；对照 mean 8.51、sd 2.11 → 预测是差值不是绝对表达；与真值逐记录 r 均值 0.34（全量 0.3967）。
4. `S31_DeepCE_recompute_719_records.csv`：719 条记录的 `Pearson(prediction, Y_beta2020/Y_dcic2021)` 与 S31 逐条一致（最大差 ≤1e-16）。
5. `S31_DeepCE_examples3_raw_vectors.npz`：3 条记录的原始向量装在本包内，可从向量现算 Pearson 并复现 S31。
6. `h5ad_demo_100rows.npz`：canonical 差值与 `normalize_total+log1p` 差值的逐行相关中位 0.9776（0.887–0.987）、SD 0.71 vs 0.08 → 两把尺不同。
7. `evidence/training_shims/` 与 `training_shims_sha256.csv`：七个训练 shim 的源码副本，`CODE_EVIDENCE.md` 摘了关键行。

## 不在包里的部分（9.3 GB 全量预测）

全量预测是 Bai/Prince/Nitschke 的基准发布 `benchmark_predictions.zip`（Zenodo DOI 10.5281/zenodo.22095049）。`asset_index.csv` 有每个 run 的 `predictions / ground_truth / control / test_identities` 在包内路径、字节数、SHA-256。要核 PRnet/PertDiT 的数组：按 `asset_index` 取该模型 `Full` 131419 某折的 `test_predictions.npy`、`test_identities.csv`，其 ground truth 文件名是 `PRnet_split131419_fold0_test_ground_truth.npy`（sha 前缀 `ffd7a529`，不是五个 canonical 用的 `canonical_…`），把它与 `log1p(normalize_total(X)) − log1p(normalize_total(X_ctl))`（PertDiT 另加 [0,1000] 截断）对比即可直接验证归一化；与 `X − X_ctl` 对比则不匹配。

## 建议写进正文（Methods 七模型句之后）

> The seven predictors delivered per-record differential vectors over the 978 landmark genes, not absolute expression profiles or processed signatures. For CIGER, DeepCE, MultiDCP, TranSiGen and XPert the stored vector is X_pert − X_ctl, where X is log2(raw L1000 count + 1) in the common SDST file (24 h, 10 μM) and X_ctl is the matched control. PRnet and PertDiT applied their own preprocessing (normalize_total followed by log1p to both profiles; PertDiT also clipped at 1,000) before subtracting the control, so their vectors are on a model-specific normalised-log scale. The 978-gene order is identical between the stored predictions and both reference matrices; the subtracted baseline is the same matched control in all seven models. Because the two scales differ nonlinearly, the seven-model comparison is reported as an exploratory stress test of published outputs and is not used to recommend one architecture over another.

中文：七模型的向量都是逐记录 978 基因的差值向量，不是绝对表达或签名；五个模型（CIGER、DeepCE、MultiDCP、TranSiGen、XPert）用 `X_pert − X_ctl`（X 为 log2(原始计数+1)，24 h、10 µM），PRnet、PertDiT 先做各自 `normalize_total` + `log1p`（PertDiT 先截断 [0,1000]）再减对照，属模型自定义归一化对数尺度；978 基因序与两份参考一致，减的基线都是同一行 `X_ctl`。因尺度非线性不同，七模型对比只作探索性压力测试，不用于推荐模型架构。

## 文件表

| 文件 | 内容 |
|---|---|
| `verify_sevenmodel_vectors.py` | 核验脚本（全部断言通过才退出 0） |
| `data/run_index.csv` | 175 个基准 run 的条件、target_space、种子、上游 commit |
| `data/asset_index.csv` | 每个 run 的预测/真值/对照/样本标识路径与 SHA-256 |
| `data/h5ad_facts.json` | 条件、形状、X 量级、h5ad SHA-256 |
| `data/gene_order_landmarks_978.json` | 978 landmark 映射（`landmark_symbols`、`internal_col`） |
| `data/h5ad_var_gene_symbol_978.txt` | h5ad `var['gene_symbol']` 原样导出 |
| `data/h5ad_demo_100rows.npz` | 100 行 X/X_ctl，用于归一化示意 |
| `data/DeepCE_Full_split131419_fold0_slice_*.npy` | 该 run 前 100 条预测/真值/对照 |
| `data/DeepCE_full_array_stats.json` | 全量数组统计与 4 个源数组 SHA-256 |
| `data/S31_DeepCE_recompute_719_records.csv` | 719 条逐条复算 vs S31 |
| `data/S31_DeepCE_examples3_raw_vectors.npz` | 3 条原始向量与对应 S31 值 |
| `evidence/training_shims/` | 七个训练 shim 源码副本 |
| `CODE_EVIDENCE.md` | 关键行摘录及解释 |
