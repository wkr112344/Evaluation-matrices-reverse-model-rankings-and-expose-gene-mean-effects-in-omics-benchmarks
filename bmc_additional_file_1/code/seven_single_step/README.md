# Single-step reconstruction for the seven published predictors (Tables S48–S52, S54, S55 and S57)

Inputs: the benchmark prediction archive `benchmark_predictions.zip` [28] (https://doi.org/10.5281/zenodo.22095049) (BENCH_PRED_ZIP), the study repository `zenodo/source_data` (REPO_SOURCE_DATA) and the outputs of code/single_step/ (SINGLE_STEP_OUT: eval_signatures.csv, sig_beta2020_modz_978.npy, sig_dcic2021_cd_978.npy, Y_gse92742_11275x978.npy). Outputs go to SEVEN_SS_OUT.

Order: extract.py (reads the Full-condition predictions of the five test folds, keeps for each model the run that reproduces table S31; TranSiGen uses a different seed per fold, XPert seed 1729) → seven_simul.py (S48, S48b; simultaneous 95% intervals as in S34, 20,000 paired drug resamples, critical value over 84 contrasts) → seven_sweep.py (S49, S49b; MODZ→CD mixture, 2,000 drug resamples, seed 20261216). → target_strata.py (S50; records stratified by r(target, MODZ) − r(target, CD), run after extract.py). → shared_response.py (S51, S51b–S51d; also needs REPO_SOURCE_DATA) → signature_search.py (S52, S52b).

After extract.py, run seven_simul_family.py for Table S48c and shared_response_gse92742.py for Table S51e, and exchange_gain_ci.py for Table S51f. Run signature_search_24h_10uM.py for Table S52c. For Tables S56a and S56b, run `python code/seven_single_step/breadth.py Additional_file_1.zip --out output_directory`; it needs only the zip file. Run matched_24h_10uM.py for Table S55. It uses the same 3,602 records for all four reference profiles and reports one 84-contrast family. The original 84 contrasts in S48 refer to a different set of four profiles.

For Table S54, run `python code/seven_single_step/restriction_24h_10uM.py Additional_file_1.zip output_directory` from the extracted root, using the path to the original zip file. Its ranks.csv and contrasts.csv correspond to the two values in the part column of S54.

Run benchmark_targets.py for Tables S57–S57c; it needs benchmark_predictions.zip and the Table S31 file in this archive:
```bash
python code/seven_single_step/benchmark_targets.py --archive benchmark_predictions.zip --af1-root . --out reproduced_S57
```
It scores the archived predictions against each model's archived benchmark target, beta2020 and dcic2021 on the same 3,603 records. r_sdst_canonical gives the common-scale sensitivity using the canonical target for every model, and S57_target_runs.csv records run provenance.

Run from the root of the extracted archive for S36b:
```bash
python code/seven_single_step/restrictions_npc_s26.py --af1-root . --out reproduced_s36b
```
To plot Fig. S4 after breadth.py, use the path to its output folder in the following command:
```bash
python code/plot_figS10_breadth.py --cells output_directory/cell_lines.csv --pairs output_directory/pair_changes.csv --out FigS4.pdf
```
The 84-contrast calibration in S48 covers beta2020, GSE92742 MODZ, rebuilt CD and dcic2021. Additional columns for rebuilt MODZ and the mixtures use the same multiplier but fall outside that family. See S48c for simultaneous inference including rebuilt MODZ.

S58 (repaired-matrix sensitivity) supporting files are in detail/ (CD integrity manifest, repair log, full model scores, full pairwise contrasts). Run `python code/seven_single_step/reproduce_S58.py --af1-root .` to check the S58 summary rows and detail tables against S43, S44b, S48 and S48c. With a local repaired cp_coeff_mat.gctx, add `--repaired-gctx <path>` (and `--scan` with h5py) to verify its MD5/SHA256 and all 257 HDF5 row blocks.
