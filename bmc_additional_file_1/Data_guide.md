# Data guide

Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark

The archive contains the numbered tables in 53 files in csv/ and 15 record-level, audit or list files in detail/. Table labels retain the source numbering for reproducibility and therefore are not consecutive. See Supplementary_table_index.md for the 21 thematic groups. See Table_notes.md for what each table measures. The later supplementary tables use the original scores or public source files as inputs.

## Reading conventions

- Files are UTF-8 CSV with one header row; some files include a UTF-8 byte-order mark.
- Pearson, Spearman, cosine, and their differences or interactions are dimensionless. Rank and overlap columns contain ranks or counts; retention and Jaccard columns contain fractions unless `_pct` specifies a percentage.
- `ci_low`/`ci_high` and `ci95_low`/`ci95_high` denote interval endpoints; `p2_5`/`p97_5` denote empirical percentile endpoints. Their resampling units and interpretation follow the corresponding caption. `B` and `rounds` identify resampling counts, and `seed` records the seed when supplied.
- `reference`, `eval`, and `evaluation_matrix` identify the scoring reference. `arm` or a model-name suffix identifies the training target. For LINCS, `beta2020` and `MODZ` refer to the beta release, and `dcic2021` and `CD` refer to the DCIC release.
- Empty cells and `NA` must not be read as zero; they indicate an undefined or inapplicable value.

## Detail-file crosswalk

The numeric prefix in a detail filename identifies the numbered table or figure the file supports; a trailing letter (e.g. `S23b`) marks a second or further file for the same parent. Table S21 is the LINCS crossed-bootstrap summary. Intervals in S43, S44, S44b, S45 and S45b come from 2,000 crossed drug and cell-line bootstrap draws in which a drug drawn k times counts k times: each drug is averaged over its sampled cell lines, and the statistic is the mean over all drawn copies of drugs with at least one sampled cell line (code/single_step/crossed.py). Table S21 uses the same estimator; S40–S42, S46 and S46b weight records by the product of the drug and cell-line counts.

| File | Analysis | Data rows |
| --- | --- | ---: |
| `csv/Supplementary Material - S1_weighting_and_metrics.csv` | Table S1 | 9 |
| `csv/Supplementary Material - S2_leave_one_cell_out.csv` | Table S2 | 63 |
| `csv/Supplementary Material - S20_lincs_perdrug_raw_vs.csv` | Table S20 | 24,444 |
| `csv/Supplementary Material - S21_lincs_crossed_bootstrap.csv` | Table S21 | 20 |
| `csv/Supplementary Material - S23_signature_pair_summary.csv` | Table S23 | 10 |
| `csv/Supplementary Material - S27_matrix_swap_reporting.csv` | Table S27 | 28 |
| `csv/Supplementary Material - S30_lincs_adaptation_overlap.csv` | Table S30 | 2,037 |
| `csv/Supplementary Material - S31_seven_model_per_record.csv` | Table S31 | 25,221 |
| `csv/Supplementary Material - S32_g2cp_contrasts.csv` | Table S32 | 6 |
| `csv/Supplementary Material - S33_seven_model_ranks.csv` | Table S33 | 7 |
| `csv/Supplementary Material - S34_paired_contrasts.csv` | Table S34 | 21 |
| `csv/Supplementary Material - S35_omission_checks.csv` | Table S35 | 36 |
| `csv/Supplementary Material - S36_record_restrictions.csv` | Table S36 | 28 |
| `csv/Supplementary Material - S36b_record_restriction_contrasts.csv` | Table S36 companion | 63 |
| `detail/Supplementary Material - S36_prefilter_drugs.csv` | Table S36 companion: drug list for the prefilter sensitivity set | 1,391 |
| `detail/Supplementary Material - S26_per_row_pearson.csv` | Table S26: per-record correlations used for S36 exclusions | 7,170 |
| `csv/Supplementary Material - S38_g2cp_holdout_drug_classes.csv` | Table S38 | 192 |
| `csv/Supplementary Material - S39_seven_model_pair_classes.csv` | Table S39 | 21 |
| `csv/Supplementary Material - S40_lincs_record_geometry.csv` | Table S40 | 11,275 |
| `csv/Supplementary Material - S41_reference_agreement_quartiles.csv` | Table S41 | 16 |
| `csv/Supplementary Material - S41b_reference_agreement_summary.csv` | Table S41 companion | 4 |
| `csv/Supplementary Material - S42_seven_model_reference_agreement.csv` | Table S42 | 21 |
| `csv/Supplementary Material - S43_single_step_reference_arms.csv` | Table S43 | 13 |
| `csv/Supplementary Material - S44_modz_cd_mixture.csv` | Table S44 | 42 |
| `csv/Supplementary Material - S44b_modz_cd_mixture_crossover.csv` | Table S44 companion | 2 |
| `csv/Supplementary Material - S45_release_vs_method_leads.csv` | Table S45 | 7 |
| `csv/Supplementary Material - S45b_release_vs_method_differing_pairs.csv` | Table S45 companion | 9 |
| `csv/Supplementary Material - S46_matched_agreement_by_rho.csv` | Table S46 | 8 |
| `csv/Supplementary Material - S46b_matched_agreement_summary.csv` | Table S46 companion | 1 |
| `csv/Supplementary Material - S47_seven_model_classes_benchmark_targets.csv` | Table S47 | 21 |
| `csv/Supplementary Material - S48_seven_model_single_step_pairs.csv` | Table S48 | 21 |
| `csv/Supplementary Material - S48b_seven_model_single_step_ranks.csv` | Table S48 companion | 7 |
| `csv/Supplementary Material - S49_seven_model_modz_cd_mixture.csv` | Table S49 | 21 |
| `csv/Supplementary Material - S49b_multidcp_crossover_t.csv` | Table S49 companion | 6 |
| `csv/Supplementary Material - S50_training_target_proximity_strata.csv` | Table S50 | 6 |
| `detail/Supplementary Material - S23_signature_pair_audit.csv` | Table S23: signature membership by cell–drug pair | 11,274 |
| `detail/Supplementary Material - S23b_beta_matrix_vs_dcic_gctx.csv` | Table S23: beta matrix membership versus DCIC GCTX | 11,274 |
| `detail/Supplementary Material - S23b_summary.csv` | Table S23: counterpart audit summary | 9 |
| `csv/Supplementary Material - S48c_simultaneous_family_check.csv` | Table S48c | 5 |
| `csv/Supplementary Material - S51_shared_response_fraction.csv` | Table S51 | 4 |
| `csv/Supplementary Material - S51b_shared_response_seven_scores.csv` | Table S51b | 7 |
| `csv/Supplementary Material - S51c_shared_response_multidcp_rank.csv` | Table S51c | 8 |
| `csv/Supplementary Material - S51d_shared_response_g2cp_lead.csv` | Table S51d | 8 |
| `csv/Supplementary Material - S51e_shared_response_gse92742.csv` | Table S51e | 6 |
| `csv/Supplementary Material - S52_signature_search_choice.csv` | Table S52 | 6 |
| `csv/Supplementary Material - S52b_signature_search_models.csv` | Table S52b | 7 |
| `csv/Supplementary Material - S52c_signature_search_24h_10uM.csv` | Table S52c | 26 |
| `csv/Supplementary Material - S53_sciplex3_construction_test.csv` | Table S53 | 72 |
| `csv/Supplementary Material - S53b_sciplex3_exclude_all_doses.csv` | Table S53b | 96 |
| `csv/Supplementary Material - S54_24h_10uM_restriction.csv` | Table S54 | 84 |
| `csv/Supplementary Material - S51f_shared_response_exchange_gains.csv` | Table S51f | 21 |
| `csv/Supplementary Material - S56a_cell_line_reversals.csv` | Table S56a | 264 |
| `csv/Supplementary Material - S56b_score_gap_changes.csv` | Table S56b | 63 |
| `csv/Supplementary Material - S55_matched_24h_10uM.csv` | Table S55 | 30 |
| `csv/Supplementary Material - S57_benchmark_target_per_record.csv` | Table S57 | 25,221 |
| `csv/Supplementary Material - S57b_benchmark_target_model_scores.csv` | Table S57b | 7 |
| `csv/Supplementary Material - S57c_benchmark_target_pairwise_contrasts.csv` | Table S57c | 21 |
| `csv/Supplementary Material - S58_cd_full_matrix_sensitivity.csv` | Table S58 | 22 |
| `detail/Supplementary Material - S58_CD_integrity_manifest.csv` | Table S58: CD source, sizes and checksums | 14 |
| `detail/Supplementary Material - S58_full_model_scores.csv` | Table S58: model scores and ranks before/after repaired-matrix reanalysis | 56 |
| `detail/Supplementary Material - S58_full_pairwise_contrasts.csv` | Table S58: 21 pairwise contrasts with simultaneous intervals on the repaired matrix | 21 |
| `detail/Supplementary Material - S57_target_runs.csv` | Table S57: model/run provenance | 35 |
| `detail/Supplementary Material - S43_signature_identifiers.csv` | Table S43 | 31,008 |
| `detail/Supplementary Material - S43_signature_identifiers_frozen.csv` | Table S58: archived frozen-subset `dcic_readable` mask for the S43 signatures (30,647 readable; 11,236 pairs) | 31,008 |
| `detail/Supplementary Material - S45_gse92742_signature_identifiers.csv` | Table S45 | 19,916 |
| `detail/Supplementary Material - S50_target_correlations.csv` | Table S50 | 3,602 |
| `detail/Supplementary Material - S52_retrieval_records.csv` | Table S52 | 48,888 |
| `detail/Supplementary Material - S55_record_scores.csv` | Table S55 | 25,214 |

## Fields by file

**csv/Supplementary Material - S1_weighting_and_metrics.csv**

`metric`, `weighting`, `n_units`, `beta_mean`, `dcic_mean`, `delta`, `ci_low`, `ci_high`, `n_positive`, `min_delta`, `max_delta`.

**csv/Supplementary Material - S20_lincs_perdrug_raw_vs.csv**

`predictor`, `arm`, `analysis`, `reference`, `drug`, `pearson`.

**csv/Supplementary Material - S21_lincs_crossed_bootstrap.csv**

`quantity`, `arm`, `reference`, `analysis`, `point_estimate`, `boot_mean`, `ci_low`, `ci_high`, `sd`, `fraction_positive`, `fraction_negative`, `rounds`.

**csv/Supplementary Material - S23_signature_pair_summary.csv**

`category`, `value`.




**csv/Supplementary Material - S27_matrix_swap_reporting.csv**

`no`, `study`, `prediction_endpoint`, `lincs_evaluation_reference`, `reported_model_comparisons`, `reference_swap_reported_in_examined_materials`, `reason_if_not`, `source_url`.

**csv/Supplementary Material - S30_lincs_adaptation_overlap.csv**

`drug`, `stratum`, `no_identical_fingerprint_in_adaptation_training`, `pcc_beta2020_978`, `pcc_dcic2021_978`, `difference_978`, `pcc_beta2020_12328`, `pcc_dcic2021_12328`, `difference_12328`.

`stratum` is `adaptation_training` (drug in the 32,039-drug adaptation vocabulary but not among the 3,204 held out; 28,835 drugs) or `adaptation_holdout` (the 3,204 held-out drugs, seed 0). `no_identical_fingerprint_in_adaptation_training` is 1 when no adaptation-training drug shares an identical ECFP4 fingerprint, which is only possible within the holdout. Differences are beta2020 minus dcic2021 per drug; the 978-gene axis is the primary one used in the main text and the 12,328-gene axis is the full signature space.

**csv/Supplementary Material - S31_seven_model_per_record.csv**

`model`, `fold`, `sample_id`, `cell`, `drug`, `pearson_beta2020`, `pearson_dcic2021`, `difference`.

One row per test record shared with the aligned evaluation matrices, for the seven additional models in the `Full` condition on split 131419: a record is scored once even when the model predicts it in more than one fold. `pearson_beta2020` and `pearson_dcic2021` are the correlations between the model's predicted profile and the two reference profiles across the 978 landmark genes; `difference` is beta2020 minus dcic2021. Drug-weighted means were calculated over 686 drugs per model; the model-level summary is in `source_data/B_sevenmodel.csv` of the archived snapshot.

**csv/Supplementary Material - S2_leave_one_cell_out.csv**

`omitted_cell`, `remaining_rows`, `remaining_drugs`, `drug_weighted_delta`.

**detail/Supplementary Material - S23_signature_pair_audit.csv**

`cell`, `drug`, `relation`, `n_sig_beta2020`, `n_sig_dcic2021`, `n_shared_sig`, `n_only_beta2020`, `n_only_dcic2021`.

**detail/Supplementary Material - S23b_beta_matrix_vs_dcic_gctx.csv**

`cell`, `drug`, `relation`, `in_eval_set`, `n_sig_beta_matrix`, `n_sig_dcic_gctx`, `n_shared_sig`, `n_only_beta`, `n_only_dcic`.

**detail/Supplementary Material - S23b_summary.csv**

`category`, `value`.







**csv/Supplementary Material - S32_g2cp_contrasts.csv**

`scale`, `subset`, `drugs`, `beta_trained_on_beta`, `beta_trained_on_dcic`, `dcic_trained_on_beta`, `dcic_trained_on_dcic`, `n_beta_wins_beta_and_dcic_wins_dcic`, `n_reverse_direction`, `D_beta_estimate`, `D_beta_lo95`, `D_beta_hi95`, `D_dcic_estimate`, `D_dcic_lo95`, `D_dcic_hi95`, `interaction_estimate`, `interaction_lo95`, `interaction_hi95`.

**csv/Supplementary Material - S33_seven_model_ranks.csv**

`model`, `beta2020_PCC`, `beta2020_rank`, `beta2020_first_fraction`, `beta2020_last_fraction`, `dcic2021_PCC`, `dcic2021_rank`, `dcic2021_first_fraction`, `dcic2021_last_fraction`.

**csv/Supplementary Material - S34_paired_contrasts.csv**

`model_A`, `model_B`, `beta2020_A_minus_B`, `beta2020_simultaneous_lo95`, `beta2020_simultaneous_hi95`, `dcic2021_A_minus_B`, `dcic2021_simultaneous_lo95`, `dcic2021_simultaneous_hi95`, `reversed_point_order`, `opposite_signs_supported_by_bands`.

**csv/Supplementary Material - S35_omission_checks.csv**

`excluded_group`, `excluded_value`, `drugs`, `MultiDCP_rank_beta`, `MultiDCP_rank_dcic`, `MultiDCP_minus_TranSiGen_beta`, `MultiDCP_minus_TranSiGen_dcic`.

**csv/Supplementary Material - S36_record_restrictions.csv**

`subset`, `n_records_per_model`, `n_drugs`, `model`, `beta2020`, `dcic2021`, `rank_beta2020`, `rank_dcic2021`.

**csv/Supplementary Material - S36b_record_restriction_contrasts.csv**

`subset`, `n_records_per_model`, `n_drugs`, `critical_value`, `beta2020_leader`, `comparator`, `beta2020_difference`, `beta2020_lo95`, `beta2020_hi95`, `dcic2021_difference`, `dcic2021_lo95`, `dcic2021_hi95`, `point_order_reversed`, `evidence_class`. Subsets are exclude_NPC, exclude_S26_drugs and exclude_NPC_and_S26_drugs; 21 pairs each.


**csv/Supplementary Material - S38_g2cp_holdout_drug_classes.csv**

`drug`, `beta_trained_beta2020`, `beta_trained_dcic2021`, `dcic_trained_beta2020`, `dcic_trained_dcic2021`, `D_beta2020`, `D_dcic2021`, `interaction`, `score_change_class`, `specified_crossover`, `opposite_crossover`, `specified_crossover_centered`.

192 rows, one per adaptation holdout. `beta_trained` and `dcic_trained` are the beta-adapted and dcic-adapted versions in the manuscript.

**csv/Supplementary Material - S39_seven_model_pair_classes.csv**

`beta2020_leader`, `comparator`, `beta2020_difference`, `beta2020_lo95`, `beta2020_hi95`, `dcic2021_difference`, `dcic2021_lo95`, `dcic2021_hi95`, `point_order_reversed`, `evidence_class`.

21 rows, one per model pair, oriented so the model leading against beta2020 comes first.

**detail/Supplementary Material - S36_prefilter_drugs.csv**

`drug`.

1,391 drug identifiers used to define the prefilter restriction in Tables S36 and S36b. The list is retained from an earlier SDST screen; only the drug identities are used here.

## Tables S51–S53

**csv/Supplementary Material - S51_shared_response_fraction.csv** `record_set`, `reference`, `mean_cos_with_shared`, `lo95`, `hi95`. Mean cosine between each rebuilt reference and the leave-one-out mean of the other references of its cell line.

**csv/Supplementary Material - S51b_shared_response_seven_scores.csv** Drug-mean Pearson correlation of each of the seven models (rows) against MODZ, CD and references built from their shared and remaining components (columns).

**csv/Supplementary Material - S51c_shared_response_multidcp_rank.csv** `arm`, `MultiDCP_rank`, `MultiDCP_score`, `pairs_MultiDCP_ahead_CI`, `pairs_MultiDCP_behind_CI` (number of the six MultiDCP pairs whose 95% drug-bootstrap interval excludes zero in each direction).

**csv/Supplementary Material - S51d_shared_response_g2cp_lead.csv** `arm`, `lead`, `lo95`, `hi95`. Lead of the beta-adapted over the dcic-adapted G2CP version.

**csv/Supplementary Material - S51f_shared_response_exchange_gains.csv** `part`, `residual`, `model`, `gain`, `lo95`, `hi95`. Exchange gains of the seven models with drug-bootstrap intervals, and summary statistics (part = summary; `gain` holds the value).

**csv/Supplementary Material - S52_signature_search_choice.csv** `benchmark_reference`, `search_library`, `benchmark_first_choice`, `task_best`, `spearman` with `spearman_lo95`/`spearman_hi95`, `task_loss_of_first_choice` with `loss_lo95`/`loss_hi95`, `p_first_choice_is_task_worst`.

**csv/Supplementary Material - S52b_signature_search_models.csv** Per model: benchmark correlation against MODZ, CD and MODZ without the shared response, and top-5% retrieval rate in the MODZ and CD libraries.

**csv/Supplementary Material - S52c_signature_search_24h_10uM.csv** `part` (choice or models), `arm`, `records`, `drugs`; choice rows add the S52 columns; models rows add `model`, `corr_*`, `top5_*` and `cells`. Blank fields are inapplicable to that part.

**csv/Supplementary Material - S56a_cell_line_reversals.csv** `part`, `cell`; MultiDCP_TranSiGen rows give `n_drugs`, `top_beta`, `top_dcic`, `top_beta_no_M`, `top_dcic_no_M`, `MT_beta`, `MT_dcic`, interval endpoints, `critical504`, `MT_point_flip`, `MT_supported_flip`; all_pairs rows give `A`, `B`, `beta_gap`, `dcic_gap`, interval endpoints and `supported_flip`.

**csv/Supplementary Material - S56b_score_gap_changes.csv** `subset`, `records`, `drugs`, `A`, `B`, `with_MultiDCP`, `gap_beta`, `gap_dcic`, `point_flip`, `gap_change`, `lo95`, `hi95`, `critical63`, `change_supported`.

**csv/Supplementary Material - S57_benchmark_target_per_record.csv** `model`, `fold`, `sample_id`, `cell`, `drug`, `run_id`, `target_space`, `r_sdst`, `r_sdst_canonical`, `r_modz`, `r_cd`. Per-record Pearson correlations across 978 genes for 25,221 model-record rows.

**csv/Supplementary Material - S57b_benchmark_target_model_scores.csv** `model`, `r_sdst_mean`, `r_sdst_lo95`, `r_sdst_hi95`, `r_sdst_rank`, `r_sdst_canonical_*`, `r_modz_*`, `r_cd_*`, `n_records`, `n_drugs`. Drug-weighted mean Pearson correlations over 686 drugs, with marginal 95% percentile intervals and ranks.

**csv/Supplementary Material - S57c_benchmark_target_pairwise_contrasts.csv** `model_A`, `model_B`; for `r_sdst`, `r_modz` and `r_cd`: `*_A_minus_B`, `*_lo95_simultaneous`, `*_hi95_simultaneous`, `*_sign_simultaneous`, `*_lo95_marginal`, `*_hi95_marginal`; plus `flip_sdst_vs_modz` and `flip_sdst_vs_cd`. Simultaneous intervals cover 63 contrasts (21 pairs × three primary endpoints).

**detail/Supplementary Material - S50_target_correlations.csv** `fold`, `sample_id`, `cell`, `drug`, `r_target_MODZ`, `r_target_CD`, `delta`. Target correlations with rebuilt references; delta = r_target_MODZ − r_target_CD.

**detail/Supplementary Material - S52_retrieval_records.csv** `fold`, `sample_id`, `cell`, `drug`, `model`, `library`, `candidates`, `rank`, `tied_others`, `hit_top5pct`. One-based rank counts strictly higher scores plus one. tied_others excludes the correct drug. hit_top5pct = 1 if (rank − 1)/(candidates − 1) ≤ 0.05.

**detail/Supplementary Material - S55_record_scores.csv** `fold`, `sample_id`, `cell`, `drug`, `n_all`, `n_matched`, `model`, `MODZ_all`, `CD_all`, `MODZ_24h10uM`, `CD_24h10uM`. Signature counts per record before and after matching and the four Pearson scores per model. Counts repeat across models.

**detail/Supplementary Material - S57_target_runs.csv** `model`, `fold`, `run_id`, `training_seed`, `target_space`, `n_records`, `prediction_sha256`, `ground_truth_sha256`, `prediction_original_name`, `ground_truth_original_name`.

**csv/Supplementary Material - S58_cd_full_matrix_sensitivity.csv** `comparison`, `record_set`, `dataset` (frozen or full_matrix), `n_pairs`, `n_drugs`, `metric`, `value`, `lo95`, `hi95`. Summary rows comparing the repaired-matrix reanalysis with the earlier frozen subset (dataset full_matrix denotes the repaired matrix): S43 and S44b rows use the G2CP pair counts (11,236/11,274 pairs; 1027/1033 holdout pairs; 2,037/192 drugs), and S48 and S48c rows use the seven-model record counts (3,569/3,602 records; 686 drugs).

**detail/Supplementary Material - S58_CD_integrity_manifest.csv** `key`, `value`. Public source URL, byte length, HDF5 shape/chunks, final analysis copy MD5/SHA256 and validation totals.


**detail/Supplementary Material - S58_full_model_scores.csv** `model`, `reference` (beta2020, rebuilt_MODZ, GSE92742_MODZ, rebuilt_CD_only_change, dcic2021, mixture_t0.25, mixture_t0.5, mixture_t0.75), `frozen_mean`, `full_mean`, `frozen_rank`, `full_rank`. 56 rows (7 models × 8 references).

**detail/Supplementary Material - S58_full_pairwise_contrasts.csv** Same columns as csv/Supplementary Material - S48_seven_model_single_step_pairs.csv: the 21 pairwise contrasts and simultaneous 95% intervals on the repaired matrix for each reference and mixture, plus the three class columns.

The 11,275-row reconstructed dcic2021 matrix averages the readable CD signatures of every pair; the one pair with six signatures lacking CD identifiers still has readable signatures. The S43 detail file records the repaired-matrix flags (31,002 readable, 6 not); the `_frozen.csv` companion records the earlier frozen-subset flags (30,647 readable) used only for Table S58. Complete-pair analyses (S43, S48, S48c) additionally require every selected signature to have a CD counterpart and therefore use 11,274 pairs / 3,602 seven-model records. Validate the S58 records with `python code/seven_single_step/reproduce_S58.py --af1-root .`.

**csv/Supplementary Material - S53_sciplex3_construction_test.csv** `subset` (all doses or 10 μM), `algorithm`, `comparison`, `cd_shrinkage`, `quantity` (shared_cos; SHARED and TRANSFER scores; their difference), `estimate`, `lo95`, `hi95`, `records`, `drugs`.

S51 and S52 use 3,492 records in 12 cell lines with at least 20 records (seven models) and 11,196 G2CP pairs in 52 cell lines. S53 uses sci-Plex3 (GEO GSM4150378), 24 h, 970 landmark genes. All post hoc; 2,000 drug resamples, seed 20261216.

## Additional sensitivity analyses

S48c reports the simultaneous interval families. S51e adds GSE92742 on the same records as S51. S51f gives bootstrap intervals for the exchange gains in S51b. S52c repeats the signature search with 24 h, 10 uM signatures only. S56a and S56b examine reversals by cell line and score-gap changes among the other six models. S53b excludes all doses of the target compound when computing the shared response. S54 restricts the eligible records. S55 instead keeps all 3,602 reconstructed records and varies the signatures used for each reference. Filter S55 by part before analysis. The two summary rows give the classifications, seven ranks rows give model means and ranks, and 21 contrasts rows give signed pairwise differences with simultaneous intervals. Blank fields are inapplicable to that part. S57–S57c score each archived model against its archived benchmark target and the two LINCS references on the same 3,603 records. `r_sdst_canonical` gives the common-scale sensitivity using the canonical target for every model.
