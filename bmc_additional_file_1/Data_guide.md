# Data guide

Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark

The archive contains 56 numbered tables in 73 files in csv/ and 17 record-level or audit files in detail/. See Table_notes.md for what each table measures. The additional tables (S32–S56) use the original scores or public source files as inputs.

## Reading conventions

- Files are UTF-8 CSV with one header row; some files include a UTF-8 byte-order mark.
- Pearson, Spearman, cosine, and their differences or interactions are dimensionless. Rank and overlap columns contain ranks or counts; retention and Jaccard columns contain fractions unless `_pct` specifies a percentage.
- `ci_low`/`ci_high` and `ci95_low`/`ci95_high` denote interval endpoints; `p2_5`/`p97_5` denote empirical percentile endpoints. Their resampling units and interpretation follow the corresponding caption. `B` and `rounds` identify resampling counts, and `seed` records the seed when supplied.
- `reference`, `eval`, and `evaluation_matrix` identify the scoring reference. `arm` or a model-name suffix identifies the training target. For LINCS, `beta2020` and `MODZ` refer to the beta release, and `dcic2021` and `CD` refer to the DCIC release.
- In the S19 context-rank columns, suffixes `_A` and `_B` denote beta2020 and dcic2021, respectively. `raw` and `zrow` retain the original pathway-scoring labels. The Global analysis uses 2,037 drugs; the disease and pathway contexts use 1,399 drugs.
- In the disease interval-verdict file, `verdict` is `below_range` when the observed value falls below the within-matrix 95% range and `within_range` when it falls inside it. These are comparisons with descriptive empirical ranges.
- Empty cells and `NA` must not be read as zero. For constant gene-mean predictions, within-gene Pearson correlation is undefined. Ridge `alpha` is inapplicable to frozen-network and mean-baseline rows. The observed row in S17c has no within-matrix bootstrap interval.
- S14 `gene_idx` runs from 0 to 17,392 and remains the positional index on the aligned DepMap gene axis. The `gene_symbol` and `entrez_id` columns give the identifier for each index, taken from the gene-axis file used when the aligned matrices were built; the axis is sorted by gene symbol, so `gene_idx` 0 and 17,392 correspond to A1BG and ZZZ3. Values in `r_across_cell` are unchanged.

## Detail-file crosswalk

The numeric prefix in a detail filename identifies the numbered table or figure the file supports; a trailing letter (`S17b`, `S19c`, `S23b`) marks a second or further file for the same parent. Table S21 is the LINCS crossed-bootstrap summary. Intervals in S43, S44, S44b, S45 and S45b come from 2,000 crossed drug and cell-line bootstrap draws in which a drug drawn k times counts k times: each drug is averaged over its sampled cell lines, and the statistic is the mean over all drawn copies of drugs with at least one sampled cell line (code/single_step/crossed.py). Table S21 uses the same estimator; S40–S42, S46 and S46b weight records by the product of the drug and cell-line counts.

| File | Analysis | Data rows |
| --- | --- | ---: |
| `csv/Supplementary Material - S1_weighting_and_metrics.csv` | Table S1 | 9 |
| `csv/Supplementary Material - S2_leave_one_cell_out.csv` | Table S2 | 63 |
| `csv/Supplementary Material - S3_topk_performance_ranking.csv` | Table S3 | 7 |
| `csv/Supplementary Material - S4_depmap_train_gene_mean.csv` | Table S4 | 8 |
| `csv/Supplementary Material - S5_depmap_raw_residualized_2x2.csv` | Table S5 | 40 |
| `csv/Supplementary Material - S6_depmap_interaction_bootstrap.csv` | Table S6 | 2 |
| `csv/Supplementary Material - S7_deepdep_common_grid.csv` | Table S7 | 8 |
| `csv/Supplementary Material - S8_gtex_reference_product_2x2.csv` | Table S8 | 4 |
| `csv/Supplementary Material - S9_depmap_crossed_bootstrap.csv` | Table S9 | 10,000 |
| `csv/Supplementary Material - S10_gtex_donor_medians.csv` | Table S10 | 189 |
| `csv/Supplementary Material - S11_gtex_donor_bootstrap.csv` | Table S11 | 5,000 |
| `csv/Supplementary Material - S12_gtex_tissue_sensitivity.csv` | Table S12 | 68 |
| `csv/Supplementary Material - S13_depmap_positive_control.csv` | Table S13 | 14 |
| `csv/Supplementary Material - S14_depmap_positive_control.csv` | Table S14 | 173,930 |
| `csv/Supplementary Material - S15_depmap_positive_control.csv` | Table S15 | 9 |
| `csv/Supplementary Material - S16_depmap_272cell_consistency.csv` | Table S16 | 11 |
| `csv/Supplementary Material - S17_within_reference_rank.csv` | Table S17 | 5 |
| `csv/Supplementary Material - S18_rank_concordance_summary.csv` | Table S18 | 2 |
| `csv/Supplementary Material - S19_disease_within_reference.csv` | Table S19 | 81 |
| `csv/Supplementary Material - S20_lincs_perdrug_raw_vs.csv` | Table S20 | 24,444 |
| `csv/Supplementary Material - S21_lincs_crossed_bootstrap.csv` | Table S21 | 20 |
| `csv/Supplementary Material - S22_disease_signature_gene.csv` | Table S22 | 3 |
| `csv/Supplementary Material - S23_signature_pair_summary.csv` | Table S23 | 10 |
| `csv/Supplementary Material - S24_paired_advantage_bootstrap.csv` | Table S24 | 3 |
| `csv/Supplementary Material - S25_sdst_beta2020_condition.csv` | Table S25 | 4 |
| `csv/Supplementary Material - S26_unrestricted_substitution.csv` | Table S26 | 6 |
| `csv/Supplementary Material - S27_matrix_swap_reporting.csv` | Table S27 | 28 |
| `csv/Supplementary Material - S28_deepdep_top10_overlap.csv` | Table S28 | 272 |
| `csv/Supplementary Material - S29_depmap_controlled_within.csv` | Table S29 | 4 |
| `csv/Supplementary Material - S30_lincs_adaptation_overlap.csv` | Table S30 | 2,037 |
| `csv/Supplementary Material - S31_seven_model_per_record.csv` | Table S31 | 25,221 |
| `csv/Supplementary Material - S32_g2cp_contrasts.csv` | Table S32 | 6 |
| `csv/Supplementary Material - S33_seven_model_ranks.csv` | Table S33 | 7 |
| `csv/Supplementary Material - S34_paired_contrasts.csv` | Table S34 | 21 |
| `csv/Supplementary Material - S35_omission_checks.csv` | Table S35 | 36 |
| `csv/Supplementary Material - S36_record_restrictions.csv` | Table S36 | 28 |
| `csv/Supplementary Material - S36b_record_restriction_contrasts.csv` | Table S36 companion | 63 |
| `csv/Supplementary Material - S37_s26_s31_overlap_check.csv` | Table S37 | 214 |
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
| `detail/Supplementary Material - S17b_coverage_ge3_rank.csv` | Table S17: coverage of at least three records | 5 |
| `detail/Supplementary Material - S17c_within_reference_spearman.csv` | Table S17 / Fig. S3 (Additional file 3): within-matrix rank correlation | 3 |
| `detail/Supplementary Material - S19_context_panel_drug_ranks.csv` | Fig. S3 (Additional file 3), panel D: disease/pathway drug ranks | 1,399 |
| `detail/Supplementary Material - S19_context_panel_summary.csv` | Fig. S3 (Additional file 3), panel D: disease/pathway summary | 10 |
| `detail/Supplementary Material - S19b_disease_shortlist_boundary.csv` | Table S19: disease-shortlist boundary diagnostics | 6 |
| `detail/Supplementary Material - S19c_disease_direction_check.csv` | Table S19: disease-shortlist direction check | 3 |
| `detail/Supplementary Material - S19d_disease_inside_outside.csv` | Table S19: observed values relative to within-matrix ranges | 54 |
| `detail/Supplementary Material - S23_signature_pair_audit.csv` | Table S23: signature membership by cell–drug pair | 11,274 |
| `detail/Supplementary Material - S23b_beta_matrix_vs_dcic_gctx.csv` | Table S23: beta matrix membership versus DCIC GCTX | 11,274 |
| `detail/Supplementary Material - S23b_summary.csv` | Table S23: counterpart audit summary | 9 |
| `detail/Supplementary Material - S26_matched_vs_mispaired.csv` | Table S26 companion: historical unrestricted scheme A | 6 |
| `detail/Supplementary Material - S26_per_row_pearson.csv` | Table S26 companion: per-record matched correlations | 7,170 |
| `detail/Supplementary Material - S26_permutation_constraint.csv` | Table S26 companion: drug-identity constraint audit | 2 |
| `detail/Supplementary Material - S26_permutation_scheme.csv` | Table S26 companion: schemes A–C | 18 |
| `detail/Supplementary Material - S26_xpert_transigen_matched.csv` | Table S26 companion: matched XPert–TranSiGen summary | 3 |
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
| `detail/Supplementary Material - S43_signature_identifiers.csv` | Table S43 | 31,008 |
| `detail/Supplementary Material - S45_gse92742_signature_identifiers.csv` | Table S45 | 19,916 |

## Fields by file

**csv/Supplementary Material - S10_gtex_donor_medians.csv**

`donor`, `interaction_pearson`, `interaction_spearman`, `adv_R`, `adv_E`.

**csv/Supplementary Material - S11_gtex_donor_bootstrap.csv**

`interaction_pearson`, `interaction_spearman`, `adv_R`, `adv_E`.

**csv/Supplementary Material - S12_gtex_tissue_sensitivity.csv**

`tissue`, `n_samples`, `n_donors`, `interaction_pearson`, `interaction_spearman`, `adv_R`, `adv_E`.

**csv/Supplementary Material - S13_depmap_positive_control.csv**

`model`, `eval`, `n_pc`, `alpha`, `cell_raw_median`, `cell_shift_median`, `cell_zres_median`, `shift_vs_z_corr`, `gene_across_cell_median`, `gene_across_cell_frac_pos`, `n_genes_across`.

**csv/Supplementary Material - S14_depmap_positive_control.csv**

`model`, `eval`, `gene_idx`, `gene_symbol`, `entrez_id`, `n_cells`, `r_across_cell`.

**csv/Supplementary Material - S15_depmap_positive_control.csv**

`metric`, `model`, `point`, `ci95_low`, `ci95_high`, `excludes_zero`, `n_cells`.

**csv/Supplementary Material - S16_depmap_272cell_consistency.csv**

`quantity`, `value`, `source`.

**csv/Supplementary Material - S17_within_reference_rank.csv**

`analysis_set`, `k`, `cross_reference_overlap`, `within_beta_mean`, `within_beta_p2_5`, `within_beta_p97_5`, `within_dcic_mean`, `within_dcic_p2_5`, `within_dcic_p97_5`.

**csv/Supplementary Material - S18_rank_concordance_summary.csv**

`metric`, `value`.

**csv/Supplementary Material - S19_disease_within_reference.csv**

`signature`, `quantity`, `scope`, `mean`, `sd`, `p2_5`, `p97_5`, `n_replicates`, `n_pairs_used`, `pairs_independent`.

**csv/Supplementary Material - S1_weighting_and_metrics.csv**

`metric`, `weighting`, `n_units`, `beta_mean`, `dcic_mean`, `delta`, `ci_low`, `ci_high`, `n_positive`, `min_delta`, `max_delta`.

**csv/Supplementary Material - S20_lincs_perdrug_raw_vs.csv**

`predictor`, `arm`, `analysis`, `reference`, `drug`, `pearson`.

**csv/Supplementary Material - S21_lincs_crossed_bootstrap.csv**

`quantity`, `arm`, `reference`, `analysis`, `point_estimate`, `boot_mean`, `ci_low`, `ci_high`, `sd`, `fraction_positive`, `fraction_negative`, `rounds`.

**csv/Supplementary Material - S22_disease_signature_gene.csv**

`disease_signature`, `msigdb_set`, `up_genes_total`, `dn_genes_total`, `up_genes`, `dn_genes`.

**csv/Supplementary Material - S23_signature_pair_summary.csv**

`category`, `value`.

**csv/Supplementary Material - S24_paired_advantage_bootstrap.csv**

`advantage_difference`, `observed`, `ci95_low`, `ci95_high`, `p_two_sided`, `B`, `seed`, `n_drugs`.

**csv/Supplementary Material - S25_sdst_beta2020_condition.csv**

`item`, `matched`, `total`, `ratio`.

**csv/Supplementary Material - S26_unrestricted_substitution.csv**

`scheme`, `evaluation_matrix`, `model`, `observed_pearson`, `null_mean`, `null_ci95_low`, `null_ci95_high`, `observed_exceeds_ci`, `n_single_record_groups`, `n_drugs`, `B`, `seed`.

**csv/Supplementary Material - S27_matrix_swap_reporting.csv**

`no`, `study`, `prediction_endpoint`, `lincs_evaluation_reference`, `reported_model_comparisons`, `reference_swap_reported_in_examined_materials`, `reason_if_not`, `source_url`.

**csv/Supplementary Material - S28_deepdep_top10_overlap.csv**

`cell`, `n_genes`, `overlap_CERES`, `overlap_Chronos`, `difference`.

**csv/Supplementary Material - S29_depmap_controlled_within.csv**

`model`, `evaluation_matrix`, `n_genes`, `median_within_gene`, `q25`, `q75`, `mean`.

**csv/Supplementary Material - S30_lincs_adaptation_overlap.csv**

`drug`, `stratum`, `no_identical_fingerprint_in_adaptation_training`, `pcc_beta2020_978`, `pcc_dcic2021_978`, `difference_978`, `pcc_beta2020_12328`, `pcc_dcic2021_12328`, `difference_12328`.

`stratum` is `adaptation_training` (drug in the 32,039-drug adaptation vocabulary but not among the 3,204 held out; 28,835 drugs) or `adaptation_holdout` (the 3,204 held-out drugs, seed 0). `no_identical_fingerprint_in_adaptation_training` is 1 when no adaptation-training drug shares an identical ECFP4 fingerprint, which is only possible within the holdout. Differences are beta2020 minus dcic2021 per drug; the 978-gene axis is the primary one used in the main text and the 12,328-gene axis is the full signature space.

**csv/Supplementary Material - S31_seven_model_per_record.csv**

`model`, `fold`, `sample_id`, `cell`, `drug`, `pearson_beta2020`, `pearson_dcic2021`, `difference`.

One row per test record shared with the aligned evaluation matrices, for the seven additional models in the `Full` condition on split 131419: a record is scored once even when the model predicts it in more than one fold. `pearson_beta2020` and `pearson_dcic2021` are the correlations between the model's predicted profile and the two reference profiles across the 978 landmark genes; `difference` is beta2020 minus dcic2021. Drug-weighted means were calculated over 686 drugs per model; the model-level summary is in `source_data/B_sevenmodel.csv` of the archived snapshot.

**csv/Supplementary Material - S2_leave_one_cell_out.csv**

`omitted_cell`, `remaining_rows`, `remaining_drugs`, `drug_weighted_delta`.

**csv/Supplementary Material - S3_topk_performance_ranking.csv**

`k`, `overlap`, `retention`, `jaccard`, `chance_expected_overlap`, `chance_expected_retention`.

**csv/Supplementary Material - S4_depmap_train_gene_mean.csv**

`n`, `mean`, `median`, `q25`, `q75`, `min`, `max`, `predictor`, `reference`, `metric`, `axis`.

**csv/Supplementary Material - S5_depmap_raw_residualized_2x2.csv**

`analysis`, `seed`, `arm`, `reference`, `median`, `mean`.

**csv/Supplementary Material - S6_depmap_interaction_bootstrap.csv**

`analysis`, `estimate`, `ci_low`, `ci_high`, `seed_min`, `seed_max`.

**csv/Supplementary Material - S7_deepdep_common_grid.csv**

`n`, `mean`, `median`, `q25`, `q75`, `min`, `max`, `analysis`, `reference`, `metric`, `axis`, `n_cells`, `n_genes`.

**csv/Supplementary Material - S8_gtex_reference_product_2x2.csv**

`statistic`, `estimate`, `ci_low`, `ci_high`.

**csv/Supplementary Material - S9_depmap_crossed_bootstrap.csv**

`raw`, `residualized`.

**detail/Supplementary Material - S17b_coverage_ge3_rank.csv**

`k`, `cross_reference_overlap`, `within_beta_mean`, `within_beta_p2_5`, `within_beta_p97_5`.

**detail/Supplementary Material - S17c_within_reference_spearman.csv**

`comparison`, `spearman`, `p2_5`, `p97_5`, `rounds`.

**detail/Supplementary Material - S19b_disease_shortlist_boundary.csv**

`signature`, `reference`, `rank10_to_rank11_gap_pct_of_top10_span`, `boundary_band_n`.

**detail/Supplementary Material - S19_context_panel_drug_ranks.csv**

`drug`, `rank_ACEVEDO_LIVER_TUMOR_VS_NORMAL_ADJACENT_TISSUE_A`, `rank_ACEVEDO_LIVER_TUMOR_VS_NORMAL_ADJACENT_TISSUE_B`, `rank_RODRIGUES_THYROID_CARCINOMA_ANAPLASTIC_A`, `rank_RODRIGUES_THYROID_CARCINOMA_ANAPLASTIC_B`, `rank_CASORELLI_ACUTE_PROMYELOCYTIC_LEUKEMIA_A`, `rank_CASORELLI_ACUTE_PROMYELOCYTIC_LEUKEMIA_B`, `rank_HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_raw_A`, `rank_HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_raw_B`, `rank_HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_zrow_A`, `rank_HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION_zrow_B`, `rank_HALLMARK_MYC_TARGETS_V1_raw_A`, `rank_HALLMARK_MYC_TARGETS_V1_raw_B`, `rank_HALLMARK_MYC_TARGETS_V1_zrow_A`, `rank_HALLMARK_MYC_TARGETS_V1_zrow_B`, `rank_HALLMARK_HYPOXIA_raw_A`, `rank_HALLMARK_HYPOXIA_raw_B`, `rank_HALLMARK_HYPOXIA_zrow_A`, `rank_HALLMARK_HYPOXIA_zrow_B`.

**detail/Supplementary Material - S19_context_panel_summary.csv**

`panel`, `n_drugs`, `spearman`, `top10_jaccard`.

**detail/Supplementary Material - S19c_disease_direction_check.csv**

`signature`, `expected_top10_overlap`, `observed_top10_overlap`, `match`.

**detail/Supplementary Material - S19d_disease_inside_outside.csv**

`signature`, `quantity`, `reference`, `observed`, `internal_lo`, `internal_hi`, `verdict`.

**detail/Supplementary Material - S23_signature_pair_audit.csv**

`cell`, `drug`, `relation`, `n_sig_beta2020`, `n_sig_dcic2021`, `n_shared_sig`, `n_only_beta2020`, `n_only_dcic2021`.

**detail/Supplementary Material - S23b_beta_matrix_vs_dcic_gctx.csv**

`cell`, `drug`, `relation`, `in_eval_set`, `n_sig_beta_matrix`, `n_sig_dcic_gctx`, `n_shared_sig`, `n_only_beta`, `n_only_dcic`.

**detail/Supplementary Material - S23b_summary.csv**

`category`, `value`.

**detail/Supplementary Material - S26_matched_vs_mispaired.csv**

`evaluation_matrix`, `model`, `matched_pearson`, `mispaired_mean`, `mispaired_ci95_low`, `mispaired_ci95_high`.

**detail/Supplementary Material - S26_per_row_pearson.csv**

`model`, `fold`, `cell`, `drug`, `r_sdst`, `r_modz`, `r_cd`.

**detail/Supplementary Material - S26_permutation_constraint.csv**

`scheme`, `permutations_checked`, `records_per_permutation`, `strata_per_permutation`, `positions_checked`, `positions_retaining_original_drug`, `deterministic_fallbacks`, `B`, `seed`, `note`.

**detail/Supplementary Material - S26_permutation_scheme.csv**

`scheme`, `evaluation_matrix`, `model`, `observed_pearson`, `null_mean`, `null_ci95_low`, `null_ci95_high`, `observed_exceeds_ci`, `p_empirical`, `n_records`, `n_excluded_groups`, `n_single_record_groups`, `n_drugs`, `B`, `seed`.

**detail/Supplementary Material - S26_xpert_transigen_matched.csv**

`evaluation_matrix`, `XPert`, `TranSiGen`, `XPert_minus_TranSiGen`, `diff_ci95_low`, `diff_ci95_high`.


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

**csv/Supplementary Material - S37_s26_s31_overlap_check.csv**

`model`, `cell`, `drug`, `fold`, `sample_id`, `S31_csv_line`, `S26_unfiltered_csv_line`, `pearson_beta2020`, `r_modz`, `abs_beta_gap`, `pearson_dcic2021`, `r_cd`, `abs_dcic_gap`.

214 key-matched rows (61 drugs, 19 cell lines; XPert and TranSiGen). `S31_csv_line` / `S26_unfiltered_csv_line` are source line numbers in S31 and in the S26 per-row file. `abs_beta_gap` = |`r_modz` − `pearson_beta2020`| (median 0.118, max 0.683); `abs_dcic_gap` = |`r_cd` − `pearson_dcic2021`| (median 0.060, max 0.735). Reference vectors are identical on both sides for every overlapping pair. S26 has no sample identifier, so rows were joined on the four keys model, fold, cell line and drug; two of the 212 S31 records matched two S26 rows each, which gives 214 rows, and for these two the S26 sample is not identified.

**csv/Supplementary Material - S38_g2cp_holdout_drug_classes.csv**

`drug`, `beta_trained_beta2020`, `beta_trained_dcic2021`, `dcic_trained_beta2020`, `dcic_trained_dcic2021`, `D_beta2020`, `D_dcic2021`, `interaction`, `score_change_class`, `specified_crossover`, `opposite_crossover`, `specified_crossover_centered`.

192 rows, one per adaptation holdout. `beta_trained` and `dcic_trained` are the beta-adapted and dcic-adapted versions in the manuscript.

**csv/Supplementary Material - S39_seven_model_pair_classes.csv**

`beta2020_leader`, `comparator`, `beta2020_difference`, `beta2020_lo95`, `beta2020_hi95`, `dcic2021_difference`, `dcic2021_lo95`, `dcic2021_hi95`, `point_order_reversed`, `evidence_class`.

21 rows, one per model pair, oriented so the model leading against beta2020 comes first.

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

**csv/Supplementary Material - S53_sciplex3_construction_test.csv** `subset` (all doses or 10 μM), `algorithm`, `comparison`, `cd_shrinkage`, `quantity` (shared_cos; SHARED and TRANSFER scores; their difference), `estimate`, `lo95`, `hi95`, `records`, `drugs`.

S51 and S52 use 3,462 records in 12 cell lines with at least 20 records (seven models) and 11,158 G2CP pairs in 52 cell lines. S53 uses sci-Plex3 (GEO GSM4150378), 24 h, 970 landmark genes. All post hoc; 2,000 drug resamples, seed 20261216.

## Additional sensitivity analyses

S48c reports the simultaneous interval families. S51e adds GSE92742 on the same records as S51. S51f gives bootstrap intervals for the exchange gains in S51b. S52c repeats the signature search with 24 h, 10 uM signatures only. S56a and S56b examine reversals by cell line and score-gap changes among the other six models. S53b excludes all doses of the target compound when computing the shared response. S54 restricts the eligible records. S55 instead keeps all 3,569 reconstructed records and varies the signatures used for each reference. Filter S55 by part before analysis. The two summary rows give the classifications, seven ranks rows give model means and ranks, and 21 contrasts rows give signed pairwise differences with simultaneous intervals. Blank fields are inapplicable to that part.
