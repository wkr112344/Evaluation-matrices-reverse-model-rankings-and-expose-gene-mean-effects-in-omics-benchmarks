# Table notes

Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark

## Table S1

Mean values, differences and 95% confidence intervals for three metrics (Pearson, Spearman, cosine) under three weighting schemes (row, drug, cell line).

## Table S2

Remaining rows, drug counts and drug-weighted differences after omitting each of the 63 cell lines in turn.

## Table S3

Sensitivity of drug-performance rankings to shortlist length.

## Table S4

Within-cell-line summaries for training-set gene-mean predictions in the four training–evaluation combinations.

## Table S5

Within-cell-line scores for the controlled networks before and after gene-mean removal, listed by analysis, seed, training state, and evaluation matrix.

## Table S6

Bootstrap summary of the training × evaluation interaction in DepMap for the controlled networks: point estimate, 95% confidence interval and per-seed range, raw and after gene-mean removal. The raw estimate is 0.0563 (95% CI 0.0559–0.0570); after gene-mean removal it is −0.0005 (95% CI −0.0047 to 0.0046).

## Table S7

Within-cell-line and within-gene summaries for DeepDEP on the 43 × 1,244 subgrid shared with the test partition.

## Table S8

Donor-level training × evaluation interactions in GTEx, with 95% confidence intervals.

## Table S9

Interaction distributions from seed × cell-line crossed bootstrap in DepMap, raw and after gene-mean removal.

## Table S10

Medians for each of the 189 test donors: Pearson and Spearman interactions, and each predictor’s matching advantage (own-pipeline minus cross-pipeline evaluation).

## Table S11

Donor-level bootstrap (5,000 replicates) distributions of the interactions and of each predictor’s matching advantage.

## Table S12

Coverage and interaction summaries for 68 tissue labels, including labels with fewer than ten test donors.

## Table S13

Positive-control scores under raw, shifted and z-residual evaluation, with within-gene correlations across cell lines: the expression-PCA→Ridge control (ridge_CERES, ridge_Chronos, ridge_perm), the frozen CERES- and Chronos-trained networks (frozen_CERES, frozen_Chronos) and the gene-mean baselines (mean_baseline_CERES, mean_baseline_Chronos). NA indicates an undefined value: a correlation where predictions have zero variance, or a proportion over genes with a defined correlation (the gene-mean baselines have none).

## Table S14

Gene-wise correlations across test cell lines for the positive control; one row per gene, model and evaluation matrix. The gene_idx field is a positional index (0–17,392) on the aligned gene axis, and gene_symbol and entrez_id give the corresponding gene symbol and Entrez identifier for that axis; n_cells gives the number of test cell lines and r_across_cell gives the dimensionless Pearson correlation.

## Table S15

Training × evaluation interactions for Ridge, frozen-network and permuted-label predictors under raw, shifted and z-residual scoring. Fig. S8F (Additional file 3) uses the difference of the four arm medians, with 95% intervals from 2,000 cell-line bootstrap resamples (seed 11). The permuted control shares one predictor across both training branches, giving an interaction of zero by construction.

## Table S16

DepMap 272-cell-line common grid: agreement between the two evaluation matrices, fixed-prediction means and paired differences.

## Table S17

Within-matrix shortlist stability on the full drug set: cross-matrix overlap and the distribution of overlap between independently bootstrapped shortlist pairs within the same matrix. The companion file detail/Supplementary Material - S17b_coverage_ge3_rank.csv gives the beta2020 columns and the cross-matrix overlap for the 1,303 drugs with at least three evaluation records, from 200 bootstrap rankings per matrix (19,900 unordered ranking pairs that share rankings, so its percentile ranges are descriptive). The S17c_within_reference_spearman.csv companion reports within-matrix and observed cross-matrix Spearman correlations for the full drug set.

## Table S18

Cross-matrix agreement of drug-level prediction-accuracy rankings: Spearman correlation 0.5675 and Kendall τ 0.4110 over 2,037 evaluation drugs.

## Table S19

Within-reference stability of the three disease-signature shortlists. For Liver, Thyroid and APL, nine shortlist and ranking quantities are reported under three treatments: cross-reference observed values, within-beta2020 bootstrap, and within-dcic2021 bootstrap. The reported empirical 95% ranges for top-10 overlap are 2–6 (Liver, beta2020), 4–8 (Thyroid, beta2020), 0–4 (APL, beta2020; Liver, dcic2021) and 0–5 (Thyroid and APL, dcic2021); observed cross-matrix overlaps are 1, 3 and 2 for Liver, Thyroid and APL. For each matrix, 11,175 ranking pairs were formed by taking all unordered pairs of the first 150 of 2,000 bootstrap rankings. Percentile ranges are descriptive because ranking pairs share bootstrap resamples. Drug scores are defined as score = −r_row, so a smaller r_row indicates stronger reversal. The context-panel files correspond to Fig. S3 in Additional file 3.

## Table S20

Per-drug LINCS Pearson correlations for both G2CP training states against beta2020 and dcic2021, before and after gene-mean removal. The table also includes per-drug scores for the gene-mean baseline.

## Table S21

LINCS summaries from the drug × cell two-factor bootstrap before and after gene-mean removal (2,000 replicates). For each treatment, the table reports the four training–evaluation scores, the within-state difference Δ (beta2020 − dcic2021), Dβ, Ddcic, and the interaction I = Dβ − Ddcic. Each estimate has a 95% confidence interval, standard deviation, and fractions of positive and negative bootstrap values. The final rows give gene-mean baseline intervals for the two matrices.

## Table S22

Number of upregulated and downregulated genes for each disease signature, before and after intersection with the 12,328-gene scoring axis. Sets are ACEVEDO_LIVER_TUMOR_VS_NORMAL_ADJACENT_TISSUE, RODRIGUES_THYROID_CARCINOMA_ANAPLASTIC and CASORELLI_ACUTE_PROMYELOCYTIC_LEUKEMIA from MSigDB C2:CGP v2023.2.

## Table S23

Pairwise audit of the underlying signatures of the two evaluation matrices, keyed by cell line and drug. Of the 11,275 shared combinations, 11,274 are traceable on both sides: 11,217 (99.49%) have identical signature-member sets and 57 are proper subsets, with none partial or disjoint. Per-combination detail is in detail/Supplementary Material - S23_signature_pair_audit.csv, and the counterpart audit based on members actually selected into the beta2020 matrix is in detail/Supplementary Material - S23b_beta_matrix_vs_dcic_gctx.csv. The counterpart summary is detail/Supplementary Material - S23b_summary.csv.

## Table S24

Paired bootstrap comparisons of the XPert minus TranSiGen contrast across three pairs of evaluation matrices (B = 2,000, seed = 20261011). Within each matrix, the contrast is the drug-weighted difference in per-drug Pearson correlation. Differences between these contrasts are SDST − MODZ = +0.01453 (95% range +0.01077 to +0.01819, P = 0.001), SDST − CD = +0.01156 (+0.00836 to +0.01447, P = 0.001), and MODZ − CD = −0.00298 (−0.00510 to −0.00088, P = 0.009).

## Table S25

Audit of experimental conditions and original well identifiers between SDST and beta2020 for the same drug and cell line. All 78,453 SDST records are 24 h at 10 µM and all have beta2020 counterparts with matching drug, cell line, duration and concentration; 219,010 of 219,066 original wells (99.97%) are locatable in beta2020, and 218,953 of those also match duration and concentration.

## Table S26

Unrestricted drug-label substitution using the original public predictions for 1,343 drugs. Null distributions summarize 2,000 permutations across cell lines. Correctly paired scores exceed the 97.5th percentile for both models under all three evaluation matrices. The original predictions in Additional file 2, Table A use 6,892 model records for 1,343 drugs after identifier exclusions. The per-row file contains 7,170 pre-filter records. The separate permutation comparison uses regenerated XPert predictions with an attention fallback. Scheme A is unrestricted. Scheme B retains singleton strata. Scheme C removes them and permutes within cell line and test fold, leaving 6,800 model records for 1,342 drugs. The S26 records use a different analysis set from S31. Do not merge scores from the two analyses.

## Table S27

Targeted, non-systematic survey of 28 LINCS perturbation-prediction studies identified by 23 November 2026. We checked the main text, figures, tables, and supplementary methods for tests in which the public evaluation matrix was changed while predictions and evaluation records were held fixed. None of the checked materials reported whether such a change reordered models.

## Table S28

Top-10 essential-gene overlap between DeepDEP predictions and each reference matrix, one row per cell line of the 272-cell-line common grid. Overlap is the fraction of the ten most essential genes shared between the prediction and the reference; the means against CERES and Chronos are 0.4298 and 0.3706, and their difference is 0.0592.

## Table S29

Within-gene correlations across the 136 test cell lines for the controlled (frozen) CERES- and Chronos-trained networks, one row per model and evaluation matrix. Median, quartiles and mean are given over 17,393 genes. Median values range from -0.0012 to 0.0055.

## Table S30

Per-drug Pearson correlations of fixed beta-trained G2CP predictions against beta2020 and dcic2021, one row per evaluation drug, stratified by membership of the adaptation-training set. Of the 2,037 evaluation drugs, 1,845 were in the adaptation-training set (28,835 drugs) and 192 in the 3,204-drug adaptation holdout; 55 of the 192 had no identical ECFP4 fingerprint among adaptation-training drugs. Drug-weighted differences are 0.2968 (1,845 drugs), 0.2842 (192 drugs) and 0.3150 (55 drugs) on the 978-gene axis, and 0.2500, 0.2289 and 0.3118 on the 12,328-gene axis.

## Table S31

Per-record scores for the seven additional models. One row per test record shared with the aligned evaluation matrices (Full condition, split 131419); pearson_beta2020 and pearson_dcic2021 are the correlations between the predicted profile and the two reference profiles across the 978 landmark genes, and difference is beta2020 minus dcic2021. Each of the seven model outputs is indexed by the same 3,603 unique record keys across 686 drugs and 31 cell lines. Results are conditional on the stored prediction and scoring setup.

## Table S32

G2CP training-target contrasts for all drugs, the adaptation holdout and the nested group without an identical ECFP4 fingerprint in the adaptation training set. Columns headed by a training label followed by “on” identify the training target and scoring reference, in that order. Each D subtracts the dcic-trained score from the beta-trained score. The interaction is D(beta2020) minus D(dcic2021). Crossover counts are based on strict opposite signs for the two drug-level D values. The reverse direction means D(beta2020) < 0 and D(dcic2021) > 0. Intervals here use 20,000 paired drug draws for every row. For full-set inference in the main text use the crossed intervals in S21. Residuals use the full-set centering already recorded in S20.

## Table S33

Mean Pearson correlations, descending ranks and frequencies of first and last place in paired drug bootstrap samples. The averages weight drugs equally after averaging their matched records. Frequencies are descriptive conditional resampling proportions.

## Table S34

All 21 unordered model pairs on both references. Each contrast subtracts model B from model A. Simultaneous intervals use the empirical 95th percentile of the maximum absolute standardized bootstrap deviation across 42 contrasts. The critical value is approximately 3.06068. Reversal requires opposite signs. The more stringent indicator also requires both simultaneous intervals to exclude zero. Fig. 1D orients each comparison so that the model leading against beta2020 comes first (table S39).

## Table S35

Omit one cell line or one test fold, recompute the means of retained drugs and rank models again. A drug drops out if none of its records remain. The 36 analyses overlap and are sensitivity checks.

## Table S36

Rankings of the seven models on all records, on records with identical source signature membership in the two products (S23), after removing all drugs in the S26 pre-filter records, and after both restrictions. The S26 exclusion tests sensitivity to overlap in drug identities. It does not validate matching of the underlying prediction vectors or identify specific mapping errors. Table S36b repeats the 42 simultaneous contrasts of S34 (20,000 paired drug resamples, seed sequence [20261218, k]) after excluding the 200 records of the NPC cell line (3,403 records per model), the drugs of the S26 pre-filter file (2,634) or both (2,483). The six pairs of S39 with opposite supported directions remain in all three subsets, and no further pair joins them. Run code/seven_single_step/restrictions_npc_s26.py.

## Table S37

Record-level overlap between the SDST two-model per-record detail (S26 per-row file) and the seven-model per-record table (S31), keyed by model, fold, cell line and drug (S26 has no sample identifier). S31_csv_line and S26_unfiltered_csv_line give the source line numbers. pearson_beta2020 and pearson_dcic2021 are the S31 correlations; r_modz and r_cd are the S26 correlations against beta2020 and dcic2021. Across the 214 matched rows the reference profiles are identical on both sides, so the differences reflect the two prediction sources rather than the references or the gene axis. The two analyses use different record sets and are not pooled. The join is one-to-many: two of the 212 S31 records matched two S26 rows each.

## Table S48c

Family check for the seven-model single-step classes. Simultaneous 95% intervals over 105 contrasts (21 pairs × beta2020, rebuilt MODZ mean, GSE92742, rebuilt CD mean, dcic2021) and, separately, over the 42 contrasts of the rebuilt MODZ and CD means. Both give the same six opposite orderings as the 84-contrast family. Written by code/seven_single_step/seven_simul_family.py.

## Table S51e

Shared-response cosine of the GSE92742 MODZ reference, computed as in S51 for the seven-model records and the G2CP pairs. Written by code/seven_single_step/shared_response_gse92742.py.

## Table S53b

sci-Plex3 sensitivity analysis in which the shared-response predictor excludes all doses of the same compound, for CD shrinkage 0.1, 0.5 and 0.9. The three outputs of code/sciplex3/02b_exclude_all_doses.py are combined as described in code/sciplex3/README.md.

## Table S54

Exploratory restriction of the seven-model comparison. part=ranks gives model means and ranks against beta2020 and dcic2021; part=contrasts gives the 21 pair differences with simultaneous intervals over 42 contrasts, 20,000 paired drug resamples, seed 20261217, for all records, records with identical and readable signatures, and records whose signatures are all 24 h and 10 μM. Written by code/seven_single_step/restriction_24h_10uM.py.

## Table S51f
Gain in drug-mean Pearson correlation when the CD shared response is replaced by the MODZ shared response, with the MODZ residual or the CD residual held fixed, for the seven published models on the 3,462 records of S51. Rows with part = gains give each model, the MultiDCP/TranSiGen ratio and the difference between MultiDCP and the next-largest gain; rows with part = summary give the Spearman correlation between the two sets of gains and the share of draws with identical order or all gains positive. Intervals are 2.5th and 97.5th percentiles of 2,000 drug resamples (seed 20261216). Written by code/seven_single_step/exchange_gain_ci.py. Shown in Additional file 3, Fig. S9.

## Table S52c
Signature search with libraries and benchmark references rebuilt only from signatures measured at 24 h and 10 uM, for the 3,462 records and 12 cell lines of S52. The all-signatures arm reproduces S52b. Rows with part = choice give, for each benchmark reference and search library, the first choice by mean correlation, the best retriever, the Spearman correlation between the two rankings and the hit-rate gap of the first choice, with 95% percentile intervals from 2,000 drug resamples (seed 20261216). Rows with part = models give mean correlations and top-5% hit rates per model and arm. Post hoc. Written by code/seven_single_step/signature_search_24h_10uM.py.

## Table S56a
MultiDCP versus TranSiGen within each of the 12 cell lines of S52, using the archived scores in S31. Rows with part = MultiDCP_TranSiGen give the drug-weighted score gap on each release with simultaneous 95% intervals over 504 contrasts (12 cell lines, 21 model pairs, two releases; 20,000 paired drug resamples, NumPy seed 20261217), the top model with and without MultiDCP, and whether the order reverses by point estimate or with interval support. Rows with part = all_pairs give the same quantities for all 21 pairs in each cell line. Drugs overlap across cell lines, so the cell lines are not independent replicates. Post hoc. Written by code/seven_single_step/breadth.py.

## Table S56b
Change in score gap between releases (gap on beta2020 minus gap on dcic2021) for all 21 model pairs in three overlapping record sets: all 3,603 records (full_S31), the 3,462 records of S52 (panel_S52) and the 590 records of S54 (strict_S54). Simultaneous 95% intervals cover the 63 changes (20,000 paired drug resamples, seed 20261217). point_flip marks a reversal by point estimate; change_supported marks an interval excluding zero, which can occur without a reversal. Post hoc. Written by code/seven_single_step/breadth.py. Shown in Additional file 3, Fig. S10.

## Table S55

All 3,569 rebuilt records, with both references rebuilt from all signatures or from the 4,858 signatures at 24 h and 10 μM only. Summary rows, model means and ranks, and the 21 pair differences with simultaneous 95% intervals over 84 contrasts (20,000 paired drug resamples, NumPy SeedSequence [20261217, 55]). The part column identifies summary, ranks and contrasts. Written by code/seven_single_step/matched_24h_10uM.py.

## Table S38

Post hoc classification of the 192 adaptation holdouts. Score change is each version’s dcic2021 score minus its beta2020 score. Both versions lower: 139 drugs (114 specified crossovers, 25 without). Beta-adapted lower and dcic-adapted higher: 52 (44 and 8). Both higher: 1 (1 and 0). The specified crossover is D(beta2020) > 0 and D(dcic2021) < 0; no drug showed the opposite crossover. After gene centering, 126 of the 159 crossovers persisted and 15 drugs crossed only after centering. The classes were defined after the main analysis. Recomputed by code/make_s38_s39.py.

## Table S39

Post hoc classification of the 21 model pairs from table S34. Each pair is oriented so that the model leading against beta2020 comes first, with simultaneous 95% intervals from S34. Opposite directions: both intervals exclude zero with opposite signs (6 pairs, all involving MultiDCP). Same direction: both exclude zero with the same sign (6). At least one interval includes zero: 9, of which 3 reverse by point estimate. Recomputed by code/make_s38_s39.py.

## Table S40

Record-level geometry of the two G2CP versions. With unit vectors centered across genes, I = (pA − pB)·(rA − rB) = ‖pA − pB‖ ‖rA − rB‖ cos θ and ‖rA − rB‖ = √(2(1 − ρ)). Exploratory and post hoc.

## Table S41

Crossover rate and median interaction by quartile of ρ (cut points 0.343, 0.406, 0.471 over all records), for all records, adaptation holdouts, identical signatures and both. Intervals: 2,000 crossed drug and cell-line bootstrap draws, seed 20261216. S41b gives Q1 − Q4 contrasts, the logistic slope of crossover on ρ, and covariance shares Cov(log factor, log I)/Var(log I) among records with I > 0 (and |I| sensitivity), which sum to one.

## Table S42

Seven-model pairs: record-level rate of the specified crossover by the same quartiles of ρ. Each pair is oriented so that the model leading overall against beta2020 comes first, and a record counts when that model scores higher against beta2020 and lower against dcic2021; the opposite direction is not counted. Intervals are marginal 95% percentile intervals from the crossed bootstrap for each quartile and for Q1 − Q4, not simultaneous intervals.

## Tables S43–S47

Single-step reconstruction of the LINCS reference. For each evaluation pair the same signature identifiers were read from the beta2020 MODZ matrix and the dcic2021 CD matrix and averaged; CD means reproduce the dcic2021 scores, and plain MODZ means reproduce the published beta2020 scores except for 56 NPC pairs. A signature was assigned to a cell line by its manufacturer cell name when that name matched a benchmark cell line, otherwise by its cell name. For the 56 NPC pairs this rule adds 152 signatures (110 FIBRNPC and 42 NPC.TAK) that the original beta2020 reference did not contain (S23); the pair means correlate with the original beta2020 vectors at 0.51 to 1.00 (median 0.77), against at least 0.9999 for every other pair. The 56 pairs are among the 3,603 seven-model records and move the model means by at most 0.0014 (S48b). S43 changes one step per arm; S44 mixes unit MODZ and CD signatures; S45 compares a change of release (GSE92742 MODZ) with a change of method; S46 compares them at matched ρ by reweighting; S47 compares the S39 classes with the benchmark's stored correlations for the full SDST test folds (78,453 records across five folds), averaged across training seeds within folds (including all three XPert seeds) and then weighted equally across folds; using only XPert seed 1729 leaves all 21 directions unchanged. Of 11,275 pairs, 38 were excluded because two unreadable blocks in the local CD file affected 355 signatures. One additional pair (THP1, BRD-K81418486) had six beta2020 signatures with no matching CD identifier. This left 11,236 pairs for reconstruction (S23b and S43 detail files). Exploratory and post hoc; seed 20261216, 2,000 crossed bootstrap draws. Intervals in S43, S44, S44b, S45 and S45b come from 2,000 crossed drug and cell-line bootstrap draws in which a drug drawn k times counts k times: each drug is averaged over its sampled cell lines, and the statistic is the mean over all drawn copies of drugs with at least one sampled cell line (code/single_step/crossed.py). Table S21 uses the same estimator; S40–S42, S46 and S46b weight records by the product of the drug and cell-line counts.

## Tables S48–S49

The single-step reconstruction of S43–S45 applied to the seven published predictors, holding their archived benchmark predictions fixed (the runs that reproduce S31). Of 3,603 seven-model records, 33 were affected by the unreadable CD blocks and one lacked CD counterparts for six beta2020 signatures. The remaining 3,569 records were used for reconstruction. Simultaneous intervals follow S34 with the critical value taken over 84 contrasts (21 pairs × beta2020, GSE92742, rebuilt CD, dcic2021). Exploratory and post hoc.

## Table S50

Tests whether proximity of the training target to MODZ explains the seven-model reversal. Post hoc; 2,000 drug resamples, seed 20261216.

## Tables S51–S53

S51 splits each rebuilt reference into the response shared by the other drugs of its cell line and the remainder, and swaps the components between MODZ and CD (code/seven_single_step/shared_response.py). S52 asks whether a benchmark ranking picks the model that best retrieves the true drug among the measured signatures of its cell line, with MODZ and CD libraries (signature_search.py). S53 rebuilds signatures in sci-Plex3 from single cells, changing the algorithm (standardized difference or CD) separately from the comparison group (vehicle cells, all cells of the batch, plate wells) and scores a shared-response and a drug-specific predictor (code/sciplex3/). Exploratory and post hoc.
