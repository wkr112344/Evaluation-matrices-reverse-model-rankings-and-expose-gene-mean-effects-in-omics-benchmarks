# Mapping for the 17 December 2026 manuscript

Manuscript: "Changing only how reference signatures are constructed reverses model rankings in perturbation prediction" (PLOS Computational Biology submission).

The original analyses are under the snapshot `gigascience-submission-20261209`, whose figure and table numbers follow an earlier version. The analyses added for this manuscript, tables S32–S53 and their scripts, are in [`plos_s1_data/`](plos_s1_data/) (identical to S1 Data, with `SHA256SUMS`). The check of the seven benchmark models' prediction vectors is in [`plos_s2_data/`](plos_s2_data/) (S2 Data).

| Current manuscript | Content | Where |
|---|---|---|
| Fig 1 | seven published predictors, single-step reconstruction | `plos_s1_data/code/seven_single_step/`; S39, S48, S49 |
| Fig 2 | two G2CP versions, 192 adaptation holdouts | `plos_s1_data/code/plot_fig1.py`; S38 |
| Fig 3 | record-level geometry | `plos_s1_data/code/plot_fig4_geometry.py`; S40–S42 |
| Table 3 | single-step reconstruction for G2CP | `plos_s1_data/code/single_step/`; S43–S47 |
| Fig 4 | gene centering and shared response | `plos_s1_data/code/plot_fig4_centering.py`, `seven_single_step/shared_response.py`; S20, S21, S51 |
| sci-Plex3 test | signature construction in an independent screen | `plos_s1_data/code/sciplex3/`; S53 (reads GEO GSM4150378) |
| Fig 5 | signature search | `plos_s1_data/code/seven_single_step/signature_search.py`; S52 |
| S6 Fig | earlier Figure 2 | `github/analysis/figure_build/build_main_figures_final.py` |
| S7 Fig (GTEx) | earlier Figure 7 | `build_main_figures_final.py`; S8, S10–S12 |
| S8 Fig (DepMap) | earlier Figure 6 | `build_main_figures_final.py`; S13–S15, S29 |
| S1 Text Table A | XPert–TranSiGen endpoint comparison | S26 |
| S1 Text Table B | controlled DepMap networks | S4–S6, S9 |
| Tables S1–S31 | original estimates | `zenodo/supplementary/` and `plos_s1_data/csv/` |

Large inputs not stored here: the beta2020 level 5 MODZ matrix, the dcic2021 CD coefficient matrix (`cp_coeff_mat.gctx`), GEO GSE92742 level 5, the benchmark prediction archive of Bai et al. (`benchmark_predictions.zip`) and sci-Plex3 (GSM4150378). The READMEs in `plos_s1_data/code/` name the environment variables that point to them.
