# Mapping for the BMC Genomics submission package (v18.4)

Manuscript: "Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark" (Research article, BMC Genomics).

| Manuscript item | Where in this repository |
|---|---|
| Additional file 1 (Tables S1-S58, record-level data, analysis code) | [`bmc_additional_file_1/`](bmc_additional_file_1/) - unpacked files verified by `SHA256SUMS` |
| Additional file 4 (check of the seven models' prediction vectors) | [`bmc_additional_file_4/sevenmodel_vector_check_20261215/`](bmc_additional_file_4/sevenmodel_vector_check_20261215/) - `MANIFEST_SHA256.csv` lists the files; run `python verify_sevenmodel_vectors.py` for six data checks |
| Additional files 2 and 3 (supplementary text and figures) | submitted with the manuscript only |
| Frozen G2CP predictions and aligned LINCS reference matrices | [`zenodo/source_data/`](zenodo/source_data/) |
| Table S58: complete-matrix reanalysis, CD repair manifest/log and full S58 tables | `bmc_additional_file_1/csv/Supplementary Material - S58_cd_full_matrix_sensitivity.csv`, `bmc_additional_file_1/detail/Supplementary Material - S58_*`, `bmc_additional_file_1/code/seven_single_step/reproduce_S58.py` |
| Tables S50, S52 and S55: target correlations, retrieval rankings and matched-condition scores | [`bmc_additional_file_1/detail/`](bmc_additional_file_1/detail/) |
| Original analyses (Tables S1-S31) | `zenodo/supplementary/` and `bmc_additional_file_1/csv/` |

Large inputs not stored here: the beta2020 level 5 MODZ matrix, the dcic2021 CD coefficient matrix (`cp_coeff_mat.gctx`), GEO GSE92742 level 5, the benchmark prediction archive of Bai et al. (`benchmark_predictions.zip`) and sci-Plex3 (GEO GSM4150378). The READMEs in `bmc_additional_file_1/code/` name the environment variables that point to them.

The current submission snapshot is git tag `bmc-genomics-submission-v18.4`. Earlier snapshots are kept under their original tags.
