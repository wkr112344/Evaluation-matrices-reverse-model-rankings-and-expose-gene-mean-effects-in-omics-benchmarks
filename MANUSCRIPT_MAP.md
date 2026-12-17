# Mapping for the BMC Genomics submission (17 December 2026)

Manuscript: "Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark" (Research article, BMC Genomics, Transcriptomic Methods).

| Manuscript item | Where in this repository |
|---|---|
| Additional file 1 (Tables S1-S56, record-level data, analysis code) | [`bmc_additional_file_1/`](bmc_additional_file_1/) - byte-identical to the submitted ZIP; verify with `SHA256SUMS` |
| Additional file 4 (check of the seven models' prediction vectors) | [`bmc_additional_file_4/sevenmodel_vector_check_20261215/`](bmc_additional_file_4/sevenmodel_vector_check_20261215/) - run `python verify_sevenmodel_vectors.py` |
| Additional files 2 and 3 (supplementary text and figures) | submitted with the manuscript only |
| Frozen G2CP predictions and aligned LINCS reference matrices | [`zenodo/source_data/`](zenodo/source_data/) |
| Original analyses (Tables S1-S31) | `zenodo/supplementary/` and `bmc_additional_file_1/csv/` |

Large inputs not stored here: the beta2020 level 5 MODZ matrix, the dcic2021 CD coefficient matrix (`cp_coeff_mat.gctx`), GEO GSE92742 level 5, the benchmark prediction archive of Bai et al. (`benchmark_predictions.zip`) and sci-Plex3 (GEO GSM4150378). The READMEs in `bmc_additional_file_1/code/` name the environment variables that point to them.

Earlier submission snapshots are available through git tags: `bmc-genomics-submission-20261217` for this submission and `gigascience-submission-20261209` for the earlier GigaScience version.
