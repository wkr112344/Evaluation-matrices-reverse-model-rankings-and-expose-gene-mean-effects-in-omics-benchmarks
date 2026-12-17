# Single-step reconstruction of the LINCS reference (tables S43–S47)

Inputs (public, not redistributed): beta2020 `level5_beta_trt_cp_n720216x12328.gctx` and `siginfo_beta.txt` (LINCS_RAW, LINCS_SIGINFO), the dcic2021 `cp_coeff_mat.gctx` (in LINCS_RAW), GEO GSE92742 level 5 MODZ gctx and sig_info (GSE92742_GCTX, GSE92742_SIGINFO), the study repository `zenodo/source_data` (REPO_SOURCE_DATA) the benchmark run index from Additional file 4 (BENCH_RUN_INDEX) and the benchmark input l1000_sdst_78453.h5ad (SDST_H5AD). Outputs go to SINGLE_STEP_OUT.

Order: extract_signatures.py → extract_gse92742.py → single_step.py, single_step_full.py (S43) → sweep.py (S44) → prospective.py, prospective_differing.py (S45) → matched_rho.py (S46) → prospective_sdst_pairs.py (S47). Seed 20261216; 2,000 crossed drug and cell-line bootstrap draws.

In our copy of cp_coeff_mat.gctx, rows 30,855–33,659 could not be read (HDF5 "wrong B-tree signature"); extract_signatures.py marks the 355 affected signatures (39 pairs) in `dcic_readable`, and all later scripts drop those pairs. The selected signature identifiers are in detail/.
