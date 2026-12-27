# Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark

> **Current submission package: BMC Genomics v18.3.** Start at [MANUSCRIPT_MAP.md](MANUSCRIPT_MAP.md).
> The submission snapshot is tag `bmc-genomics-submission-v18.3`. Earlier tags are retained for traceability.
> The repository URL retains the earlier title slug; renaming it would break the citation in the manuscript.

The BMC Genomics reproducibility package contains analysis code, frozen predictions, reference matrices and the contents of Additional files 1 and 4.

> **Scope.** This repository is the reproducibility package only. The G2CP modelling framework described in the companion preprint is a separate project at <https://github.com/wkr112344/G2CP-virtual-cell/tree/master/platform>. Nothing from that platform is needed here: the reported contrasts are re-derived from frozen predictions.

## Start here

- **BMC Genomics submission (current):**
  - [`MANUSCRIPT_MAP.md`](MANUSCRIPT_MAP.md) - manuscript item to repository path
  - [`bmc_additional_file_1/`](bmc_additional_file_1/) - Additional file 1: Tables S1-S58, record-level data and code, matching the unpacked submission files (`SHA256SUMS`)
  - [`bmc_additional_file_4/`](bmc_additional_file_4/) - Additional file 4: verification of the seven models' prediction vectors
  - Additional files 2 and 3 (supplementary text and figures) are submitted with the manuscript only
- **Original analysis package (earlier numbering S1-S31):** [`REPRODUCTION_MAP.md`](REPRODUCTION_MAP.md), [`zenodo/supplementary/INDEX.md`](zenodo/supplementary/INDEX.md), [`zenodo/source_data/`](zenodo/source_data/), [`zenodo/supplementary/`](zenodo/supplementary/), and [`github/analysis/`](github/analysis/).

## Submission snapshots

Version 18.3 adds record-level exports for Tables S50, S52 and S55 and updates the prediction vector checks in Additional file 4. To retrieve this snapshot:

```bash
git clone https://github.com/wkr112344/Evaluation-matrices-reverse-model-rankings-and-expose-gene-mean-effects-in-omics-benchmarks.git
cd Evaluation-matrices-reverse-model-rankings-and-expose-gene-mean-effects-in-omics-benchmarks
git checkout bmc-genomics-submission-v18.3
```

The earlier GigaScience submission snapshot is kept as tag `gigascience-submission-20261209` for traceability. `CITATION.cff` names this repository, and the manuscript cites it by URL.

## What is in the repository

- `bmc_additional_file_1/` - Additional file 1: Tables S1-S58, record-level data, figure data and analysis code for the BMC Genomics submission; `SHA256SUMS` lists hashes for every file
- `bmc_additional_file_4/sevenmodel_vector_check_20261215/` - prediction vector checks and upstream source hashes (`MANIFEST_SHA256.csv`)
- `MANUSCRIPT_MAP.md` - mapping from each current manuscript item to its file in this repository
- `zenodo/source_data/` - frozen G2CP prediction matrices (11,275 x 978) and aligned LINCS reference matrices
- `zenodo/supplementary/` - original supplementary tables S1-S31 plus S17b/S17c, with `INDEX.md` and `analysis_artifacts/`
- `zenodo/figures/`, `zenodo/_svgout/` - earlier figure set and vector sources
- `zenodo/checksums/` - MD5 and SHA-256 lists
- `github/analysis/` - original analysis and figure-build scripts, including `stability_checks/_audit_numbers.py`
- `REPRODUCTION_MAP.md` - each original conclusion mapped to script, input and expected output
- `DATA_SOURCES.md` - where every external input comes from and how to rebuild it
- `MANIFEST.csv` - inventory of the original analysis package (404 entries)
- `EXPECTED_OUTPUTS.json` - expected audit values
- `run_all.sh`, `requirements_freeze.txt` - reproduction driver and pinned Python 3.11 environment
- `AI_USE_RECORD.md` - manuscript editing declaration
- `LICENSE`, `LICENSE_CODE.txt`, `LICENSE_DATA.txt` - licences

## How to verify

From the repository root:

```bash
(cd bmc_additional_file_1; sha256sum -c SHA256SUMS)
python bmc_additional_file_1/code/seven_single_step/reproduce_S58.py --af1-root bmc_additional_file_1
python bmc_additional_file_4/sevenmodel_vector_check_20261215/verify_sevenmodel_vectors.py
```

The vector script runs six checks on the supplied files. To check the seven upstream source files as well, pass `--training-dir` pointing to `experiments/_shared/training` in [Bai et al.'s repository](https://github.com/baijinming97/drug-perturbation-benchmark). The expected hashes are in `evidence/training_shims_sha256.csv` under Additional file 4.

For the original analyses, run `./run_all.sh` from a fresh checkout. It rebuilds S5/S6/S9 from the archived per-cell scores, checks key numbers against `EXPECTED_OUTPUTS.json`, and optionally rebuilds the raw DepMap tables with `--data <pkg-root>` (raw pkg1-4 matrices are large and rebuilt from public sources; see `DATA_SOURCES.md`). The checker resolves all paths relative to the script and accepts `--expected`, `--data` and `--manuscript`.

Checking convention: key numbers tolerate 5e-4, interval endpoints 1e-3. Compare one by one with `github/analysis/stability_checks/_audit_numbers.py`, driven by `EXPECTED_OUTPUTS.json`. A verification run reported 74 checks, 0 mismatched.

## Repository structure

```
.
├── README.md  CITATION.cff  LICENSE*           # what this is, how to cite, licences
├── MANUSCRIPT_MAP.md                           # BMC Genomics item -> repository path
├── REPRODUCTION_MAP.md                         # original conclusion -> script + expected output
├── DATA_SOURCES.md                             # where every input comes from, how to rebuild it
├── MANIFEST.csv  EXPECTED_OUTPUTS.json         # inventory / expected audit values
├── run_all.sh  requirements_freeze.txt         # reproduction driver / pinned environment
├── AI_USE_RECORD.md                            # Manuscript editing declaration
├── bmc_additional_file_1/                      # Additional file 1 (S1-S58, data, code)
├── bmc_additional_file_4/                      # Additional file 4 (vector verification)
├── github/
│   ├── analysis/                               # original analysis scripts
│   └── docs/                                   # original provenance notes
└── zenodo/
    ├── source_data/                            # frozen predictions, reference matrices
    ├── supplementary/                          # S1-S31 (+S17b/S17c), INDEX.md
    ├── figures/                                # earlier figure set
    ├── manuscript/                             # Chinese versions of main text and cover letter
    ├── _svgout/                                # figure sources
    └── checksums/                              # MD5 and SHA-256 lists
```

## Data availability

Training data sources (public):
- LINCS L1000: GSE92742 (level 5, moderated Z-scores)
- DepMap CRISPR: 21Q2 public release, CERES scores
- ChEMBL 37 (CPI annotations)
- GEO: GSE61302, GSE11917, GSE17579, GSE20986, GSE21413, GSE25941, GSE33622, GSE50378, GSE50397, GSE53751, GSE62914, GSE22886, GSE60235 (13 series)

Large inputs are not stored in this repository: the beta2020 level 5 MODZ matrix, the dcic2021 CD coefficient matrix (`cp_coeff_mat.gctx`), GEO GSE92742 level 5, the benchmark prediction archive of Bai et al. (`benchmark_predictions.zip`) and sci-Plex3 (GEO GSM4150378). The READMEs in `bmc_additional_file_1/code/` name the environment variables that point to them; see also `DATA_SOURCES.md`.

No trained checkpoints are deposited: scoring is re-derived from the frozen predictions, which is what the reported contrasts need. The manuscript cites this repository by URL.

## Paths

Nothing in this package points at a particular machine. Scripts that read files from the repository resolve the root from their own location. Scripts that need data kept outside the repository read it from environment variables and stop with a message if a variable is unset:

| Variable | What it should point at |
|---|---|
| `GIGASCIENCE_V5` | the LINCS working copy that holds the cache files and raw matrices |
| `GIGASCIENCE_55POINT` | the earlier submission folder used for the per-drug detail tables |
| `GIGASCIENCE_FIGWORK` | the figure working copy with `source_data/frozen_multimetric_perrow_scores.csv` |
| `GCP_WORKSPACE` | the earlier G2CP working copy with the caches |
| `GCP_SCRATCH` | any folder holding the intermediate `.npz`/`.json` files |
| `DESKTOP_ROOT` | the folder that holds the third-party inputs (GTEx tables, DepMap exports) |

## Citation

```bibtex
@misc{wei2026evaluationmatrices,
  title={Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark},
  author={Wei, Kairui and Wang, Yayu and Ren, Jiayi and Zhan, Lijing and Qi, Canyang and Li, Shuyi and Aishan, Muladili and Yu, Guanglei and Bi, Xuehua},
  year={2026},
  howpublished={Reproduction snapshot, tag bmc-genomics-submission-v18.3}
}
```

The companion modelling framework is cited separately:

```bibtex
@article{wei2026g2cp,
  title={Cancer cell line heterogeneity imposes a primary bottleneck for virtual perturbation screening at scale},
  author={Wei, Kairui and Zhan, Lijing and Qi, Canyang},
  journal={bioRxiv},
  year={2026},
  doi={10.64898/2026.08.10.743942}
}
```

## License

Code in this repository is licensed under the MIT License; author-created data, model weights and figures are dedicated to the public domain under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). Third-party resources keep their original licences.

## Author

**Kairui Wei** - College of Medical Engineering and Technology, Xinjiang Medical University, Urumqi 830017, China
