# Changing only how reference signatures are constructed reverses model rankings in perturbation prediction

> **Current manuscript (17 Dec 2026, PLOS Computational Biology):** start at [MANUSCRIPT_20261217_MAP.md](MANUSCRIPT_20261217_MAP.md). Tables S32–S53 and their code are in [`plos_s1_data/`](plos_s1_data/); the seven-model vector check is in [`plos_s2_data/`](plos_s2_data/). The rest of this README describes the original analyses under their earlier numbering (Evaluation matrix dependence in omics prediction benchmarks: training–evaluation alignment, gene-mean effects and ranking stability).


> The repository URL retains the earlier title slug; renaming it would break the citation in the manuscript.

Reproducibility package for a manuscript now under review at PLOS Computational Biology (previously submitted to GigaScience). This repository holds
the analysis and figure-build code, the frozen prediction and reference matrices, the numbered
supplementary tables and the reproduction driver.

> **Scope.** This repository is the reproducibility package only (manuscript ref. [44]). The G2CP
> modelling framework described in the companion preprint (ref. [30]) is a separate project and
> lives at <https://github.com/wkr112344/G2CP-virtual-cell/tree/master/platform>. Nothing from that platform
> is needed here: the reported contrasts are re-derived from frozen predictions.
>
> **Reviewers:** start at [`REPRODUCTION_MAP.md`](REPRODUCTION_MAP.md), then
> [`zenodo/supplementary/INDEX.md`](zenodo/supplementary/INDEX.md) for table numbering, then
> `github/analysis/` for the scripts.

## Pinned submission snapshot

The data and code state used for the submitted manuscript is the snapshot tagged
**`gigascience-submission-20261209`** (commit at which the supplementary tables were aligned to
the manuscript's identifiers). Check out the tag, or the commit it points at:

```bash
git clone https://github.com/wkr112344/Evaluation-matrices-reverse-model-rankings-and-expose-gene-mean-effects-in-omics-benchmarks.git
cd Evaluation-matrices-reverse-model-rankings-and-expose-gene-mean-effects-in-omics-benchmarks
git checkout gigascience-submission-20261209   # or the commit this tag points at
```

`CITATION.cff` names this repository, and the manuscript cites it by URL.

Two earlier snapshots are kept for traceability: `a8d6b77` (tag `gigascience-submission-20261202`,
2026-12-02) and `8e22ed3` (the first reproducibility release). The 2026-12-09 commits
(`958baf6`, `87bb726`, `8e7a3de`) go beyond documentation: they renumber
`zenodo/supplementary/` to the manuscript's own identifiers (S1–S31 plus S17b/S17c), pin line
endings so the checksum lists verify on any platform, and fix the manuscript path in `run_all.sh`.
Details: [`zenodo/supplementary/INDEX.md`](zenodo/supplementary/INDEX.md).

## What is in the package

- `REPRODUCTION_MAP.md` — each paper conclusion mapped to the script, input, and expected output
- `MANIFEST.csv` — 404 entries: 354 files shipped to GitHub (113) or Zenodo (241), plus 50 recorded as duplicates of an archived copy (47) or as deliberately not included (3), each with its origin and role
- `github/analysis/` — analysis and figure-build scripts, including `stability_checks/_audit_numbers.py`
- `zenodo/source_data/` — frozen prediction matrices (11,275 × 978), reference matrices, and index files
- `zenodo/supplementary/` — the numbered supplementary tables under the manuscript's own identifiers: S1–S31 plus S17b/S17c at the top level, 15 detail files, and `INDEX.md` mapping each identifier to its filename. Analysis-era tables that were not submitted are kept unchanged under `zenodo/supplementary/analysis_artifacts/`
- `zenodo/figures/`, `zenodo/_svgout/` — the figure set and its vector sources
- `zenodo/checksums/` — MD5 and SHA-256 lists
- `reproduction_outputs/` — the earlier figure set and `analysis_summary.json`
- `run_all.sh` — reproduction driver; `requirements_freeze.txt` pins the archived Python 3.11 environment

## How to reproduce

Run `./run_all.sh` from a fresh checkout. It rebuilds S5/S6/S9 from the archived per-cell scores,
checks all key numbers against `EXPECTED_OUTPUTS.json`, and optionally rebuilds the raw DepMap
tables with `--data <pkg-root>` (raw pkg1–4 matrices are large and rebuilt from public sources;
see `DATA_SOURCES.md`). The checker resolves all paths relative to the script and accepts
`--expected`, `--data`, and `--manuscript`.

Checking convention: key numbers tolerate 5×10⁻⁴, interval endpoints 1×10⁻³. Compare one by one
with `github/analysis/stability_checks/_audit_numbers.py`, driven by `EXPECTED_OUTPUTS.json`. A
verification run reported 74 checks, 0 mismatched.

## Repository Structure

```
.
├── README.md  CITATION.cff  LICENSE*           # what this is, how to cite, licences
├── REPRODUCTION_MAP.md                         # each paper conclusion -> script + expected output
├── DATA_SOURCES.md                             # where every input comes from, how to rebuild it
├── MANIFEST.csv  EXPECTED_OUTPUTS.json         # file inventory / expected audit values
├── run_all.sh  requirements_freeze.txt         # reproduction driver / pinned environment
├── AI_USE_RECORD.md                            # AI-use statement
├── docs/                                       # frozen review and packaging records
├── github/
│   └── analysis/                               # 76 analysis scripts, grouped by chain
├── zenodo/
│   ├── source_data/                            # 814 MB derived data (frozen predictions, matrices, panels)
│   ├── supplementary/                          # S1-S31 (+S17b/S17c), detail/, INDEX.md, analysis_artifacts/
│   ├── figures/                                # fig1-7 and Figure S1/S2
│   ├── manuscript/                             # Chinese versions of the main text and cover letter
│   ├── _svgout/                                # figure sources
│   └── checksums/                              # MD5 and SHA-256 lists
└── reproduction_outputs/                       # earlier figure set and analysis_summary.json
```

## Data Availability

Training data sources (public):
- LINCS L1000: GSE92742 (level 5, moderated Z-scores)
- DepMap CRISPR: 21Q2 public release, CERES scores (the platform described in the companion preprint was trained on later releases; every score in this package uses 21Q2)
- ChEMBL 37 (CPI annotations)
- GEO: GSE61302, GSE11917, GSE17579, GSE20986, GSE21413, GSE25941, GSE33622, GSE50378, GSE50397, GSE53751, GSE62914, GSE22886, GSE60235 (13 series)

**This repository is the archival copy for the manuscript**: the snapshot tagged
`gigascience-submission-20261209`, which pins scripts, frozen prediction matrices,
aligned reference matrices, figures and supplementary tables. No trained checkpoints are
deposited: scoring is re-derived from the frozen predictions, which is what the reported
contrasts need. The tag is the identifier to check out; the manuscript cites this repository by URL.
Supplementary tables are named exactly as the manuscript cites them (S1–S31 plus S17b/S17c);
the analysis-era numbering is preserved under `zenodo/supplementary/analysis_artifacts/` and
mapped in `zenodo/supplementary/INDEX.md`. The earlier archive at 10.5281/zenodo.22720615
covers the preceding study, not this one.

### Tables added for the PLOS Computational Biology submission

Tables S32–S39 and the scripts for Figs 1, 3 and 4 were added after the GigaScience submission. They are supplied in the S1 Data archive of the PLOS Computational Biology submission, together with the code (`code/plot_fig4.py`, `code/recheck.py`). They are post hoc analyses of recorded scores. This pinned snapshot keeps the original analysis set S1–S31 plus S17b/S17c and is unchanged.

The original study's open resources: [GitHub](https://github.com/lynn-1998/UniPert-G2CP_reproduce) | [Zenodo](https://zenodo.org/records/20355906)

## Paths

Nothing in this snapshot points at a particular machine. Scripts that read files from the
snapshot resolve the repository root from their own location. Scripts that need data kept
outside the snapshot read it from environment variables and stop with a message if a
variable is unset:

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
  title={Evaluation matrix dependence in omics prediction benchmarks: training--evaluation alignment, gene-mean effects and ranking stability},
  author={Wei, Kairui and Wang, Yayu and Ren, Jiayi and Zhan, Lijing and Qi, Canyang and Li, Shuyi and Aishan, Muladili and Yu, Guanglei and Bi, Xuehua},
  year={2026},
  howpublished={Reproduction snapshot, tag gigascience-submission-20261209}
}
```

The companion modelling framework (ref. [30]) is cited separately:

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

**Kairui Wei** — College of Medical Engineering and Technology, Xinjiang Medical University, Urumqi 830017, China
