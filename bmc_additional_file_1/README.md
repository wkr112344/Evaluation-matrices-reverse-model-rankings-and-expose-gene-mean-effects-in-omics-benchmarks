# Additional file 1

Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark

## Contents

- Data_guide.md lists the files, column names, row counts and abbreviations.
- Table_notes.md describes the estimands for tables S1–S56.
- csv/ contains tables S1–S31 as provided by the study team, followed by S32–S56 based on supplied scores and external source files.
- detail/ contains the 15 original companion tables and the signature lists for S43 and S45.
- code/ includes analysis and figure scripts. The figure scripts retain earlier numbering. The commands below identify the current panels.
- code/single_step/ rebuilds the LINCS references for S43–S47. code/seven_single_step/ uses the archived predictions for S48–S52c, S54 and S55 and the archived scores for S36b, and the archived scores for S56a and S56b. code/sciplex3/ covers S53 and S53b. See the README in each directory for inputs and run order.
- SHA256SUMS records the files as packaged.

## Reproduction

Extract the archive. Run the following in the extracted folder containing this README with Python and the dependencies listed in code/requirements.txt.

```bash
python code/recheck.py --out reproduced
python code/make_s38_s39.py --out reproduced
python code/plot_fig1.py --out Fig2.pdf   # main Fig 2 (G2CP)
python code/plot_fig3.py --out Fig1D.pdf  # main Fig 1D (21 model pairs)
python code/plot_fig4_centering.py --out Fig4AD.pdf  # main Fig 4A–D
python code/plot_fig4_geometry.py --input figure_data --out Fig3.pdf  # main Fig 3
# S40–S42 need the frozen prediction and LINCS reference matrices from the study repository:
python code/make_geometry_tables.py --source <repository>/zenodo/source_data --s1data . --out reproduced_geometry
```

The analysis reads tables S20, S30 and S31, the S23 signature membership file and the S26 pre-filter per-record file. Preserve the relative paths of the original files. The random seed is 20261214, with separate streams by analysis and shared draws across the raw and centered versions of each G2CP cohort. These checks condition on the available drug-level and record-level scores and do not require network access. Plotting requires Matplotlib, and plot_fig4_centering.py also requires SciPy. The input-dependent calculations have been checked with Python 3.12.16.

## Interpretation

The analysis does not repeat model training or reconstruct raw profiles. The G2CP holdout tests exclusion during adaptation only. The S31 scores and the XPert–TranSiGen S26 comparison belong to separate scoring analyses. The reported uncertainty for the new contrasts is conditional on the fitted predictors, observed cells and underlying reference products. The annotations in Fig. 1D describe model rankings on a fixed record set. They do not measure biological validity.

## Provenance

The post hoc code, table summaries, documentation and figure data were prepared with assistance from ChatGPT (OpenAI). The Methods describe the scope and validation checks. Source datasets and original models have their own terms and are cited in the manuscript.

## Earlier snapshot

The [original analysis repository](https://github.com/wkr112344/Evaluation-matrices-reverse-model-rankings-and-expose-gene-mean-effects-in-omics-benchmarks) identifies the data and code for the earlier study version with tag `gigascience-submission-20261209`. The snapshot retains its earlier manuscript title and numbering. Figure and table numbers differ from that snapshot. Use this archive and the manuscript for the current numbering. Tables S32–S56 are supplied with this version. The two-model endpoint comparison is Table A and the DepMap network comparison Table B in Additional file 2.
