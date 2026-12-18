# Additional file 1

Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark

## Contents

- Supplementary_table_index.md is the reader-facing index of 21 related analysis groups. Original numerical CSV identifiers are retained for the reproducibility scripts.
- Data_guide.md lists the files, column names, row counts and abbreviations.
- Table_notes.md describes the estimands for the numbered supplementary tables.
- csv/ contains the study-team tables and the S32–S58 analyses based on supplied scores and external source files.
- detail/ contains companion tables, the S26 per-row table, the S36 prefilter drug list, the signature lists for S43 and S45 (including the archived frozen-subset mask for S43 used in Table S58), and the S58 CD-repair manifest, repair log and full model/pairwise tables.
- code/ includes analysis and figure scripts. The figure scripts retain earlier numbering. The commands below identify the current panels.
- code/single_step/ rebuilds the LINCS references for S43–S47. code/seven_single_step/ uses the archived predictions for S48–S52c, S54, S55 and S57 and the archived scores for S36b, and the archived scores for S56a and S56b. code/sciplex3/ covers S53 and S53b. See the README in each directory for inputs and run order.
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

Tables S57–S57c additionally require benchmark_predictions.zip and Table S31; run `python code/seven_single_step/benchmark_targets.py --archive benchmark_predictions.zip --af1-root . --out reproduced_S57`. S58 records the complete-matrix reanalysis; validate its summary rows with `python code/seven_single_step/reproduce_S58.py --af1-root .` (add `--repaired-gctx <path> [--scan]` with a local repaired cp_coeff_mat.gctx). The main recheck reads tables S20, S30 and S31, the S23 signature membership file and the S36 prefilter drug list. Preserve the relative paths of the original files. The random seed is 20261214, with separate streams by analysis and shared draws across the raw and centered versions of each G2CP cohort. These checks condition on the available drug-level and record-level scores and do not require network access. Plotting requires Matplotlib, and plot_fig4_centering.py also requires SciPy. The input-dependent calculations have been checked with Python 3.12.16.

## Interpretation

The analysis does not repeat model training or reconstruct raw profiles. The G2CP holdout tests exclusion during adaptation only. The S31 scores condition on the archived predictions and references. The reported uncertainty for the new contrasts is conditional on the fitted predictors, observed cells and underlying reference products. The annotations in Fig. 1D describe model rankings on a fixed record set. They do not measure biological validity.

## Provenance

The post hoc code, table summaries, documentation and figure data were prepared with assistance from ChatGPT (OpenAI). The Methods describe the scope and validation checks. Source datasets and original models have their own terms and are cited in the manuscript.

## Earlier snapshot

The [original analysis repository](https://github.com/wkr112344/Evaluation-matrices-reverse-model-rankings-and-expose-gene-mean-effects-in-omics-benchmarks) identifies the data and code for the earlier study version with tag `gigascience-submission-20261209`. The snapshot retains its earlier manuscript title and numbering. Figure and table numbers differ from that snapshot. Use this archive and the manuscript for the current numbering. The benchmark-target comparison is Table A in Additional file 2. Original table identifiers are retained, including gaps; the core numerical files are unchanged from the previous analysis version.
