# External test in sci-Plex3 (table S53)

Inputs (GEO GSM4150378, series GSE139944; Srivatsan et al. 2020) in the folder given by SCIPLEX3_DIR:
`GSM4150378_sciPlex3_A549_MCF7_K562_screen_UMI.count.matrix.gz` (3.1 GB), `..._screen_cell.annotations.txt.gz`, `..._screen_gene.annotations.txt.gz`, `GSM4150378_sciPlex3_pData.txt.gz`.

Order: 01_extract_landmarks.py (970 of the 978 LINCS landmark genes, sparse counts; about 2 min, 8 GB RAM) → 02_signatures_and_test.py with CD shrinkage 0.1, 0.5 and 0.9 as argument (standardized difference and CD, each against vehicle cells or all cells of the cell line and replicate) → 03_plate_population.py (robust z-scores of well profiles against all wells of the plate or its vehicle wells, as for CMap level 4) → 04_make_s53.py.
Requires NumPy, pandas and SciPy. Drug bootstrap 2,000, seed 20261216. Post hoc.
