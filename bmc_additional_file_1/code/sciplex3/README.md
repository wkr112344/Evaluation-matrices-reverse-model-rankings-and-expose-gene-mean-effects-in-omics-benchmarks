# External test in sci-Plex3 (table S53)

Inputs (GEO GSM4150378, series GSE139944; Srivatsan et al. 2020) in the folder given by SCIPLEX3_DIR:
`GSM4150378_sciPlex3_A549_MCF7_K562_screen_UMI.count.matrix.gz` (3.1 GB), `..._screen_cell.annotations.txt.gz`, `..._screen_gene.annotations.txt.gz`, `GSM4150378_sciPlex3_pData.txt.gz`.

Order: 01_extract_landmarks.py (970 of the 978 LINCS landmark genes, sparse counts; about 2 min, 8 GB RAM) → 02_signatures_and_test.py with CD shrinkage 0.1, 0.5 and 0.9 as argument (standardized difference and CD, each against vehicle cells or all cells of the cell line and replicate) → 03_plate_population.py (robust z-scores of well profiles against all wells of the plate or its vehicle wells, as for CMap level 4) → 04_make_s53.py.
Requires NumPy, pandas and SciPy. Drug bootstrap 2,000, seed 20261216. Post hoc.

## Sensitivity analysis, Table S53b

After step 01, run 02b_exclude_all_doses.py once for each shrinkage value (0.1, 0.5 and 0.9). This omits all doses of the target compound when estimating the shared predictor and the shared reference mean. Only the cell-based arms are included. The following commands combine the three summaries from the directory indicated by SCIPLEX3_DIR.

```python
import os
from pathlib import Path
import pandas as pd
folder = Path(os.environ["SCIPLEX3_DIR"])
frames = []
for value in (0.1, 0.5, 0.9):
    frame = pd.read_csv(folder / f"sciplex3_summary_lam{value}_exdrug.csv")
    frame.insert(0, "cd_shrinkage", value)
    frames.append(frame)
pd.concat(frames, ignore_index=True).to_csv(folder / "S53b_sciplex3_exclude_all_doses.csv", index=False)
```
