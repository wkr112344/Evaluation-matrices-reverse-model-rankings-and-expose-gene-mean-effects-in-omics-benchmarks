"""Fig. S10: breadth of reference sensitivity (Tables S56a and S56b). Redrawn from the archived table values."""
import argparse
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
p = argparse.ArgumentParser(); p.add_argument("--cells", type=Path, required=True); p.add_argument("--pairs", type=Path, required=True); p.add_argument("--out", type=Path, required=True); a = p.parse_args()
png = a.out.with_suffix(".png")
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#607581", "text.color": "#182732", "ytick.color": "#182732", "xtick.color": "#182732"})
BLUE, ORANGE, INK, GRID, TEAL, GREY = "#15658c", "#bb471d", "#132938", "#d5dfe3", "#007974", "#8a96a0"
c = pd.read_csv(a.cells).sort_values("n_drugs", ascending=False).reset_index(drop=True)
x = pd.read_csv(a.pairs); x = x[(x.subset == "full_S31") & ~x.with_MultiDCP].sort_values("gap_change").reset_index(drop=True)
assert len(c) == 12 and c.MT_point_flip.all() and c.MT_supported_flip.sum() == 6
assert len(x) == 15 and x.change_supported.sum() == 12 and x.point_flip.sum() == 3
fig = plt.figure(figsize=(6.6929, 4.5))
A = fig.add_axes([0.13, 0.14, 0.33, 0.665]); B = fig.add_axes([0.665, 0.14, 0.315, 0.665])
for ax in (A, B):
    ax.axvline(0, color="#607581", lw=0.8); ax.grid(axis="x", color=GRID, lw=0.4, zorder=0); ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0, pad=3, labelsize=7.6); ax.tick_params(axis="x", labelsize=7.6)
y = np.arange(len(c))
for key, off, col, mk, lab in [("beta", -0.17, BLUE, "o", "MODZ (beta2020)"), ("dcic", 0.17, ORANGE, "s", "CD (dcic2021)")]:
    v = c["MT_" + key]
    A.errorbar(v, y + off, xerr=[v - c[key + "_lo"], c[key + "_hi"] - v], fmt=mk, color=col, ms=3.6, lw=1.0, capsize=1.6, label=lab, zorder=3)
A.set_yticks(y); A.set_yticklabels([f"{r.cell}{' *' if r.MT_supported_flip else ''}  ({r.n_drugs})" for r in c.itertuples()])
A.set_ylim(len(c) - 0.4, -0.6); A.set_xlabel("MultiDCP minus TranSiGen", fontsize=8.2)
A.legend(frameon=False, fontsize=7.2, loc="lower center", bbox_to_anchor=(0.42,1.02), ncol=2, handletextpad=0.3, columnspacing=1.4, borderaxespad=0)
yb = np.arange(len(x))
for r in x.itertuples():
    col = TEAL if r.change_supported else GREY
    B.errorbar(r.gap_change, r.Index, xerr=[[r.gap_change - r.lo95], [r.hi95 - r.gap_change]], fmt="o", color=col, ms=3.6, lw=1.1, capsize=1.8, zorder=3)
B.set_yticks(yb); B.set_yticklabels([f"{r.A} \u2212 {r.B}" for r in x.itertuples()])
B.set_ylim(len(x) - 0.4, -0.6); B.set_xlabel("Gap on MODZ minus gap on CD", fontsize=8.2)
B.text(0.50, 1.055, "12 of 15 intervals exclude zero", transform=B.transAxes, ha="center", va="center", fontsize=7.4, color=TEAL)
fig.text(0.01, 0.943, "A", fontweight="bold", fontsize=10); fig.text(0.04, 0.943, "MultiDCP versus TranSiGen in 12 cell lines", fontweight="bold", fontsize=8.9)
fig.text(0.535, 0.943, "B", fontweight="bold", fontsize=10); fig.text(0.565, 0.943, "Score gaps among six other models", fontweight="bold", fontsize=8.9)
fig.savefig(a.out, dpi=350,metadata={"CreationDate":None} if a.out.suffix==".pdf" else None); fig.savefig(png, dpi=400); print("wrote", a.out, png)
