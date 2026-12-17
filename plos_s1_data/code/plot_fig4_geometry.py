"""Draw the new Fig 4 (reference disagreement / prediction-difference geometry).

Inputs (all in ../fig_geom relative to this script's parent _rw_out):
  figdata_A_C_records.csv, figdata_B_quartiles.csv,
  figdata_D_heatmap_all.csv, figdata_E_F_cases.csv, figdata_E_F_case_vectors.csv
Outputs: Fig4_geometry.pdf / .png / .tif in _rw_out.

Style follows the new Fig 1 / Fig 3 (plot_fig4.py): DejaVu Sans 9 pt, bold
left panel headings, palette 15658c / bb471d / 132938 / 647581, spines
top/right off. Every number printed on the figure is asserted against the
tables.

Layout is explicit (positions in points on a 6.69 x 8.72 in canvas, PLOS max
height 8.75 in): row 1 A / B, row 2 C / D, row 3 E / F.  The E/F case details
sit above their axes (subtitle block) so that no text box covers the scatter.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import gaussian_kde

p = argparse.ArgumentParser()
p.add_argument("--input", type=Path, default=Path(__file__).resolve().parents[1] / "fig_geom")
p.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1] / "Fig4_geometry.pdf")
a = p.parse_args()

R = pd.read_csv(a.input / "figdata_A_C_records.csv")
B = pd.read_csv(a.input / "figdata_B_quartiles.csv")
DH = pd.read_csv(a.input / "figdata_D_heatmap_all.csv")
CASE = pd.read_csv(a.input / "figdata_E_F_cases.csv")
VEC = pd.read_csv(a.input / "figdata_E_F_case_vectors.csv")
S41B = pd.read_csv(a.input / "Supplementary Material - S41b_reference_agreement_summary.csv")

# ---------------------------------------------------------------- assertions
assert len(R) == 11275 and int(R.adaptation_holdout.sum()) == 1033
assert int(R.specified_crossover.sum()) == 9263
assert (R.interaction <= 0).sum() == 80 and R.loc[R.interaction <= 0, "specified_crossover"].sum() == 0
qa = B[B.record_set == "all"].sort_values("rho_quartile")
qh = B[B.record_set == "adaptation_holdout"].sort_values("rho_quartile")
cuts = [round(float(qa.rho_max.iloc[i]), 4) for i in range(3)]
assert cuts == [0.3432, 0.4057, 0.4713]
assert round(float(R.rho.median()), 4) == 0.4057
assert round(float(R.rho.min()), 4) == 0.0593 and round(float(R.rho.max()), 4) == 0.9218
assert round(float(R.interaction.min()), 3) == -0.172 and round(float(R.interaction.max()), 3) == 1.050
BA = qa.set_index("rho_quartile"); BH = qh.set_index("rho_quartile")
assert np.allclose(BA.crossover_rate.values, [0.871586, 0.843207, 0.806955, 0.764455], atol=1e-5)
assert np.allclose(BA.interaction_median.values, [0.318014, 0.283203, 0.246820, 0.213761], atol=1e-5)
assert np.allclose(BH.crossover_rate.values, [0.771084, 0.686992, 0.673993, 0.686792], atol=1e-5)
assert np.allclose(BH.interaction_median.values, [0.296079, 0.247106, 0.219226, 0.212695], atol=1e-5)
d_all = BA.crossover_rate.iloc[0] - BA.crossover_rate.iloc[3]
di_all = BA.interaction_median.iloc[0] - BA.interaction_median.iloc[3]
assert round(d_all, 3) == 0.107 and round(di_all, 3) == 0.104
assert round(float(qa.crossover_hi95.max()), 3) == 0.901
assert round(float(qa.interaction_hi95.max()), 3) == 0.343
SR = S41B.set_index("record_set")
for key, cr, cl, ch, ir, il, ih in [
        ("all", .10713, .070862, .147767, .104254, .082720, .131235),
        ("adaptation_holdout", .084292, -.050354, .220661, .083384, .032264, .137629)]:
    q = SR.loc[key]
    assert np.allclose([q.q1_minus_q4_crossover, q.q1_minus_q4_crossover_lo95, q.q1_minus_q4_crossover_hi95,
                        q.q1_minus_q4_interaction, q.q1_minus_q4_interaction_lo95, q.q1_minus_q4_interaction_hi95],
                       [cr, cl, ch, ir, il, ih], atol=2e-4), key
def _iffmt(v, nd=3):
    return ("−" if v < 0 else "") + f"{abs(v):.{nd}f}"
# heatmap values in row order low, mid, high x cols low, mid, high
Hv = np.array([[DH[(DH.rho_tertile == r) & (DH.alignment_tertile == c)].crossover_rate.iloc[0]
                for c in ["low", "mid", "high"]] for r in ["low", "mid", "high"]])
Hn = np.array([[int(DH[(DH.rho_tertile == r) & (DH.alignment_tertile == c)].n_records.iloc[0])
                for c in ["low", "mid", "high"]] for r in ["low", "mid", "high"]])
assert Hn.sum() == 11275
assert np.allclose(Hv.round(3), np.array([[0.700, 0.925, 0.964], [0.703, 0.872, 0.930], [0.614, 0.818, 0.865]]))
# cases and vectors
for _, r in CASE.iterrows():
    v = VEC[VEC.case == r.case]
    assert len(v) == 978
    pdiff, rdiff = v.pred_diff.values, v.ref_diff.values
    assert abs(np.dot(pdiff, rdiff) - r.interaction) < 5e-5
    assert abs(np.linalg.norm(pdiff) - r.prediction_separation) < 5e-4
    assert abs(np.linalg.norm(rdiff) - r.reference_separation) < 5e-4
    cosv = np.dot(pdiff, rdiff) / np.linalg.norm(pdiff) / np.linalg.norm(rdiff)
    assert abs(cosv - r.directional_alignment) < 5e-4
E = CASE.loc[CASE.case.str.startswith("E")].iloc[0]
F = CASE.loc[CASE.case.str.startswith("F")].iloc[0]
assert (round(E.rho, 3), round(E.reference_separation, 3), round(E.directional_alignment, 3)) == (0.176, 1.283, 0.046)
assert (round(E.D_beta2020, 3), round(E.D_dcic2021, 3), round(E.interaction, 3)) == (0.161, 0.094, 0.067)
assert not bool(E.specified_crossover)
assert (round(F.rho, 3), round(F.reference_separation, 3), round(F.directional_alignment, 3)) == (0.806, 0.623, 0.419)
assert (round(F.D_beta2020, 3), round(F.D_dcic2021, 3), round(F.interaction, 3)) == (0.073, -0.103, 0.176)
assert bool(F.specified_crossover)

# ---------------------------------------------------------------- style
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#607581", "text.color": "#182732",
                     "ytick.color": "#182732", "xtick.color": "#182732",
                     "axes.labelsize": 8.6, "xtick.labelsize": 8.2, "ytick.labelsize": 8.2,
                     "legend.fontsize": 7.8, "mathtext.fontset": "dejavusans"})
BLUE, ORANGE, INK, GREY = "#15658c", "#bb471d", "#132938", "#647581"
LIGHT = "#9fc3d8"

# ---------------------------------------------------------------- canvas / layout (points)
W, Hin = 6.6929, 8.72  # 170 mm wide; height under the PLOS 8.75 in cap
Hp = Hin * 72.0
L1, CW = 0.104, 0.370
L2 = 0.585
TOP = Hp - 25.0          # row 1 axes top
H1, GAP12, H2, GAP23, H3, BOT = 146.0, 60.0, 132.0, 94.0, 138.84, 32.0
R1B = TOP - H1
R2T = R1B - GAP12
R2B = R2T - H2
R3T = R2B - GAP23
R3B = R3T - H3
assert abs(R3B - BOT) < 1e-6, (R3B, BOT)
assert R2B - R3T == GAP23 and GAP23 > 80, "room for the C xlabel and the E/F subtitle block"
assert R1B - R2T == GAP12 and GAP12 > 55, "room for the A/B xlabels and the C/D titles"

def fy(v):
    return v / Hp

fig = plt.figure(figsize=(W, Hin))

def panel(ax, letter, title, pad=10, size=9.8):
    ax.set_title(letter + "  " + title, loc="left", fontweight="bold", fontsize=size, pad=pad)

# ================================================================ A
ax = fig.add_axes([L1, fy(R1B), CW, fy(H1)])
rho = R.rho.values
bins = np.linspace(0.04, 0.94, 46)
ax.hist(rho, bins=bins, density=True, color=BLUE, alpha=.32, edgecolor="white", lw=.35, zorder=1,
        label="All records (n = 11,275)")
hold = R.loc[R.adaptation_holdout, "rho"].values
kde = gaussian_kde(hold)
xs = np.linspace(0.05, 0.94, 400)
ax.plot(xs, kde(xs), color=ORANGE, lw=1.5, zorder=3, label="Adaptation holdout (n = 1,033)")
for q in cuts:
    ax.axvline(q, color=GREY, lw=.75, ls=(0, (2.4, 2.2)), zorder=0.5)
ax.set(xlim=(0.04, 0.94), ylim=(0, 5.2), xlabel="Reference agreement ρ (beta2020 vs dcic2021)",
       ylabel="Density")
tr = ax.get_xaxis_transform()
segs = [0.0593] + cuts + [0.9218]
for i in range(4):
    ax.text((segs[i] + segs[i + 1]) / 2, 0.025, f"Q{i+1}", transform=tr, ha="center", va="bottom",
            rotation=90, fontsize=7.6, color=GREY,
            bbox=dict(facecolor="white", edgecolor="none", pad=.3), zorder=6)
ax.legend(loc="upper right", bbox_to_anchor=(1.0, .995), frameon=True, facecolor="white", edgecolor="none",
          framealpha=1, borderpad=.3, handlelength=1.4, borderaxespad=.0, labelspacing=.25)
panel(ax, "A", "Reference agreement ρ")

# ================================================================ B
HB = (H1 - 26.0) / 2.0
B1B = TOP - HB
B2B = R1B
B2T = B2B + HB
assert abs((B1B - 26.0) - B2T) < 1e-6
axb1 = fig.add_axes([L2, fy(B1B), CW, fy(HB)])
axb2 = fig.add_axes([L2, fy(B2B), CW, fy(HB)], sharex=axb1)
q = np.arange(4)
bw = 0.36
for j, (tab, col, lab) in enumerate([(BA, BLUE, "All records"), (BH, ORANGE, "Holdout")]):
    x = q + (j - 0.5) * bw
    for ax_, ykey, lkey, hkey in [(axb1, "crossover_rate", "crossover_lo95", "crossover_hi95"),
                                  (axb2, "interaction_median", "interaction_lo95", "interaction_hi95")]:
        y = tab[ykey].values
        lo = y - tab[lkey].values
        hi = tab[hkey].values - y
        if ax_ is axb1:
            ax_.bar(x, y, bw * .92, color=col, alpha=.88 if j == 0 else .78, zorder=1)
            ax_.errorbar(x, y, yerr=[lo, hi], fmt="none", ecolor=INK, lw=.8, capsize=1.8, zorder=3)
        else:
            ax_.errorbar(x, y, yerr=[lo, hi], fmt="o" if j == 0 else "s", color=col, ms=4.4,
                         lw=1.1, capsize=1.9, zorder=3)
            ax_.plot(x, y, color=col, lw=.7, zorder=2, alpha=.7)
axb1.set_ylim(0, 1.58); axb1.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
axb1.set_ylabel("Crossover rate", fontsize=8.3)
axb1.tick_params(labelbottom=False)
axb2.set_ylabel("Interaction I (median)", fontsize=8.3)
axb2.set_xticks(q, ["Q1\n0.06–0.34", "Q2\n0.34–0.41", "Q3\n0.41–0.47", "Q4\n0.47–0.92"], fontsize=7.8)
axb2.set_xlabel("ρ quartile", fontsize=8.4)
axb2.set_ylim(0.17, 0.50); axb2.set_yticks([0.2, 0.3, 0.4])
ra, rh = SR.loc["all"], SR.loc["adaptation_holdout"]
for ax_ in (axb1, axb2):
    ax_.text(0.01, 0.985, "All: Q1 − Q4 = " + f"{ra.q1_minus_q4_crossover:.3f} [{ra.q1_minus_q4_crossover_lo95:.3f}, {ra.q1_minus_q4_crossover_hi95:.3f}]"
             if ax_ is axb1 else "All: Q1 − Q4 = " + f"{ra.q1_minus_q4_interaction:.3f} [{ra.q1_minus_q4_interaction_lo95:.3f}, {ra.q1_minus_q4_interaction_hi95:.3f}]",
             transform=ax_.transAxes, va="top", fontsize=6.9, color=BLUE)
    ax_.text(0.01, 0.790, "Holdout: Q1 − Q4 = " + f"{rh.q1_minus_q4_crossover:.3f} [{_iffmt(rh.q1_minus_q4_crossover_lo95)}, {rh.q1_minus_q4_crossover_hi95:.3f}]"
             if ax_ is axb1 else "Holdout: Q1 − Q4 = " + f"{rh.q1_minus_q4_interaction:.3f} [{_iffmt(rh.q1_minus_q4_interaction_lo95)}, {rh.q1_minus_q4_interaction_hi95:.3f}]",
             transform=ax_.transAxes, va="top", fontsize=6.9, color=ORANGE)
axb1.set_title("B  Reversal rate and interaction", loc="left", fontweight="bold", fontsize=9.8, pad=10)

# ================================================================ C
ax = fig.add_axes([L1, fy(R2B), CW, fy(H2)])
isx = R.specified_crossover.values
ax.scatter(R.loc[~isx, "rho"], R.loc[~isx, "interaction"], s=5, color=ORANGE, alpha=.55, lw=0, zorder=2,
           label="No crossover (n = 2,012)")
ax.scatter(R.loc[isx, "rho"], R.loc[isx, "interaction"], s=4, color=BLUE, alpha=.14, lw=0, zorder=1,
           label="Specified crossover (n = 9,263)")
ax.axhline(0, color=INK, lw=.8, ls=(0, (3, 2.5)), zorder=1.5)
for lab, row in [("E", E), ("F", F)]:
    ax.scatter([row.rho], [row.interaction], s=42, facecolor="white", edgecolor=INK, lw=1.0, zorder=6)
    ax.annotate(lab, (row.rho, row.interaction), xytext=(5, 4), textcoords="offset points",
                fontsize=9.5, fontweight="bold", color=INK, zorder=7,
                path_effects=[pe.withStroke(linewidth=2.8, foreground="white")])
ax.set(xlim=(0.04, 0.94), ylim=(-0.20, 1.09), xlabel="Reference agreement ρ",
       ylabel="Interaction I = (BB − BD) − (DB − DD)")
ax.text(0.012, 0.018, "I ≤ 0: 80 records, no crossover", transform=ax.transAxes, ha="left", va="bottom",
        fontsize=7.4, color=GREY, bbox=dict(facecolor="white", edgecolor="none", alpha=.85, pad=.8), zorder=7)
ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="none", framealpha=1,
          markerscale=1.6, handletextpad=.2, borderpad=.3)
panel(ax, "C", "Interaction vs agreement")

# ================================================================ D
cwt = 10.0; cgap = 4.0
colw_pt = CW * W * 72.0
heat_w = (colw_pt - cwt - cgap) / (W * 72.0)
cbar_x = L2 + (colw_pt - cwt) / (W * 72.0)
ax = fig.add_axes([L2, fy(R2B), heat_w, fy(H2)])
cax = fig.add_axes([cbar_x, fy(R2B), cwt / (W * 72.0), fy(H2)])
cmap = LinearSegmentedColormap.from_list("crossover", ["#f2f6f8", "#c8dce8", "#7aa9c2", "#2a6f92", "#0d3c55"])
im = ax.imshow(Hv, cmap=cmap, vmin=0.58, vmax=0.98, aspect="auto")
for i in range(3):
    for j in range(3):
        v = Hv[i, j]
        col = "white" if v > 0.86 else INK
        ax.text(j, i - 0.10, f"{v:.3f}", ha="center", va="center", fontsize=9.2, fontweight="bold", color=col)
        ax.text(j, i + 0.19, f"n = {Hn[i, j]:,}", ha="center", va="center", fontsize=7.4, color=col)
ax.set_xticks(range(3), ["low", "mid", "high"])
ax.set_yticks(range(3), ["low", "mid", "high"])
ax.set_xlabel("Directional alignment cos θ (tertile)")
ax.set_ylabel("Reference agreement ρ (tertile)")
ax.tick_params(length=0)
for sp_ in ax.spines.values():
    sp_.set_visible(False)
ax.set_xticks(np.arange(-.5, 3, 1), minor=True); ax.set_yticks(np.arange(-.5, 3, 1), minor=True)
ax.grid(which="minor", color="white", lw=1.6); ax.tick_params(which="minor", length=0)
cb = fig.colorbar(im, cax=cax, ticks=[0.6, 0.7, 0.8, 0.9])
cb.ax.tick_params(labelsize=7.4, length=2, pad=1.5)
cb.outline.set_visible(False)
panel(ax, "D", "Crossover rate: ρ × alignment")

# ================================================================ E, F
def header(ax, letter, title, lines, fs_t=9.8, fs_i=7.4, gap=7.5, lh=1.36):
    """Bold panel heading on top, a small info block underneath; both above the axes."""
    Hpt = ax.get_position().height * Hin * 72.0
    t = ax.text(0, 1 + gap / Hpt, "\n".join(lines), transform=ax.transAxes, va="bottom", ha="left",
                fontsize=fs_i, linespacing=lh, color=INK)
    fig.canvas.draw()
    bb = t.get_window_extent(fig.canvas.get_renderer())
    ih = bb.height * 72.0 / fig.dpi
    ax.text(0, 1 + (gap + ih + 3.5) / Hpt, f"{letter}  {title}", transform=ax.transAxes, va="bottom",
            ha="left", fontsize=fs_t, fontweight="bold")
    return 1 + (gap + ih + 3.5) / Hpt

def neg(v, nd=3):
    return ("−" if v < 0 else "") + f"{abs(v):.{nd}f}"

for k, (row, letter, col, head, lines) in enumerate([
    (E, "E", ORANGE, "Low agreement, no reversal",
     [f"A375 · {E.drug}", f"ρ = {E.rho:.3f} · |ref diff| = {E.reference_separation:.3f}",
      f"cos θ = {E.directional_alignment:.3f} · I = {E.interaction:.3f}",
      f"D {E.D_beta2020:.3f} → {neg(E.D_dcic2021):}"]),
    (F, "F", BLUE, "High agreement, reversal",
     [f"HT29 · {F.drug}", f"ρ = {F.rho:.3f} · |ref diff| = {F.reference_separation:.3f}",
      f"cos θ = {F.directional_alignment:.3f} · I = {F.interaction:.3f}",
      f"D {F.D_beta2020:.3f} → {neg(F.D_dcic2021):}"])]):
    ax = fig.add_axes([L1 if k == 0 else L2, fy(R3B), CW, fy(H3)])
    v = VEC[VEC.case == row.case]
    ax.axhline(0, color=GREY, lw=.6, ls=(0, (3, 2.5)), zorder=1)
    ax.axvline(0, color=GREY, lw=.6, ls=(0, (3, 2.5)), zorder=1)
    ax.scatter(v.ref_diff, v.pred_diff, s=9, color=col, alpha=.55, lw=0, zorder=2)
    ax.set_xlim(-0.34, 0.27); ax.set_ylim(-0.215, 0.165)
    ax.set_xlabel("Reference difference (beta2020 − dcic2021)", fontsize=8.2)
    ax.set_ylabel("Prediction difference (beta − dcic version)", fontsize=8.2)
    ytop = header(ax, letter, head, lines)
    assert ytop * H3 <= H3 + GAP23 - 26 - 2, "E/F header leaves the row-3 slot"
    # data never sits in the header zone: axis ylim top is the only drawn region
    assert ax.get_ylim()[1] == 0.165 and ax.get_ylim()[0] == -0.215

fig.savefig(a.out, dpi=350)
fig.savefig(a.out.with_suffix(".png"), dpi=300)
print("wrote", a.out)
