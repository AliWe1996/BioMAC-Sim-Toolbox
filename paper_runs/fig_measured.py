"""Measured gait: no exo, unpowered, default (Session 1) and optimised (Session 2)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import wilcoxon
D = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
COL = {"noExo": "#c3c2b7", "unpowered": "#52514e", "powered": "#eb6834", "optimised": "#2a78d6"}
LS = {"noExo": ":", "unpowered": "-", "powered": "-", "optimised": "-"}
LAB = {"noExo": "no exo (S1)", "unpowered": "unpowered (S1)", "powered": "default (S1)", "optimised": "thesis-optimised (S2)"}
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7.5, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.facecolor": SURF, "figure.facecolor": SURF})
IDS = [f"P{i}" for i in range(1, 8)]; CONDS = ["noExo", "unpowered", "powered", "optimised"]
T = pd.read_csv(D / "measured_all_conditions.csv")
VARS = [("hip_flexion_r", "Hip angle", "deg (+ flexion)"), ("knee_angle_r", "Knee angle", "deg (− flexion)"),
        ("ankle_angle_r", "Ankle angle", "deg (+ dorsiflexion)"), ("GRF_x_r", "Horizontal GRF", "BW"), ("GRF_y_r", "Vertical GRF", "BW")]
def cur(p, c, v): return T[(T.participant == p) & (T.condition == c) & (T.variable == v)].sort_values("gc_pct")["mean"].values
def save(fig, name):
    for ext in ("pdf", "png"): fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)
g = np.arange(100)
# ---- Fig 15: group mean +- SD
fig, axs = plt.subplots(2, 3, figsize=(7.4, 4.3)); axs = axs.ravel()
for ax, (v, ttl, yl) in zip(axs, VARS):
    for c in CONDS:
        A = np.array([cur(p, c, v) for p in IDS]); mu, sd = A.mean(0), A.std(0, ddof=1)
        if c in ("unpowered", "powered", "optimised"): ax.fill_between(g, mu - sd, mu + sd, color=COL[c], alpha=0.10, lw=0)
        ax.plot(g, mu, LS[c], color=COL[c], lw=1.4 if c != "noExo" else 1.1)
    ax.set_title(ttl); ax.set_ylabel(yl, fontsize=7); ax.set_xlim(0, 100); ax.axhline(0, color=AXIS, lw=0.6, zorder=0); ax.set_xlabel("gait cycle (%)")
# feature panel: offset-invariant ankle features (Session 2 shows a constant offset in swing, see text)
feat = {}
for c in CONDS:
    a = np.array([cur(p, c, "ankle_angle_r") for p in IDS])
    dfi = a[:, :62].argmax(1)
    push = np.array([a[k, dfi[k]] - a[k, dfi[k]:80].min() for k in range(len(IDS))])
    sw = a[:, 75:96].mean(1)
    feat[c] = dict(PUSH=push, ROM=np.ptp(a, 1), SWING=sw)
ax = axs[5]
xs = np.arange(2); w = 0.2
for k, c in enumerate(CONDS):
    m = [feat[c][f].mean() for f in ["PUSH", "ROM"]]; s_ = [feat[c][f].std(ddof=1) for f in ["PUSH", "ROM"]]
    ax.bar(xs + (k - 1.5) * w, m, w, yerr=s_, color=COL[c], error_kw=dict(lw=0.7, capsize=2, ecolor=INK2))
ax.set_xticks(xs, ["push-off excursion\n(peak DF → min PF)", "ankle ROM"]); ax.set_ylabel("deg"); ax.set_title("Ankle excursion (offset-free)"); ax.grid(axis="x", visible=False)
h = [Line2D([], [], color=COL[c], ls=LS[c], lw=1.4, label=LAB[c]) for c in CONDS]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.06), ncol=4)
fig.text(0.01, -0.1, "Measured right leg, mean ± SD across n = 7 (no-exo trial without SD band). S1 = Session 1, S2 = Session 2. Session-2 ankle angles are offset by +4.7° on average in swing (exo inactive),\nlikely a calibration/marker difference between sessions; compare shapes and excursions rather than absolute ankle angles.", fontsize=6.3, color=MUTED)
fig.tight_layout(); save(fig, "fig15_measured_conditions")
# ---- Fig 16: individual ankle angle and vertical GRF
fig, axs = plt.subplots(2, 7, figsize=(7.6, 3.2), sharex=True, sharey="row")
for j, p in enumerate(IDS):
    for i, (v, yl) in enumerate([("ankle_angle_r", "ankle angle (deg)"), ("GRF_y_r", "vertical GRF (BW)")]):
        ax = axs[i, j]
        for c in CONDS: ax.plot(g, cur(p, c, v), LS[c], color=COL[c], lw=1.1 if c != "noExo" else 0.9)
        if i == 0: ax.set_title(p)
        if j == 0: ax.set_ylabel(yl, fontsize=7)
        if i == 1: ax.set_xlabel("GC (%)"); ax.set_xticks([0, 50, 100])
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.08), ncol=4)
fig.tight_layout(); save(fig, "fig16_measured_individual")
# ---- stats: change vs unpowered
rows = []
for c in ["powered", "optimised"]:
    for f in ["PUSH", "ROM", "SWING"]:
        d = feat[c][f] - feat["unpowered"][f]
        rows.append(dict(condition=c, feature=f, mean_change=d.mean(), sd=d.std(ddof=1), n_neg=int((d < 0).sum()), p=wilcoxon(d).pvalue))
d = feat["optimised"]; 
for f in ["PUSH", "ROM", "SWING"]:
    dd = feat["optimised"][f] - feat["powered"][f]
    rows.append(dict(condition="optimised-vs-default", feature=f, mean_change=dd.mean(), sd=dd.std(ddof=1), n_neg=int((dd < 0).sum()), p=wilcoxon(dd).pvalue))
S = pd.DataFrame(rows); S.to_csv(OUT / "measured_ankle_feature_changes.csv", index=False); print(S.round(3).to_string())
st = T.groupby(["participant", "condition"]).stride_s.first().unstack()[CONDS]; print((st*1).round(3)); print(st.mean().round(3))
