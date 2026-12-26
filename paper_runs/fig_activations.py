"""Fig 25: soleus, gastrocnemius, tibialis anterior activation (right leg). Usage: python3 fig_activations.py <results_paper_vX>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import os
R = Path(sys.argv[1]); FINAL = bool(os.environ.get("BIEXO_FINAL"))
OUT = R / ("figures_final" if FINAL else "figures"); OUT.mkdir(exist_ok=True)
FDIR = R / ("figdata_ms" if FINAL else "figdata"); ADIR = R / ("analysis_ms" if FINAL else "analysis")
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
COL = {"unpowered": "#8a8984", "default": "#eb6834", "group": "#1baf7a", "personal": "#2a78d6"}
LAB = {"unpowered": "unpowered", "default": "default", "group": "group-optimised", "personal": "personally optimised"}
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7.2, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.facecolor": SURF, "figure.facecolor": SURF})
IDS = [f"P{i}" for i in range(1, 8)]; CONDS = ["unpowered", "default", "group", "personal"]
A = pd.read_csv(FDIR / "activations.csv")
MUS = [("Soleus", "soleus"), ("Gastroc", "gastrocnemius"), ("TibialisAnt", "tibialis anterior")]
fig, axs = plt.subplots(3, 2, figsize=(7.4, 6.4), gridspec_kw={"width_ratios": [1.6, 1]})
rows = []
for r, (m, name) in enumerate(MUS):
    ax = axs[r, 0]
    for c in CONDS:
        X = np.array([A[(A.participant == p) & (A.condition == c) & (A.muscle == m)].sort_values("gc_pct").activation.values for p in IDS])
        gc = A[(A.participant == IDS[0]) & (A.condition == c) & (A.muscle == m)].sort_values("gc_pct").gc_pct.values
        mu, sd = X.mean(0), X.std(0, ddof=1)
        ax.fill_between(gc, np.clip(mu - sd, 0, None), mu + sd, color=COL[c], alpha=0.12, lw=0)
        ax.plot(gc, mu, color=COL[c], lw=1.6 if c == "personal" else 1.2)
        for p, x in zip(IDS, X): rows.append(dict(muscle=name, condition=c, participant=p, peak=x.max(), mean=x.mean()))
    ax.set_xlim(0, 100); ax.set_ylim(0, None); ax.set_ylabel("activation"); ax.set_title(f"{'abc'[r]}  {name.capitalize()}, mean ± SD (n = 7)")
    if r == 2: ax.set_xlabel("gait cycle (%)")
P = pd.DataFrame(rows)
for r, (m, name) in enumerate(MUS):
    ax = axs[r, 1]; d = P[P.muscle == name].pivot(index="participant", columns="condition", values="peak").loc[IDS, CONDS]
    for p in IDS: ax.plot(range(4), d.loc[p], color=AXIS, lw=0.8, zorder=1)
    for j, c in enumerate(CONDS): ax.scatter(np.full(7, j), d[c], s=14, color=COL[c], zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels(["unpow.", "default", "group", "personal"]); ax.set_ylim(0, None)
    rel = 100 * (d["personal"] / d["unpowered"] - 1); rd = 100 * (d["default"] / d["unpowered"] - 1)
    ax.set_title(f"{'def'[r]}  Peak; default {rd.mean():+.0f}%, personal {rel.mean():+.0f}%"); ax.grid(axis="x", visible=False)
fig.legend(handles=[Line2D([], [], color=COL[c], lw=1.6, label=LAB[c]) for c in CONDS], loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.03, 1, 1))
for ext in ("pdf", "png"): fig.savefig(OUT / f"fig25_muscle_activations.{ext}", dpi=220, bbox_inches="tight")
S = P.groupby(["muscle", "condition"])["peak"].agg(["mean", "std"]).round(3)
S.to_csv(ADIR / "activation_peaks_summary.csv"); P.to_csv(ADIR / "activation_peaks.csv", index=False)
print(S.to_string())
