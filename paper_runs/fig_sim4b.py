"""Fig 26 / 27: unpowered (Sim2) vs Sim4b (hardware-deployed controller, 0.75 Nm/kg, tracking the measured
Session-2 gait) vs v3fix personal optimum (1 Nm/kg, predicted). Usage: python3 fig_sim4b.py <results_paper_v3fix>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R = Path(sys.argv[1]); FD = R / "figdata"; OUT = R / "figures"
MODE = sys.argv[2] if len(sys.argv) > 2 else "personal"
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
COL = {"unpowered": "#8a8984", "sim4b": "#c2399a", "personal": "#2a78d6", "sim4a_v2": "#e0a019", "sim4a_thesis": "#e0a019"}
LS = {"sim4a_thesis": "--"}
LAB = {"unpowered": "unpowered (Sim 2)", "sim4b": "Sim 4b: deployed controller, tracks measured Session 2",
       "personal": "personal optimum, 1 Nm/kg (predicted)",
       "sim4a_v2": "Sim 4a: deployed controller, predicted (corrected pipeline)", "sim4a_thesis": "Sim 4a: thesis (original pipeline)"}
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 6.8, "ytick.labelsize": 6.8, "legend.fontsize": 7.2, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.facecolor": SURF, "figure.facecolor": SURF})
IDS = [f"P{i}" for i in range(1, 8)]
M = pd.read_csv(FD / "sim4b_vs_v3_measured.csv")
if MODE == "sim4a":
    CONDS = ["unpowered", "sim4a_thesis", "sim4a_v2", "sim4b"]
    T = pd.read_csv(FD / "sim4a_vs_4b.csv"); K = pd.read_csv(FD / "sim4a_vs_4b_costs.csv")
else:
    CONDS = ["unpowered", "sim4b", "personal"]
    T = pd.read_csv(FD / "sim4b_vs_v3.csv"); K = pd.read_csv(FD / "sim4b_vs_v3_costs.csv")
rows = [("ankle_deg", "ankle angle\n(deg)"), ("bioMoment_Nmkg", "biological\nmoment (Nm/kg)"), ("exoTorque_Nmkg", "exo torque\n(Nm/kg)"),
        ("soleus", "soleus\nactivation"), ("gastroc", "gastrocnemius\nactivation")]
fig, axs = plt.subplots(len(rows), 8, figsize=(7.8, 6.6), sharex=True, sharey="row")
for j, pid in enumerate(IDS + ["mean"]):
    for i, (var, yl) in enumerate(rows):
        ax = axs[i, j]
        if var == "ankle_deg":
            for tr, ls in [("unpowered", ":"), ("optimised", "--")]:
                g = np.linspace(0, 100, 101)
                if pid == "mean":
                    mm = np.mean([np.interp(g, M[(M.participant == p) & (M.trial == tr)].gc_pct, M[(M.participant == p) & (M.trial == tr)].ankle_mean_deg) for p in IDS], 0)
                else:
                    d = M[(M.participant == pid) & (M.trial == tr)]; mm = np.interp(g, d.gc_pct, d.ankle_mean_deg)
                ax.plot(g, mm, ls, color=INK, lw=0.8, alpha=0.8)
        for c in CONDS:
            if var == "exoTorque_Nmkg" and c == "unpowered": continue
            if pid == "mean":
                A = np.array([T[(T.participant == p) & (T.condition == c)].sort_values("gc_pct")[var].values for p in IDS]); gc = np.sort(T.gc_pct.unique())
                mu, sd = A.mean(0), A.std(0, ddof=1); ax.fill_between(gc, mu - sd, mu + sd, color=COL[c], alpha=0.12, lw=0); y = mu
            else:
                d = T[(T.participant == pid) & (T.condition == c)].sort_values("gc_pct"); gc, y = d.gc_pct, d[var]
            ax.plot(gc, y, LS.get(c, "-"), color=COL[c], lw=1.2 if c != "unpowered" else 1.0)
        ax.axhline(0, color=AXIS, lw=0.6, zorder=0)
        if i == 0:
            if pid == "mean": ax.set_title("mean ± SD", fontsize=7.5)
            else:
                k = K[K.participant == pid].set_index("condition")
                if MODE == "sim4a":
                    ax.set_title(f"{pid}\n{k.loc['sim4a_thesis','red_vs_sim2_pct']:.0f} / {k.loc['sim4a_v2','red_vs_sim2_pct']:.0f} / {k.loc['sim4b','red_vs_sim2_pct']:.0f}%", fontsize=6.5)
                else:
                    ax.set_title(f"{pid}\n{k.loc['sim4b','red_vs_sim2_pct']:.0f} / {k.loc['personal','red_vs_sim2_pct']:.0f}%", fontsize=6.8)
        if j == 0: ax.set_ylabel(yl, fontsize=7)
        if i == len(rows) - 1: ax.set_xlabel("GC (%)", fontsize=7); ax.set_xticks([0, 50, 100])
h = [Line2D([], [], color=COL[c], ls=LS.get(c, "-"), lw=1.4, label=LAB[c]) for c in CONDS]
h += [Line2D([], [], color=INK, ls=":", lw=0.9, label="measured unpowered"), Line2D([], [], color=INK, ls="--", lw=0.9, label="measured Session 2 (optimised)")]
fig.legend(handles=h, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.07), fontsize=6.8)
NOTE = ("Titles: metabolic cost reduction vs Sim 2: Sim 4a thesis (vs thesis Sim 2) / Sim 4a corrected / Sim 4b. Sim 4a predicts the hardware-deployed controller "
        "(original parameterisation, 0.75 Nm/kg) from the unpowered trial; Sim 4b tracks the gait measured with it. Thesis pipeline: no exo mass, variance-normalised tracking.")
if MODE != "sim4a": NOTE = None
fig.text(0.01, -0.105, NOTE if NOTE else "Titles: metabolic cost reduction vs Sim 2, Sim 4b / predicted 1 Nm/kg personal optimum. Sim 4b uses the controller tested on hardware "
         "(original parameterisation, 0.75 Nm/kg) and tracks the gait measured with it; the personal optimum is predicted from the unpowered trial.", fontsize=6, color=MUTED, wrap=True)
fig.tight_layout()
NAME = "fig27_sim4a_vs_sim4b" if MODE == "sim4a" else "fig26_sim4b_vs_personal"
for ext in ("pdf", "png"): fig.savefig(OUT / f"{NAME}.{ext}", dpi=220, bbox_inches="tight")
print(K.pivot(index="participant", columns="condition", values=["red_vs_sim2_pct", "peakExo_Nmkg"]).round(2).to_string())
