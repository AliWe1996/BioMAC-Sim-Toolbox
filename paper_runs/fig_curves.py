"""Fig 9-11 (v2): controller torque-angle curves, simulated ankle angle / moment / exo torque."""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
D = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
COL = {"unpowered": "#8a8984", "default": "#eb6834", "group": "#1baf7a", "personal": "#2a78d6"}
LAB = {"unpowered": "unpowered", "default": "default", "group": "group-optimised", "personal": "personally optimised"}
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7.5, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.facecolor": SURF, "figure.facecolor": SURF})
IDS = [f"P{i}" for i in range(1, 8)]
C = pd.read_csv(D / "controller_curves.csv"); T = pd.read_csv(D / "sim_trajectories.csv"); M = pd.read_csv(D / "measured_unpowered_ankle.csv")
def save(fig, name):
    for ext in ("pdf", "png"): fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)

# ---------------- Fig 9: torque-angle curves per participant
fig, axs = plt.subplots(2, 4, figsize=(7.4, 4.0), sharey=True)
axs = axs.ravel()
for k, pid in enumerate(IDS):
    ax = axs[k]; c = C[C.participant == pid]
    for ctrl in ["default", "group", "personal"]:
        for ph, ls in [("dorsi", "-"), ("plantar", "--")]:
            d = c[(c.controller == ctrl) & (c.phase == ph)]
            ax.plot(d.angle_deg, d.torque_Nmkg, ls, color=COL[ctrl], lw=1.4 if ctrl == "personal" else 1.1,
                    zorder=3 if ctrl == "personal" else 2)
    dd = c[(c.controller == "default") & (c.phase == "dorsi")]
    if dd.angle_deg.iloc[0] > dd.angle_deg.iloc[-1]:
        ax.text(0.03, 0.04, "onset angle > peak angle", transform=ax.transAxes, fontsize=6, color="#d03b3b")
    ax.set_title(pid); ax.set_ylim(-0.03, 0.82)
    if k % 4 == 0: ax.set_ylabel("exo torque (Nm/kg)")
ax = axs[7]; ax.axis("off")
from matplotlib.lines import Line2D
h = [Line2D([], [], color=COL[c], lw=1.4, label=LAB[c]) for c in ["default", "group", "personal"]]
h += [Line2D([], [], color=INK2, ls="-", lw=1.1, label="dorsiflexion phase (loading)"),
      Line2D([], [], color=INK2, ls="--", lw=1.1, label="plantarflexion phase (push-off)")]
ax.legend(handles=h, loc="center left", fontsize=7)
fig.suptitle("Controller torque–angle curves (angles from each participant's unpowered simulation; peak 0.75 Nm/kg)",
             x=0.01, ha="left", fontsize=8.5, color=INK2, y=1.01)
fig.supxlabel("ankle angle (deg, + dorsiflexion)", fontsize=8, color=INK2)
fig.tight_layout(); save(fig, "fig9_controller_curves")

# ---------------- Fig 10: group mean +- SD
conds = ["unpowered", "default", "group", "personal"]
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.7))
specs = [("ankle_deg", "a  Ankle angle", "angle (deg, + dorsiflexion)"),
         ("bioMoment_Nmkg", "b  Biological ankle moment", "plantarflexion moment (Nm/kg)"),
         ("exoTorque_Nmkg", "c  Exoskeleton torque", "torque (Nm/kg)")]
for ax, (var, ttl, yl) in zip(axs, specs):
    if var == "ankle_deg":
        g = np.linspace(0, 100, 100)
        mm = np.array([np.interp(g, M[M.participant == p].gc_pct, M[M.participant == p].ankle_mean_deg) for p in IDS])
        ax.plot(g, mm.mean(0), color=INK, ls=":", lw=1.1, label="measured, unpowered")
    for cnd in conds:
        if var == "exoTorque_Nmkg" and cnd == "unpowered": continue
        A = np.array([T[(T.participant == p) & (T.condition == cnd)].sort_values("gc_pct")[var].values for p in IDS])
        gc = T[(T.participant == IDS[0]) & (T.condition == cnd)].sort_values("gc_pct").gc_pct.values
        mu, sd = A.mean(0), A.std(0, ddof=1)
        ax.fill_between(gc, mu - sd, mu + sd, color=COL[cnd], alpha=0.13, lw=0)
        ax.plot(gc, mu, color=COL[cnd], lw=1.4, label=LAB[cnd])
    ax.set_title(ttl); ax.set_ylabel(yl); ax.set_xlabel("gait cycle (%)"); ax.set_xlim(0, 100)
    ax.axhline(0, color=AXIS, lw=0.7, zorder=0)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.1), ncol=5)
fig.text(0.01, -0.16, "Simulated right leg, mean ± SD across participants (n = 7). Biological moment = muscles + passive joint moment (plantarflexion positive). Measured = mean of the participants' unpowered trials.",
         fontsize=6.3, color=MUTED)
fig.tight_layout(); save(fig, "fig10_ankle_mean_sd")

# ---------------- Fig 11: individual curves
fig, axs = plt.subplots(3, 7, figsize=(7.6, 4.6), sharex=True, sharey="row")
rows = [("ankle_deg", "ankle angle\n(deg)"), ("bioMoment_Nmkg", "biological moment\n(Nm/kg)"), ("exoTorque_Nmkg", "exo torque\n(Nm/kg)")]
for j, pid in enumerate(IDS):
    for i, (var, yl) in enumerate(rows):
        ax = axs[i, j]
        if var == "ankle_deg":
            mm = M[M.participant == pid]
            ax.fill_between(mm.gc_pct, mm.ankle_mean_deg - mm.ankle_sd_deg, mm.ankle_mean_deg + mm.ankle_sd_deg, color=INK, alpha=0.08, lw=0)
            ax.plot(mm.gc_pct, mm.ankle_mean_deg, color=INK, ls=":", lw=0.9)
        for cnd in conds:
            if var == "exoTorque_Nmkg" and cnd == "unpowered": continue
            d = T[(T.participant == pid) & (T.condition == cnd)].sort_values("gc_pct")
            ax.plot(d.gc_pct, d[var], color=COL[cnd], lw=1.2 if cnd == "personal" else 0.9, zorder=3 if cnd == "personal" else 2)
        ax.axhline(0, color=AXIS, lw=0.6, zorder=0)
        if i == 0: ax.set_title(pid)
        if j == 0: ax.set_ylabel(yl)
        if i == 2: ax.set_xlabel("GC (%)"); ax.set_xticks([0, 50, 100])
h = [Line2D([], [], color=COL[c], lw=1.4, label=LAB[c]) for c in conds] + [Line2D([], [], color=INK, ls=":", lw=1, label="measured unpowered (mean ± SD)")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.06), ncol=5)
fig.tight_layout(); save(fig, "fig11_ankle_individual")
print("done")
