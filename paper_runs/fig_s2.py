"""Session-2 comparison: measured gait with the deployed (thesis-optimised) controller vs simulations (v2)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
D = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
C_MS2, C_MS1, C_PERS, C_DEP, C_S4B = INK, "#8a8984", "#2a78d6", "#eb6834", "#1baf7a"
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7.5, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.facecolor": SURF, "figure.facecolor": SURF})
IDS = [f"P{i}" for i in range(1, 8)]
M = pd.read_csv(D / "s2_measured.csv"); S = pd.read_csv(D / "s2_simulated.csv")
VARS = [("hip_flexion_r", "Hip angle", "deg (+ flexion)"), ("knee_angle_r", "Knee angle", "deg (− flexion)"),
        ("ankle_angle_r", "Ankle angle", "deg (+ dorsiflexion)"), ("GRF_x_r", "Horizontal GRF", "BW"),
        ("GRF_y_r", "Vertical GRF", "BW"), ("bioAnkleMoment", "Biological ankle moment", "Nm/kg (+ plantarflexion)"),
        ("exoTorque", "Exoskeleton torque", "Nm/kg")]
g = np.arange(100)
def meas(pid, cond, var):
    d = M[(M.participant == pid) & (M.condition == cond) & (M.variable == var)].sort_values("gc_pct"); return d["mean"].values, d["sd"].values
def sim(pid, cond, var):
    return S[(S.participant == pid) & (S.condition == cond) & (S.variable == var)].sort_values("gc_pct")["value"].values
def save(fig, name):
    for ext in ("pdf", "png"): fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)

# ---------- metrics
rows = []
for pid in IDS:
    for var, _, _ in VARS[:5]:
        m2, _ = meas(pid, "optimised", var); m1, _ = meas(pid, "unpowered", var)
        rng2 = np.ptp(m2); rng1 = np.ptp(m1)
        r = dict(participant=pid, variable=var)
        for c in ["sim_personal", "sim_deployed_pred", "sim_deployed_S2"]:
            r[f"rRMSE_{c}_vs_meas2"] = np.sqrt(np.mean((sim(pid, c, var) - m2) ** 2)) / rng2
        r["rRMSE_sim_unpowered_vs_meas1"] = np.sqrt(np.mean((sim(pid, "sim_unpowered", var) - m1) ** 2)) / rng1
        rows.append(r)
E = pd.DataFrame(rows)
E.to_csv(OUT / "s2_rRMSE.csv", index=False)
feat = []
def push(a):
    i = a[:62].argmax(); return a[i] - a[i:80].min()
for pid in IDS:
    a1, _ = meas(pid, "unpowered", "ankle_angle_r"); a2, _ = meas(pid, "optimised", "ankle_angle_r")
    f1, _ = meas(pid, "unpowered", "GRF_y_r"); f2, _ = meas(pid, "optimised", "GRF_y_r")
    su, sp, sd = (sim(pid, c, "ankle_angle_r") for c in ["sim_unpowered", "sim_personal", "sim_deployed_pred"])
    gu, gp, gd = (sim(pid, c, "GRF_y_r") for c in ["sim_unpowered", "sim_personal", "sim_deployed_pred"])
    feat.append(dict(participant=pid,
        dPUSH_meas=push(a2) - push(a1), dPUSH_pred_deployed=push(sd) - push(su), dPUSH_pred_personal=push(sp) - push(su),
        dROM_meas=np.ptp(a2) - np.ptp(a1), dROM_pred_deployed=np.ptp(sd) - np.ptp(su), dROM_pred_personal=np.ptp(sp) - np.ptp(su),
        dGRF2_meas=f2[35:62].max() - f1[35:62].max(), dGRF2_pred_deployed=gd[35:62].max() - gu[35:62].max(), dGRF2_pred_personal=gp[35:62].max() - gu[35:62].max()))
F = pd.DataFrame(feat); F.to_csv(OUT / "s2_feature_changes.csv", index=False)

# ---------- Fig 12: group mean +- SD
fig, axs = plt.subplots(2, 4, figsize=(7.6, 4.3)); axs = axs.ravel()
for ax, (var, ttl, yl) in zip(axs, VARS):
    if not var.startswith(("bio", "exo")):
        A = np.array([meas(p, "unpowered", var)[0] for p in IDS]); ax.plot(g, A.mean(0), color=C_MS1, ls=":", lw=1.1)
        A = np.array([meas(p, "optimised", var)[0] for p in IDS]); mu, sd = A.mean(0), A.std(0, ddof=1)
        ax.fill_between(g, mu - sd, mu + sd, color=C_MS2, alpha=0.10, lw=0); ax.plot(g, mu, color=C_MS2, lw=1.4)
    else:
        A = np.array([sim(p, "sim_unpowered", var) for p in IDS]); ax.plot(g, A.mean(0), color=C_MS1, ls="--", lw=1.0)
    A = np.array([sim(p, "sim_deployed_pred", var) for p in IDS]); ax.plot(g, A.mean(0), color=C_DEP, lw=1.1)
    A = np.array([sim(p, "sim_personal", var) for p in IDS]); mu, sd = A.mean(0), A.std(0, ddof=1)
    ax.fill_between(g, mu - sd, mu + sd, color=C_PERS, alpha=0.13, lw=0); ax.plot(g, mu, color=C_PERS, lw=1.4)
    ax.set_title(ttl); ax.set_ylabel(yl, fontsize=7); ax.set_xlim(0, 100); ax.axhline(0, color=AXIS, lw=0.6, zorder=0)
    if ax in axs[3:]: ax.set_xlabel("gait cycle (%)")
ax = axs[7]; ax.axis("off")
h = [Line2D([], [], color=C_MS2, lw=1.4, label="measured, Session 2\n(thesis-optimised controller)"),
     Line2D([], [], color=C_MS1, ls=":", lw=1.1, label="measured, unpowered (Session 1)"),
     Line2D([], [], color=C_PERS, lw=1.4, label="simulated, personal optimum\n(new pipeline)"),
     Line2D([], [], color=C_DEP, lw=1.1, label="simulated, thesis-optimised\ncontroller (prediction)"),
     Line2D([], [], color=C_MS1, ls="--", lw=1.0, label="simulated, unpowered")]
ax.legend(handles=h, loc="center left", fontsize=6.8)
fig.text(0.01, -0.02, "Right leg, mean (± SD for measured Session 2 and personal optimum) across n = 7. Measured joint moments were not available; ankle moment and exo torque are simulated only.",
         fontsize=6.3, color=MUTED)
fig.tight_layout(); save(fig, "fig12_session2_mean")

# ---------- Fig 13: individual ankle angle, knee angle, vertical GRF
rowsv = [("ankle_angle_r", "ankle angle\n(deg)"), ("knee_angle_r", "knee angle\n(deg)"), ("GRF_y_r", "vertical GRF\n(BW)")]
fig, axs = plt.subplots(3, 7, figsize=(7.6, 4.4), sharex=True, sharey="row")
for j, pid in enumerate(IDS):
    for i, (var, yl) in enumerate(rowsv):
        ax = axs[i, j]
        mu, sd = meas(pid, "optimised", var)
        ax.fill_between(g, mu - sd, mu + sd, color=C_MS2, alpha=0.10, lw=0); ax.plot(g, mu, color=C_MS2, lw=1.1)
        ax.plot(g, meas(pid, "unpowered", var)[0], color=C_MS1, ls=":", lw=0.9)
        ax.plot(g, sim(pid, "sim_deployed_pred", var), color=C_DEP, lw=0.9)
        ax.plot(g, sim(pid, "sim_personal", var), color=C_PERS, lw=1.2)
        if i == 0: ax.set_title(pid)
        if j == 0: ax.set_ylabel(yl)
        if i == 2: ax.set_xlabel("GC (%)"); ax.set_xticks([0, 50, 100])
fig.legend(handles=h[:4], loc="lower center", bbox_to_anchor=(0.5, -0.09), ncol=4, fontsize=6.6)
fig.tight_layout(); save(fig, "fig13_session2_individual")

# ---------- Fig 14: predicted vs measured changes from unpowered
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.3))
for ax, (key, ttl, un) in zip(axs, [("dPUSH", "Δ push-off excursion", "deg"),
                                    ("dROM", "Δ ankle ROM", "deg"), ("dGRF2", "Δ 2nd vertical GRF peak", "BW")]):
    x = F[f"{key}_meas"].values
    for c, col, mk in [("deployed", C_DEP, "o"), ("personal", C_PERS, "D")]:
        y = F[f"{key}_pred_{c}"].values
        ax.scatter(x, y, s=18, color=col, marker=mk, edgecolor=SURF, lw=0.5, zorder=3)
    agree = np.mean(np.sign(F[f"{key}_pred_deployed"]) == np.sign(x))
    lim = np.nanmax(np.abs(np.r_[x, F[f"{key}_pred_deployed"], F[f"{key}_pred_personal"]])) * 1.15
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.axhline(0, color=AXIS, lw=0.7); ax.axvline(0, color=AXIS, lw=0.7)
    ax.plot([-lim, lim], [-lim, lim], color=AXIS, lw=0.7, ls="--")
    ax.set_title(ttl, fontsize=7.5); ax.set_xlabel(f"measured ({un})"); ax.text(0.03, 0.92, f"sign agreement {agree*7:.0f}/7", transform=ax.transAxes, fontsize=6.2, color=INK2)
axs[0].set_ylabel("predicted")
fig.legend(handles=[Line2D([], [], marker="o", ls="", color=C_DEP, label="thesis-optimised controller (tested)"),
                    Line2D([], [], marker="D", ls="", color=C_PERS, label="personal optimum (not tested)")],
           loc="lower center", bbox_to_anchor=(0.5, -0.17), ncol=2)
fig.tight_layout(); save(fig, "fig14_session2_changes")
print(E.groupby("variable").mean(numeric_only=True).round(3).to_string())
print(F.round(2).to_string())
