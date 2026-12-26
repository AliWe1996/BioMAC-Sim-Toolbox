"""Figures: optimised vs default controller (predicted metabolic cost) and subjective ratings.

Usage: python3 make_figures_metabolic.py <figdata_dir> <out_dir>
Subjective data: Borg RPE from thesis Tab. 4.4; overall user-experience score (mean of
24 items, 7-point scale) extracted from the vector data of thesis Fig. 4.23.
"""
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

D, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)

SURF, INK, INK2, MUTED = "#ffffff", "#0b0b0b", "#52514e", "#898781"
GRID, AXIS = "#e1e0d9", "#c3c2b7"
C_DEF, C_PERS, C_GRP = "#eb6834", "#2a78d6", "#1baf7a"     # orange, blue, aqua (validated set)
mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.labelcolor": INK2,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
    "axes.titlecolor": INK, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "figure.facecolor": SURF, "axes.facecolor": SURF,
    "savefig.facecolor": SURF, "legend.frameon": False, "pdf.fonttype": 42,
})
IDS = [f"P{i}" for i in range(1, 8)]


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- data
gp = pd.read_csv(D / "gp_key_points.csv")
G = gp.pivot(index="participant", columns="controller", values="gpRed").loc[IDS]
GS = gp.pivot(index="participant", columns="controller", values="gpSD").loc[IDS]
bl = pd.read_csv(D / "baselines.csv")
sim2 = bl.set_index("participant").loc[IDS, "sim2"].astype(float).values
sim3 = bl.set_index("participant").loc[IDS, "sim3"].astype(float).values
s4 = pd.read_csv(D / "evals_trackOptimised.csv").set_index("participant")
s4b = s4.loc[IDS, "metCost"].values.astype(float)
rt = pd.read_csv(D / "evals_retry.csv")
for k, pid in enumerate(IDS):   # converged stage-5 retries replace failed Sim4b solves
    r = rt[(rt.jobId == f"{pid}_deployed_trackOptimised") & (rt.converged == 1)]
    if len(r) and not np.isfinite(s4b[k]):
        s4b[k] = float(r.metCost.iloc[0])
gait_informed = 100 * (sim3 - s4b) / sim2          # Sim3 (default, Exp1 gait) -> Sim4b (deployed, Exp2 gait)

borg_def = np.full(7, np.nan)   # P1-P7, participant data not published, fill in locally
borg_opt = np.full(7, np.nan)   # P1-P7, participant data not published, fill in locally
ux_def = np.full(7, np.nan)   # P1-P7, participant data not published, fill in locally
ux_opt = np.full(7, np.nan)   # P1-P7, participant data not published, fill in locally

pred_tested = (G["deployed"] - G["default"]).values  # smoothed predicted change, tested controller
gain_pers = (G["personalSmoothed"] - G["default"]).values
gain_grp = (G["groupSmoothed"] - G["default"]).values

summary = pd.DataFrame({
    "participant": IDS,
    "red_default": G["default"].values, "red_groupOpt": G["groupSmoothed"].values,
    "red_personalOpt": G["personalSmoothed"].values, "red_deployed": G["deployed"].values,
    "gain_personal_pp": gain_pers, "gain_group_pp": gain_grp, "gain_deployed_pp": pred_tested,
    "gain_deployed_gaitInformed_pp": gait_informed,
    "borg_default": borg_def, "borg_optimised": borg_opt, "dBorg": borg_opt - borg_def,
    "ux_default": ux_def, "ux_optimised": ux_opt, "dUX": ux_opt - ux_def,
})
summary.to_csv(OUT / "default_vs_optimised_summary.csv", index=False)

# =============================================================================
# Fig 6 - predicted metabolic benefit of optimised vs default controller
# =============================================================================
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1.15, 1]})
ax = axs[0]
y = np.arange(7)
for i in range(7):
    vals = [G["default"].iloc[i], G["groupSmoothed"].iloc[i], G["personalSmoothed"].iloc[i]]
    ax.plot([min(vals), max(vals)], [i, i], color=AXIS, lw=1.5, zorder=1)
ax.scatter(G["default"], y, s=34, marker="s", color=C_DEF, edgecolor=SURF, lw=0.8, zorder=3, label="default controller")
ax.scatter(G["groupSmoothed"], y, s=34, marker="D", color=C_GRP, edgecolor=SURF, lw=0.8, zorder=3, label="group-optimised")
ax.scatter(G["personalSmoothed"], y, s=40, marker="o", color=C_PERS, edgecolor=SURF, lw=0.8, zorder=3, label="personally optimised")
ax.axvline(0, color=AXIS, lw=0.8)
ax.set_yticks(y, IDS)
ax.invert_yaxis()
ax.grid(axis="y", visible=False)
ax.set_xlabel("Predicted metabolic cost reduction vs unpowered exo (%)")
ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, handletextpad=0.2, columnspacing=0.8)
ax.set_title("a  Predicted reduction per controller", loc="left", pad=22)

ax = axs[1]
yy = np.arange(8)
for v, col, mk, o, lab in [(gain_pers, C_PERS, "o", -0.2, "personally optimised"),
                           (gain_grp, C_GRP, "D", 0.2, "group-optimised")]:
    ax.scatter(v, yy[:7] + o, s=30, color=col, marker=mk, edgecolor=SURF, lw=0.7, zorder=3, label=lab)
    m, sd = v.mean(), v.std(ddof=1)
    ax.errorbar(m, 7 + o, xerr=sd, fmt=mk, color=col, ms=6, mec=SURF, mew=0.7, elinewidth=1.2, capsize=0, zorder=3)
    p = wilcoxon(v).pvalue
    ax.text(6.4, 7 + o * 1.6, f"{m:.1f} ± {sd:.1f} pp (p = {p:.3f})", va="center", fontsize=6.3, color=INK2)
ax.axhline(6.5, color=GRID, lw=0.8)
ax.axvline(0, color=AXIS, lw=0.8)
ax.set_yticks(yy, IDS + ["mean ± SD"])
ax.invert_yaxis()
ax.grid(axis="y", visible=False)
ax.set_xlim(-2, 11)
ax.set_xticks([-2, 0, 2, 4, 6])
ax.set_xlabel("Additional reduction over default (pp)")
ax.set_title("b  Gain over default (● personal, ◆ group)", loc="left", pad=22)
fig.tight_layout(w_pad=2)
save(fig, "fig6_optimised_vs_default")

# =============================================================================
# Fig 7 - tested controllers: predicted metabolic change vs subjective ratings
# =============================================================================
fig = plt.figure(figsize=(7.2, 5.4))
gs0 = fig.add_gridspec(2, 1, hspace=0.62)
gtop = gs0[0].subgridspec(1, 3, wspace=0.5)
gbot = gs0[1].subgridspec(1, 5, wspace=0.25, width_ratios=[1, 1, 0.3, 1, 1])


def slope(ax, a, b, ttl, ylab, better, lim):
    for i in range(7):
        worse = (b[i] - a[i]) * better < 0
        ax.plot([0, 1], [a[i], b[i]], color=C_DEF if worse else AXIS, lw=1.4 if worse else 1.1, zorder=1)
        ax.scatter([0, 1], [a[i], b[i]], s=16, color=INK2, edgecolor=SURF, lw=0.6, zorder=2)
        if worse:
            ax.text(1.06, b[i], IDS[i], fontsize=6.5, color=INK2, va="center")
    ax.plot([0, 1], [a.mean(), b.mean()], color=C_PERS, lw=2.2, zorder=3)
    ax.scatter([0, 1], [a.mean(), b.mean()], s=26, color=C_PERS, edgecolor=SURF, lw=0.7, zorder=4)
    ax.set_xticks([0, 1], ["default", "optimised"])
    ax.set_xlim(-0.2, 1.3)
    ax.set_ylim(*lim)
    ax.grid(axis="x", visible=False)
    ax.set_ylabel(ylab)
    ax.set_title(ttl, loc="left", pad=6)


ax = fig.add_subplot(gtop[0])
slope(ax, borg_def, borg_opt, "a  Perceived exertion", "Borg RPE (6–20)", better=-1, lim=(6, 20))
ax.text(0.02, 0.02, "blue = group mean; orange = worse", transform=ax.transAxes, fontsize=6, color=MUTED)
ax = fig.add_subplot(gtop[1])
slope(ax, ux_def, ux_opt, "b  User experience", "overall score (1–7)", better=1, lim=(1, 7))

ax = fig.add_subplot(gtop[2])
yv = np.arange(7)
ax.scatter(pred_tested, yv - 0.14, s=30, color=C_PERS, marker="o", edgecolor=SURF, lw=0.7, zorder=3,
           label="model")
ax.scatter(gait_informed, yv + 0.14, s=30, color=C_GRP, marker="s", edgecolor=SURF, lw=0.7, zorder=3,
           label="gait-informed")
ax.axvline(0, color=AXIS, lw=0.8)
ax.set_yticks(yv, IDS)
ax.invert_yaxis()
ax.grid(axis="y", visible=False)
ax.set_xlabel("Predicted reduction,\noptimised vs default (pp)")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), ncol=1, handletextpad=0.2, borderaxespad=0.1)
ax.set_title("c  Predicted metabolic change", loc="left", pad=6)


def assoc(ax, x, yv, xl, ttl, col, mk):
    m = np.isfinite(x) & np.isfinite(yv)
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.axvline(0, color=AXIS, lw=0.8)
    ax.scatter(x[m], yv[m], s=32, color=col, marker=mk, edgecolor=SURF, lw=0.8, zorder=3)
    for i in np.where(m)[0]:
        ax.annotate(IDS[i], (x[i], yv[i]), xytext=(3, 3), textcoords="offset points", fontsize=6, color=INK2)
    rho, p = spearmanr(x[m], yv[m])
    ax.set_title(f"$\\bf{{{ttl}}}$  ρ = {rho:.2f}, p = {p:.2f}", loc="left", pad=6, fontsize=6.8, fontweight="normal")
    lo, hi = np.nanmin(x[m]), np.nanmax(x[m]); pad = 0.15*(hi - lo + 1e-9)
    ax.set_xlim(min(lo, 0) - pad, max(hi, 0) + pad)
    ax.set_xlabel(xl)
    return rho, p


dB, dU = borg_opt - borg_def, ux_opt - ux_def
stats = []
axB = axU = None
for k, (x, yv, xl, ttl, col, mk, kind) in enumerate([
        (pred_tested, dB, "model gain (pp)", "d", C_PERS, "o", "B"),
        (gait_informed, dB, "gait-informed (pp)", "e", C_GRP, "s", "B"),
        (pred_tested, dU, "model gain (pp)", "f", C_PERS, "o", "U"),
        (gait_informed, dU, "gait-informed (pp)", "g", C_GRP, "s", "U")]):
    share = axB if kind == "B" else axU
    ax = fig.add_subplot(gbot[[0, 1, 3, 4][k]], sharey=share)
    rho, p = assoc(ax, x, yv, xl, ttl, col, mk)
    if kind == "B" and axB is None:
        axB = ax; ax.set_ylabel("Δ Borg RPE (opt − def)")
    elif kind == "U" and axU is None:
        axU = ax; ax.set_ylabel("Δ UX score (opt − def)")
    else:
        plt.setp(ax.get_yticklabels(), visible=False)
    stats.append((ttl, rho, p))
fig.text(0.1, 0.475, f"Predicted metabolic gain vs perceived change, Spearman ρ  (model: n = 7, gait-informed: n = {int(np.isfinite(gait_informed).sum())};  Borg: negative = easier;  UX: positive = better)", ha="left", fontsize=7.5, color=INK2)
save(fig, "fig7_subjective_vs_predicted")
pd.DataFrame(stats, columns=["panel", "spearman_rho", "p"]).to_csv(OUT / "subjective_vs_predicted_stats.csv", index=False)
print(summary.round(2).to_string())
print(stats)


# =============================================================================
# Fig 8 - mean ± SD per controller, and ΔBorg vs predicted gain (individual + group)
# =============================================================================
fig = plt.figure(figsize=(7.2, 2.75))
gs8 = fig.add_gridspec(1, 3, wspace=0.42, width_ratios=[1.05, 1, 1])

ax = fig.add_subplot(gs8[0])
conds = [("default", "Default", C_DEF, "s"), ("groupSmoothed", "Group\nopt.", C_GRP, "D"),
         ("personalSmoothed", "Personal\nopt.", C_PERS, "o")]
V = np.column_stack([G[c].values for c, *_ in conds])
for i in range(7):
    ax.plot(range(3), V[i], color=GRID, lw=1.0, zorder=1)
    ax.scatter(range(3), V[i], s=10, color=MUTED, zorder=2, lw=0)
for k, (c, lab, col, mk) in enumerate(conds):
    m, sd = V[:, k].mean(), V[:, k].std(ddof=1)
    ax.errorbar(k + 0.22, m, yerr=sd, fmt=mk, color=col, ms=7, mec=SURF, mew=0.8, elinewidth=1.6, capsize=0, zorder=4)
    ax.text(k + 0.36, m, f"{m:.1f}\n±{sd:.1f}", fontsize=6.3, color=INK2, va="center")
ytop = V.max() + 2.0
for (a, b), lvl in zip([(0, 1), (1, 2), (0, 2)], [0, 1, 2]):
    p = wilcoxon(V[:, b] - V[:, a]).pvalue
    yb = ytop + lvl * 1.9
    ax.plot([a, a, b, b], [yb - 0.4, yb, yb, yb - 0.4], color=INK2, lw=0.7)
    ax.text((a + b) / 2, yb + 0.2, f"p = {p:.3f}", ha="center", va="bottom", fontsize=6.3, color=INK2)
ax.set_xticks(range(3), [l for _, l, *_ in conds])
ax.set_xlim(-0.4, 2.75)
ax.axhline(0, color=AXIS, lw=0.8)
ax.grid(axis="x", visible=False)
ax.set_ylabel("Predicted reduction vs unpowered (%)")
ax.set_title("a  Mean ± SD", loc="left", pad=6)


def borg_panel(ax, x, ttl, xl, col, mk, note):
    dB = borg_opt - borg_def
    m = np.isfinite(x)
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.axvline(0, color=AXIS, lw=0.8)
    ax.scatter(x[m], dB[m], s=30, color=col, marker=mk, edgecolor=SURF, lw=0.8, zorder=3, label="participant")
    for i in np.where(m)[0]:
        ax.annotate(IDS[i], (x[i], dB[i]), xytext=(3, 3), textcoords="offset points", fontsize=6, color=INK2)
    mx, sx, my, sy = x[m].mean(), x[m].std(ddof=1), dB[m].mean(), dB[m].std(ddof=1)
    ax.errorbar(mx, my, xerr=sx, yerr=sy, fmt="P", color=INK, ms=8, mec=SURF, mew=0.8, elinewidth=1.2,
                capsize=0, zorder=4, label="group mean ± SD")
    rho, p = spearmanr(x[m], dB[m])
    ax.set_title(f"{ttl}", loc="left", pad=6)
    ax.text(0.97, 0.97, f"ρ = {rho:.2f}, p = {p:.2f}\nmean Δ: {mx:+.1f} pp, {my:+.1f} RPE", transform=ax.transAxes,
            ha="right", va="top", fontsize=6.3, color=INK2)
    ax.text(0.97, 0.03, note, transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=MUTED)
    ax.set_xlabel(xl)
    ax.set_ylim(-9.5, 3.5)
    return rho, p


ax = fig.add_subplot(gs8[1])
borg_panel(ax, pred_tested, "b  Tested controller", "predicted gain over default (pp)", C_PERS, "o",
           "walked in Exp 2")
ax.set_ylabel("Δ Borg RPE (optimised − default)")
h_, l_ = ax.get_legend_handles_labels()
fig.legend(h_, l_, loc="upper center", bbox_to_anchor=(0.66, -0.04), ncol=2, handletextpad=0.3, fontsize=7)
ax = fig.add_subplot(gs8[2])
borg_panel(ax, gain_pers, "c  New personal optimum", "predicted gain over default (pp)", C_PERS, "o",
           "not tested on hardware")
save(fig, "fig8_controllers_and_borg")
