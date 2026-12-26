"""Paper figures for the BiExo study (corrected bilevel pipeline).

Reads the CSV exports in results_paper/figdata and writes PDF + PNG figures.
Usage: python3 make_figures.py <figdata_dir> <out_dir>
"""
import re
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

D = Path(sys.argv[1])
OUT = Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)

# ---- design tokens (reference palette, light mode, print surface) -------------
SURF = "#ffffff"
INK, INK2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, AXIS = "#e1e0d9", "#c3c2b7"
C1, C2, C3 = "#2a78d6", "#eb6834", "#1baf7a"   # blue, orange, aqua (validated, all-pairs)
NEUTRAL = "#f0efec"
BLUE_RAMP = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
RED_RAMP = ["#fbd5d4", "#f2a3a2", "#e66767", "#d03b3b", "#a12a2a"]

mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.labelcolor": INK2,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
    "axes.titlecolor": INK, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-",
    "axes.axisbelow": True, "figure.facecolor": SURF, "axes.facecolor": SURF,
    "savefig.facecolor": SURF, "legend.frameon": False, "pdf.fonttype": 42,
    "hatch.color": "#c3c2b7", "hatch.linewidth": 0.5,
})
IDS = [f"P{i}" for i in range(1, 8)]
SEQ = LinearSegmentedColormap.from_list("blue_seq", BLUE_RAMP)
DIV = LinearSegmentedColormap.from_list("div", RED_RAMP[::-1][:4] + [NEUTRAL] + BLUE_RAMP[2:])


def real(x):
    """Parse MATLAB complex strings like '3.61+6.2e-07i'."""
    if isinstance(x, str):
        m = re.match(r"^\s*([-+]?[\d.]+(?:e[-+]?\d+)?)", x)
        return float(m.group(1)) if m else np.nan
    return float(x)


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def panel_label(ax, s):
    ax.set_title(s, loc="left", pad=6)


# =============================================================================
# Fig 1 - the exoskeleton mass was missing from every thesis simulation
# =============================================================================
au = pd.read_csv(D / "audit_mass.csv", sep=";")
simnames = {"sim1_no_exo_walking": "Sim1 no exo", "sim2_unpowered_walking": "Sim2 unpowered",
            "sim3_powered_default_walking": "Sim3 default", "sim4a_bilevel_optimised": "Sim4a optimised",
            "sim4b_optimized_experimental_Wt1p00": "Sim4b tested"}
au["simlab"] = au["sim"].map(simnames)
order = list(simnames.values())
bl = pd.read_csv(D / "baselines.csv")
for c in bl.columns[1:]:
    bl[c] = bl[c].map(real)

fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.25, 1]})
ax = axs[0]
rng = np.random.default_rng(0)
for k, lab in enumerate(order):
    sub = au[au.simlab == lab]
    j = rng.uniform(-0.12, 0.12, len(sub))
    ax.scatter(sub.maxC_noExtra, k + j - 0.17, s=22, color=C1, edgecolor=SURF, linewidth=0.8, zorder=3,
               marker="o", label="dynamics without exo mass" if k == 0 else None)
    ax.scatter(sub.maxC_withExo, k + j + 0.17, s=22, color=C2, edgecolor=SURF, linewidth=0.8, zorder=3,
               marker="s", label="dynamics with 1.4 kg/leg" if k == 0 else None)
ax.axvline(1e-3, color=INK2, lw=0.8)
ax.text(1.3e-3, -0.45, "IPOPT feasibility tolerance", color=INK2, fontsize=6.5, va="center")
ax.set_xscale("log")
ax.set_yticks(range(len(order)), order)
ax.set_ylim(len(order) - 0.5, -0.8)
ax.set_xlabel("Max. dynamic-constraint violation at stored solution")
ax.grid(axis="y", visible=False)
ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, handletextpad=0.3, columnspacing=1)
ax.set_title("a  Feasibility of the stored thesis solutions", loc="left", pad=22)

ax = axs[1]
y = np.arange(7)
th = bl.thesis_sim2vs1_pct.values
co = bl.massEffect_pct.values
for i in range(7):
    ax.plot([th[i], co[i]], [i, i], color=AXIS, lw=1.5, zorder=1)
ax.scatter(th, y, s=34, color=SURF, edgecolor=C1, linewidth=1.5, zorder=3, marker="o", label="thesis (no exo mass)")
ax.scatter(co, y, s=34, color=C1, edgecolor=SURF, linewidth=0.8, zorder=3, marker="o", label="corrected (with mass)")
ax.set_yticks(y, IDS)
ax.invert_yaxis()
ax.axvline(0, color=AXIS, lw=0.8)
ax.set_xlabel("Increase in metabolic cost (%)")
ax.grid(axis="y", visible=False)
ax.legend(loc="lower right", ncol=1, handletextpad=0.3)
ax.set_title("b  Unpowered-exo penalty (Sim2 vs Sim1)", loc="left", pad=22)
fig.tight_layout(w_pad=2.5)
save(fig, "fig1_mass_bug")

# =============================================================================
# Fig 2 - thesis controllers: as reported vs re-evaluated with the corrected model
# =============================================================================
dd = pd.read_csv(D / "default_vs_deployed_predicted.csv")
thesis_dep = np.full(7, np.nan)   # P1-P7, participant data not published, fill in locally
thesis_def = 100 * (bl.thesis_sim2 - bl.thesis_sim3) / bl.thesis_sim2

fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), sharey=True, sharex=True)
for ax, (dfl, dpl, ttl) in zip(axs, [(thesis_def.values, thesis_dep, "a  As reported in the thesis (no exo mass)"),
                                    (dd.red_default_pct.values, dd.red_deployed_pct.values,
                                     "b  Re-evaluated, corrected model")]):
    for i in range(7):
        if np.isfinite(dfl[i]) and np.isfinite(dpl[i]):
            ax.plot([dfl[i], dpl[i]], [i, i], color=AXIS, lw=1.5, zorder=1)
    ax.scatter(dfl, y, s=34, marker="s", color=C2, edgecolor=SURF, linewidth=0.8, zorder=3, label="default controller")
    ax.scatter(dpl, y, s=40, marker="o", color=C1, edgecolor=SURF, linewidth=0.8, zorder=3, label="thesis-deployed controller")
    for i in range(7):
        if not np.isfinite(dfl[i]):
            ax.text(dpl[i] + 1.0, i, "default not converged", fontsize=6.5, color=MUTED, va="center", ha="left")
        if not np.isfinite(dpl[i]):
            ax.text(dfl[i] + 1.0, i, "deployed not converged", fontsize=6.5, color=MUTED, va="center", ha="left")
    ax.axvline(0, color=AXIS, lw=0.8)
    ax.set_yticks(y, IDS)
    ax.grid(axis="y", visible=False)
    ax.set_title(ttl, loc="left", pad=6)
    ax.set_xlabel("Predicted metabolic cost reduction vs unpowered (%)")
axs[0].invert_yaxis()
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, 1.07), ncol=2, handletextpad=0.3)
mean_gain = np.nanmean(dd.red_deployed_pct - dd.red_default_pct)
axs[1].text(0.98, 0.62, f"mean deployed − default\n{mean_gain:+.1f} pp (n = 5)", transform=axs[1].transAxes,
            ha="right", va="center", fontsize=7, color=INK2)
axs[0].text(0.98, 0.97, f"mean deployed − default\n{np.mean(thesis_dep - thesis_def):+.1f} pp (n = 7)",
            transform=axs[0].transAxes, ha="right", va="top", fontsize=7, color=INK2)
fig.tight_layout(w_pad=2)
save(fig, "fig2_thesis_controllers")

# =============================================================================
# Fig 3 - landscape: sensitivity, identifiability and concavity slices
# =============================================================================
ls = pd.read_csv(D / "landscape_sensitivity.csv")
pn = ["skew\ndorsi", "skew\nplantar", "concavity\ndorsi", "concavity\nplantar"]
ST = ls[["ST_skewD", "ST_skewP", "ST_concD", "ST_concP"]].clip(0, 1).values
W = ls[["w90_skewD", "w90_skewP", "w90_concD", "w90_concP"]].values

fig = plt.figure(figsize=(7.2, 6.3))
gs = fig.add_gridspec(3, 4, height_ratios=[1.15, 1, 1], hspace=0.5, wspace=0.3)
for k, (M, ttl, cbl) in enumerate([(ST, "a  Total-order Sobol index", ""),
                                   (W, "b  Width of near-optimal set (fraction of range)", "")]):
    ax = fig.add_subplot(gs[0, 2 * k:2 * k + 2])
    im = ax.imshow(M, cmap=SEQ, vmin=0, vmax=1, aspect="auto")
    for i in range(7):
        for j in range(4):
            v = M[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6.5,
                    color="#ffffff" if v > 0.55 else INK)
    ax.set_xticks(range(4), pn)
    ax.set_yticks(range(7), [f"{p}  R²={r:.2f}" if k == 0 else p for p, r in zip(IDS, ls.cvR2)])
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    if k == 1:
        ax.set_yticklabels([])
    ax.set_title(ttl, loc="left", pad=6)

sl = pd.read_csv(D / "gp_slices_conc.csv")
opt = pd.read_csv(D / "optima.csv").set_index("Row")
gp_s = pd.read_csv(D / "H1_gp_smoothed.csv").set_index("participant")
levels = np.linspace(-10, 0, 11)
axes3 = []
for i, pid in enumerate(IDS):
    r, c = divmod(i, 4)
    ax = fig.add_subplot(gs[1 + r, c])
    axes3.append(ax)
    s = sl[sl.participant == pid]
    gd = np.sort(s.concDorsi.unique())
    gpl = np.sort(s.concPlantar.unique())
    Z = s.pivot_table(index="concPlantar", columns="concDorsi", values="gpMean").values
    Zr = np.clip(Z - np.nanmax(Z), -10, 0)
    cf = ax.contourf(gd, gpl, Zr, levels=levels, cmap=SEQ)
    ax.contour(gd, gpl, Zr, levels=[-0.5], colors=[INK], linewidths=0.9, linestyles="solid")
    ax.scatter(gp_s.loc[pid, "thetaP_concDorsi"], gp_s.loc[pid, "thetaP_concPlantar"], marker="*", s=70, clip_on=False,
               color=C2, edgecolor=SURF, linewidth=0.6, zorder=4)
    ax.scatter(opt.loc[pid, "concDorsi"], opt.loc[pid, "concPlantar"], marker="o", s=26, color=SURF, clip_on=False,
               edgecolor=INK, linewidth=1.0, zorder=4)
    ax.scatter(opt.loc["group", "concDorsi"], opt.loc["group", "concPlantar"], marker="D", s=22, color=C3, clip_on=False,
               edgecolor=SURF, linewidth=0.6, zorder=4)
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.set_xticks([-1, 0, 1])
    ax.set_yticks([-1, 0, 1])
    ax.grid(False)
    ax.text(0.04, 0.96, pid, transform=ax.transAxes, va="top", fontsize=7.5, fontweight="bold",
            color=INK, bbox=dict(boxstyle="round,pad=0.15", fc=SURF, ec="none", alpha=0.8))
    if c == 0:
        ax.set_ylabel("concavity plantar")
    if r == 1 or i >= 3:
        ax.set_xlabel("concavity dorsi")
axes3[0].set_title("c  GP-smoothed landscape (concavities; skews at personal smoothed optimum)",
                   loc="left", pad=6)
# legend + colorbar in 8th slot
ax = fig.add_subplot(gs[2, 3])
ax.axis("off")
handles = [Line2D([], [], marker="*", ls="", color=C2, ms=9, label="smoothed personal optimum"),
           Line2D([], [], marker="o", ls="", mfc=SURF, mec=INK, ms=5.5, label="observed personal optimum"),
           Line2D([], [], marker="D", ls="", color=C3, ms=4.5, label="group optimum"),
           Line2D([], [], color=INK, lw=0.8, label="0.5 pp below smoothed best")]
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.05, 1.05), handletextpad=0.4)
cax = ax.inset_axes([0.0, 0.12, 0.9, 0.08])
cb = fig.colorbar(cf, cax=cax, orientation="horizontal")
cb.set_label("reduction relative to own best (pp)", color=INK2, fontsize=7)
cb.outline.set_visible(False)
cb.ax.tick_params(length=0, labelsize=6.5)
save(fig, "fig3_landscape")

# =============================================================================
# Fig 4 - H1: cross-evaluation and personalisation benefit
# =============================================================================
M = pd.read_csv(D / "H1_cross_matrix_reduction_pct.csv", header=None).values
pg = pd.read_csv(D / "H1_personal_vs_group.csv")
sh = pd.read_csv(D / "H1_shared_candidate_set.csv")
Mg = np.column_stack([M, pg.red_groupOpt.values])

fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={"width_ratios": [1.25, 1]})
ax = axs[0]
norm = TwoSlopeNorm(vmin=-8, vcenter=0, vmax=19)
im = ax.imshow(np.ma.masked_invalid(Mg), cmap=DIV, norm=norm, aspect="auto")
for i in range(7):
    for j in range(8):
        v = Mg[i, j]
        if np.isfinite(v):
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=6.3,
                    color="#ffffff" if (v > 11 or v < -5) else INK)
        else:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="#f7f6f3", edgecolor="none",
                                   hatch="////", linewidth=0))
    ax.add_patch(Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, edgecolor=INK, linewidth=1.3))
ax.axvline(6.5, color=SURF, lw=3)
ax.set_xticks(range(8), [f"θ*{p[1]}" for p in IDS] + ["θ*G"])
ax.set_yticks(range(7), IDS)
ax.set_xlabel("Controller (personal optimum of participant, or group optimum)", labelpad=12)
ax.set_ylabel("Evaluated on")
ax.grid(False)
for s in ax.spines.values():
    s.set_visible(False)
ax.tick_params(length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03)
cb.set_label("predicted reduction vs unpowered (%)", color=INK2)
cb.outline.set_visible(False)
cb.ax.tick_params(length=0)
ax.set_title("a  Cross-evaluation (box = own controller)", loc="left", pad=36)
ax.text(0, 1.0, "hatched = inner loop did not converge", transform=ax.transAxes, fontsize=6.5, color=MUTED, va="bottom", ha="left") if False else None
ax.text(-0.5, 7.15, "hatched: inner loop did not converge", fontsize=6.5, color=MUTED, va="top", ha="left")

ax = axs[1]
est = [("raw (all evaluations)", pg.personalisationBenefit_pp.values, C1, "o"),
       ("shared candidate set", sh.benefit_pp.values, C3, "s"),
       ("GP-smoothed", gp_s.loc[IDS, "gpBenefit_pp"].values, C2, "D")]
off = [-0.22, 0, 0.22]
yy = np.arange(8)
for (lab, v, col, mk), o in zip(est, off):
    ax.scatter(v, yy[:7] + o, s=26, color=col, marker=mk, edgecolor=SURF, linewidth=0.7, zorder=3, label=lab)
    m = np.mean(v)
    ax.scatter([m], [7 + o], s=40, color=col, marker=mk, edgecolor=SURF, linewidth=0.7, zorder=3)
    ax.text(m + 0.35, 7 + o, f"{m:.1f}", va="center", fontsize=6.5, color=INK2)
ax.axhline(6.5, color=GRID, lw=0.8)
ax.axvline(0, color=AXIS, lw=0.8)
ax.set_yticks(yy, IDS + ["mean"])
ax.invert_yaxis()
ax.grid(axis="y", visible=False)
ax.set_xlabel("Personalisation benefit over group optimum (pp)")
ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, handletextpad=0.3, columnspacing=0.8)
ax.set_title("b  Benefit of personalisation", loc="left", pad=36)
fig.tight_layout(w_pad=2)
save(fig, "fig4_H1_personalisation")

# =============================================================================
# Fig 5 - H2: predicted vs measured device-level changes
# =============================================================================
h2 = pd.read_csv(D / "H2_pred_vs_meas.csv")
cc = np.isfinite(h2.dPeakTau_pred)
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5))
for ax, (xm, yp, ttl, unit) in zip(axs[:2], [("dPeakTau_meas", "dPeakTau_pred", "a  Δ peak exo torque", "Nm"),
                                            ("dROM_meas", "dROM_pred", "b  Δ ankle range of motion", "deg")]):
    xv, yv = h2[xm].values, h2[yp].values
    lim = np.nanmax(np.abs(np.r_[xv, yv])) * 1.15
    ax.add_patch(Rectangle((0, 0), lim, lim, color="#eef5fd", zorder=0, lw=0))
    ax.add_patch(Rectangle((-lim, -lim), lim, lim, color="#eef5fd", zorder=0, lw=0))
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.axvline(0, color=AXIS, lw=0.8)
    ax.scatter(xv[cc], yv[cc], s=34, color=C1, edgecolor=SURF, linewidth=0.8, zorder=3)
    for p, a, b in zip(h2.participant[cc], xv[cc], yv[cc]):
        ax.annotate(p, (a, b), xytext=(4, 3), textcoords="offset points", fontsize=6.5, color=INK2)
    agree = int(np.sum(np.sign(xv[cc]) == np.sign(yv[cc])))
    ax.text(0.03, 0.97, f"shaded = same sign\nagreement {agree}/{cc.sum()}", transform=ax.transAxes, fontsize=6.5,
            color=INK2, va="top")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel(f"measured ({unit})")
    ax.set_ylabel(f"predicted ({unit})")
    ax.set_title(ttl, loc="left", pad=6)
ax = axs[2]
xv, yv = h2.peakTau_default_meas.values, h2.peakTau_default_pred.values
m = np.isfinite(yv)
ax.plot([0, 110], [0, 110], color=AXIS, lw=0.8)
ax.scatter(xv[m], yv[m], s=34, color=C2, marker="s", edgecolor=SURF, linewidth=0.8, zorder=3)
for p, a, b in zip(h2.participant[m], xv[m], yv[m]):
    ax.annotate(p, (a, b), xytext=(4, -8 if p == "P7" else 2), textcoords="offset points", fontsize=6.5, color=INK2)
ax.text(70, 76, "identity", rotation=38, fontsize=6.5, color=MUTED)
ax.set_xlim(0, 110)
ax.set_ylim(0, 110)
ax.set_xlabel("measured (Nm)")
ax.set_ylabel("predicted (Nm)")
ax.set_title("c  Peak torque, default", loc="left", pad=6)
fig.tight_layout(w_pad=1.8)
save(fig, "fig5_H2_hardware")
print("done", sorted(p.name for p in OUT.iterdir()))
