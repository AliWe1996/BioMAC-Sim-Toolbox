"""v3 figures (timing optimisation at 1 Nm/kg). Usage: python3 fig_v3.py <results_paper_v3> <results_paper_v2>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

R3 = Path(sys.argv[1]); R2 = Path(sys.argv[2])
import os
FINAL = bool(os.environ.get("BIEXO_FINAL"))
FD, AN, OUT = (R3 / "figdata_ms", R3 / "analysis_ms", R3 / "figures_final") if FINAL else (R3 / "figdata", R3 / "analysis", R3 / "figures")
OUT.mkdir(exist_ok=True)
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
COL = {"unpowered": "#8a8984", "default": "#eb6834", "group": "#1baf7a", "personal": "#2a78d6"}
LAB = {"unpowered": "unpowered", "default": "default", "group": "group-optimised", "personal": "personally optimised"}
BLUE_RAMP = ["#f4f8fd", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
SEQ = LinearSegmentedColormap.from_list("seq", BLUE_RAMP)
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7.5, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.facecolor": SURF, "figure.facecolor": SURF})
IDS = [f"P{i}" for i in range(1, 8)]
CTRL = ["default", "group", "personal"]

def save(fig, name):
    for ext in ("pdf", "png"): fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)

# ---------------- Fig 17: v2 vs v3 savings
V = pd.read_csv(AN / "v2_vs_v3.csv").set_index("participant").loc[IDS]
fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.9), gridspec_kw={"width_ratios": [2.3, 1]})
ax = axs[0]; x = np.arange(len(IDS)); off = {"default": -0.22, "group": 0, "personal": 0.22}
for c in CTRL:
    k2 = {"default": "v2_default", "group": "v2_group", "personal": "v2_personal"}[c]; k3 = k2.replace("v2", "v3")
    for xi, a, b in zip(x + off[c], V[k2], V[k3]):
        ax.plot([xi, xi], [a, b], color=COL[c], lw=0.9, alpha=0.5)
    ax.scatter(x + off[c], V[k2], s=18, facecolor=SURF, edgecolor=COL[c], lw=1.1, zorder=3)
    ax.scatter(x + off[c], V[k3], s=20, color=COL[c], zorder=4)
ax.set_xticks(x); ax.set_xticklabels(IDS); ax.set_ylabel("metabolic cost reduction vs unpowered (%)")
ax.set_title("a  Per participant"); ax.set_ylim(0, 35); ax.grid(axis="x", visible=False)
h = [Line2D([], [], marker="o", ls="", color=COL[c], label=LAB[c]) for c in CTRL]
h += [Line2D([], [], marker="o", ls="", mfc=SURF, mec=INK2, label="v2: 0.75 Nm/kg, shape"),
      Line2D([], [], marker="o", ls="", color=INK2, label="v3: 1 Nm/kg, shape + timing")]
ax.legend(handles=h, loc="lower center", bbox_to_anchor=(0.62, 0.0), ncol=2, fontsize=6.6)
ax = axs[1]
for j, c in enumerate(CTRL):
    for v, (sfx, filled) in enumerate([("v2", False), ("v3", True)]):
        y = V[f"{sfx}_{c}"]; xx = j + (-0.15 if v == 0 else 0.15)
        ax.errorbar(xx, y.mean(), yerr=y.std(ddof=1), fmt="o", ms=5, color=COL[c], mfc=COL[c] if filled else SURF, mec=COL[c], capsize=2, lw=1)
        ax.text(xx, y.mean() - y.std(ddof=1) - 0.8, f"{y.mean():.1f}", ha="center", va="top", fontsize=6.3, color=INK2)
ax.axhline(24, color=MUTED, ls=":", lw=0.9); ax.text(-0.45, 24.4, "Zhang 2017 (24%, measured)", fontsize=6, color=MUTED, ha="left", va="bottom")
ax.set_xticks(range(3)); ax.set_xticklabels(["default", "group", "personal"]); ax.set_ylim(0, 35); ax.set_xlim(-0.5, 2.5)
ax.set_title("b  Mean ± SD (n = 7)"); ax.grid(axis="x", visible=False)
fig.tight_layout(); save(fig, "fig17_v2_vs_v3")

# ---------------- Fig 18: torque-angle curves
C = pd.read_csv(FD / "controller_curves.csv")
fig, axs = plt.subplots(2, 4, figsize=(7.4, 4.1), sharey=True); axs = axs.ravel()
for k, pid in enumerate(IDS):
    ax = axs[k]; c = C[C.participant == pid]
    for ctrl in CTRL:
        for ph, ls in [("dorsi", "-"), ("plantar", "--")]:
            d = c[(c.controller == ctrl) & (c.phase == ph)]
            ax.plot(d.angle_deg, d.torque_Nmkg, ls, color=COL[ctrl], lw=1.4 if ctrl == "personal" else 1.0, zorder=3 if ctrl == "personal" else 2)
        d0 = c[c.controller == ctrl].iloc[0]
        ax.plot([d0.onset_deg], [-0.06], marker="^", ms=4, color=COL[ctrl], clip_on=False, zorder=5)
        ax.plot([d0.peak_deg], [1.06], marker="v", ms=4, color=COL[ctrl], clip_on=False, zorder=5)
    ax.set_title(pid); ax.set_ylim(-0.06, 1.06)
    if k % 4 == 0: ax.set_ylabel("exo torque (Nm/kg)")
axs[7].axis("off")
h = [Line2D([], [], color=COL[c], lw=1.4, label=LAB[c]) for c in CTRL]
h += [Line2D([], [], color=INK2, ls="-", lw=1.1, label="dorsiflexion phase (loading)"),
      Line2D([], [], color=INK2, ls="--", lw=1.1, label="plantarflexion phase (push-off)"),
      Line2D([], [], color=INK2, marker="^", ls="", ms=4, label="onset angle"),
      Line2D([], [], color=INK2, marker="v", ls="", ms=4, label="peak-torque angle")]
axs[7].legend(handles=h, loc="center left", fontsize=7)
fig.supxlabel("ankle angle (deg, + dorsiflexion)", fontsize=8, color=INK2)
fig.tight_layout(); save(fig, "fig18_v3_controller_curves")

# ---------------- Fig 19/20: simulated ankle angle, biological moment, exo torque
T = pd.read_csv(FD / "sim_trajectories.csv"); M = pd.read_csv(FD / "measured_unpowered_ankle.csv")
conds = ["unpowered"] + CTRL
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
        ok = [p for p in IDS if ((T.participant == p) & (T.condition == cnd)).any()]
        A = np.array([T[(T.participant == p) & (T.condition == cnd)].sort_values("gc_pct")[var].values for p in ok])
        gc = T[(T.participant == ok[0]) & (T.condition == cnd)].sort_values("gc_pct").gc_pct.values
        mu, sd = A.mean(0), A.std(0, ddof=1)
        ax.fill_between(gc, mu - sd, mu + sd, color=COL[cnd], alpha=0.13, lw=0)
        ax.plot(gc, mu, color=COL[cnd], lw=1.4, label=LAB[cnd])
    ax.set_title(ttl); ax.set_ylabel(yl); ax.set_xlabel("gait cycle (%)"); ax.set_xlim(0, 100)
    ax.axhline(0, color=AXIS, lw=0.7, zorder=0)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.1), ncol=5)
fig.text(0.01, -0.16, "Simulated right leg, mean ± SD across participants (n = 7), peak torque 1 Nm/kg. Biological moment = muscles + passive joint moment.",
         fontsize=6.3, color=MUTED)
fig.tight_layout(); save(fig, "fig19_v3_ankle_mean_sd")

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
fig.tight_layout(); save(fig, "fig20_v3_ankle_individual")

# ---------------- Fig 21: landscape — sensitivity + GP timing maps
L = pd.read_csv(AN / "landscape_sensitivity.csv").set_index("participant").loc[IDS]
G = pd.read_csv(FD / "gp_timing_grid.csv"); Ctab = pd.read_csv(AN / "controllers_default_personal_group.csv")
names = ["concDorsi", "concPlantar", "onsetGap", "peakShift"]
plab = ["concavity\ndorsi", "concavity\nplantar", "onset\ngap", "peak\nshift"]
fig = plt.figure(figsize=(7.4, 5.4))
gt = fig.add_gridspec(1, 2, top=0.96, bottom=0.66, wspace=0.38); gb = fig.add_gridspec(1, 7, top=0.42, bottom=0.13, wspace=0.18)
ax = fig.add_subplot(gt[0, 0])
ST = L[[f"ST_{n}" for n in names]].clip(0, 1).values
ax.boxplot(ST, widths=0.45, showfliers=False, medianprops=dict(color=INK), boxprops=dict(color=AXIS), whiskerprops=dict(color=AXIS), capprops=dict(color=AXIS))
for d in range(4): ax.scatter(np.full(7, d + 1) + np.linspace(-0.12, 0.12, 7), ST[:, d], s=12, color="#2a78d6", zorder=3)
ax.set_xticks(range(1, 5)); ax.set_xticklabels(plab); ax.set_ylabel("total-order Sobol index"); ax.set_ylim(0, 1.02)
ax.set_title("a  Which parameter matters"); ax.grid(axis="x", visible=False)
ax = fig.add_subplot(gt[0, 1])
W = L[[f"w90_{n}" for n in names]].values
ax.boxplot(W, widths=0.45, showfliers=False, medianprops=dict(color=INK), boxprops=dict(color=AXIS), whiskerprops=dict(color=AXIS), capprops=dict(color=AXIS))
for d in range(4): ax.scatter(np.full(7, d + 1) + np.linspace(-0.12, 0.12, 7), W[:, d], s=12, color="#eb6834", zorder=3)
ax.set_xticks(range(1, 5)); ax.set_xticklabels(plab); ax.set_ylabel("width of near-optimal set\n(fraction of range)"); ax.set_ylim(0, 1.02)
ax.set_title("b  How well it is identified (within 0.5 pp)"); ax.grid(axis="x", visible=False)
vmin, vmax = G.gpRed.quantile(0.02), G.gpRed.max()
for k, pid in enumerate(IDS):
    ax = fig.add_subplot(gb[0, k]); g = G[G.participant == pid]
    og = np.sort(g.onsetGap.unique()); ps = np.sort(g.peakShift.unique())
    Z = g.pivot_table(index="peakShift", columns="onsetGap", values="gpRed").values
    im = ax.pcolormesh(og, ps, Z, cmap=SEQ, shading="auto", vmin=Z.min(), vmax=Z.max())
    ax.contour(og, ps, Z, levels=[Z.max() - 0.5], colors=INK, linewidths=0.7)
    r = Ctab[(Ctab.participant == pid)].set_index("controller")
    ax.scatter(r.loc["personal", "onsetGap"], r.loc["personal", "peakShift"], marker="*", s=55, color=SURF, edgecolor=INK, lw=0.6, zorder=4, clip_on=False)
    ax.scatter(r.loc["group", "onsetGap"], r.loc["group", "peakShift"], marker="D", s=16, color="#1baf7a", edgecolor=INK, lw=0.4, zorder=4, clip_on=False)
    ax.set_title(f"{pid}\n{Z.min():.0f}–{Z.max():.0f}%", fontsize=7); ax.grid(False)
    ax.set_xticks([2, 11, 20]); ax.set_yticks([-10, -5, 0])
    if k > 0: ax.set_yticklabels([])
    else: ax.set_ylabel("peak shift (deg)")
    ax.tick_params(labelsize=6)
fig.text(0.5, 0.065, "onset gap (deg, peak-torque angle − onset angle)", ha="center", fontsize=8, color=INK2)
fig.text(0.01, 0.535, "c  GP-predicted reduction over timing", fontsize=9, weight="bold")
fig.text(0.01, 0.505, "concavities fixed at each participant's GP optimum; colour scaled per participant (range in %)", fontsize=7, color=MUTED)
fig.legend(handles=[Line2D([], [], marker="*", ls="", ms=8, mfc=SURF, mec=INK, label="personal optimum"),
                    Line2D([], [], marker="D", ls="", ms=4, color="#1baf7a", mec=INK, label="group optimum"),
                    Line2D([], [], color=INK, lw=0.7, label="within 0.5 pp of the GP best")],
           loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=3)
save(fig, "fig21_v3_landscape")

# ---------------- Fig 22: cross-evaluation matrix + personalisation benefit
Mx = pd.read_csv(AN / "cross_matrix_reduction_pct.csv", header=None).values
H = Ctab.pivot(index="participant", columns="controller", values="red_pct").loc[IDS]
fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.9), gridspec_kw={"width_ratios": [1.25, 1]})
ax = axs[0]; Mg = np.column_stack([Mx, H["group"].values])
im = ax.imshow(Mg, cmap=SEQ, vmin=np.nanmin(Mg), vmax=np.nanmax(Mg)); ax.grid(False)
for i in range(7):
    for j in range(8):
        v = Mg[i, j]; ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=6.2, color=SURF if v > np.nanmean(Mg) + 3 else INK)
    ax.add_patch(plt.Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, ec=INK, lw=1.1))
ax.set_xticks(range(8)); ax.set_xticklabels([f"opt{p}" for p in IDS] + ["group"], rotation=45, ha="right")
ax.set_yticks(range(7)); ax.set_yticklabels(IDS); ax.set_ylabel("evaluated on"); ax.set_xlabel("controller")
ax.set_title("a  Cross-evaluation (% reduction)")
ax = axs[1]
for i, pid in enumerate(IDS):
    ax.plot([0, 1, 2], H.loc[pid, CTRL], color=AXIS, lw=0.8, zorder=1)
for j, c in enumerate(CTRL):
    ax.scatter(np.full(7, j), H[c], s=16, color=COL[c], zorder=3)
    ax.errorbar(j + 0.18, H[c].mean(), yerr=H[c].std(ddof=1), fmt="o", ms=4, color=INK, capsize=2, lw=0.9)
ax.set_xticks(range(3)); ax.set_xticklabels(CTRL); ax.set_ylabel("reduction vs unpowered (%)"); ax.set_xlim(-0.4, 2.5)
import sys as _sys; _sys.path.insert(0, str(Path(__file__).parent)); from stats_ctrl import controller_report
chi2, pf, TR, REF = controller_report(H, ref_pp=9.0)
pd.DataFrame(TR).assign(friedman_chi2=chi2, friedman_p=pf, ref_pp=REF["ref_pp"], ref_t=REF["t"],
    ref_p_t_less=REF["p_t_less"], ref_p_wilcoxon=REF["p_wilcoxon_two"]).to_csv(AN / "controller_tests.csv", index=False)
ax.set_title("b  Paired per participant"); ax.grid(axis="x", visible=False)
pos = {"default": 0, "group": 1, "personal": 2}
top = np.nanmax(H[CTRL].values); step = 0.085 * (top - np.nanmin(H[CTRL].values) + 1)
fmtp = lambda q: "p < 0.001" if q < 0.001 else f"p = {q:.3f}"
for lev, (a_, b_) in enumerate([("default", "group"), ("group", "personal"), ("default", "personal")]):
    r = next(t for t in TR if t["a"] == a_ and t["b"] == b_)
    y = top + step * (1.0 + 2.8 * lev); x0, x1 = pos[a_], pos[b_]
    ax.plot([x0, x0, x1, x1], [y - step * 0.3, y, y, y - step * 0.3], color=INK2, lw=0.8)
    ax.text((x0 + x1) / 2, y + step * 0.12, f"+{r['mean_diff_pp']:.1f} pp [{r['ci_lo']:.1f}, {r['ci_hi']:.1f}]\n{fmtp(r['p_holm'])}",
            ha="center", va="bottom", fontsize=6.0, color=INK2, linespacing=1.05, bbox=dict(boxstyle="square,pad=0.1", fc=SURF, ec="none"))
ax.set_ylim(None, top + step * 8.9)
pfmt = lambda q: "< 0.001" if q < 0.001 else f"= {q:.3f}"
ax.text(0.0, -0.17, f"Mean difference [95% CI]; p: exact Wilcoxon signed-rank, Holm-corrected for 3 comparisons\n"
        f"(Friedman χ²(2) = {chi2:.1f}, p {pfmt(pf)}; n = {len(H)}). Personal − group vs 9 pp measured benefit of\n"
        f"customisation (Poggensee & Collins 2021): t({len(H)-1}) = {REF['t']:.1f}, one-sided p {pfmt(REF['p_t_less'])}.",
        transform=ax.transAxes, va="top", fontsize=6.0, color=MUTED)
fig.tight_layout(); save(fig, "fig22_v3_personalisation")
print("done")
