"""Paper figures (final, multi-start). Usage: python3 fig_paper.py <repo>
Fig 1  pipeline schematic: (a) bilevel loop, (b) controller parameterisation, (c) optimisation stages
Fig 6  simulated mechanics and muscle activity (combined fig19 + fig25), nominal muscles
Other main figures are copied from figures_final (see FIGMAP at the bottom).
Output: results_paper_v3fix/figures_paper/"""
import sys, shutil
from pathlib import Path
import numpy as np, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D

R = Path(sys.argv[1]) if len(sys.argv) > 1 else None
OUT = (R / "results_paper_v3fix" / "figures_paper") if R else Path(".")
OUT.mkdir(parents=True, exist_ok=True)
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
COL = {"unpowered": "#8a8984", "default": "#eb6834", "group": "#1baf7a", "personal": "#2a78d6", "loo": "#8a5cc2"}
LAB = {"unpowered": "unpowered", "default": "default", "group": "group-optimised", "personal": "personally optimised"}
FILL = {"outer": "#eaf2fc", "inner": "#fdf0ea", "data": "#f4f4f1", "stage": "#ffffff"}
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7.2, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.facecolor": SURF, "figure.facecolor": SURF})
IDS = [f"P{i}" for i in range(1, 8)]


def save(fig, name):
    for ext in ("pdf", "png"): fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def box(ax, x, y, w, h, title, body="", fc=FILL["stage"], ec=AXIS, tsize=7.4, bsize=6.4, lw=0.9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.012", fc=fc, ec=ec, lw=lw,
                                transform=ax.transAxes, clip_on=False))
    if body:
        ax.text(x + w / 2, y + h - 0.022, title, ha="center", va="top", fontsize=tsize, weight="bold", transform=ax.transAxes)
        ax.text(x + w / 2, y + h - 0.022 - 0.052, body, ha="center", va="top", fontsize=bsize, color=INK2,
                transform=ax.transAxes, linespacing=1.3)
    else:
        ax.text(x + w / 2, y + h / 2, title, ha="center", va="center", fontsize=tsize, weight="bold", transform=ax.transAxes)


def arrow(ax, p, q, color=INK2, rad=0.0, lw=1.0, ls="-", txt=None, txy=(0, 0), ha="center", tsize=6.6):
    ax.add_patch(FancyArrowPatch(p, q, transform=ax.transAxes, arrowstyle="-|>", mutation_scale=8, color=color, lw=lw,
                                 ls=ls, connectionstyle=f"arc3,rad={rad}", clip_on=False, shrinkA=0, shrinkB=0))
    if txt: ax.text(txy[0], txy[1], txt, ha=ha, va="center", fontsize=tsize, color=color, transform=ax.transAxes)


def bezier(p0, p1, p2, n=80):
    t = np.linspace(0, 1, n)[:, None]
    return (1 - t) ** 2 * np.array(p0) + 2 * (1 - t) * t * np.array(p1) + t ** 2 * np.array(p2)


def curve(a0, a1, conc, rising=True):
    """Quadratic Bezier from (a0,0) to (a1,1); conc in [-1,1] moves the middle control point along the
    anti-diagonal (illustration of the concavity parameter, not the exact controller implementation)."""
    mid = np.array([(a0 + a1) / 2, 0.5]); corner = np.array([a1, 0.0]) if rising else np.array([a0, 1.0])
    p1 = mid + conc * (corner - mid)
    return bezier((a0, 0), p1, (a1, 1))


# ======================================================== Fig 1
def box2(ax, x, y, w, h, title, body, fc="#ffffff", ec=AXIS, lw=0.9, dt=0.035, db=0.085, ts=6.9, bs=5.9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.01", fc=fc, ec=ec, lw=lw,
                                transform=ax.transAxes, clip_on=False))
    ax.text(x + w / 2, y + h - dt, title, ha="center", va="top", fontsize=ts, weight="bold", transform=ax.transAxes)
    ax.text(x + w / 2, y + h - dt - db, body, ha="center", va="top", fontsize=bs, color=INK2, transform=ax.transAxes, linespacing=1.35)

fig = plt.figure(figsize=(7.4, 6.4))
# ---- (a) bilevel loop
ax = fig.add_axes([0.0, 0.52, 0.56, 0.44]); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.text(0.0, 1.03, "a  Bilevel optimisation", fontsize=8.5, weight="bold", transform=ax.transAxes)
box2(ax, 0.02, 0.66, 0.62, 0.28, "Outer loop: Bayesian optimisation",
     "Gaussian-process surrogate of $C_{met}(\\theta)$\nexpected-improvement-plus acquisition\n"
     "$\\theta^*=\\arg\\min_\\theta\\, C_{met}\\left(X^*(\\theta)\\right)$", fc=FILL["outer"], ec="#9ec5f4", db=0.075)
box2(ax, 0.02, 0.15, 0.62, 0.35, "Inner loop: predictive optimal control",
     "$X^*(\\theta)=\\arg\\min_X\\, J(X,\\theta)$\n"
     "$J$: tracking of the unpowered-exoskeleton trial\n+ muscle effort + regularisation\n"
     "2D musculoskeletal model, exoskeleton mass,\nankle torque $\\tau_{exo}(q,\\theta)$; direct collocation",
     fc=FILL["inner"], ec="#f3b89c", db=0.075)
box2(ax, 0.72, 0.70, 0.27, 0.20, "Metabolic cost", "$C_{met}(X^*)$ (Umberger),\nrel. to unpowered", fc=FILL["data"], db=0.07)
box2(ax, 0.72, 0.20, 0.27, 0.22, "Participant data", "unpowered trial (angles,\nGRF), mass, height,\nspeed, stride time", fc=FILL["data"], db=0.07)
arrow(ax, (0.17, 0.66), (0.17, 0.50), txt="candidate $\\theta$", txy=(0.19, 0.58), ha="left")
arrow(ax, (0.64, 0.42), (0.855, 0.70), rad=0.3, txt="$X^*(\\theta)$", txy=(0.80, 0.53), ha="left")
arrow(ax, (0.72, 0.80), (0.64, 0.80))
arrow(ax, (0.72, 0.31), (0.64, 0.31))
ax.text(0.33, 0.06, "repeated for every participant; 1,449 inner solves per analysis", ha="center", fontsize=6.0, color=MUTED, transform=ax.transAxes)

# ---- (b) controller parameterisation
ax = fig.add_axes([0.665, 0.585, 0.33, 0.36])
ax.set_title("b  Angle-based controller", loc="left")
maxdf, toe = 12.0, -10.0; shift, gap = -4.0, 9.0
peak = maxdf + shift; onset = peak - gap
for c in (-0.6, 0.95):
    d = curve(onset, peak, c, True); ax.plot(d[:, 0], d[:, 1], color=COL["personal"], lw=0.8, alpha=0.35)
for c in (-0.6, 0.85):
    d = curve(toe, peak, c, False); ax.plot(d[:, 0], d[:, 1], color=COL["default"], lw=0.8, alpha=0.35, ls="--")
d = curve(toe, peak, 0.0, False); ax.plot(d[:, 0], d[:, 1], color=COL["default"], lw=1.5, ls="--")
d = curve(onset, peak, 0.4, True); ax.plot(d[:, 0], d[:, 1], color=COL["personal"], lw=1.6)
ax.plot([-15, onset], [0, 0], color=INK2, lw=1.0); ax.plot([peak, 20], [1, 1], color=INK2, lw=1.0)
ax.plot([maxdf, maxdf], [0, 1.30], color=MUTED, lw=0.8, ls=":"); ax.plot([toe, toe], [0, 0.75], color=MUTED, lw=0.8, ls=":")
ax.text(toe - 0.3, 0.70, "toe-off", fontsize=5.8, color=MUTED, ha="right", va="center")
ax.annotate("", xy=(onset, 1.10), xytext=(peak, 1.10), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.8, shrinkA=0, shrinkB=0))
ax.text((onset + peak) / 2, 1.14, "onset gap 2–20°", ha="center", fontsize=6.0, color=INK2)
ax.annotate("", xy=(peak, 1.30), xytext=(maxdf, 1.30), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.8, shrinkA=0, shrinkB=0))
ax.text(maxdf + 0.5, 1.30, "peak shift −10–0°\nfrom max. dorsiflexion", ha="left", va="center", fontsize=5.8, color=INK2)
ax.plot([onset], [0], marker="^", color=INK2, ms=4.5, clip_on=False); ax.plot([peak], [1], marker="v", color=INK2, ms=4.5)
ax.annotate("dorsiflexion phase\n(concavity dorsi)", xy=(5.6, 0.45), xytext=(8.6, 0.12), fontsize=5.9, color=COL["personal"],
            arrowprops=dict(arrowstyle="-", color=COL["personal"], lw=0.6))
ax.annotate("plantarflexion phase\n(concavity plantar)", xy=(-3.4, 0.37), xytext=(-14.6, 1.37), fontsize=5.9, color=COL["default"],
            va="center", arrowprops=dict(arrowstyle="-", color=COL["default"], lw=0.6))
ax.set_xlim(-15, 20); ax.set_ylim(-0.04, 1.52); ax.set_yticks([0, 1.0]); ax.set_yticklabels(["0", "$\\tau_{max}$"])
ax.set_xlabel("ankle angle (deg, + dorsiflexion)"); ax.set_ylabel("exoskeleton torque"); ax.grid(False)
ax.text(0.0, -0.25, "$\\tau_{max}$ = 1 Nm/kg. Dorsiflexion phase 10–50%, plantarflexion\nphase 50–80% of the gait cycle. Faint: other concavities.",
        transform=ax.transAxes, fontsize=5.6, color=MUTED, va="top")

# ---- (c) stages
ax = fig.add_axes([0.0, 0.0, 1.0, 0.40]); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(-0.16, 1)
ax.text(0.0, 1.06, "c  Optimisation stages (each analysis: nominal and individualised muscle parameters)", fontsize=8.5, weight="bold", transform=ax.transAxes)
W, H = 0.172, 0.40
X = [0.0, 0.207, 0.414, 0.621, 0.828]
box2(ax, X[0], 0.28, W, H, "1  Shared design", "128 Sobol points\n+ default controller,\nsolved for all\n7 participants")
box2(ax, X[1], 0.54, W, H, "2  Personal BO", "warm start: own\nshared-design results\n+40 evaluations\nper participant", ec=COL["personal"], lw=1.2)
box2(ax, X[1], 0.00, W, H, "3  Group BO", "mean normalised cost\nof all 7 participants\n+30 evaluations", ec=COL["group"], lw=1.2)
box2(ax, X[2], 0.28, W, H, "4  Leave-one-out", "group BO on n − 1\nparticipants, warm start\nfrom Sobol points only\n+30 evaluations, × 7", ec=COL["loo"], lw=1.2)
box2(ax, X[3], 0.28, W, H, "5  Multi-start", "3 initial guesses per\ncontroller–participant\npair, keep lowest inner $J$;\nre-select personal optima\nfrom each top 5", ec=INK2, lw=1.2)
box2(ax, X[4], 0.28, W, H, "6  Cross-evaluation", "default, group,\nleave-one-out group and\n7 personal optima on\nevery participant\n→ statistics", ec=INK2, lw=1.2)
arrow(ax, (X[0] + W, 0.56), (X[1], 0.70))
arrow(ax, (X[0] + W, 0.40), (X[1], 0.24))
arrow(ax, (X[1] + W, 0.80), (X[3] + 0.03, 0.68), rad=-0.12)
arrow(ax, (X[1] + W, 0.14), (X[3] + 0.03, 0.28), rad=0.12)
arrow(ax, (X[2] + W, 0.48), (X[3], 0.48))
arrow(ax, (X[3] + W, 0.48), (X[4], 0.48))
x1, x4 = X[0] + W / 2, X[2] + W / 2
ax.plot([x1, x1, x4], [0.28, -0.065, -0.065], color=MUTED, lw=0.8, ls="--", transform=ax.transAxes, clip_on=False)
arrow(ax, (x4, -0.065), (x4, 0.28), color=MUTED, lw=0.8, ls="--")
ax.text(X[1] + W / 2, -0.12, "Sobol points only (no data of the left-out participant)", fontsize=5.9, color=MUTED, ha="center", transform=ax.transAxes)
save(fig, "Fig1_pipeline")

if R is None: sys.exit(0)

# ======================================================== Fig 6: mechanics + activations (nominal)
import pandas as pd
R3 = R / "results_paper_v3fix"; FD = R3 / "figdata_ms"
T = pd.read_csv(FD / "sim_trajectories.csv"); M = pd.read_csv(FD / "measured_unpowered_ankle.csv"); A = pd.read_csv(FD / "activations.csv")
conds = ["unpowered", "default", "group", "personal"]
fig, axs = plt.subplots(2, 3, figsize=(7.4, 4.9))
specs = [("ankle_deg", "a  Ankle angle", "angle (deg, + dorsiflexion)"),
         ("bioMoment_Nmkg", "b  Biological ankle moment", "plantarflexion moment (Nm/kg)"),
         ("exoTorque_Nmkg", "c  Exoskeleton torque", "torque (Nm/kg)")]
for ax, (var, ttl, yl) in zip(axs[0], specs):
    if var == "ankle_deg":
        g = np.linspace(0, 100, 100)
        mm = np.array([np.interp(g, M[M.participant == p].gc_pct, M[M.participant == p].ankle_mean_deg) for p in IDS])
        ax.plot(g, mm.mean(0), color=INK, ls=":", lw=1.1, label="measured, unpowered")
    for cnd in conds:
        if var == "exoTorque_Nmkg" and cnd == "unpowered": continue
        ok = [p for p in IDS if ((T.participant == p) & (T.condition == cnd)).any()]
        X = np.array([T[(T.participant == p) & (T.condition == cnd)].sort_values("gc_pct")[var].values for p in ok])
        gc = T[(T.participant == ok[0]) & (T.condition == cnd)].sort_values("gc_pct").gc_pct.values
        mu, sd = X.mean(0), X.std(0, ddof=1)
        ax.fill_between(gc, mu - sd, mu + sd, color=COL[cnd], alpha=0.12, lw=0)
        ax.plot(gc, mu, color=COL[cnd], lw=1.5 if cnd == "personal" else 1.2, label=LAB[cnd])
    ax.set_title(ttl); ax.set_ylabel(yl); ax.set_xlim(0, 100); ax.axhline(0, color=AXIS, lw=0.7, zorder=0)
MUS = [("Soleus", "d  Soleus"), ("Gastroc", "e  Gastrocnemius"), ("TibialisAnt", "f  Tibialis anterior")]
for ax, (m, ttl) in zip(axs[1], MUS):
    pk = {}
    for c in conds:
        X = np.array([A[(A.participant == p) & (A.condition == c) & (A.muscle == m)].sort_values("gc_pct").activation.values for p in IDS])
        gc = A[(A.participant == IDS[0]) & (A.condition == c) & (A.muscle == m)].sort_values("gc_pct").gc_pct.values
        mu, sd = X.mean(0), X.std(0, ddof=1); pk[c] = X.max(1)
        ax.fill_between(gc, np.clip(mu - sd, 0, None), mu + sd, color=COL[c], alpha=0.12, lw=0)
        ax.plot(gc, mu, color=COL[c], lw=1.5 if c == "personal" else 1.2)
    rd = 100 * np.mean(pk["default"] / pk["unpowered"] - 1); rp = 100 * np.mean(pk["personal"] / pk["unpowered"] - 1)
    ax.text(0.98, 0.95, f"peak vs unpowered\ndefault {rd:+.0f}%\npersonal {rp:+.0f}%", transform=ax.transAxes, ha="right", va="top", fontsize=6.3, color=INK2)
    ax.set_title(ttl); ax.set_xlim(0, 100); ax.set_ylim(0, None); ax.set_xlabel("gait cycle (%)")
    if m == "Soleus": ax.set_ylabel("activation")
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.045), ncol=5)
fig.tight_layout(rect=(0, 0.03, 1, 1))
save(fig, "Fig6_mechanics_activations")

# ======================================================== copy the remaining main and supplementary figures
F3, F3m, F2 = R3 / "figures_final", R / "results_paper_v3mus" / "figures_final", R / "results_paper_v2"
FIGMAP = {"Fig2_controller_comparison": F3 / "fig28_final_multistart", "Fig3_personalisation_benefit": F3 / "fig23_personalisation_benefit",
          "Fig4_controllers": F3 / "fig18_v3_controller_curves", "Fig5_landscape": F3 / "fig21_v3_landscape",
          "S1_shape_vs_timing": F3 / "fig17_v2_vs_v3", "S2_ankle_individual": F3 / "fig20_v3_ankle_individual",
          "S3_nominal_vs_individualised": F3 / "fig24_nominal_vs_individualised", "S4_multistart_effect": F3 / "fig29_benefit_multistart",
          "S5_individualised_controller_comparison": F3m / "fig28_final_multistart", "S6_individualised_controllers": F3m / "fig18_v3_controller_curves",
          "S7_individualised_landscape": F3m / "fig21_v3_landscape", "S8_sim4b_vs_personal": F3 / "fig26_sim4b_vs_personal",
          "S9_sim4a_vs_sim4b": F3 / "fig27_sim4a_vs_sim4b"}
for new, src in FIGMAP.items():
    for ext in ("pdf", "png"):
        s = src.with_suffix("." + ext)
        if s.exists(): shutil.copy(s, OUT / f"{new}.{ext}")
        else: print("missing", s)
print("done")

# ======================================================== S10: BioRob cohort validation (stage 11)
B = pd.read_csv(R / "results_paper_v2" / "analysis" / "biorob_final.csv")
fig, axs = plt.subplots(1, 2, figsize=(6.2, 2.7), gridspec_kw={"width_ratios": [1, 1.25]})
ok = B.red.notna()
ax = axs[0]
for j, (lab, v, c) in enumerate([("simulated", B.red[ok], COL["personal"]), ("measured", B.measured[ok], COL["default"])]):
    ax.scatter(np.full(ok.sum(), j) + np.linspace(-0.08, 0.08, ok.sum()), v, s=14, color=c, alpha=0.7, lw=0, zorder=3)
    ax.errorbar(j + 0.22, v.mean(), yerr=v.std(ddof=1), fmt="o", ms=5, color=INK, capsize=2, lw=1, zorder=4)
jit = np.linspace(-0.08, 0.08, ok.sum())
for jj, k in zip(jit, np.where(ok)[0]): ax.plot([jj, 1 + jj], [B.red[k], B.measured[k]], color=AXIS, lw=0.7, zorder=1)
ax.set_xticks([0, 1]); ax.set_xticklabels(["simulated", "measured"]); ax.set_xlim(-0.4, 1.5); ax.grid(axis="x", visible=False)
ax.set_ylabel("reduction vs unpowered (%)"); ax.set_title("a  Default controller, 0.75 Nm/kg")
ax = axs[1]
ax.scatter(B.measured[ok], B.red[ok], s=22, color=COL["personal"], zorder=3)
for k in np.where(ok)[0]: ax.annotate(B.participant[k], (B.measured[k], B.red[k]), xytext=(3, 2), textcoords="offset points", fontsize=6.2, color=MUTED)
ax.plot([0, 25], [0, 25], color=AXIS, lw=0.8, zorder=1); ax.set_xlim(-1, 25); ax.set_ylim(-1, 25); ax.set_aspect("equal")
r = np.corrcoef(B.measured[ok], B.red[ok])[0, 1]
ax.set_xlabel("measured (%)"); ax.set_ylabel("simulated (%)"); ax.set_title(f"b  Per participant (r = {r:.2f})")
fig.text(0.01, -0.04, f"Cohort of Weiss et al. 2024, refined inner loop; n = {ok.sum()} (both solves failed for {', '.join(B.participant[~ok])}).", fontsize=6.2, color=MUTED)
fig.tight_layout(); save(fig, "S10_biorob_validation")
print("S10 done")
