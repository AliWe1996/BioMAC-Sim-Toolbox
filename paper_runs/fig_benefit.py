"""Fig 23/24: personalisation benefit (v3fix nominal vs v3mus individualised muscles).
Usage: python3 fig_benefit.py <repo>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R = Path(sys.argv[1]); OUT = R / "results_paper_v3fix" / "figures"; OUT.mkdir(exist_ok=True)
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
COL = {"default": "#eb6834", "group": "#1baf7a", "personal": "#2a78d6", "loo": "#8a5cc2"}
VCOL = {"v3fix": "#2a78d6", "v3mus": "#eb6834"}; VLAB = {"v3fix": "nominal muscles", "v3mus": "individualised muscles"}
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7.2, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.facecolor": SURF, "figure.facecolor": SURF})
IDS = [f"P{i}" for i in range(1, 8)]
def save(fig, name):
    for ext in ("pdf", "png"): fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)

D = {}
for v in ["v3fix", "v3mus"]:
    A = R / f"results_paper_{v}" / "analysis"
    C = pd.read_csv(A / "controllers_default_personal_group.csv").pivot(index="participant", columns="controller", values="red_pct").loc[IDS]
    L = pd.read_csv(A / "loo_group_bo.csv").set_index("heldOut").loc[IDS]
    S = pd.read_csv(A / "loo_group_sobol.csv").set_index("participant").loc[IDS]
    G = pd.read_csv(A / "gp_smoothed.csv").set_index("participant").loc[IDS]
    D[v] = dict(C=C, L=L, est={"in-sample\ngroup": C.personal - C.group, "GP-smoothed": G.gpBenefit_pp,
                               "leave-one-out\n(selection)": S.benefit_vs_looGroup_pp, "leave-one-out\n(group BO)": L.benefit_pp})
    D[v]["C"]["loo"] = L.red_looGroup

# ---------------- Fig 23
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw={"width_ratios": [1.35, 1]})
ax = axs[0]; keys = list(D["v3fix"]["est"].keys())
for j, k in enumerate(keys):
    for o, v in [(-0.17, "v3fix"), (0.17, "v3mus")]:
        y = D[v]["est"][k].values
        ax.scatter(np.full(7, j + o) + np.linspace(-0.05, 0.05, 7), y, s=11, color=VCOL[v], alpha=0.55, zorder=3, lw=0)
        ax.errorbar(j + o, y.mean(), yerr=y.std(ddof=1), fmt="o", ms=5, color=VCOL[v], mec=INK, mew=0.5, capsize=2, lw=1, zorder=4)
        ax.text(j + o, -1.6, f"{y.mean():.1f}", ha="center", fontsize=6.3, color=VCOL[v])
p4 = D["v3fix"]["est"][keys[3]]["P4"]; ax.annotate("P4 (both runs)", (3 - 0.12, p4), xytext=(3 - 0.55, 7.6), fontsize=6.3, color=INK2, ha="right", arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
ax.axhline(9.0, color=MUTED, ls=":", lw=0.9); ax.text(-0.45, 9.25, "measured: customised vs generic, +9.0 pp (Poggensee & Collins 2021)", fontsize=6.2, color=MUTED, va="bottom")
ax.axhline(0, color=AXIS, lw=0.7)
ax.set_xticks(range(len(keys))); ax.set_xticklabels(keys); ax.set_ylim(-2.2, 10.5); ax.set_xlim(-0.5, len(keys) - 0.5)
ax.set_ylabel("personalisation benefit\n(personal − group, percentage points)"); ax.grid(axis="x", visible=False)
ax.set_title("a  Benefit of personalisation, four estimates")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=VCOL[v], label=VLAB[v]) for v in VCOL], loc="upper left", bbox_to_anchor=(0.0, 0.86))
ax = axs[1]; C = D["v3fix"]["C"]; x = np.arange(7); w = 0.2
for o, k, lab in [(-1.5 * w, "default", "default"), (-0.5 * w, "loo", "group (leave-one-out)"), (0.5 * w, "group", "group (in-sample)"), (1.5 * w, "personal", "personal")]:
    ax.bar(x + o, C[k], w, color=COL[k], label=lab)
ax.set_xticks(x); ax.set_xticklabels(IDS); ax.set_ylabel("reduction vs unpowered (%)"); ax.set_ylim(0, 35)
ax.set_title("b  Per participant (nominal muscles)"); ax.grid(axis="x", visible=False)
ax.legend(loc="upper left", ncol=2, fontsize=6.4)
fig.tight_layout(); save(fig, "fig23_personalisation_benefit")

# ---------------- Fig 24
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax = axs[0]
for k in ["default", "group", "personal"]:
    ax.scatter(D["v3fix"]["C"][k], D["v3mus"]["C"][k], s=22, color=COL[k], label=k, zorder=3)
for pid in IDS:
    ax.annotate(pid, (D["v3fix"]["C"].personal[pid], D["v3mus"]["C"].personal[pid]), xytext=(3, -2), textcoords="offset points", fontsize=6, color=MUTED)
ax.plot([0, 35], [0, 35], color=AXIS, lw=0.8, zorder=1); ax.set_xlim(0, 35); ax.set_ylim(0, 35); ax.set_aspect("equal")
ax.set_xlabel("nominal muscles (%)"); ax.set_ylabel("individualised muscles (%)"); ax.set_title("a  Reduction vs unpowered"); ax.legend(loc="upper left")
ax = axs[1]
for k, m in [("in-sample\ngroup", "o"), ("leave-one-out\n(group BO)", "s")]:
    ax.scatter(D["v3fix"]["est"][k], D["v3mus"]["est"][k], s=22, marker=m, color=INK2 if m == "o" else COL["loo"], label=k.replace("\n", " "), zorder=3)
mx = max(D["v3fix"]["est"]["leave-one-out\n(group BO)"].max(), D["v3mus"]["est"]["leave-one-out\n(group BO)"].max()) + 1
ax.plot([-1, mx], [-1, mx], color=AXIS, lw=0.8, zorder=1); ax.set_xlim(-1, mx); ax.set_ylim(-1, mx); ax.set_aspect("equal")
ax.set_xlabel("nominal muscles (pp)"); ax.set_ylabel("individualised muscles (pp)"); ax.set_title("b  Personalisation benefit")
ax.legend(loc="upper left")
fig.tight_layout(); save(fig, "fig24_nominal_vs_individualised")
for v in D:
    print(v, {k.replace(chr(10), ' '): f"{e.mean():.2f}±{e.std(ddof=1):.2f}" for k, e in D[v]["est"].items()})
