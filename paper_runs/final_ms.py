"""Final results after multi-start (stage 7): tables, statistics, Fig 28 (per run) and Fig 29 (summary).
Usage: python3 final_ms.py <repo>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
sys.path.insert(0, str(Path(__file__).parent)); from stats_ctrl import controller_report, wilcoxon_exact, paired_t
REPO = Path(sys.argv[1])
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
COL = {"default": "#eb6834", "group": "#1baf7a", "looGroup": "#8a5cc2", "personal": "#2a78d6"}
LAB = {"default": "default", "group": "group (in-sample)", "looGroup": "group (leave-one-out)", "personal": "personal"}
VCOL = {"v3fix": "#2a78d6", "v3mus": "#eb6834"}; VLAB = {"v3fix": "nominal muscles", "v3mus": "individualised muscles"}
SEQ = LinearSegmentedColormap.from_list("seq", ["#f4f8fd", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"])
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.facecolor": SURF, "figure.facecolor": SURF})
IDS = [f"P{i}" for i in range(1, 8)]
fmtp = lambda q: "p < 0.001" if q < 0.001 else f"p = {q:.3f}"
RES = {}
for v in ["v3fix", "v3mus"]:
    R = REPO / f"results_paper_{v}"; AN = R / "analysis"
    S = pd.read_csv(AN / "ms_selected.csv"); A = pd.read_csv(AN / "ms_all.csv")
    P = S.pivot(index="participant", columns="ctrl", values="red_pct").loc[IDS]
    own = pd.Series({p: P.loc[p, "opt" + p] for p in IDS})
    H = pd.DataFrame({"default": P["default"], "group": P["group"], "looGroup": P["looGroup"], "personal": own})
    M = P[[f"opt{p}" for p in IDS]].values                      # rows evaluated on, cols owner
    chi2, pf, TR, REF = controller_report(H[["default", "group", "personal"]], ref_pp=9.0)
    Wl, pl = wilcoxon_exact(H.looGroup, H.personal); tl = paired_t(H.looGroup, H.personal); tl9 = paired_t(H.looGroup, H.personal, mu=9.0)
    # cross-evaluation permutation (diagonal vs random assignment)
    rng = np.random.default_rng(2); stat = np.nanmean(np.diag(M))
    perm = np.array([np.nanmean(M[np.arange(7), rng.permutation(7)]) for _ in range(10000)])
    p_perm = (1 + (perm >= stat - 1e-12).sum()) / 10001
    offd = M.copy(); np.fill_diagonal(offd, np.nan)
    # before multi-start (stage 4 / LOO, single start)
    C0 = pd.read_csv(AN / "controllers_default_personal_group.csv").pivot(index="participant", columns="controller", values="red_pct").loc[IDS]
    L0 = pd.read_csv(AN / "loo_group_bo.csv").set_index("heldOut").loc[IDS]
    agree = (S.spreadJ <= 1e-4).mean(); igbest = (S.bestStart == 1).mean()
    RES[v] = dict(H=H, M=M, TR=TR, REF=REF, chi2=chi2, pf=pf, loo=dict(mean=tl["mean"], lo=tl["ci_lo"], hi=tl["ci_hi"], p_w=pl, p_t=tl["p_two"], t9=tl9["t"], p9=tl9["p_less"]),
                  perm=dict(own=stat, other=np.nanmean(offd), p=p_perm), before=dict(C=C0, L=L0), agree=agree, igbest=igbest,
                  nsolve=len(A), conv=A.converged.mean(), maxchg=(S.metCost_igStart - S.metCost).abs().max())
    out = H.copy(); out.to_csv(AN / "final_ms_controllers.csv")
    rows = pd.DataFrame(TR); rows["run"] = v
    rows.to_csv(AN / "final_ms_tests.csv", index=False)
    with open(AN / "final_ms_summary.txt", "w") as f:
        f.write(f"{v}: multi-start final results ({len(A)} solves, {100*A.converged.mean():.1f}% converged; starts agree (|dJ| <= 1e-4) in {100*agree:.0f}% of pairs; IG start best in {100*igbest:.0f}%)\n")
        f.write(H.round(2).to_string() + "\n\nmean:\n" + H.mean().round(2).to_string() + "\nSD:\n" + H.std().round(2).to_string() + "\n")
        f.write(f"\nFriedman chi2(2) = {chi2:.2f}, p = {pf:.5f}\n")
        for r in TR: f.write(f"{r['comparison']}: {r['mean_diff_pp']:.2f} [{r['ci_lo']:.2f}, {r['ci_hi']:.2f}] pp, dz {r['dz']:.2f}, Wilcoxon p {r['p_wilcoxon']:.4f}, Holm {r['p_holm']:.4f}; t p {r['p_t']:.5f}, Holm {r['p_t_holm']:.5f}\n")
        f.write(f"personal - group vs 9 pp: t = {REF['t']:.2f}, one-sided p = {REF['p_t_less']:.2e}\n")
        f.write(f"personal - LOO group: {tl['mean']:.2f} [{tl['ci_lo']:.2f}, {tl['ci_hi']:.2f}] pp, Wilcoxon p {pl:.4f}, t p {tl['p_two']:.5f}; vs 9 pp: t = {tl9['t']:.2f}, p = {tl9['p_less']:.2e}\n")
        f.write(f"cross-evaluation: own {stat:.2f} % vs others {np.nanmean(offd):.2f} %, permutation p = {p_perm:.4f}\n")
    print(open(AN / "final_ms_summary.txt").read())

# ---------------- Fig 28: per run, cross matrix + paired with tests
for v, D in RES.items():
    H, M = D["H"], D["M"]
    fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.6), gridspec_kw={"width_ratios": [1.0, 1.25]})
    ax = axs[0]; Mg = np.column_stack([M, H.group.values, H.looGroup.values])
    ax.imshow(Mg, cmap=SEQ, vmin=np.nanmin(Mg), vmax=np.nanmax(Mg)); ax.grid(False)
    for i in range(7):
        for j in range(9):
            val = Mg[i, j]; ax.text(j, i, "–" if np.isnan(val) else f"{val:.0f}", ha="center", va="center", fontsize=6.2, color=SURF if val > np.nanmean(Mg) + 3 else INK)
        ax.add_patch(plt.Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, ec=INK, lw=1.1))
    ax.set_xticks(range(9)); ax.set_xticklabels([f"opt{p}" for p in IDS] + ["group", "LOO\ngroup"], rotation=45, ha="right")
    ax.set_yticks(range(7)); ax.set_yticklabels(IDS); ax.set_ylabel("evaluated on"); ax.set_xlabel("controller")
    ax.set_title("a  Cross-evaluation (% reduction)", fontsize=8.5, pad=12)
    ax.text(0.0, 1.015, f"own {D['perm']['own']:.1f}% vs others {D['perm']['other']:.1f}%, perm. {fmtp(D['perm']['p'])}", transform=ax.transAxes, fontsize=6.3, color=MUTED, va="bottom")
    ax = axs[1]; K = ["default", "group", "looGroup", "personal"]; pos = {k: i for i, k in enumerate(K)}
    for p in IDS: ax.plot(range(4), H.loc[p, K], color=AXIS, lw=0.8, zorder=1)
    for k in K:
        ax.scatter(np.full(7, pos[k]), H[k], s=15, color=COL[k], zorder=3)
        ax.errorbar(pos[k] + 0.2, H[k].mean(), yerr=H[k].std(ddof=1), fmt="o", ms=4, color=INK, capsize=2, lw=0.9)
    top = np.nanmax(H.values); step = 0.085 * (top - np.nanmin(H.values) + 1)
    br = [("default", "group", next(t for t in D["TR"] if t["b"] == "group")), ("group", "personal", next(t for t in D["TR"] if t["a"] == "group")),
          ("looGroup", "personal", None), ("default", "personal", next(t for t in D["TR"] if t["a"] == "default" and t["b"] == "personal"))]
    for lev, (a, b, r) in enumerate(br):
        if r is None: md, lo, hi, pp = D["loo"]["mean"], D["loo"]["lo"], D["loo"]["hi"], D["loo"]["p_w"]
        else: md, lo, hi, pp = r["mean_diff_pp"], r["ci_lo"], r["ci_hi"], r["p_holm"]
        y = top + step * (1.0 + 2.8 * lev); x0, x1 = pos[a], pos[b]
        ax.plot([x0, x0, x1, x1], [y - step * 0.3, y, y, y - step * 0.3], color=INK2, lw=0.8)
        ax.text((x0 + x1) / 2, y + step * 0.12, f"+{md:.1f} pp [{lo:.1f}, {hi:.1f}]\n{fmtp(pp)}", ha="center", va="bottom", fontsize=5.8, color=INK2,
                linespacing=1.05, bbox=dict(boxstyle="square,pad=0.1", fc=SURF, ec="none"))
    ax.set_ylim(None, top + step * 11.7); ax.set_xticks(range(4)); ax.set_xticklabels(["default", "group\nin-sample", "group\nLOO", "personal"])
    ax.set_ylabel("reduction vs unpowered (%)"); ax.grid(axis="x", visible=False); ax.set_xlim(-0.4, 3.5)
    ax.set_title(f"b  Paired per participant ({VLAB[v]})")
    ax.text(0.0, -0.2, f"Mean difference [95% CI]. p: exact Wilcoxon signed-rank; default/group/personal Holm-corrected (Friedman χ²(2) = {D['chi2']:.1f}, {fmtp(D['pf'])}),\n"
            f"leave-one-out uncorrected. Personal − group vs 9 pp (Poggensee & Collins 2021): t(6) = {D['REF']['t']:.1f}, one-sided {fmtp(D['REF']['p_t_less'])}.\n"
            f"Multi-start: best of 3 starts by inner objective; starts agreed in {100*D['agree']:.0f}% of pairs.", transform=ax.transAxes, va="top", fontsize=5.8, color=MUTED)
    fig.tight_layout()
    for ext in ("pdf", "png"): fig.savefig(REPO / f"results_paper_{v}" / "figures" / f"fig28_final_multistart.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)

# ---------------- Fig 29: benefit before/after multi-start, both runs
fig, ax = plt.subplots(figsize=(5.2, 3.0))
est = [("in-sample group", lambda D: D["before"]["C"].personal - D["before"]["C"].group, lambda D: D["H"].personal - D["H"].group),
       ("leave-one-out group", lambda D: D["before"]["C"].personal - D["before"]["L"].red_looGroup, lambda D: D["H"].personal - D["H"].looGroup)]
for j, (name, fb, fa) in enumerate(est):
    for o, v in [(-0.2, "v3fix"), (0.2, "v3mus")]:
        for dx, f, mk in [(-0.07, fb, "o"), (0.07, fa, "s")]:
            y = f(RES[v]).values; x = j + o + dx
            ax.scatter(np.full(7, x), y, s=8, color=VCOL[v], alpha=0.45, lw=0, marker=mk)
            ax.errorbar(x, y.mean(), yerr=y.std(ddof=1), fmt=mk, ms=4.5, color=VCOL[v], mfc=SURF if f is fb else VCOL[v], mec=VCOL[v], capsize=2, lw=0.9)
ax.axhline(9.0, color=MUTED, ls=":", lw=0.9); ax.text(-0.45, 9.2, "measured customisation benefit, 9.0 pp (Poggensee & Collins 2021)", fontsize=6, color=MUTED, va="bottom")
ax.axhline(0, color=AXIS, lw=0.7); ax.set_xticks([0, 1]); ax.set_xticklabels([e[0] for e in est]); ax.set_xlim(-0.5, 1.5); ax.set_ylim(-1.5, 10.5)
ax.set_ylabel("personalisation benefit (pp)"); ax.grid(axis="x", visible=False); ax.set_title("Benefit of personalisation before and after multi-start")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=VCOL[v], label=VLAB[v]) for v in VCOL] +
          [Line2D([], [], marker="o", ls="", mfc=SURF, mec=INK2, label="single start"), Line2D([], [], marker="s", ls="", color=INK2, label="multi-start")],
          loc="upper right", bbox_to_anchor=(1.0, 0.9), ncol=2, fontsize=6.3)
fig.tight_layout()
for ext in ("pdf", "png"): fig.savefig(REPO / "results_paper_v3fix" / "figures" / f"fig29_benefit_multistart.{ext}", dpi=220, bbox_inches="tight")
print("figures done")
