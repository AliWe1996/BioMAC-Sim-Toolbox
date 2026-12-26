"""Gait comparison animation from anim_export.m output.
Usage: python3 anim_gait.py <animations/P> <P-id> <red_default> <red_group> <red_personal>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, FFMpegWriter, PillowWriter

D = Path(sys.argv[1]); PID = sys.argv[2]; RED = dict(default=float(sys.argv[3]), group=float(sys.argv[4]), personal=float(sys.argv[5]))
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
COL = {"unpowered": "#8a8984", "default": "#eb6834", "group": "#1baf7a", "personal": "#2a78d6"}
LAB = {"unpowered": "unpowered", "default": "default", "group": "group-optimised", "personal": "personally optimised"}
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlesize": 9.5})
S = pd.read_csv(D / "stick.csv"); F = pd.read_csv(D / "signals.csv")
T = pd.read_csv(D.parent.parent / "figdata" / "sim_trajectories.csv")
T = T[T.participant == PID][["condition", "gc_pct", "bioMoment_Nmkg"]]
F["gc_key"] = F.gc_pct.round(3); T["gc_key"] = T.gc_pct.round(3)
F = F.merge(T[["condition", "gc_key", "bioMoment_Nmkg"]], on=["condition", "gc_key"], how="left")
F["totMoment_Nmkg"] = F.bioMoment_Nmkg + F.exo_Nmkg
for c in ["unpowered", "default", "group", "personal"]:
    st = pd.read_csv(D / f"{PID}_{c}_kinetics_activation.sto", sep=r"\s+", skiprows=5)
    for mcol, key in [("Soleus_r", "soleus"), ("Gastroc_r", "gastroc")]:
        F.loc[F.condition == c, key] = st[mcol].values[:int((F.condition == c).sum())]
assert F.bioMoment_Nmkg.notna().all()
CONDS = ["unpowered", "default", "group", "personal"]
NF = int(F.frame.max()); cyc = F.cycle_s.iloc[0]
pts = {c: {s: S[(S.condition == c) & (S.side == s)].sort_values(["frame", "point"]) for s in "RL"} for c in CONDS}
def xy(c, s, f):
    d = pts[c][s]; d = d[d.frame == f]; return d.x.values, d.y.values

fig = plt.figure(figsize=(12, 8.6), facecolor=SURF)
gs = fig.add_gridspec(3, 4, height_ratios=[1.7, 1, 1], hspace=0.42, wspace=0.34, left=0.05, right=0.98, top=0.87, bottom=0.1)
fig.text(0.05, 0.965, f"{PID}: predicted gait with the ankle exoskeleton (1 Nm/kg peak torque)", fontsize=12, weight="bold")
fig.text(0.05, 0.92, f"Simulated full gait cycle, pelvis translation removed, slowed {30/ (NF/cyc):.1f}× ... right leg in colour", fontsize=8.5, color=MUTED)
art = {}
STICK = ["unpowered", "default", "personal"]
for k, c in enumerate(STICK):
    ax = fig.add_subplot(gs[0, k]); ax.set_aspect("equal"); ax.set_xlim(-0.7, 0.7); ax.set_ylim(-0.05, 1.5)
    ax.axis("off"); ax.axhline(0, color=AXIS, lw=1)
    t = LAB[c] + ("" if c == "unpowered" else f"\n−{RED[c]:.1f}% metabolic cost")
    ax.set_title(t, color=COL[c], fontsize=9.5, loc="center")
    lL, = ax.plot([], [], color=AXIS, lw=3, solid_capstyle="round")
    tr, = ax.plot([], [], color=INK2, lw=4, solid_capstyle="round")
    hd, = ax.plot([], [], "o", color=INK2, ms=9)
    lR, = ax.plot([], [], color=COL[c], lw=3.2, solid_capstyle="round")
    ex, = ax.plot([], [], "o", color=COL[c], ms=4, alpha=0.9)
    art[c] = (lL, tr, hd, lR, ex)
axO = fig.add_subplot(gs[0, 3]); axO.set_aspect("equal"); axO.set_xlim(-0.45, 0.6); axO.set_ylim(-0.05, 0.85); axO.axis("off")
axO.axhline(0, color=AXIS, lw=1); axO.set_title("right leg overlaid\n(zoomed)", fontsize=9.5, loc="center", color=INK2)
ovl = {c: axO.plot([], [], color=COL[c], lw=2.6 if c == "personal" else 2.0, alpha=0.9, solid_capstyle="round")[0] for c in STICK}
axs = [fig.add_subplot(gs[1, k]) for k in range(4)] + [fig.add_subplot(gs[2, k]) for k in range(2)]
specs = [("ankle_deg", "deg (+ dorsiflexion)", "Ankle angle"),
         ("exo_Nmkg", "Nm/kg", "Exoskeleton torque"),
         ("bioMoment_Nmkg", "Nm/kg (+ plantarflexion)", "Biological ankle moment"),
         ("totMoment_Nmkg", "Nm/kg (+ plantarflexion)", "Total moment (bio + exo)"),
         ("soleus", "activation (0–1)", "Soleus activation"),
         ("gastroc", "activation (0–1)", "Gastrocnemius activation")]
for ax, (var, yl, ttl) in zip(axs, specs):
    for c in CONDS:
        if var == "exo_Nmkg" and c == "unpowered": continue
        d = F[F.condition == c]; ax.plot(d.gc_pct, d[var], color=COL[c], lw=1.8 if c == "personal" else 1.2, label=LAB[c])
    ax.set_xlim(0, 100); ax.set_xlabel("gait cycle (%)"); ax.set_ylabel(yl, fontsize=8); ax.set_title(ttl, fontsize=9)
    ax.grid(True, color=GRID, lw=0.6); ax.axhline(0, color=AXIS, lw=0.7); ax.tick_params(labelsize=7.5)
lo = min(F.bioMoment_Nmkg.min(), F.totMoment_Nmkg.min()) - 0.1; hi = max(F.bioMoment_Nmkg.max(), F.totMoment_Nmkg.max()) + 0.1
axs[2].set_ylim(lo, hi); axs[3].set_ylim(lo, hi)
amax = max(F.soleus.max(), F.gastroc.max()) * 1.08; axs[4].set_ylim(0, amax); axs[5].set_ylim(0, amax)
axN = fig.add_subplot(gs[2, 2:]); axN.axis("off")
def integ(c, k): return F[F.condition == c][k].mean()
rows = [f"{'':22s}{'soleus':>9s}{'gastroc':>10s}"] + [f"{LAB[c]:22s}{F[F.condition == c].soleus.max():9.2f}{F[F.condition == c].gastroc.max():10.2f}" for c in CONDS]
axN.text(0.04, 0.95, "Peak activation (right leg)", fontsize=9, weight="bold", va="top")
axN.text(0.04, 0.78, "\n".join(rows), fontsize=8.5, family="DejaVu Sans Mono", va="top", color=INK2)
h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, frameon=False, fontsize=8.5, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.0))
curs = [ax.axvline(0, color=INK, lw=1) for ax in axs]
dots = {c: [ax.plot([], [], "o", color=COL[c], ms=5)[0] for ax in axs] for c in CONDS}
VARS = [v for v, _, _ in specs]

def upd(i):
    f = i % NF + 1
    for c in STICK:
        rx, ry = xy(c, "R", f); ovl[c].set_data(rx[1:], ry[1:])
    for c in CONDS:
        d = F[(F.condition == c) & (F.frame == f)].iloc[0]
        for dt, v in zip(dots[c], VARS): dt.set_data([d.gc_pct], [d[v]])
        dots[c][1].set_visible(c != "unpowered")
        if c not in STICK: continue
        lL, tr, hd, lR, ex = art[c]
        rx, ry = xy(c, "R", f); lx, ly = xy(c, "L", f)
        lL.set_data(lx, ly); lR.set_data(rx[1:], ry[1:])
        hip = np.array([rx[1], ry[1]]); top = np.array([rx[0], ry[0]]); v = top - hip
        sh = hip + v / np.linalg.norm(v) * 0.5; tr.set_data([hip[0], sh[0]], [hip[1], sh[1]])
        h = hip + v / np.linalg.norm(v) * 0.62; hd.set_data([h[0]], [h[1]])
        tau = F[(F.condition == c) & (F.frame == f)].exo_Nmkg.values[0]
        ex.set_data([rx[3]], [ry[3]]); ex.set_markersize(3 + 9 * max(tau, 0)); ex.set_visible(c != "unpowered")
    g = (f - 1) / NF * 100
    for cu in curs: cu.set_xdata([g, g])
    return []

fps = 30
slow = fps / (NF / cyc)
fig.texts[1].set_text(f"Simulated full gait cycle (right leg in colour, left leg grey), pelvis translation removed; curves = right leg; slow motion {1/slow:.1f}×.\n"
                      f"Circle at the ankle grows with exo torque. Group-optimised (−{RED['group']:.1f}%) shown in the curves.")
an = FuncAnimation(fig, upd, frames=2 * NF, interval=1000 / fps)
an.save(D / f"{PID}_gait_comparison.mp4", writer=FFMpegWriter(fps=fps, bitrate=2400), dpi=110)
an.save(D / f"{PID}_gait_comparison.gif", writer=PillowWriter(fps=20), dpi=70)
upd(int(0.45 * NF)); fig.savefig(D / f"{PID}_gait_comparison_still.png", dpi=150)
print("done")
