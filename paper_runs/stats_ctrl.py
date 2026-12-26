"""Exact non-parametric tests for paired controller comparisons (numpy only).
friedman(*cols): Friedman chi2 (ties: average ranks, tie-corrected), p for df = k-1 (chi2 survival).
wilcoxon_exact(x, y): two-sided exact Wilcoxon signed-rank p (full enumeration, n <= 20; zeros dropped,
                       average ranks for ties).
holm(p): Holm-Bonferroni adjusted p-values."""
import itertools, math
import numpy as np

def _rank(a):
    a = np.asarray(a, float); o = np.argsort(a); r = np.empty(len(a)); r[o] = np.arange(1, len(a) + 1)
    for v in np.unique(a):
        m = a == v
        if m.sum() > 1: r[m] = r[m].mean()
    return r

def wilcoxon_exact(x, y):
    d = np.asarray(y, float) - np.asarray(x, float); d = d[d != 0]; n = len(d)
    r = _rank(np.abs(d)); wplus = r[d > 0].sum()
    tot = r.sum(); obs = abs(wplus - tot / 2)
    cnt = sum(1 for s in itertools.product([0, 1], repeat=n) if abs(np.dot(s, r) - tot / 2) >= obs - 1e-9)
    return wplus, cnt / 2 ** n

def _chi2_sf(x, df):
    if df == 2: return math.exp(-x / 2)
    # regularised upper incomplete gamma via series (df small)
    a, z = df / 2, x / 2; s = term = 1 / a; k = 0
    while term > 1e-15: k += 1; term *= z / (a + k); s += term
    return 1 - math.exp(-z + a * math.log(z) - math.lgamma(a)) * s

def friedman(*cols):
    X = np.column_stack(cols); n, k = X.shape
    R = np.vstack([_rank(row) for row in X]); Rj = R.sum(0)
    chi2 = 12 / (n * k * (k + 1)) * (Rj ** 2).sum() - 3 * n * (k + 1)
    ties = sum(((np.unique(row, return_counts=True)[1] ** 3) - np.unique(row, return_counts=True)[1]).sum() for row in X)
    chi2 /= 1 - ties / (n * (k ** 3 - k))
    return chi2, _chi2_sf(chi2, k - 1)

def holm(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); adj = np.empty(m); run = 0.0
    for r, i in enumerate(o): run = max(run, min(1.0, (m - r) * p[i])); adj[i] = run
    return adj

def controller_tests(C):
    """C: DataFrame with columns default, group, personal (one row per participant)."""
    chi2, pf = friedman(C["default"], C["group"], C["personal"])
    pairs = [("default", "group"), ("default", "personal"), ("group", "personal")]
    rows = []
    for a, b in pairs:
        W, p = wilcoxon_exact(C[a], C[b]); d = C[b] - C[a]
        rows.append(dict(comparison=f"{b} vs {a}", a=a, b=b, mean_diff_pp=d.mean(), sd_diff_pp=d.std(ddof=1),
                         n_positive=int((d > 0).sum()), n=len(d), W_plus=W, p_wilcoxon=p))
    padj = holm([r["p_wilcoxon"] for r in rows])
    for r, q in zip(rows, padj): r["p_holm"] = q
    return chi2, pf, rows

# ---------------- parametric helpers (Student t), numpy/math only
def _betacf(a, b, x, itmax=300, eps=3e-14):
    qab, qap, qam = a + b, a + 1, a - 1; c, d = 1.0, 1 - qab * x / qap
    d = 1 / (d if abs(d) > 1e-300 else 1e-300); h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m; aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d; d = 1 / (d if abs(d) > 1e-300 else 1e-300); c = 1 + aa / c if abs(c) > 1e-300 else 1e300; h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d; d = 1 / (d if abs(d) > 1e-300 else 1e-300); c = 1 + aa / c if abs(c) > 1e-300 else 1e300; de = d * c; h *= de
        if abs(de - 1) < eps: break
    return h

def betainc(a, b, x):
    if x <= 0: return 0.0
    if x >= 1: return 1.0
    lb = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    if x < (a + 1) / (a + b + 2): return math.exp(lb) * _betacf(a, b, x) / a
    return 1 - math.exp(lb) * _betacf(b, a, 1 - x) / b

def t_sf(t, df):
    """P(T > t)."""
    x = df / (df + t * t); p = 0.5 * betainc(df / 2, 0.5, x)
    return p if t >= 0 else 1 - p

def t_ppf(q, df):
    lo, hi = -50.0, 50.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if 1 - t_sf(mid, df) < q: lo = mid
        else: hi = mid
    return (lo + hi) / 2

def paired_t(x, y, mu=0.0):
    """Mean of y - x, 95% CI, Cohen's dz, two-sided p vs mu, and one-sided p for mean < mu."""
    d = np.asarray(y, float) - np.asarray(x, float); n = len(d); m, s = d.mean(), d.std(ddof=1); se = s / math.sqrt(n)
    tc = t_ppf(0.975, n - 1); t = (m - mu) / se
    return dict(mean=m, ci_lo=m - tc * se, ci_hi=m + tc * se, dz=m / s, t=t, p_two=2 * t_sf(abs(t), n - 1), p_less=1 - t_sf(t, n - 1))

def controller_report(C, ref_pp=9.0):
    """Estimation-first report: per pair mean, 95% CI, dz; exact Wilcoxon + Holm (primary);
    paired t + Holm (sensitivity); personal vs group additionally tested against ref_pp."""
    chi2, pf, rows = controller_tests(C)
    pt = [paired_t(C[r["a"]], C[r["b"]]) for r in rows]
    adj = holm([q["p_two"] for q in pt])
    for r, q, a in zip(rows, pt, adj):
        r.update(ci_lo=q["ci_lo"], ci_hi=q["ci_hi"], dz=q["dz"], p_t=q["p_two"], p_t_holm=a)
    pg = next(r for r in rows if r["a"] == "group" and r["b"] == "personal")
    q = paired_t(C["group"], C["personal"], mu=ref_pp)
    d = C["personal"] - C["group"] - ref_pp
    _, pw = wilcoxon_exact(np.zeros(len(d)), d)
    ref = dict(ref_pp=ref_pp, t=q["t"], p_t_less=q["p_less"], p_wilcoxon_two=pw)
    return chi2, pf, rows, ref
