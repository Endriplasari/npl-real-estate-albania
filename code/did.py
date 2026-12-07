"""Cross-country difference-in-differences: did the COVID-19 shock raise NPL ratios more where the economy was more
exposed to it? The quarter fixed effects absorb the effect of the pandemic common to all economies, so the design
identifies the differential effect of exposure through tourism dependence, not the overall effect of COVID-19.

Design (continuous treatment intensity, Card 1992). Every country is hit by the pandemic in 2020Q2, but not equally.
The intensity is the share of international tourism receipts in exports of goods and services in 2019, fixed before
the shock (World Bank, ST.INT.RCPT.XP.ZS). The outcome is the logarithm of the system NPL ratio of deposit takers
(IMF Financial Soundness Indicators, quarterly core indicator), so that the coefficient is a proportional effect and
countries whose ratios fell from very different levels are compared on the same scale.

    ln npl_it = a_i + g_t + b * (intensity_i/10 x post_t) + e_it                  (static)
    ln npl_it = a_i + g_t + sum_k b_k * (intensity_i/10 x 1[t = k]) + e_it        (event study, k != 2019Q4)

Main sample: the economies of Central, Eastern and South-Eastern Europe named in the paper with both series
(Serbia has no quarterly FSI series and Kosovo no tourism series). Main window: 2015Q1-2021Q4, so that the
post-period is the pandemic and its support measures; the event study runs to 2024Q4.

Series breaks: a quarter-on-quarter rise of more than 50% and more than one percentage point, dated before the shock,
is treated as a potential measurement or reporting break (no official documentation was found) and absorbed by a
country-specific step dummy (Slovenia 2018Q1, Hungary 2020Q1 in the main sample). Series with three or more such
jumps are seasonal, not broken, and are dropped.

Inference: standard errors clustered by country (CRV1); with a dozen clusters these over-reject, so the p-values
used in the paper come from the restricted wild cluster bootstrap with Webb six-point weights (Cameron, Gelbach &
Miller, 2008; Webb, 2023), 9,999 replications. Checks: differential pre-shock trend, placebo shock in 2018Q2,
leave-one-country-out, binary treatment, levels with and without country trends, extended window, European and
global samples.

usage: python code/did.py      (reads data/raw/did/, writes output/did.json and output/did_event_study.png)
"""
import json, pathlib
import numpy as np
import pandas as pd
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW, OUT = ROOT / "data" / "raw" / "did", ROOT / "output"
SEED, B = 20261202, 9999
WEBB = np.array([-np.sqrt(1.5), -1.0, -np.sqrt(0.5), np.sqrt(0.5), 1.0, np.sqrt(1.5)])
SHOCK, REF = pd.Period("2020Q2", "Q"), pd.Period("2019Q4", "Q")
CESEE = ["ALB", "BIH", "MNE", "MKD", "BGR", "HRV", "ROU", "HUN", "POL", "CZE", "SVK", "SVN"]
REQUESTED = CESEE + ["SRB", "XKX"]
SCALE = 10.0                                      # effects per 10 percentage points of tourism exposure


# ----------------------------------------------------------------------------- data
def load(start="2015Q1", end="2024Q4"):
    f = pd.read_csv(RAW / "imf_fsi_npl_to_gross_loans_quarterly.csv", dtype=str, encoding="utf-8-sig")
    f["iso3"] = f["SERIES_CODE"].str.split(".").str[0].replace({"KOS": "XKX", "WBG": "PSE"})   # IMF -> World Bank codes
    qc = [c for c in f.columns if len(c) == 7 and c[4:6] == "-Q"]
    X = f.set_index("iso3")[qc].apply(pd.to_numeric, errors="coerce")
    p = X.stack().rename("npl").reset_index().rename(columns={"level_1": "quarter"})
    p["q"] = pd.PeriodIndex(p["quarter"].str.replace("-", ""), freq="Q")
    p = p[(p["q"] >= pd.Period(start, "Q")) & (p["q"] <= pd.Period(end, "Q")) & (p["npl"] > 0)]
    t = pd.read_csv(RAW / "API_ST.INT.RCPT.XP.ZS.csv", skiprows=4).set_index("Country Code")
    meta = pd.read_csv(RAW / "Metadata_Country_API_ST.INT.RCPT.XP.ZS.csv").set_index("Country Code")
    p["intensity"] = p["iso3"].map(t["2019"])
    p["region"] = p["iso3"].map(meta["Region"])
    p = p.dropna(subset=["intensity"]).rename(columns={"iso3": "country"})
    p["lnpl"] = np.log(p["npl"])
    p["t"] = p["q"].apply(lambda x: x.ordinal - REF.ordinal).astype(float)
    return p.sort_values(["country", "q"]).reset_index(drop=True), t, set(f["iso3"])


def breaks(s):
    """Jumps in each series: q/q rise > 50% and > 1 pp. Returns {country: [quarters]}."""
    out = {}
    for c, g in s.groupby("country"):
        g = g.sort_values("q")
        jump = (g["npl"].pct_change() > 0.5) & (g["npl"].diff() > 1.0)
        out[c] = [str(q) for q in g.loc[jump, "q"]]
    return out


def sample(p, countries=None, region=None, start="2015Q1", end="2021Q4", min_cov=0.85):
    s = p[(p["q"] >= pd.Period(start, "Q")) & (p["q"] <= pd.Period(end, "Q"))].copy()
    if countries is not None: s = s[s["country"].isin(countries)]
    if region is not None: s = s[s["region"] == region]
    nq = pd.Period(end, "Q").ordinal - pd.Period(start, "Q").ordinal + 1
    cov = s.groupby("country")["npl"].count()
    s = s[s["country"].isin(cov[cov >= min_cov * nq].index)]
    br = breaks(s)
    drop = sorted(c for c, b in br.items() if len(b) >= 3)
    s = s[~s["country"].isin(drop)].copy()
    steps, used = [], {}
    for c, qs in br.items():
        for q in qs:
            if c in drop or pd.Period(q, "Q") >= SHOCK: continue
            n = f"brk_{c}_{q}"; s[n] = ((s["country"] == c) & (s["q"] >= pd.Period(q, "Q"))).astype(float)
            steps.append(n); used.setdefault(c, []).append(q)
    s.attrs = dict(steps=steps, dropped_seasonal=drop, breaks=used)
    return s


def copy_with(s, d):
    d.attrs = {k: (list(v) if isinstance(v, list) else dict(v) if isinstance(v, dict) else v) for k, v in s.attrs.items()}
    return d


# ----------------------------------------------------------------------------- estimation
def design(d, terms):
    C = pd.get_dummies(d["country"], dtype=float)
    T = pd.get_dummies(d["q"].astype(str), drop_first=True, dtype=float)
    X = pd.concat([d[terms].astype(float), C, T], axis=1)
    return X.values, list(X.columns)


def ols(y, X):
    XtX_inv = np.linalg.pinv(X.T @ X)
    b = XtX_inv @ X.T @ y
    return b, y - X @ b, XtX_inv


def crv1(X, u, XtX_inv, groups):
    G = np.unique(groups); n = X.shape[0]; k = np.linalg.matrix_rank(X)
    meat = np.zeros((X.shape[1], X.shape[1]))
    for g in G:
        s = X[groups == g].T @ u[groups == g]; meat += np.outer(s, s)
    c = len(G) / (len(G) - 1) * (n - 1) / (n - k)
    return c * XtX_inv @ meat @ XtX_inv


def fit(d, terms, y):
    X, cols = design(d, terms)
    yy = d[y].values.astype(float)
    b, u, XtX_inv = ols(yy, X)
    return dict(b=b, V=crv1(X, u, XtX_inv, d["country"].values), X=X, cols=cols, y=yy, XtX_inv=XtX_inv)


def wcr(d, terms, test, y, reps=B, seed=SEED):
    """Restricted wild cluster bootstrap p-value for H0: b_test = 0 (Webb weights). Vectorized: with X fixed,
    the bootstrap coefficient and residuals are linear in the cluster weights."""
    rng = np.random.default_rng(seed)
    f = fit(d, terms, y); X, XtX_inv = f["X"], f["XtX_inv"]
    j = f["cols"].index(test)
    t_obs = f["b"][j] / np.sqrt(f["V"][j, j])
    Xr, _ = design(d, [t for t in terms if t != test])
    br, ur, _ = ols(f["y"], Xr); yhat = Xr @ br
    g = d["country"].values; G = np.unique(g)
    n = X.shape[0]; k = np.linalg.matrix_rank(X)
    P = XtX_inv @ X.T; M = np.eye(n) - X @ P
    A0 = M @ yhat
    A = np.column_stack([M[:, g == c] @ ur[g == c] for c in G])
    bj0 = P[j] @ yhat; bjg = np.array([P[j, g == c] @ ur[g == c] for c in G])
    W = rng.choice(WEBB, size=(len(G), reps))
    bstar = bj0 + bjg @ W
    U = A0[:, None] + A @ W
    cc = len(G) / (len(G) - 1) * (n - 1) / (n - k)
    S = np.stack([P[j, g == c] @ U[g == c] for c in G])
    tstar = bstar / np.sqrt(cc * (S ** 2).sum(axis=0))
    return float(np.mean(np.abs(tstar) >= abs(t_obs))), float(t_obs)


def static(s, y="lnpl", shock=SHOCK, label="intensity", extra=(), reps=B):
    d = s.copy()
    d["treat"] = d[label] / SCALE * (d["q"] >= shock).astype(float)
    terms = ["treat"] + list(s.attrs.get("steps", [])) + list(extra)
    f = fit(d, terms, y)
    j = f["cols"].index("treat"); G = d["country"].nunique()
    b, se = float(f["b"][j]), float(np.sqrt(f["V"][j, j]))
    p_wcr, t = wcr(d, terms, "treat", y, reps=reps)
    tc = stats.t.ppf(0.975, G - 1)
    return dict(b=b, se=se, t=t, p_cluster=float(2 * stats.t.sf(abs(t), G - 1)), p_wcr=p_wcr,
                ci95=(b - tc * se, b + tc * se), n=int(len(d)), countries=int(G),
                window=(str(d["q"].min()), str(d["q"].max())), shock=str(shock), outcome=y,
                breaks=s.attrs.get("breaks", {}))


def trends(s):
    """Country-specific linear trends (one omitted: collinear with the quarter effects)."""
    d = s.copy(); names = []
    for c in sorted(d["country"].unique())[1:]:
        n = f"tr_{c}"; d[n] = (d["country"] == c) * d["t"]; names.append(n)
    return copy_with(s, d), names


def event_study(s, y="lnpl", lo="2016Q1", hi="2024Q4"):
    d = s.copy()
    k = d["q"].clip(lower=pd.Period(lo, "Q"), upper=pd.Period(hi, "Q")).astype(str)
    terms = []
    for per in sorted(k.unique()):
        if per == str(REF): continue
        c = f"ev_{per}"; d[c] = (k == per).astype(float) * d["intensity"] / SCALE; terms.append(c)
    f = fit(d, terms + list(s.attrs.get("steps", [])), y)
    rows = [dict(quarter=c[3:], b=float(f["b"][f["cols"].index(c)]),
                 se=float(np.sqrt(f["V"][f["cols"].index(c), f["cols"].index(c)]))) for c in terms]
    G = d["country"].nunique()
    def joint(sel):
        idx = [f["cols"].index(c) for c in sel]
        bb, VV = f["b"][idx], f["V"][np.ix_(idx, idx)]
        F = float(bb @ np.linalg.pinv(VV) @ bb) / len(idx)
        return dict(F=F, df=(len(idx), G - 1), p=float(stats.f.sf(F, len(idx), G - 1)))
    pand = [c for c in terms if SHOCK <= pd.Period(c[3:], "Q") <= pd.Period("2021Q4", "Q")]
    return dict(rows=rows, ref=str(REF), binned=(lo, hi), pandemic=joint(pand),
                countries=int(G), n=int(len(d)), window=(str(d["q"].min()), str(d["q"].max())),
                note="endpoint quarters bin all earlier/later quarters; the joint Wald test is referred to F(q, G-1). "
                     "A joint test of all pre-shock coefficients is infeasible with fewer clusters than coefficients; "
                     "pre-trends are tested by the differential linear trend in 'pretrend_slope'.")


def pretrend_slope(s, y="lnpl"):
    """Differential linear trend before the shock: ln npl on FE + (intensity/10 x t), pre-shock quarters only.
    Reported per year."""
    d = copy_with(s, s[s["q"] < SHOCK].copy())
    d["slope"] = d["intensity"] / SCALE * d["t"]
    terms = ["slope"] + list(d.attrs.get("steps", []))
    terms = [x for x in terms if d[x].std() > 0]
    f = fit(d, terms, y); j = f["cols"].index("slope")
    p_wcr, t = wcr(d, terms, "slope", y)
    return dict(b_per_year=4 * float(f["b"][j]), se_per_year=4 * float(np.sqrt(f["V"][j, j])), t=t, p_wcr=p_wcr,
                window=(str(d["q"].min()), str(d["q"].max())), countries=int(d["country"].nunique()), n=int(len(d)))


def run():
    p, t, fsi = load()
    R = dict(source=dict(npl="IMF Financial Soundness Indicators, IMF.STA:FSIC 13.0.1, core indicator "
                             "'Nonperforming loans to total gross loans', deposit takers, quarterly",
                         intensity="World Bank WDI ST.INT.RCPT.XP.ZS, 2019", scale_pp=SCALE))
    R["requested_not_available"] = {c: ("no quarterly FSI series" if c not in fsi
                                        else "no 2019 tourism share")
                                    for c in REQUESTED if c not in set(p["country"])}
    main = sample(p, CESEE)
    R["main"] = dict(countries=sorted(main["country"].unique()), breaks=main.attrs["breaks"],
                     intensity=main.groupby("country")["intensity"].first().round(1).to_dict(),
                     npl_2019Q4=main[main["q"] == REF].set_index("country")["npl"].round(2).to_dict(),
                     npl_2021Q4=main[main["q"] == pd.Period("2021Q4", "Q")].set_index("country")["npl"].round(2).to_dict())
    R["static"] = static(main)
    alb = R["main"]["intensity"]["ALB"] / SCALE
    R["albania_implied"] = dict(intensity=R["main"]["intensity"]["ALB"],
                                pct=100 * (np.exp(R["static"]["b"] * alb) - 1),
                                ci95_pct=[100 * (np.exp(x * alb) - 1) for x in R["static"]["ci95"]])
    full = sample(p, CESEE, end="2024Q4")
    R["event_study"] = event_study(full)
    R["pretrend_slope"] = pretrend_slope(main)
    R["pretrend_slope_levels"] = pretrend_slope(main, y="npl")
    rob = {}
    rob["extended_window_2024Q4"] = static(full)
    rob["levels"] = static(main, y="npl")
    m_tr, tr = trends(main); rob["levels_country_trends"] = static(m_tr, y="npl", extra=tr)
    rob["log_country_trends"] = static(m_tr, extra=tr)
    nb = copy_with(main, main[~main["country"].isin(["HUN", "SVN"])].copy()); nb.attrs.update(steps=[], breaks={})
    rob["excluding_HUN_SVN"] = static(nb)
    pre = sample(p, CESEE, end="2020Q1"); rob["placebo_2018Q2"] = static(pre, shock=pd.Period("2018Q2", "Q"))
    med = main.groupby("country")["intensity"].first().median()
    bi = copy_with(main, main.copy()); bi["binary"] = (bi["intensity"] > med).astype(float) * SCALE
    rob["binary_above_median"] = static(bi, label="binary")
    rob["europe_central_asia"] = static(sample(p, region="Europe & Central Asia"))
    gl = sample(p); rob["global"] = static(gl); rob["global"]["dropped_seasonal"] = gl.attrs["dropped_seasonal"]
    R["robustness"] = rob
    R["leave_one_out"] = {}
    for c in R["main"]["countries"]:
        s = copy_with(main, main[main["country"] != c].copy())
        s.attrs["steps"] = [x for x in main.attrs["steps"] if f"_{c}_" not in x]
        r = static(s); R["leave_one_out"][c] = dict(b=r["b"], p_wcr=r["p_wcr"])
    return R


def figure(R, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = R["event_study"]["rows"] + [dict(quarter=R["event_study"]["ref"], b=0.0, se=0.0)]
    rows.sort(key=lambda r: pd.Period(r["quarter"], "Q").ordinal)
    x = np.arange(len(rows)); b = np.array([r["b"] for r in rows]); se = np.array([r["se"] for r in rows])
    lab = [r["quarter"] for r in rows]
    fig, ax = plt.subplots(figsize=(5.6, 2.6), dpi=300)
    ax.axhline(0, color="0.35", lw=0.7)
    ax.axvline(lab.index(str(SHOCK)) - 0.5, color="0.35", lw=0.7, ls="--")
    ax.fill_between(x, b - 1.96 * se, b + 1.96 * se, color="0.82", lw=0)
    ax.plot(x, b, color="0.1", lw=1.1, marker="o", ms=2.2)
    ticks = [i for i, l in enumerate(lab) if l.endswith("Q1")]
    ax.set_xticks(ticks); ax.set_xticklabels([lab[i][:4] for i in ticks], fontsize=8)
    ax.set_ylabel("Effect on log NPL ratio\nper 10 pp of tourism exposure", fontsize=8)
    ax.tick_params(axis="y", labelsize=8)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


if __name__ == "__main__":
    R = run()
    OUT.mkdir(exist_ok=True)
    json.dump(R, open(OUT / "did.json", "w"), indent=1, default=float)
    figure(R, OUT / "did_event_study.png")
    s = R["static"]
    print(f"main: b = {s['b']:.4f} (se {s['se']:.4f}), cluster p = {s['p_cluster']:.3f}, WCR p = {s['p_wcr']:.3f}, "
          f"{s['countries']} countries, {s['n']} obs, breaks {s['breaks']}")
    print("pre-trend slope (log):", R["pretrend_slope"], "\npre-trend slope (levels):", R["pretrend_slope_levels"],
          "\npandemic quarters:", R["event_study"]["pandemic"])
    for k, v in R["robustness"].items():
        print(f"  {k:28} b = {v['b']:+.4f} (se {v['se']:.4f})  WCR p = {v['p_wcr']:.3f}  G = {v['countries']}  n = {v['n']}")
    print("Albania implied:", R["albania_implied"])
    lo = R["leave_one_out"]; print("leave-one-out:", {k: round(v["b"], 4) for k, v in lo.items()})
    print("not available:", R["requested_not_available"])
    print("saved -> output/did.json, output/did_event_study.png")
