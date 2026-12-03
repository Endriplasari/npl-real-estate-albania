"""
Checks requested in the second round of review (version 2.1.0).

  A. Where the observed t-statistic on the lagged level of the dependent
     variable lies under the calibrated null of no level relationship, for
     every lag order of Table A2 and for M1, M1t, M1r and M1s. A positive and
     significant coefficient is not evidence against a level relationship in
     the PSS sense; it signals misspecification of the conditional model.
  B. The lag-order grid of Table A2 repeated for M1t (linear trend, Case V),
     M1r (regime dummy from 2022Q1) and M1s (quarterly seasonal dummies).
  C. Zivot-Andrews unit-root tests with the lag order selected by AIC from
     0 to 4. Version 2.0.0 let the routine search up to its default maximum
     (6 to 10 lags here); where the selected order left too few observations
     the test was infeasible and was reported as n/a.
  D. Size and power of the sub-sample bounds tests of Table 15, Panel C, at
     their actual sample sizes (16 and 23 observations).

The null models are those of size_power.py: an autoregression in first
differences estimated on the data (intercept, COVID dummy; with seasonal
dummies for M1s and a regime-specific drift for M1r), with Gaussian errors
and, as a check, resampled residuals. Regressors are held at their observed
values.
"""
import json
import numpy as np
import statsmodels.api as sm
from arch.unitroot import ZivotAndrews

from common import load, fit_ecm, bounds_stats, bounds_cv, jdump, OUT, REGIME_START

SEED = 20261202
NREP = 5000
NREP_POWER = 2000
rng = np.random.default_rng(SEED)
d = load()
DEP = "npl_logit"
REGS = ["hip_share", "ppb_share", "pbb", "repo_real"]
FULL = ("2016Q1", "2026Q1")
RES = {}

# ----------------------------------------------------------------------------- helpers
def ecm_stats(y, Xm, fixed, p, q, hb, trend=False):
    """F (lagged levels jointly zero), t and phi on y_{t-1} in the conditional ECM."""
    n = len(y)
    dy = np.diff(y, prepend=np.nan)
    dX = np.diff(Xm, axis=0, prepend=np.full((1, Xm.shape[1]), np.nan))
    idx = np.arange(hb, n)
    cols = [np.ones(len(idx))]
    if trend:
        cols.append(np.arange(1, n + 1, dtype=float)[idx])
    j0 = len(cols)
    cols.append(y[idx - 1])
    for j in range(Xm.shape[1]):
        cols.append(Xm[idx - 1, j])
    nlev = 1 + Xm.shape[1]
    for i in range(1, p):
        cols.append(dy[idx - i])
    for j in range(Xm.shape[1]):
        for i in range(0, q):
            cols.append(dX[idx - i, j])
    for f in range(fixed.shape[1]):
        cols.append(fixed[idx, f])
    Z = np.column_stack(cols)
    yv = dy[idx]
    ZtZi = np.linalg.inv(Z.T @ Z)
    b = ZtZi @ (Z.T @ yv)
    e = yv - Z @ b
    s2 = e @ e / (len(yv) - Z.shape[1])
    Rm = np.zeros((nlev, Z.shape[1]))
    for i in range(nlev):
        Rm[i, j0 + i] = 1.0
    rb = Rm @ b
    F = float(rb @ np.linalg.solve(Rm @ ZtZi @ Rm.T, rb) / nlev / s2)
    return F, float(b[j0] / np.sqrt(s2 * ZtZi[j0, j0])), float(b[j0])


def null_model(y, covid, extra):
    """AR(1) in first differences with intercept, COVID dummy and extra regressors."""
    dy = np.diff(y)
    Z = np.column_stack([np.ones(len(y) - 2), dy[:-1], covid[2:]] + [e[2:] for e in extra])
    f = sm.OLS(dy[1:], Z).fit()
    return f.params, float(np.sqrt(f.scale)), f.resid - f.resid.mean()


def gen_null(y0, params, covid, extra, errors):
    T = len(errors)
    y = np.empty(T); y[:2] = y0[:2]
    for t in range(2, T):
        m = params[0] + params[1] * (y[t - 1] - y[t - 2]) + params[2] * covid[t]
        for k, e in enumerate(extra):
            m += params[3 + k] * e[t]
        y[t] = y[t - 1] + m + errors[t]
    return y


SPECS = {   # label: (fixed regressors, trend, null-model extras, regime drift)
    "M1":  (("d_covid",), False, ()),
    "M1t": (("d_covid",), True, ()),
    "M1r": (("d_covid", "d_regime"), False, ("d_regime",)),
    "M1s": (("d_covid", "s1", "s2", "s3"), False, ("s1", "s2", "s3")),
}
ardl = json.load(open(str(OUT / "results.json")))["ardl"]

# ----------------------------------------------------------------------------- A and B
A = {}
for lab, (fixed, trend, ex) in SPECS.items():
    dd = d.loc[FULL[0]:FULL[1], [DEP] + REGS + list(set(fixed) | set(ex))].dropna()
    y = dd[DEP].values.astype(float); X = dd[REGS].values.astype(float)
    Fx = dd[list(fixed)].values.astype(float); cov = dd["d_covid"].values.astype(float)
    extra = [dd[e].values.astype(float) for e in ex]
    params, sig, res0 = null_model(y, cov, extra)
    case = 5 if trend else 3
    rows = []
    # the specification as estimated in the paper (its own AIC-selected lags, hold-back 2) and the 4x3 grid (hold-back 4)
    orders = [("paper", ardl[lab]["p"], ardl[lab]["q"], 2)] + [("grid", p, q, 4) for p in (1, 2, 3, 4) for q in (1, 2, 3)]
    for kind, p, q, hb in orders:
        F, t, phi = ecm_stats(y, X, Fx, p, q, hb, trend)
        # cross-check against the estimation code
        res, _, _ = fit_ecm(dd, DEP, REGS, p, q, trend="ct" if trend else "c", fixed=fixed, hold_back=hb)
        F2, t2, phi2, _, _ = bounds_stats(res, DEP, REGS)
        assert abs(F - F2) < 1e-8 and abs(t - t2) < 1e-8
        tn = np.empty(NREP); tr = np.empty(NREP // 2)
        for r in range(NREP):
            tn[r] = ecm_stats(gen_null(y, params, cov, extra, rng.standard_normal(len(y)) * sig), X, Fx, p, q, hb, trend)[1]
        for r in range(NREP // 2):
            tr[r] = ecm_stats(gen_null(y, params, cov, extra, rng.choice(res0, size=len(y))), X, Fx, p, q, hb, trend)[1]
        cv = bounds_cv(int(res.nobs), len(REGS), case, nsim=40000, seed=42)
        row = dict(kind=kind, p=p, q=q, hold_back=hb, nobs=int(res.nobs), aic=float(res.aic), bic=float(res.bic),
                   F=F, t=t, phi=phi, cvF5=cv["F"]["5"], cvt5=cv["t"]["5"],
                   null_q=dict(zip(("1", "2.5", "50", "97.5", "99"), np.percentile(tn, [1, 2.5, 50, 97.5, 99]).tolist())),
                   p_right=float((tn >= t).mean()), p_left=float((tn <= t).mean()),
                   p_right_resampled=float((tr >= t).mean()), p_left_resampled=float((tr <= t).mean()),
                   level_relationship=bool(F > cv["F"]["5"][1] and t < cv["t"]["5"][1] and phi < 0))
        rows.append(row)
        print(f"{lab:4} {kind:5} ({p},{q}) nobs={row['nobs']} F={F:5.2f} [U5 {cv['F']['5'][1]:.2f}] "
              f"t={t:6.2f} phi={phi:6.3f} null t 2.5/50/97.5%: {row['null_q']['2.5']:.2f}/{row['null_q']['50']:.2f}/"
              f"{row['null_q']['97.5']:.2f}  P(t>=obs)={row['p_right']:.4f} P(t<=obs)={row['p_left']:.3f} "
              f"[t bounds 5%: {cv['t']['5'][0]:.2f}/{cv['t']['5'][1]:.2f}]")
    g = [r for r in rows if r["kind"] == "grid"]
    A[lab] = dict(fixed=list(fixed), trend=trend, case=case, null_params=params.tolist(), null_sigma=sig,
                  rows=rows,
                  aic_choice=(min(g, key=lambda r: r["aic"])["p"], min(g, key=lambda r: r["aic"])["q"]),
                  bic_choice=(min(g, key=lambda r: r["bic"])["p"], min(g, key=lambda r: r["bic"])["q"]),
                  any_level_relationship=any(r["level_relationship"] for r in rows),
                  n_phi_positive=sum(r["phi"] > 0 for r in g), n_grid=len(g))
    print(f"     AIC {A[lab]['aic_choice']} BIC {A[lab]['bic_choice']} positive phi in {A[lab]['n_phi_positive']}/12;"
          f" level relationship anywhere: {A[lab]['any_level_relationship']}")
RES["ecm_sign_null"] = A

# ----------------------------------------------------------------------------- C. Zivot-Andrews
VARS = ["npl_logit", "ln_stok", "hip_share", "ppb_share", "eksp_ndertim", "ln_hpi", "ln_hpi_tr",
        "pbb", "repo_real", "rritje_kredi", "dln_kredi", "re_fx_share", "ln_eur", "papunesia", "ln_re", "ln_other", "car"]
ZA = {}
for v in VARS:
    s = d[v].dropna()
    for ml in (4, 3, 2, 1, 0):                    # largest feasible maximum lag, at most 4
        try:
            z = ZivotAndrews(s, trend="c", max_lags=ml)
            ZA[v] = dict(n=len(s), stat=float(z.stat), pvalue=float(z.pvalue), lags=int(z.lags), max_lags=ml)
            break
        except Exception:
            continue
    print(f"ZA {v:13} n={len(s):2} stat={ZA[v]['stat']:6.2f} p={ZA[v]['pvalue']:.3f} lags={ZA[v]['lags']} (max {ZA[v]['max_lags']})")
RES["zivot_andrews_maxlag4"] = ZA

# ----------------------------------------------------------------------------- D. sub-sample power
SUBP = {}
reg = json.load(open(str(OUT / "regimes.json")))["subsample_bounds"]
full_m1 = fit_ecm(d.loc[FULL[0]:FULL[1], [DEP] + REGS + ["d_covid"]].dropna(), DEP, REGS,
                  ardl["M1"]["p"], ardl["M1"]["q"], trend="c", fixed=("d_covid",), hold_back=2)[0]
SIGMA = float(np.sqrt(full_m1.scale))
PHIS = (-0.10, -0.20, -0.30, -0.50, -0.75)
BETAS = (0.05, 0.10, 0.20)
for lab, a, b, fixed in (("write-off regime", "2016Q1", "2021Q4", ("d_covid",)),
                         ("credit-expansion regime", REGIME_START, "2026Q1", ())):
    dd = d.loc[a:b, [DEP, "eksp_total", "pbb"] + list(fixed)].dropna()
    y = dd[DEP].values.astype(float); X = dd[["eksp_total", "pbb"]].values.astype(float)
    Fx = dd[list(fixed)].values.astype(float) if fixed else np.zeros((len(y), 0))
    F_obs, t_obs, _ = ecm_stats(y, X, Fx, 1, 1, 1)
    key = f"{DEP}|{lab}"
    assert abs(F_obs - reg[key]["F"]) < 1e-8
    nobs = len(y) - 1
    cv = bounds_cv(nobs, 2, 3, nsim=40000, seed=42)
    FU, TU = cv["F"]["5"][1], cv["t"]["5"][1]
    cells = []
    for phi in PHIS:
        for beta in BETAS:
            c = y[0] - beta * X[0, 0]
            rj = 0; rf = 0
            for r in range(NREP_POWER):
                e = rng.standard_normal(len(y)) * SIGMA
                ys = np.empty(len(y)); ys[0] = y[0]
                for t in range(1, len(y)):
                    ys[t] = ys[t - 1] + phi * (ys[t - 1] - c - beta * X[t - 1, 0]) + e[t]
                F, t_, _ = ecm_stats(ys, X, Fx, 1, 1, 1)
                rf += F > FU; rj += (F > FU) and (t_ < TU)
            cells.append(dict(phi=phi, beta=beta, half_life=float(np.log(0.5) / np.log(1 + phi)),
                              power_F=rf / NREP_POWER, power_joint=rj / NREP_POWER))
    SUBP[lab] = dict(sample=(a, b), nobs=nobs, sigma=SIGMA, cells=cells)
    print(f"power {lab:24} nobs={nobs}: " + "  ".join(f"phi={c['phi']},b={c['beta']}: {c['power_joint']:.3f}" for c in cells if c["beta"] == 0.10))
RES["subsample_power"] = SUBP

# sup-F path around the estimated break (Table 15, Panel B)
sup = json.load(open(str(OUT / "regimes.json")))["supF"]["npl_logit"]
RES["supF_logit"] = dict(supF=sup["supF"], break_date=sup["break_date"], boot_p=sup["boot_p"],
                         boot_cv95=sup["boot_cv95"], top5=sorted(sup["path"].items(), key=lambda kv: -kv[1])[:5])
print("sup-F logit:", RES["supF_logit"])

jdump(RES, "round2_checks.json")
print("saved -> output/round2_checks.json")
