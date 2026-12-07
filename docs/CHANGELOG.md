# Change log

## 2.1.0 (second-round revision, December 2026)

This version accompanies the manuscript revised in response to the second-round
reports. The outputs of version 2.0.0 are kept in `output/v2.0.0/`.

### Changes to existing computations

| # | Change | Effect | Where |
|---|---|---|---|
| 1 | Separate negative-equity multiple for corporate real estate loans. Residential loans keep 2; the corporate multiple is 2 for developers (NACE F and L) and 1 for other firms, blended with the developer share of business real estate lending at 2026Q2 (48%), i.e. 1.5. Both multiples vary in the sensitivity table and are drawn independently in the simulation (triangular 1-2-3 and 1-1.5-3); the adverse reverse stress test sets the corporate multiple to 2. | Most severe cell: loss ALL 27.9 bn -> 23.7 bn, 11.8% -> 10.1% of capital, CAR 17.40% -> 17.75%. Reverse stress test (baseline): NPL ratio 31.7% -> 33.1% at a 30% fall, 22.4% -> 22.8% at a 50% fall; adverse variant unchanged. | `scenario.py` (`developer_share`, `KAPPA_RES`, `KAPPA_COM`) |
| 2 | Zivot-Andrews test: the lag order is chosen by AIC from 0 to 4, lowered until the test is computable (2 for the 23-observation house price series). With the default maximum of `arch`, the AIC search reached 6 to 10 lags and the test was infeasible after 15% trimming for real GDP growth, unemployment, the capital ratio and both house price series (reported as n/a in 2.0.0). | All series now have a statistic. Three statistics computed in 2.0.0 change with the narrower lag range; quarter-on-quarter credit growth no longer rejects at 5%. No classification changes (the test does not enter the rule). | `econ.za_capped` |

### Additions

* `round2_checks.py` (seed 20261202): the t-statistic on the lagged level located
  in its distribution under the calibrated null of no level relationship, for
  every lag order of M1, M1t, M1r and M1s (5,000 samples each); the lag-order
  grid for M1t, M1r and M1s with finite-sample bounds; the Zivot-Andrews rule
  above; the power of the sub-sample bounds tests at their actual sample sizes;
  a summary of the sup-F statistics. Output: `output/round2_checks.json`
  (Tables 7, 15, A2 and A3; Sections 6.4, 6.6 and 6.8).
* `did.py` (seed 20261202): cross-country difference-in-differences design with
  the COVID-19 outbreak (2020Q2) as the intervention and the 2019 share of
  tourism receipts in exports as the treatment intensity, which identifies the
  differential effect of exposure (the common effect is absorbed by the quarter
  fixed effects); potential reporting breaks (Slovenia 2018Q1, Hungary 2020Q1)
  absorbed by step dummies; log NPL ratio of
  deposit takers from the IMF Financial Soundness Indicators; twelve economies of
  Central, Eastern and South-Eastern Europe; country and quarter fixed effects;
  restricted wild cluster bootstrap with Webb weights; event study, pre-trend,
  placebo, leave-one-out, binary-treatment, levels, country-trend, European and
  global variants. Outputs: `output/did.json` (Table A4, Section 6.8) and
  `output/did_event_study.png` (Figure 1). Main estimate: -0.0016 per 10
  percentage points of intensity, bootstrap p = 0.96.
* New inputs in `data/raw/did/`: the rows of the IMF FSI download (IMF.STA:FSIC
  13.0.1, retrieved 2 December 2026) for the core indicator "Nonperforming loans
  to total gross loans", deposit takers, quarterly, all countries; and the World
  Bank WDI file for ST.INT.RCPT.XP.ZS with its country and indicator metadata.
* `requirements.txt`: matplotlib, for Figure 1.

A complete run of `run_all.py` reproduces every file in `output/` exactly.

## 2.0.0 (revised manuscript, November 2026)

This version accompanies the revised manuscript submitted in response to the
reviewers' reports. The outputs of version 1.1.0, which accompanied the first
submission, are kept in `output/v1_submitted/` so that every change can be
traced.

### Corrections to the computations of version 1

| # | What was wrong in version 1 | Effect | Where it is fixed |
|---|---|---|---|
| 1 | Residual diagnostics were computed on `u.model.exog`, i.e. the static levels regression, not on the estimated error-correction model. | Table 8 of the first submission: identical rows for M1 and M1t and rejections of every test in every model. On the correct residuals RESET and CUSUM do not reject in any model. | `common.diagnostics` |
| 2 | The bounds F-statistic came from statsmodels' `UECM.bounds_test`, which drops fixed regressors, so the COVID dummy was excluded from the tested model. | F-statistics change (M1: 1.805 to 2.290). No decision changes. | `common.bounds_stats` |
| 3 | The asymptotic critical values reported were those for k + 1 regressors. | The "asymptotic 5%" column was too low (M1: 2.64 / 3.79 instead of 2.88 / 4.01). | `common.pss_asymptotic_F` |
| 4 | Long-run coefficients were taken from `ci_params` (theta / phi), which has the opposite sign to the long-run coefficient -theta / phi. | Signs in the long-run table were reversed. | `common.long_run` |
| 5 | Lag orders were compared by AIC on samples of different length. | Selected orders change for M1t, M3 and M5. | `econ.run_model` (common hold-back) |
| 6 | The Johansen system included the two I(0) variables. | Trace statistics rejected mechanically. On the I(1) variables there is no rejection, corrected or not. | `econ.py`, section 6 |
| 7 | The Gregory-Hansen statistic used an AIC-selected lag while its critical values were simulated with one lag, and the tabulated values could not be reproduced from the deposited script. The validation was against Gregory and Hansen (1996a), Table 1, not 1996b. | Statistic and critical values now come from one routine. No decision changes. | `gh_critical_values.py` |
| 8 | The text stated that unconstrained AIC selection prefers a pure autoregression. This is not reproduced. | The statement was removed from the manuscript. | - |

None of the corrections changes the paper's conclusion: no specification
supports a level relationship.

### Additions

* t-test of Pesaran, Shin and Smith (2001) on the lagged dependent level, with
  bounds simulated for the exact sample size (`common.simulate_bounds_cv`).
* Ten further specifications (seven listed here, M10 to M12 below): M4T (Tirana index), M6 (quarter-on-quarter
  credit growth), M7 (log levels, no common denominator), M8 (foreign-currency
  share), M9 (exposure shares only), M1r (regime dummy), M1s (seasonal dummies).
* M10, M11 and M12 add the standard macroeconomic determinants requested in review: the
  logarithm of the lek/euro exchange rate (`data/raw/boa_exchange_rates_end_of_month.csv`),
  the quarterly Labour Force Survey unemployment rate
  (`data/raw/instat_lfs_quarterly_indicators.xml`), and both together.
* Lag-order grid for M1, p = 1..4 and q = 1..3, on a common sample.
* Breusch-Godfrey test in chi-square and F form; OLS-based CUSUM test.
* `regimes.py`: interaction and Chow tests at 2022Q1 and 2020Q2, moratorium
  interaction, sup-F test with recursive bootstrap, sub-sample bounds tests.
* `size_power.py`: data-generating processes calibrated to the estimated
  models; designs with resampled residuals, AR(1) errors, a break in drift and
  simulated regressors; power over adjustment speed and long-run coefficient.
* `scenario.py`: new impairments separated from the provisioned stock;
  impairment rate conditional on negative equity; loan-to-value ratios
  distributed within buckets; workout cost and time to recovery; one-at-a-time
  sensitivity; Monte Carlo loss distribution; reverse stress test; benchmark
  under the IMF staff assumptions. The version 1 calculation is kept as
  `run_v1` for reconciliation.
* `build.py`: foreign-currency shares of real estate loans, logarithms of real
  estate and other loans, quarter-on-quarter credit growth, regime dummies, the
  lek/euro exchange rate and the unemployment rate.
  All version 1 columns are unchanged.

## 1.1.0 (first submission, October 2026)

Initial deposit.
