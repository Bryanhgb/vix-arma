# Can a linear model forecast the VIX?

ARMA modelling of daily log-VIX (2010-2026), written in **base R**: ACF, PACF (Durbin-Levinson),
Ljung-Box, Yule-Walker, recursive h-step forecasts and the Diebold-Mariano test are coded by hand
and unit-tested against R's built-ins.

![VIX series](docs/series.png)

## Results (parameters frozen end-2022, tested on 2023-2026, errors on log VIX)

| Horizon (sessions) | RMSE random walk | RMSE ARMA(2,1) | Gain |
|---|---|---|---|
| 1 | 0.0785 | 0.0772 | 1.8 % |
| 5 | 0.1555 | 0.1454 | 6.5 % |
| 21 | 0.2235 | 0.1962 | 12.2 % |

What the model does **not** do:
- Residuals are uncorrelated but not independent (squared residuals are strongly autocorrelated).
- Shocks are skewed to the upside (skewness 1.45, kurtosis 10.3), so Gaussian intervals are miscalibrated in the tails.
- The day-of-week effect is significant in sample but adds nothing out of sample.
- This is **not a trading strategy**: spot VIX is not tradable, and futures were not studied.

## Run

```bash
Rscript tests/test_fonctions.R   # checks the hand-written functions
Rscript run_all.R                # figures and tables in output/
pdflatex -output-directory=report report/rapport.tex   # run twice, from repo root
```

No R package needed beyond the base distribution.

## Layout

| Path | Content |
|---|---|
| `R/00_functions.R` | course methods coded by hand |
| `R/01_donnees.R` | quality checks, train/test split |
| `R/02_exploration.R` | transformation, trend, seasonality, stationarity |
| `R/03_modele.R` | order selection, estimation, residual diagnostics |
| `R/04_prevision.R` | out-of-sample forecasts and intervals |
| `R/05_robustesse.R` | unit root, persistence, seasonality ablation |
| `report/` | report (French) |
| `data/` | frozen data snapshot and provenance |

Course project, M2 IFMA (Sorbonne Université). Authors: HONGBO Bryan, VALENTIN Hippolyte.
