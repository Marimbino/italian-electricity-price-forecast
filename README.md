# PUN forecast

Day-ahead forecast of the PUN (Prezzo Unico Nazionale), the Italian wholesale electricity price, using econometric time series models in R.

This was a group project by Riccardo Ravelli, Andrea Rossini, Alessio Scrazzolo and Mattia Zanin. The full report is in [`report/Electricity_Price_Forecasting.pdf`](report/Electricity_Price_Forecasting.pdf).

## The project

The goal was to forecast the daily PUN one day ahead. During the course we had to submit a forecast every week, so each week we moved to a better model. We started from a naive random walk and ended with a SARIMAX model with external regressors and a GARCH(1,1) with Student-t errors for the variance.

We used daily data from 17 April 2023 to 1 May 2026. We left out 2020-2022 on purpose: COVID and the energy crisis made prices behave in a way that has little to do with the market today, and including those years would only add a lot of extra variance.

Besides the PUN, we used these variables:

| Variable | Source | How it enters the model |
|---|---|---|
| PUN (€/MWh) | [GME](https://www.mercatoelettrico.org/) | target |
| Natural gas price, TTF | [Investing.com](https://www.investing.com/) | lag 1 |
| CO2 emission allowances, EUA | [Investing.com](https://www.investing.com/) | lag 1 |
| Load forecast (MWh) | Terna, via [ENTSO-E](https://transparency.entsoe.eu/) | same day |
| Wind speed at 120 m, solar radiation, temperature | [Open-Meteo](https://open-meteo.com/) | same day |

Gas and carbon enter with one day of lag because when the day-ahead auction closes, traders only know yesterday's closing prices. Load and weather are forecasts for the delivery day, so they are known at auction time and we use them without lag. TTF and EUA are not traded on weekends and holidays, so on those days we carry the last available price forward. The weather variables are a weighted average of five locations (Rho, Fiumicino, Foggia, Enna and Cagliari), chosen because there are many solar and wind plants near them.

## Models and results

All models are evaluated with a rolling-origin scheme: the first 900 days are the training set, and for each of the 211 days in the test set (3 October 2025 to 1 May 2026) the model is re-estimated on all the data up to the day before and gives a one-step-ahead forecast. Besides RMSE, MAE and MAPE we also report the CRPS, which evaluates the whole predictive distribution of the forecast.

| Model | RMSE | MAE | MAPE (%) | CRPS |
|---|---|---|---|---|
| M1 Naive (random walk) | 11.703 | 8.778 | 7.323 | 6.437 |
| M2 ARIMA(7,1,1) | 10.488 | 7.839 | 6.510 | 5.713 |
| M3 SARIMA(2,0,2)(3,1,3)[7] | 8.956 | 6.783 | 5.661 | 4.892 |
| M4 SARIMAX(1,0,2)(2,1,1)[7] + 5 regressors | 7.361 | 5.650 | 4.691 | 4.097 |
| M5a ARIMAX(1,1,1) + non-working day dummy | **6.951** | **5.315** | **4.355** | **3.869** |
| M5b ARIMAX(1,1,1) + Fourier terms | 7.025 | 5.380 | 4.461 | 3.903 |
| M6 M4 + GARCH(1,1)-t | 7.361 | 5.650 | 4.691 | 3.945 |
| M7 M6 + TTF at lag 2 (from the VARX) | 7.341 | 5.630 | 4.674 | 4.019 |

What we learned:

- Most of the improvement comes from adding the fundamentals (gas, carbon, load and weather). Going from M3 to M4 cuts the RMSE by about 18%, while all the later changes gain much less. With the Diebold-Mariano test, M2 vs M1, M3 vs M2 and M4 vs M3 are significant at 1%, while M5 vs M4, M6 vs M4 and M7 vs M6 are not.
- M5a has the lowest errors, but the dummy itself is not significant once the load forecast is in the model, because Terna's forecast already accounts for weekends and holidays. Removing the load forecast, the dummy says the PUN is about 13 €/MWh lower on non-working days.
- The SARIMAX residuals have strong ARCH effects. Adding the GARCH(1,1)-t doesn't change the point forecast, but it improves the CRPS and the Ljung-Box test on the squared standardized residuals is no longer rejected (p = 0.90).
- The best model for forecasting is not the one with the cleanest residuals: M5a and M5b still fail the Ljung-Box test, while M6 passes it.

The ARIMAX and GARCH parts are estimated in two steps (first the mean equation, then a GARCH on its residuals), because the `rugarch` solvers almost never converged when we put the regressors directly in the mean equation. The report explains this choice and what it costs.

## Repository structure

```
PUN-forecast/
├── data/
│   ├── raw/                  original files we downloaded
│   └── PUN_eua.csv           merged daily dataset used by all the models
├── R/
│   ├── 01_build_dataset.R
│   ├── 02_plots_and_model_selection.R
│   ├── 03_weekly_submissions.R
│   ├── 04_final_models.R
│   └── 05_varx.R
├── figures/                  plots saved by the scripts
└── report/
    └── Electricity_Price_Forecasting.pdf
```

- `01_build_dataset.R` reads the raw files, aggregates the hourly weather and load data to daily values and builds `data/PUN_eua.csv`.
- `02_plots_and_model_selection.R` has the plots of the report and many of the models we tried before choosing the final ones (different ARIMA and SARIMA orders, `auto.arima`, different sets of regressors, GARCH with normal and Student-t errors). It was written on an earlier version of the dataset, so some numbers will be a bit different from the report.
- `03_weekly_submissions.R` contains the forecasts we submitted week by week, each one with the data available at that moment. We wrote this file again after the course, because we deleted the original scripts by mistake and in the meantime we understood the electricity market better. So the numbers can be different from what we actually submitted.
- `04_final_models.R` re-estimates all the models of the report on the same test window, so the metrics can be compared. It also runs the Diebold-Mariano tests and makes the metrics plot. These are the numbers in the table above.
- `05_varx.R` has the VAR and VARX analysis on the log-returns of PUN, TTF and EUA (lag selection, Granger causality, impulse responses, variance decomposition). This is where the idea of the second TTF lag in M7 comes from.

## How to run

Open `PUN-forecast.Rproj` in RStudio (or set the working directory to the main folder of the repository), because all the paths start from there. The packages you need are:

```r
install.packages(c("tidyverse", "tsibble", "feasts", "readxl", "forecast",
                   "rugarch", "scoringRules", "MTS", "vars", "tseries", "lmtest"))
```

`data/PUN_eua.csv` is already in the repository, so you can run scripts 02 to 05 directly without running `01_build_dataset.R`. The rolling-window loops re-estimate the model 211 times, so the GARCH models in particular take a few minutes.

## References

The main references are Weron (2014), *Electricity price forecasting: A review of the state-of-the-art with a look into the future*, and Hyndman & Athanasopoulos, [*Forecasting: Principles and Practice*](https://otexts.com/fpp3/). The full list is at the end of the report.
