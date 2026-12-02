
library(tidyverse)
library(tsibble)
library(lubridate)
library(forecast)
library(rugarch)
library(scoringRules)
library(MTS)

data <- read.csv("data/PUN_eua.csv", header = TRUE, sep = ",") |>
  mutate(date = ymd(date))
data$ttf_dummy <- as.factor(data$ttf_dummy)
data <- as_tsibble(data, index = date)


compute_metrics <- function(actual, forecast_mean, forecast_sd) {
  data.frame(
    RMSE = round(sqrt(mean((actual - forecast_mean)^2)), 3),
    MAE  = round(mean(abs(actual - forecast_mean)), 3),
    MAPE = round(mean(abs((actual - forecast_mean) / actual)) * 100, 3),
    CRPS = round(mean(crps_norm(actual, mean = forecast_mean,
                                sd = forecast_sd)), 3)
  )
}
results <- list()


################################################################################
##                                                                            ##
##   MODEL 1 - NAIVE (RANDOM WALK)                                            ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.first <- data |> filter(date <= dmy("20/03/2026"))

y       <- data.first$pun
n_train <- 900
n_obs   <- length(y)
n_fc    <- n_obs - n_train
y_test  <- y[(n_train + 1):n_obs]

prev1 <- numeric(n_fc)
sd1   <- numeric(n_fc)
for (i in seq_len(n_fc)) {
  idx <- n_train + i
  prev1[i] <- y[idx - 1]
  if (i > 7) {
    past_err <- y_test[1:(i - 1)] - prev1[1:(i - 1)]
    sd1[i] <- sd(tail(past_err, 7))
  } else {
    sd1[i] <- sd(y[(idx - 7):(idx - 1)])
  }
}

(metrics1 <- compute_metrics(y_test, prev1, sd1))
# RMSE   MAE  MAPE  CRPS
# 10.479 7.838 6.515 5.781

results$M1 <- list(name = "M1 Naive",
                   y = y_test, mu = prev1, sigma = sd1,
                   metrics = metrics1)



################################################################################
##                                                                            ##
##   MODEL 2 - ARIMA(7,1,1)                                                   ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.second <- data |> filter(date <= dmy("27/03/2026"))

y       <- data.second$pun
n_train <- 900
n_obs   <- length(y)
n_fc    <- n_obs - n_train
y_test  <- y[(n_train + 1):n_obs]

prev2 <- numeric(n_fc)
sd2   <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(7, 1, 1), method = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev2[i] <- as.numeric(fc$mean)
  sd2[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}

(metrics2 <- compute_metrics(y_test, prev2, sd2))
# RMSE MAE  MAPE  CRPS
# 9.181 6.9 5.636 5.029

checkresiduals(fc) # 6.439e-15
summary(fit)

results$M2 <- list(name = "M2 ARIMA(7,1,1)",
                   y = y_test, mu = prev2, sigma = sd2,
                   metrics = metrics2)

fit <- Arima(ts(y, frequency = 7), order = c(7, 1, 1))
forecast(fit, h = 1)


################################################################################
##                                                                            ##
##   MODEL 3 - SARIMA(2,0,2)(3,1,3)[7]                                        ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.third <- data |> filter(date <= dmy("03/04/2026"))

y       <- data.third$pun
n_train <- 900
n_obs   <- length(y)
n_fc    <- n_obs - n_train
y_test  <- y[(n_train + 1):n_obs]

prev3 <- numeric(n_fc)
sd3   <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y,
                   order    = c(2, 0, 2),
                   seasonal = c(3, 1, 3),
                   method   = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev3[i] <- as.numeric(fc$mean)
  sd3[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}

(metrics3 <- compute_metrics(y_test, prev3, sd3))
# RMSE   MAE MAPE  CRPS
# 8.404 6.294 5.12 4.562

checkresiduals(fc) # 0.09905
summary(fit)

results$M3 <- list(name = "M3 SARIMA(2,0,2)(3,1,3)[7]",
                   y = y_test, mu = prev3, sigma = sd3,
                   metrics = metrics3)

fit <- Arima(ts(y, frequency = 7), order = c(2, 0, 2), seasonal = c(3, 1, 3))
forecast(fit, h = 1)



################################################################################
##                                                                            ##
##   MODEL 4 - SARIMAX(1,0,2)(2,1,1)[7] + XREG                                ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.forth <- data |> filter(date <= dmy("11/04/2026"))

y       <- data.forth$pun
n_train <- 900
n_obs   <- length(y)
n_fc    <- n_obs - n_train
y_test  <- y[(n_train + 1):n_obs]

ttf_lag1    <- c(NA, head(data.forth$ttf, -1))
eua_lag1    <- c(NA, head(data.forth$eua, -1))
load_f      <- data.forth$forecast
wind        <- data.forth$wind
radiation   <- data.forth$radiation

xreg_full <- cbind(ttf_lag1, eua_lag1, load_f, wind, radiation)
xreg_full <- xreg_full[-1, , drop = FALSE]
y_adj     <- window(y, start = time(y)[2])

n_obs_adj   <- length(y_adj)
n_train_adj <- 899
n_fc_adj    <- n_obs_adj - n_train_adj
y_test_adj  <- y_adj[(n_train_adj + 1):n_obs_adj]

prev4 <- numeric(n_fc_adj)
sd4   <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx      <- n_train_adj + i
  train_y  <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr  <- xreg_full[1:(idx - 1), , drop = FALSE]
  xreg_new <- xreg_full[idx, , drop = FALSE]
  
  fit <- forecast::Arima(
    train_y,
    order    = c(1, 0, 2),
    seasonal = c(2, 1, 1),
    xreg     = xreg_tr,
    method   = "CSS",
    fixed    = c(NA, NA, NA,  0,  NA, NA, NA, NA, NA, NA, NA)
    #            ar1 ma1 ma2 sar1 sar2 sma1 ttf eua load wind  rad
  )
  fc <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev4[i] <- as.numeric(fc$mean)
  sd4[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}

(metrics4 <- compute_metrics(y_test_adj, prev4, sd4))
# RMSE   MAE  MAPE  CRPS
# 7.01 5.325 4.346 3.898

checkresiduals(fc) # 0.6802
summary(fit)

Box.test(fc$residuals^2, lag = 14)
MTS::archTest(fc$residuals, lag = 14)


results$M4 <- list(name = "M4 SARIMAX(1,0,2)(2,1,1)[7]",
                   y = y_test_adj, mu = prev4, sigma = sd4,
                   metrics = metrics4)

fit <- forecast::Arima(
  ts(y[2:1090], frequency = 7),
  order    = c(1, 0, 2), seasonal = c(2, 1, 1),
  xreg     = xreg_full[1:1089, , drop = FALSE],
  fixed    = c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA, NA)
)
forecast::forecast(fit, xreg = xreg_full[1090, , drop = FALSE], h = 1)



################################################################################
##                                                                            ##
##   MODEL 5a - ARIMAX(1,1,1) + non-working-day dummy                         ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.fifth <- data |> filter(date <= dmy("18/04/2026"))

y       <- ts(data.fifth$pun, frequency = 7)[1:1098]
n_train <- 900
n_obs   <- length(y)
n_fc    <- n_obs - n_train
y_test  <- y[(n_train + 1):n_obs]

# Calendar dummy: weekends and Italian national holidays
data.fifth$is_weekend <- ifelse(wday(data.fifth$date) %in% c(1, 7), 1, 0)
fixed_holidays <- c("01-01", "01-06", "04-25", "05-01", "06-02",
                    "08-15", "11-01", "12-08", "12-25", "12-26")
data.fifth$month_day      <- format(data.fifth$date, "%m-%d")
pasquetta_dates           <- as.Date(c("2024-04-01", "2025-04-21",
                                       "2026-04-06"))
data.fifth$is_holiday     <- ifelse(
  data.fifth$month_day %in% fixed_holidays |
    data.fifth$date %in% pasquetta_dates, 1, 0)
data.fifth$month_day      <- NULL
data.fifth$non_working_day <- ifelse(
  data.fifth$is_weekend == 1 | data.fifth$is_holiday == 1, 1, 0)
data.fifth <- data.fifth |> dplyr::select(!c(is_weekend, is_holiday))

ttf_lag1  <- c(NA, head(data.fifth$ttf, -1))
eua_lag1  <- c(NA, head(data.fifth$eua, -1))
load_f    <- data.fifth$forecast
wind      <- data.fifth$wind
radiation <- data.fifth$radiation
nwd       <- data.fifth$non_working_day

xreg_full <- cbind(ttf_lag1, eua_lag1, load_f, wind, radiation, nwd)
xreg_full <- xreg_full[-1, , drop = FALSE]
y_adj     <- window(y, start = time(y)[2])

n_obs_adj   <- length(y_adj)
n_train_adj <- 899
n_fc_adj    <- n_obs_adj - n_train_adj
y_test_adj  <- y_adj[(n_train_adj + 1):n_obs_adj]

prev5a <- numeric(n_fc_adj)
sd5a   <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx      <- n_train_adj + i
  train_y  <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr  <- xreg_full[1:(idx - 1), , drop = FALSE]
  xreg_new <- xreg_full[idx, , drop = FALSE]
  
  fit <- forecast::Arima(train_y, order = c(1, 1, 1),
                         xreg = xreg_tr, method = "CSS")
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev5a[i] <- as.numeric(fc$mean)
  sd5a[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}

(metrics5a <- compute_metrics(y_test_adj, prev5a, sd5a))
# RMSE   MAE  MAPE  CRPS
# 6.951 5.315 4.355 3.869

checkresiduals(fc) # 0.0005142
summary(fit)

results$M5a <- list(name = "M5a SARIMAX(1,1,1)+dummy",
                   y = y_test_adj, mu = prev5a, sigma = sd5a,
                   metrics = metrics5a)

fit <- forecast::Arima(
  ts(y_adj[1:1096], frequency = 7),
  order = c(1, 1, 1), xreg = xreg_full[1:1096, , drop = FALSE]
)
forecast::forecast(fit, xreg = xreg_full[1097, , drop = FALSE], h = 1)



################################################################################
##                                                                            ##
##   MODEL 6 - SARIMAX(1,0,2)(2,1,1)[7]  -  GARCH(1,1) Student-t              ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.sixth <- data |> filter(date <= dmy("25/04/2026"))
data.sixth <- na.omit(data.sixth)

y       <- data.sixth$pun
n_train <- 900
n_obs   <- length(y)
n_fc    <- n_obs - n_train
y_test  <- y[(n_train + 1):n_obs]

ttf_lag1  <- c(NA, head(data.sixth$ttf, -1))
eua_lag1  <- c(NA, head(data.sixth$eua, -1))
load_f    <- data.sixth$forecast
wind      <- data.sixth$wind
radiation <- data.sixth$radiation

xreg_full <- cbind(ttf_lag1, eua_lag1, load_f, wind, radiation)
xreg_full <- xreg_full[-1, , drop = FALSE]
y_adj     <- window(y, start = time(y)[2])

n_obs_adj   <- length(y_adj)
n_train_adj <- 899
n_fc_adj    <- n_obs_adj - n_train_adj
y_test_adj  <- y_adj[(n_train_adj + 1):n_obs_adj]

garch_spec_std <- ugarchspec(
  variance.model     = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model         = list(armaOrder = c(0, 0), include.mean = FALSE),
  distribution.model = "std"
)

prev6 <- numeric(n_fc_adj)
sd6   <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx      <- n_train_adj + i
  train_y  <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr  <- xreg_full[1:(idx - 1), , drop = FALSE]
  xreg_new <- xreg_full[idx, , drop = FALSE]
  
  # Stage 1 - SARIMAX for the conditional mean
  fit_arima <- forecast::Arima(
    train_y,
    order    = c(1, 0, 2), seasonal = c(2, 1, 1),
    xreg     = xreg_tr, method = "CSS",
    fixed    = c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA, NA)
  )
  fc_arima  <- forecast::forecast(fit_arima, h = 1, xreg = xreg_new)
  prev6[i]  <- as.numeric(fc_arima$mean)
  
  # Stage 2 - GARCH on the SARIMAX residuals
  resid_arima <- as.numeric(residuals(fit_arima))
  fit_garch   <- tryCatch(
    ugarchfit(garch_spec_std, data = resid_arima, solver = "hybrid"),
    error = function(e) NULL
  )
  sd6[i] <- if (!is.null(fit_garch))
    as.numeric(sigma(ugarchforecast(fit_garch, n.ahead = 1)))
  else
    sd(resid_arima)
}

(metrics6 <- compute_metrics(y_test_adj, prev6, sd6))
# RMSE   MAE  MAPE  CRPS
# 7.308 5.592 4.618 4.006

checkresiduals(residuals(fit_garch)) # 0.9323
fit_garch

res.garch     <- residuals(fit_garch)
std.res.garch <- res.garch / sigma(fit_garch)

Box.test(std.res.garch^2) # 0.9273
MTS::archTest(std.res.garch)

results$M6 <- list(name = "M6 SARIMAX-GARCH-t",
                   y = y_test_adj, mu = prev6, sigma = sd6,
                   metrics = metrics6)

fit <- forecast::Arima(
  ts(data.sixth$pun[2:1104], frequency = 7),
  order    = c(1, 0, 2), seasonal = c(2, 1, 1),
  xreg     = xreg_full[1:1103, , drop = F],
  fixed    = c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA, NA)
)
forecast::forecast(fit, xreg = xreg_full[1104, , drop = FALSE], h = 1)






# Diebold-Mariano test (squared loss, h = 1) ------------------------------
# H0: same expected loss. Test windows are different for each model, so we
# compare only the days in common
dm_pair <- function(a, b, power = 2) {
  # use the shorter test window
  n <- min(length(results[[a]]$y), length(results[[b]]$y))
  e1 <- tail(results[[a]]$y - results[[a]]$mu, n)
  e2 <- tail(results[[b]]$y - results[[b]]$mu, n)
  out <- forecast::dm.test(e1, e2, alternative = "greater",
                           h = 1, power = power)
  data.frame(better = b, worse = a,
             DM = round(out$statistic, 3),
             p  = round(out$p.value, 4))
}
# Sequential improvements
do.call(rbind, list(
  dm_pair("M1", "M2"),
  dm_pair("M2", "M3"),
  dm_pair("M3", "M4"),
  dm_pair("M4", "M5"),
  dm_pair("M4", "M6")
))
# we expect M1 vs M2, M2 vs M3 and M3 vs M4 to be rejected (each model better
# than the previous one) and M4 vs M5, M4 vs M6 to be not significant.
# This is what we get in 04_final_models.R with the same test window


