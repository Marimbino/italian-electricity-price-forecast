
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

data.first <- data |> filter(date <= dmy("01/05/2026"))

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
# 11.703 8.778 7.323 6.437

results$M1 <- list(name = "M1 Naive",
                   y = y_test, mu = prev1, sigma = sd1,
                   metrics = metrics1)



################################################################################
##                                                                            ##
##   MODEL 2 - ARIMA(7,1,1)                                                   ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.second <- data |> filter(date <= dmy("01/05/2026"))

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
# RMSE   MAE MAPE  CRPS
# 10.488 7.839 6.51 5.713

checkresiduals(fc) # 4.663e-15
Acf(fc$residuals, lag.max = 35, main = "")
summary(fit)

results$M2 <- list(name = "M2 ARIMA(7,1,1)",
                   y = y_test, mu = prev2, sigma = sd2,
                   metrics = metrics2)

(fit <- Arima(ts(y, frequency = 7), order = c(7, 1, 1)))
summary(fit)
forecast(fit, h = 1)
          


################################################################################
##                                                                            ##
##   MODEL 3 - SARIMA(2,0,2)(3,1,3)[7]                                        ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.third <- data |> filter(date <= dmy("01/05/2026"))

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
# RMSE   MAE  MAPE  CRPS
# 8.956 6.783 5.661 4.892

checkresiduals(fc) # 0.1571
summary(fit)

results$M3 <- list(name = "M3 SARIMA(2,0,2)(3,1,3)[7]",
                   y = y_test, mu = prev3, sigma = sd3,
                   metrics = metrics3)

fit <- Arima(ts(y, frequency = 7), order = c(2, 0, 2), seasonal = c(3, 1, 3))
summary(fit)
forecast(fit, h = 1)




################################################################################
##                                                                            ##
##   MODEL 4 - SARIMAX(1,0,2)(2,1,1)[7] + XREG                                ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.forth <- data |> filter(date <= dmy("01/05/2026"))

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
# RMSE  MAE  MAPE  CRPS
# 7.361 5.65 4.691 4.097

checkresiduals(fc) # 0.6732
summary(fit)

Box.test(fc$residuals^2, lag = 14) # 3.55e-09
MTS::archTest(fc$residuals, lag = 14)

results$M4 <- list(name = "M4 SARIMAX(1,0,2)(2,1,1)[7]",
                   y = y_test_adj, mu = prev4, sigma = sd4,
                   metrics = metrics4)

data.forth <- data
y <- data.forth$pun

ttf_lag1    <- c(NA, head(data.forth$ttf, -1))
eua_lag1    <- c(NA, head(data.forth$eua, -1))
load_f      <- data.forth$forecast
wind        <- data.forth$wind
radiation   <- data.forth$radiation

xreg_full <- cbind(ttf_lag1, eua_lag1, load_f, wind, radiation)
xreg_full <- xreg_full[-1, , drop = FALSE]   
y_adj     <- window(y, start = time(y)[2])


fit <- forecast::Arima(
  ts(y_adj[1:1110], frequency = 7),
  order    = c(1, 0, 2), seasonal = c(2, 1, 1),
  xreg     = xreg_full[1:1110, , drop = FALSE],
  fixed    = c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA, NA)
)
summary(fit)
forecast::forecast(fit, xreg = xreg_full[1111, , drop = FALSE], h = 1)



################################################################################
##                                                                            ##
##   MODEL 5a - ARIMAX(1,1,1) + non-working-day dummy                         ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.fifth <- data |> filter(date <= dmy("01/05/2026"))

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

prev5 <- numeric(n_fc_adj)
sd5   <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx      <- n_train_adj + i
  train_y  <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr  <- xreg_full[1:(idx - 1), , drop = FALSE]
  xreg_new <- xreg_full[idx, , drop = FALSE]
  
  fit <- forecast::Arima(train_y, order = c(1, 1, 1),
                         xreg = xreg_tr, method = "CSS")
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev5[i] <- as.numeric(fc$mean)
  sd5[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}

(metrics5 <- compute_metrics(y_test_adj, prev5, sd5))
# RMSE   MAE  MAPE  CRPS
# 6.951 5.315 4.355 3.869

checkresiduals(fc) # 0.0005142
summary(fit)

results$M5 <- list(name = "M5 SARIMAX(1,1,1)+dummy",
                   y = y_test_adj, mu = prev5, sigma = sd5,
                   metrics = metrics5)

data.fifth <- data

y       <- ts(data.fifth$pun, frequency = 7)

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

fit <- forecast::Arima(
  ts(y_adj[1:1110], frequency = 7),
  order = c(1, 1, 1), xreg = xreg_full[1:1110, , drop = FALSE]
)
summary(fit)
forecast::forecast(fit, xreg = xreg_full[1111, , drop = FALSE], h = 1)



################################################################################
##                                                                            ##
##   MODEL 5.b - ARIMAX(1,1,1)-Fourier                                        ##
##                                                                            ##
################################################################################


rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.fifth <- data |> filter(date <= dmy("01/05/2026"))

y       <- data.fifth$pun
n_train <- 900
n_obs   <- length(y)
n_fc    <- n_obs - n_train
y_test  <- y[(n_train + 1):n_obs]

ttf_lag1    <- c(NA, head(data.fifth$ttf, -1))
eua_lag1    <- c(NA, head(data.fifth$eua, -1))
load_f      <- data.fifth$forecast
wind        <- data.fifth$wind
radiation   <- data.fifth$radiation

xreg_full <- cbind(ttf_lag1, eua_lag1, load_f, wind, radiation)
xreg_full <- xreg_full[-1, , drop = FALSE]    
y_adj     <- msts(y[2:1111], seasonal.periods = c(7, 365.25))    

f <- fourier(y_adj, K = c(3, 2))
xreg_full <- cbind(xreg_full, f)

n_obs_adj   <- length(y_adj)
n_train_adj <- 899
n_fc_adj    <- n_obs_adj - n_train_adj
y_test_adj  <- y_adj[(n_train_adj + 1):n_obs_adj]

prev5b <- numeric(n_fc_adj)
sd5b   <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- msts(y_adj[1:(idx - 1)], seasonal.periods = c(7, 365.25))
  xreg_tr   <- xreg_full[1:(idx - 1), , drop = FALSE]
  xreg_new  <- xreg_full[idx, , drop = FALSE]
  
  fit <- forecast::Arima(train_y, order = c(1, 1, 1),
                         xreg = xreg_tr, method = "CSS")
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev5b[i] <- as.numeric(fc$mean)
  sd5b[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}

(metrics5b <- compute_metrics(y_test_adj, prev5b, sd5b))
# RMSE  MAE  MAPE  CRPS
# 7.025 5.38 4.461 3.903

checkresiduals(fc, lag = 14) # 4.894e-05
summary(fit)

results$M5b <- list(name = "M5b Fourier",
                    y = y_test_adj, mu = prev5b, sigma = sd5b,
                    metrics = metrics5b)

data.fifth <- data
y <- data.fifth$pun

ttf_lag1    <- c(NA, head(data.fifth$ttf, -1))
eua_lag1    <- c(NA, head(data.fifth$eua, -1))
load_f      <- data.fifth$forecast
wind        <- data.fifth$wind
radiation   <- data.fifth$radiation

xreg_full <- cbind(ttf_lag1, eua_lag1, load_f, wind, radiation)
xreg_full <- xreg_full[-1, , drop = FALSE]   
y_adj     <- msts(c(y[2:1111], 92), seasonal.periods = c(7, 365.25))  

f <- fourier(y_adj, K = c(3, 2))
xreg_full <- cbind(xreg_full, f)

y_adj     <- msts(y[2:1111], seasonal.periods = c(7, 365.25))  

fit <- forecast::Arima(y_adj, order = c(3, 1, 1),
                       xreg = xreg_full[1:1110, , drop = FALSE], method = "CSS")
summary(fit)
forecast::forecast(fit, xreg = xreg_full[1111, , drop = FALSE], h = 1)



################################################################################
##                                                                            ##
##   MODEL 6 - SARIMAX(1,0,2)(2,1,1)[7]  -  GARCH(1,1) Student-t              ##
##                                                                            ##
################################################################################

rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.sixth <- data |> filter(date <= dmy("01/05/2026"))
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

# GARCH spec: zero-mean (residuals already mean-zero), sGARCH(1,1), Student-t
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
# RMSE  MAE  MAPE  CRPS
# 7.361 5.65 4.691 4.041

checkresiduals(residuals(fit_garch), lag = 14) # 0.972
fit_garch

res.garch     <- residuals(fit_garch)
std.res.garch <- res.garch / sigma(fit_garch)

Box.test(std.res.garch^2) # 0.9036
MTS::archTest(std.res.garch)

results$M6 <- list(name = "M6 SARIMAX-GARCH-t",
                   y = y_test_adj, mu = prev6, sigma = sd6,
                   metrics = metrics6)

data.sixth <- data
y <- data.sixth$pun

ttf_lag1    <- c(NA, head(data.sixth$ttf, -1))
eua_lag1    <- c(NA, head(data.sixth$eua, -1))
load_f      <- data.sixth$forecast
wind        <- data.sixth$wind
radiation   <- data.sixth$radiation

xreg_full <- cbind(ttf_lag1, eua_lag1, load_f, wind, radiation)
xreg_full <- xreg_full[-1, , drop = FALSE]   
y_adj     <- window(y, start = time(y)[2])

fit <- forecast::Arima(
  ts(y_adj[1:1110], frequency = 7),
  order    = c(1, 0, 2), seasonal = c(2, 1, 1),
  xreg     = xreg_full[1:1110, , drop = F],
  fixed    = c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA, NA)
)
summary(fit)
forecast::forecast(fit, xreg = xreg_full[1111, , drop = FALSE], h = 1)         



################################################################################
##                                                                            ##
##   MODEL 7 - VARX                                                           ##
##                                                                            ##
################################################################################


rm(list = ls()[!(ls() %in% c("data", "compute_metrics", "results"))])

data.seventh <- data |> filter(date <= dmy("01/05/2026"))
data.seventh <- na.omit(data.seventh)

y       <- data.seventh$pun
n_train <- 900
n_obs   <- length(y)
n_fc    <- n_obs - n_train
y_test  <- y[(n_train + 1):n_obs]

ttf_lag1  <- c(NA, head(data.seventh$ttf, -1))
ttf_lag2  <- c(NA, NA, head(data.seventh$ttf, -2))
eua_lag1  <- c(NA, head(data.seventh$eua, -1))
load_f    <- data.seventh$forecast
wind      <- data.seventh$wind
radiation <- data.seventh$radiation

xreg_full <- cbind(ttf_lag1, ttf_lag2, eua_lag1, load_f, wind, radiation)
xreg_full <- xreg_full[-c(1, 2), , drop = FALSE]
y_adj     <- window(y, start = time(y)[3])

n_obs_adj   <- length(y_adj)
n_train_adj <- 898
n_fc_adj    <- n_obs_adj - n_train_adj
y_test_adj  <- y_adj[(n_train_adj + 1):n_obs_adj]

# GARCH spec: zero-mean (residuals already mean-zero), sGARCH(1,1), Student-t
garch_spec_std <- ugarchspec(
  variance.model     = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model         = list(armaOrder = c(0, 0), include.mean = FALSE),
  distribution.model = "std"
)

prev7 <- numeric(n_fc_adj)
sd7   <- numeric(n_fc_adj)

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
    fixed    = c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA, NA, NA)
  )
  fc_arima  <- forecast::forecast(fit_arima, h = 1, xreg = xreg_new)
  prev7[i]  <- as.numeric(fc_arima$mean)
  
  # Stage 2 - GARCH on the SARIMAX residuals
  resid_arima <- as.numeric(residuals(fit_arima))
  fit_garch   <- tryCatch(
    ugarchfit(garch_spec_std, data = resid_arima, solver = "hybrid"),
    error = function(e) NULL
  )
  sd7[i] <- if (!is.null(fit_garch))
    as.numeric(sigma(ugarchforecast(fit_garch, n.ahead = 1)))
  else
    sd(resid_arima)
}

(metrics7 <- compute_metrics(y_test_adj, prev7, sd7))
# RMSE  MAE  MAPE  CRPS
# 7.341 5.63 4.674 4.019

checkresiduals(residuals(fit_garch)) # 0.9702
summary(fit_arima)
fit_garch

res.garch     <- residuals(fit_garch)
std.res.garch <- res.garch / sigma(fit_garch)

Box.test(std.res.garch^2) # 0.745
MTS::archTest(std.res.garch)

results$M7 <- list(name = "M7 SARIMAX-GARCH-t lag_2",
                   y = y_test_adj, mu = prev7, sigma = sd7,
                   metrics = metrics7)

data.seventh <- data 
y <- data.seventh$pun

ttf_lag1    <- c(NA, head(data.seventh$ttf, -1))
ttf_lag2    <- c(NA, head(data.seventh$ttf, -1))
eua_lag1    <- c(NA, head(data.seventh$eua, -1))
load_f      <- data.seventh$forecast
wind        <- data.seventh$wind
radiation   <- data.seventh$radiation

xreg_full <- cbind(ttf_lag2, eua_lag1, load_f, wind, radiation)
xreg_full <- xreg_full[-c(1, 2), , drop = FALSE]   
y_adj     <- window(y, start = time(y)[3])

fit <- forecast::Arima(
  y_adj[1:1109],
  order    = c(1, 0, 2), seasonal = c(2, 1, 1),
  xreg     = xreg_full[1:1109, , drop = F], method = "CSS"
)
summary(fit)
forecast::forecast(fit, xreg = xreg_full[1110, , drop = FALSE], h = 1)


################################################################################
##                                                                            ##
##   CROSS-MODEL COMPARISON                                                   ##
##                                                                            ##
################################################################################

# Metrics table
cmp <- do.call(rbind, lapply(results, function(r)
  cbind(Model = r$name, r$metrics)))
rownames(cmp) <- NULL
print(cmp)


# Diebold-Mariano
dm_pair <- function(a, b, power = 2) {
  n  <- min(length(results[[a]]$y), length(results[[b]]$y))
  e1 <- tail(results[[a]]$y - results[[a]]$mu, n)
  e2 <- tail(results[[b]]$y - results[[b]]$mu, n)
  if (isTRUE(all.equal(as.numeric(e1), as.numeric(e2)))) {
    return(data.frame(better = b, worse = a,
                      DM = NA_real_, p = NA_real_,
                      note = "identical point forecasts"))
  }
  out <- forecast::dm.test(e1, e2, alternative = "greater",
                           h = 1, power = power)
  data.frame(better = b, worse = a,
             DM   = round(unname(out$statistic), 3),
             p    = round(out$p.value, 4),
             note = "")
}

dm_pair_crps <- function(a, b) {
  n  <- min(length(results[[a]]$y), length(results[[b]]$y))
  y  <- tail(results[[a]]$y, n)
  
  crps1 <- scoringRules::crps_norm(y,
                                   mean = tail(results[[a]]$mu,    n),
                                   sd   = tail(results[[a]]$sigma, n))
  crps2 <- scoringRules::crps_norm(y,
                                   mean = tail(results[[b]]$mu,    n),
                                   sd   = tail(results[[b]]$sigma, n))
  
  out <- forecast::dm.test(crps1, crps2, alternative = "greater",
                           h = 1, power = 1)
  data.frame(better = b, worse = a,
             DM = round(unname(out$statistic), 3),
             p  = round(out$p.value, 4))
}

dm_point <- do.call(rbind, list(
  dm_pair("M1", "M2"),
  dm_pair("M2", "M3"),
  dm_pair("M3", "M4"),
  dm_pair("M4", "M5"),
  dm_pair("M4", "M6")
))
print(dm_point)

dm_density <- do.call(rbind, list(
  dm_pair_crps("M4", "M6"),
  dm_pair_crps("M6", "M7")
))
print(dm_density)



# Plot of metrics
df <- tibble::tribble(
  ~Model,                       ~RMSE,  ~MAE,  ~MAPE, ~CRPS,
  "M1 Naive",                   11.703, 8.778, 7.323, 6.437,
  "M2 ARIMA",                   10.488, 7.839, 6.510, 5.713,
  "M3 SARIMA",                   8.956, 6.783, 5.661, 4.892,
  "M4 SARIMAX",                  7.361, 5.650, 4.691, 4.097,
  "M5a Dummy",                   6.951, 5.315, 4.355, 3.869,
  "M5b Fourier",                 7.025, 5.380, 4.461, 3.903,
  "M6 GARCH-t",                  7.361, 5.650, 4.691, 3.945,
  "M7 GARCH-t (TTF lag-2)",      7.341, 5.630, 4.674, 4.019
)
df_long <- df |>
  pivot_longer(cols = -Model, names_to = "Metric", values_to = "Value") |>
  mutate(
    Model  = factor(Model, levels = df$Model),
    Metric = factor(Metric, levels = c("RMSE", "MAE", "MAPE", "CRPS"))
  )
ggplot(df_long, aes(x = Model, y = Value, fill = Model)) +
  geom_col(width = 0.75, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2f", Value)),
            vjust = -0.5, size = 3, colour = "white") +
  facet_wrap(~ Metric, nrow = 1, scales = "free_y", strip.position = "top") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  scale_fill_brewer(palette = "Set2") +  
  labs(
    title = "",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.background    = element_rect(fill = "grey15", colour = NA),
    panel.background   = element_rect(fill = "grey15", colour = NA),
    panel.grid.major.y = element_line(colour = "grey35", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.title         = element_text(colour = "white", face = "bold",
                                      hjust = 0.5, size = 13,
                                      margin = margin(b = 12)),
    strip.background   = element_rect(fill = "steelblue4", colour = NA),
    strip.text         = element_text(colour = "white", face = "bold",
                                      size = 11, margin = margin(4, 0, 4, 0)),
    axis.text.x        = element_text(colour = "white", angle = 45,
                                      hjust = 1, size = 8),
    axis.text.y        = element_text(colour = "white", size = 8),
    axis.ticks         = element_line(colour = "grey50"),
    plot.margin        = margin(15, 15, 10, 15)
  )
ggsave("figures/metric_bars.pdf", width = 12, height = 4.5)

