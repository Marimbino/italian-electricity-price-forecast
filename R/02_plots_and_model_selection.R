
library(tidyverse)
library(tsibble)
library(lubridate)
library(scoringRules)
library(forecast)
library(rugarch)

data <- read.csv("data/PUN_eua.csv", header = T, sep = ",")
data <- data |> 
  mutate(date = ymd(date))
data$ttf_dummy <- as.factor(data$ttf_dummy)
data <- as_tsibble(data, index = date)



# Basic Plot --------------------------------------------------------------

data.plot <- na.omit(data)
ggplot(data = data.plot, aes(x = date, y = pun)) +
  geom_line(color = "#6FA8C9", linewidth = 1) +
  geom_smooth(method = "loess", span = 0.2,
              color = "white", fill = "white",
              linewidth = 1, alpha = 0.2) +
  geom_hline(aes(yintercept = mean(pun)),
             color = "white", linewidth = 1, linetype = "dashed") +
  annotate("text",
           x = min(data.plot$date)+600,
           y = 180,
           label = paste0("Mean: ", round(mean(data.plot$pun), 2), " €/MWh"),
           color = "white", fill = "#3a3a3a",
           hjust = 1, vjust = -0.3, size = 4) +
  labs(x = "Date", y = "Price (€/MWh)") +
  theme_minimal(base_size = 13) +
  theme(
    plot.background    = element_rect(fill = "#3a3a3a", color = NA),
    panel.background   = element_rect(fill = "#3a3a3a", color = NA),
    panel.grid.major   = element_line(color = "grey55", linetype = "dashed", 
                                      linewidth = 0.3),
    panel.grid.minor   = element_blank(),
    axis.text          = element_text(color = "white"),
    axis.title         = element_text(color = "white"),
    axis.text.x        = element_text(angle = 45, hjust = 1),
    
  )



# Nadaraya-Watson to show Yearly Trend ------------------------------------

data.plot <- na.omit(data)
data.plot <- data.plot |> 
  mutate(
    date = as.Date(date),
    y = as.factor(year(date)),
    doy = yday(date)
  )
smoothed <- data.plot |> 
  group_by(y) |> 
  group_modify(~ {
    fit <- ksmooth(
      x = .x$doy,
      y = .x$pun,
      kernel = "normal",
      bandwidth = 30, 
      n.points = 365
    )
    data.frame(doy = fit$x, pun_smooth = fit$y)
  }) |> 
  ungroup()
month_breaks <- yday(as.Date(paste0("2023-", 1:12, "-01")))
month_labels <- c("Jan","Feb","Mar","Apr","May","Jun",
                  "Jul","Aug","Sep","Oct","Nov","Dec")
color <- c("2023" = "#5BB6A8",
            "2024" = "#E8D85C",
            "2025" = "#9B8FBF",
            "2026" = "#E87A6B")
ggplot(smoothed, aes(x = doy, y = pun_smooth, color = y)) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = color, name = NULL) +
  scale_x_continuous(breaks = month_breaks, labels = month_labels,
                     expand = c(0.01, 0.01)) +
  labs(x = "Month", y = "Price (€/MWh)") +
  theme_minimal(base_size = 13) +
  theme(
    plot.background    = element_rect(fill = "#3a3a3a", color = NA),
    panel.background   = element_rect(fill = "#3a3a3a", color = NA),
    panel.grid.major   = element_line(color = "grey55", linetype = "dashed", linewidth = 0.3),
    panel.grid.minor   = element_blank(),
    axis.text          = element_text(color = "white"),
    axis.title         = element_text(color = "white"),
    axis.text.x        = element_text(angle = 45, hjust = 1),
    legend.background  = element_rect(fill = "#3a3a3a", color = "white"),
    legend.text        = element_text(color = "white")
  )



# Boxplots to show Weekly Seasonality -------------------------------------

data.plot <- na.omit(data)
data.plot <- data.plot |> 
  mutate(
    date = as.Date(date),
    y = year(date),
    d = wday(date, week_start = 1, label = TRUE, abbr = TRUE,
                  locale = "C")
  ) |> 
  filter(y %in% c(2023, 2024, 2025, 2026)) |> 
  mutate(y = factor(y, levels = c("2023", "2024", "2025", "2026")))
levels_d <- c("Mon","Tue","Wed","Thu","Fri","Sat","Sun")
data.plot$d <- factor(data.plot$d, levels = levels_d)
color <- c("2023" = "#5BB6A8",
           "2024" = "#E8D85C",
           "2025" = "#9B8FBF",
           "2026" = "#E87A6B")
ggplot(data.plot, aes(x = d, y = pun, fill = y, color = y)) +
  annotate("rect",
           xmin = 0.5, xmax = 5.5,
           ymin = -Inf, ymax = Inf,
           alpha = 0.08, fill = "white") +
  geom_boxplot(
    outlier.shape = NA,
    position = position_dodge(width = 0.85),
    width = 0.75,
    alpha = 0.85,
    linewidth = 0.4
  ) +
  scale_fill_manual(values = color, name = NULL) +
  scale_color_manual(values = color, name = NULL) +
  scale_y_continuous(limits = c(50, 175),
                     breaks = seq(50, 175, 25)) +
  labs(x = "Day of week", y = "Price (€/MWh)") +
  theme_minimal(base_size = 13) +
  theme(
    plot.background    = element_rect(fill = "#3a3a3a", color = NA),
    panel.background   = element_rect(fill = "#3a3a3a", color = NA),
    panel.grid.major.y = element_line(color = "grey55", linetype = "dashed", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text          = element_text(color = "white"),
    axis.title         = element_text(color = "white"),
    legend.background  = element_rect(fill = "#3a3a3a", color = "white"),
    legend.text        = element_text(color = "white"),
    legend.direction   = "vertical",
  )




# Models ------------------------------------------------------------------

rm(list = ls()[ls()!=c("data")])



# Function to compute metrics (RMSE, MAE, MAPE, CRPS)
compute_metrics <- function(actual, forecast_mean, forecast_sd) {
  data.frame(
    RMSE = round(sqrt(mean((actual - forecast_mean)^2)), 3),
    MAE  = round(mean(abs(actual - forecast_mean)), 3),
    MAPE  = round(mean(abs((actual - forecast_mean)/actual)) * 100, 3),
    CRPS = round(mean(crps_norm(actual, mean = forecast_mean, sd = forecast_sd)), 3)
  )
}


# Basic data for basic model
y       <- ts(data$pun, frequency = 7)[1:1104] # to remove last row (NA)
n_train <- 900
n_obs   <- length(y)
n_fc    <- n_obs - n_train
y_test  <- y[(n_train + 1):n_obs]




# ============================================================
# NAIVE 1: Mean last 7 observations
# ============================================================
prev_n1    <- numeric(n_fc)
sd_n1      <- numeric(n_fc)
for (i in seq_len(n_fc)) {
  idx <- n_train + i
  vec <- y[(idx - 7):(idx - 1)]
  prev_n1[i] <- mean(vec)
  sd_n1[i]   <- sd(vec)
}
(metrics_n1 <- compute_metrics(y_test, prev_n1, sd_n1))



# ============================================================
# NAIVE 2: Last observation Lag 1
# ============================================================
prev_n2 <- numeric(n_fc)
sd_n2   <- numeric(n_fc)
for (i in seq_len(n_fc)) {
  idx <- n_train + i 
  prev_n2[i] <- y[idx - 1]
  if (i > 7) {
    past_err <- y_test[1:(i - 1)] - prev_n2[1:(i - 1)]
    sd_n2[i] <- sd(tail(past_err, 7))
  } else {
    sd_n2[i] <- sd(y[(idx - 7):(idx - 1)])
  }
}
(metrics_n2 <- compute_metrics(y_test, prev_n2, sd_n2))



# ============================================================
# NAIVE 3: Last observation Lag 7
# ============================================================
prev_n3 <- numeric(n_fc)
sd_n3   <- numeric(n_fc)
for (i in seq_len(n_fc)) {
  idx <- n_train + i
  prev_n3[i] <- y[idx - 7]
  if (i > 7) {
    past_err <- y_test[1:(i - 1)] - prev_n3[1:(i - 1)]
    sd_n3[i] <- sd(tail(past_err, 7))
  } else {
    sd_n3[i] <- sd(y[(idx - 7):(idx - 1)])
  }
}
(metrics_n3 <- compute_metrics(y_test, prev_n3, sd_n3))



# ============================================================
# ARIMA(7,0,1)
# ============================================================
prev_a1   <- numeric(n_fc)
sd_a1     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(7, 0, 1), method = "CSS",
                   fixed = c(NA, NA, 0, 0, 0, NA, NA, NA, NA))
  fc      <- forecast::forecast(fit, h = 1)
  prev_a1[i] <- as.numeric(fc$mean)
  sd_a1[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_a1 <- compute_metrics(y_test, prev_a1, sd_a1))
summary(fit)
checkresiduals(fc)
# LB fails, Significant ar1, ar2, ar6, ar7 and ma1


prev_a1.1   <- numeric(n_fc)
sd_a1.1     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(7, 0, 1), method = "CSS",
                   fixed = c(NA, NA, 0, 0, 0, NA, NA, NA, NA))
  fc      <- forecast::forecast(fit, h = 1)
  prev_a1.1[i] <- as.numeric(fc$mean)
  sd_a1.1[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_a1.1 <- compute_metrics(y_test, prev_a1.1, sd_a1.1))
summary(fit)
checkresiduals(fc)
# Even better log lik and RMSE with less parameter


# ============================================================ 
# ARIMA(1,0,7)
# ============================================================
prev_a2   <- numeric(n_fc)
sd_a2     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(1, 0, 7), method = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev_a2[i] <- as.numeric(fc$mean)
  sd_a2[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_a2 <- compute_metrics(y_test, prev_a2, sd_a2))
checkresiduals(fc)
summary(fit)
# Same as before: ma3, ma4, ma5 not significant


# ============================================================
# ARIMA(7,1,1)
# ============================================================ 
prev_a3   <- numeric(n_fc)
sd_a3     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(7, 1, 1), method = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev_a3[i] <- as.numeric(fc$mean)
  sd_a3[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_a3 <- compute_metrics(y_test, prev_a3, sd_a3))
checkresiduals(fc)
summary(fit)
# From ACF we can see a lot of seasonality left, spike at lag 7, 14, 21...


# ============================================================ 
# auto.arima -> ARIMA(2,1,2)
# ============================================================
fit <- auto.arima(y, seasonal = F)
summary(fit)

prev_a4   <- numeric(n_fc)
sd_a4     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(2, 1, 2), method = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev_a4[i] <- as.numeric(fc$mean)
  sd_a4[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_a4 <- compute_metrics(y_test, prev_a4, sd_a4))
checkresiduals(fc)
summary(fit)
# With auto.arima lower log lik (so AIC) but much higher RMSE
# auto.arima is not useful for our goal


# ============================================================
# SARIMA(1,0,1)(1,1,1)[7]
# ============================================================
prev_s1   <- numeric(n_fc)
sd_s1     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(1, 0, 1), seasonal = c(1, 1, 1), method = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev_s1[i] <- as.numeric(fc$mean)
  sd_s1[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_s1 <- compute_metrics(y_test, prev_s1, sd_s1))
checkresiduals(fc)
summary(fit)
# Better RMSE, LB, stil some spike in the ACF, sar1 not significant


# ============================================================
# SARIMA(2,0,2)(2,1,2)[7]
# ============================================================
prev_s2   <- numeric(n_fc)
sd_s2     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(2, 0, 2), seasonal = c(2, 1, 2), method = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev_s2[i] <- as.numeric(fc$mean)
  sd_s2[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_s2 <- compute_metrics(y_test, prev_s2, sd_s2))
checkresiduals(fc)
summary(fit)
# Lower RMSE, good LB, now it's important to choose the right model with
# significant parameter


# ============================================================
# SARIMA(2,0,3)(2,1,2)[7]
# ============================================================
prev_s3   <- numeric(n_fc)
sd_s3     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(2, 0, 3), seasonal = c(2, 1, 2), method = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev_s3[i] <- as.numeric(fc$mean)
  sd_s3[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_s3 <- compute_metrics(y_test, prev_s3, sd_s3))



# ============================================================
# SARIMA(2,0,2)(3,1,3)[7]
# ============================================================
prev_s4   <- numeric(n_fc)
sd_s4     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(2, 0, 3), seasonal = c(3, 1, 3), method = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev_s4[i] <- as.numeric(fc$mean)
  sd_s4[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}

(metrics_s4 <- compute_metrics(y_test, prev_s4, sd_s4))



# ============================================================
# auto.arima -> SARIMA(1,0,5)(1,1,5)[7]
# ============================================================
fit <- auto.arima(y, seasonal = T)
summary(fit) # Not seasonal, ignore for now

prev_s5   <- numeric(n_fc)
sd_s5     <- numeric(n_fc)

for (i in seq_len(n_fc)) {
  idx     <- n_train + i
  train_y <- ts(y[1:(idx - 1)], frequency = 7)
  fit     <- Arima(train_y, order = c(3, 0, 3), seasonal = c(3, 1, 3), method = "CSS")
  fc      <- forecast::forecast(fit, h = 1)
  prev_s5[i] <- as.numeric(fc$mean)
  sd_s5[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sarima5 <- compute_metrics(y_test, prev_s5, sd_s5))




# ============================================================
# XREG for the X part in SARIMAX 
# ============================================================

data <- na.omit(data)

ttf_lag1    <- c(NA, head(data$ttf, -1))
load_f      <- data$forecast
temperature <- data$temperature
wind        <- data$wind
radiation   <- data$radiation

xreg_ttf <- matrix(ttf_lag1, ncol = 1, dimnames = list(NULL, "ttf_lag1"))
xreg_ttf_meteo <- cbind(ttf_lag1, temperature, wind, radiation)
xreg_ttf_loadf <- cbind(ttf_lag1, load_f)
xreg_full <- cbind(ttf_lag1, load_f, temperature, wind, radiation)

xreg_ttf  <- xreg_ttf[-1, , drop = FALSE]
xreg_ttf_meteo <- xreg_ttf_meteo[-1, , drop = FALSE]
xreg_ttf_loadf <- xreg_ttf_loadf[-1, , drop = FALSE]
xreg_full <- xreg_full[-1, , drop = FALSE]

y_adj     <- window(y, start = time(y)[2])

n_obs_adj  <- length(y_adj)
n_train_adj <- 899
n_fc_adj    <- n_obs_adj - n_train_adj
y_test_adj  <- y_adj[(n_train_adj + 1):n_obs_adj]


# ============================================================
# SARIMAX(1,0,1)(1,1,1)[7] (TTF_lag1)
# ============================================================
prev_sx1   <- numeric(n_fc_adj)
sd_sx1     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_ttf[1:(idx - 1), , drop = FALSE]
  xreg_new  <- xreg_ttf[idx, , drop = FALSE]
  
  fit <- Arima(train_y, order = c(1, 0, 1), seasonal = c(1, 1, 1),
               xreg = xreg_tr, method = "CSS")
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev_sx1[i] <- as.numeric(fc$mean)
  sd_sx1[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sx1 <- compute_metrics(y_test_adj, prev_sx1, sd_sx1))


# ============================================================
# SARIMAX(2,0,2)(2,1,2)[7] (TTF_lag1)
# ============================================================
prev_sx1.1   <- numeric(n_fc_adj)
sd_sx1.1     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_ttf[1:(idx - 1), , drop = FALSE]
  xreg_new  <- xreg_ttf[idx, , drop = FALSE]
  
  fit <- Arima(train_y, order = c(2, 0, 2), seasonal = c(2, 1, 2),
               xreg = xreg_tr, method = "CSS")
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev_sx1.1[i] <- as.numeric(fc$mean)
  sd_sx1.1[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sx1.1 <- compute_metrics(y_test_adj, prev_sx1.1, sd_sx1.1))


# ============================================================
# SARIMAX(2,0,2)(3,1,3)[7] (TTF_lag1)
# ============================================================
prev_sx1.2   <- numeric(n_fc_adj)
sd_sx1.2     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_ttf[1:(idx - 1), , drop = FALSE]
  xreg_new  <- xreg_ttf[idx, , drop = FALSE]
  
  fit <- Arima(train_y, order = c(2, 0, 2), seasonal = c(3, 1, 3),
               xreg = xreg_tr, method = "CSS")
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev_sx1.2[i] <- as.numeric(fc$mean)
  sd_sx1.2[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sx1.2 <- compute_metrics(y_test_adj, prev_sx1.2, sd_sx1.2))



# ============================================================
# SARIMAX(2,0,2)(2,1,2)[7] (TTF_lag1, temp, wind, radiation)
# ============================================================
prev_sx2   <- numeric(n_fc_adj)
sd_sx2     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_ttf_meteo[1:(idx - 1), , drop = FALSE]
  xreg_new  <- xreg_ttf_meteo[idx, , drop = FALSE]
  
  fit <- Arima(train_y, order = c(2, 0, 2), seasonal = c(2, 1, 2),
               xreg = xreg_tr, method = "CSS")
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev_sx2[i] <- as.numeric(fc$mean)
  sd_sx2[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sx2 <- compute_metrics(y_test_adj, prev_sx2, sd_sx2))



# ============================================================
# SARIMAX(2,0,2)(2,1,2)[7] (TTF_lag1, load_f)
# ============================================================
prev_sx3   <- numeric(n_fc_adj)
sd_sx3     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_ttf_loadf[1:(idx - 1), , drop = FALSE]
  xreg_new  <- xreg_ttf_loadf[idx, , drop = FALSE]
  
  fit <- Arima(train_y, order = c(2, 0, 2), seasonal = c(2, 1, 2),
               xreg = xreg_tr, method = "CSS")
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev_sx3[i] <- as.numeric(fc$mean)
  sd_sx3[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sx3 <- compute_metrics(y_test_adj, prev_sx3, sd_sx3))



# ============================================================
# SARIMAX(2,0,2)(2,1,2)[7] (TTF_lag1, load_f, temp, wind, radiation)
# ============================================================
prev_sx4   <- numeric(n_fc_adj)
sd_sx4     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_full[1:(idx - 1), , drop = FALSE]
  xreg_new  <- xreg_full[idx, , drop = FALSE]
  
  fit <- Arima(train_y, order = c(2, 0, 2), seasonal = c(2, 1, 2),
               xreg = xreg_tr, method = "CSS")
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev_sx4[i] <- as.numeric(fc$mean)
  sd_sx4[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sx4 <- compute_metrics(y_test_adj, prev_sx4, sd_sx4))
checkresiduals(fc)
summary(fit)



# ============================================================
# SARIMAX(1,0,2)(2,1,1)[7] (full - temperature) (sar1=0!)
# ============================================================
prev_sx5   <- numeric(n_fc_adj)
sd_sx5     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_full[1:(idx - 1), c(1, 2, 4, 5), drop = FALSE]
  xreg_new  <- xreg_full[idx, c(1, 2, 4, 5), drop = FALSE]
  
  fit <- forecast::Arima(train_y, order = c(1, 0, 2), seasonal = c(2, 1, 1),
               xreg = xreg_tr, method = "CSS", 
               fixed=c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA))
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev_sx5[i] <- as.numeric(fc$mean)
  sd_sx5[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sx5 <- compute_metrics(y_test_adj, prev_sx5, sd_sx5))
checkresiduals(fc)
summary(fit)




# ============================================================
# SARIMAX(try)[7] 
# ============================================================
prev_sx6   <- numeric(n_fc_adj)
sd_sx6     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_full[1:(idx - 1), , drop = FALSE]
  xreg_new  <- xreg_full[idx, , drop = FALSE]
  
  fit <- forecast::Arima(train_y, order = c(1, 0, 2), seasonal = c(2, 1, 1),
                         xreg = xreg_tr, method = "CSS", 
                         fixed=c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA, NA))
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev_sx6[i] <- as.numeric(fc$mean)
  sd_sx6[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sx6 <- compute_metrics(y_test_adj, prev_sx6, sd_sx6))
checkresiduals(fc)
summary(fit)




# SARIMAX(1,0,2)(2,1,1)(sar1=0!)(ttf_lag1, load_f, wind, radiation) -------

prev_sx5   <- numeric(n_fc_adj)
sd_sx5     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_full[1:(idx - 1), c(1, 2, 4, 5), drop = FALSE]
  xreg_new  <- xreg_full[idx, c(1, 2, 4, 5), drop = FALSE]
  
  fit <- forecast::Arima(train_y, order = c(1, 0, 2), seasonal = c(2, 1, 1),
                         xreg = xreg_tr, method = "CSS", 
                         fixed=c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA))
  fc  <- forecast::forecast(fit, h = 1, xreg = xreg_new)
  
  prev_sx5[i] <- as.numeric(fc$mean)
  sd_sx5[i]   <- (fc$upper[1, 2] - fc$lower[1, 2]) / (2 * qnorm(0.975))
}
(metrics_sx5 <- compute_metrics(y_test_adj, prev_sx5, sd_sx5))
checkresiduals(fc)
summary(fit)

# ARCH effects
Box.test(fc$residuals^2, lag = 14)
MTS::archTest(fc$residuals, lag = 21)


# SARIMAX(1,0,2)(2,1,1)-GARCH (sar1=0!)(ttf_lag1, load_f, wind, radiation)
garch_spec <- ugarchspec(
  variance.model  = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model      = list(armaOrder = c(0, 0), include.mean = FALSE),
  distribution.model = "norm"
)

prev_sg1   <- numeric(n_fc_adj)
sd_sg1     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_full[1:(idx - 1), c(1,2,4,5), drop = FALSE]
  xreg_new  <- xreg_full[idx, c(1,2,4,5), drop = FALSE]
  
  # SARIMAX
  fit_arima <- forecast::Arima(train_y, order = c(1, 0, 2), seasonal = c(2, 1, 1),
                         xreg = xreg_tr, method = "CSS", 
                         fixed=c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA))
  fc_arima  <- forecast::forecast(fit_arima, h = 1, xreg = xreg_new)
  prev_sg1[i] <- as.numeric(fc_arima$mean)
  
  # GARCH 
  resid_arima <- as.numeric(residuals(fit_arima))
  fit_garch   <- tryCatch(
    ugarchfit(garch_spec, data = resid_arima, solver = "hybrid"),
    error = function(e) NULL
  )
  
  if (!is.null(fit_garch)) {
    fc_garch   <- ugarchforecast(fit_garch, n.ahead = 1)
    sd_sg1[i]  <- as.numeric(sigma(fc_garch))
  } else {
    sd_sg1[i] <- sd(resid_arima)
  }
}
(metrics_sg1 <- compute_metrics(y_test_adj, prev_sg1, sd_sg1))
fit_garch
checkresiduals(residuals(fit_garch))
res.garch11 <- residuals(fit_garch)
std.res.garch11 <- res.garch11/sigma(fit_garch)

# No more arch effects
Box.test(std.res.garch11^2)
MTS::archTest(std.res.garch11)


# better to use std distribution
garch_spec_std <- ugarchspec(
  variance.model  = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model      = list(armaOrder = c(0, 0), include.mean = FALSE),
  distribution.model = "std"
)

prev_sg2   <- numeric(n_fc_adj)
sd_sg2     <- numeric(n_fc_adj)

for (i in seq_len(n_fc_adj)) {
  idx       <- n_train_adj + i
  train_y   <- ts(y_adj[1:(idx - 1)], frequency = 7)
  xreg_tr   <- xreg_full[1:(idx - 1), c(1,2,4,5), drop = FALSE]
  xreg_new  <- xreg_full[idx, c(1,2,4,5), drop = FALSE]
  
  # SARIMAX
  fit_arima <- forecast::Arima(train_y, order = c(1, 0, 2), seasonal = c(2, 1, 1),
                               xreg = xreg_tr, method = "CSS", 
                               fixed=c(NA, NA, NA, 0, NA, NA, NA, NA, NA, NA))
  fc_arima  <- forecast::forecast(fit_arima, h = 1, xreg = xreg_new)
  prev_sg2[i] <- as.numeric(fc_arima$mean)
  
  # GARCH 
  resid_arima <- as.numeric(residuals(fit_arima))
  fit_garch   <- tryCatch(
    ugarchfit(garch_spec_std, data = resid_arima, solver = "hybrid"),
    error = function(e) NULL
  )
  
  if (!is.null(fit_garch)) {
    fc_garch   <- ugarchforecast(fit_garch, n.ahead = 1)
    sd_sg2[i]  <- as.numeric(sigma(fc_garch))
  } else {
    sd_sg2[i] <- sd(resid_arima)
  }
}
(metrics_sg2 <- compute_metrics(y_test_adj, prev_sg2, sd_sg2))
fit_garch
checkresiduals(residuals(fit_garch))
res.garch11 <- residuals(fit_garch)
std.res.garch11 <- res.garch11/sigma(fit_garch)

# No more arch effects
Box.test(std.res.garch11^2)
MTS::archTest(std.res.garch11)

# distribution.model = "std" is better.
# Final model:
# SARIMAX(1,0,2)(2,1,1)(sar1=0!)(ttf_lag1, load_f, wind,radiation)-GARCH(1,1)(std)







