
library(vars)
library(MTS)
library(tseries)
library(lmtest)

raw <- read.csv("data/PUN_eua.csv", stringsAsFactors = T)
raw$date <- as.Date(raw$date)

future_X <- raw[is.na(raw$pun), c("date", "wind", "radiation", "forecast")]

data <- raw[!is.na(raw$pun) & !is.na(raw$ttf) & !is.na(raw$eua), ]

data$rpun <- c(NA, 100 * diff(log(data$pun)))
data$rttf <- c(NA, 100 * diff(log(data$ttf)))
data$reua <- c(NA, 100 * diff(log(data$eua)))
data <- data[-1, ]

endog_names <- c("rpun", "rttf", "reua")
exog_names  <- c("wind", "radiation", "forecast")

summary(data[, endog_names])
apply(data[, endog_names], 2, sd)
# Different levels of volatility

par(mfrow = c(3, 1), mar = c(3, 4, 2, 1))
plot(data$date, data$rpun, type = "l", ylab = "rpun (%)", main = "PUN log-returns")
plot(data$date, data$rttf, type = "l", ylab = "rttf (%)", main = "TTF log-returns")
plot(data$date, data$reua, type = "l", ylab = "reua (%)", main = "EUA log-returns")
par(mfrow = c(1, 1))

round(cor(data[, endog_names]), 3)

# Stationarity test
adf_results <- sapply(data[, c(endog_names, exog_names)],
                      function(x) adf.test(x)$p.value)
round(adf_results, 4)


# VAR (VAR Select and VAR Model) ------------------------------------------

lag_sel <- VARselect(data[, endog_names], lag.max = 10, type = "const")
lag_sel$selection
# 7 for AIC, HQ and FPE. 6 for SC (most parsimonious)
# choose 7 because it makes sense with the weekly seasonality


var_mod <- vars::VAR(data[, endog_names], p = 7, type = "const")
summary(var_mod)


# Granger Test ------------------------------------------------------------

print(grangertest(rpun ~ rttf, data = data, order = 7))
# TTF Granger-cause PUN

print(grangertest(rpun ~ reua, data = data, order = 7))
# EUA Granger-cause PUN

print(grangertest(rttf ~ rpun, data = data, order = 7))
# PUN Do Not Granger-cause TTF

print(grangertest(reua ~ rpun, data = data, order = 7))
# PUN Do Not Granger-cause EUA

# So gas and carbon help to predict the PUN, but not the other way around
# (makes sense, the italian market is too small to move TTF or EUA prices)


joint_test <- vars::causality(var_mod, cause = c("rttf", "reua"))
joint_test$Granger
# H0: rttf and reua together do not Granger-cause rpun
# p-value very small, we reject H0



# IRF ---------------------------------------------------------------------

# response of each variable to a 1 sd shock
ir <- vars::irf(var_mod, n.ahead = 10, ortho = TRUE,
                boot = TRUE, runs = 200, ci = 0.95)
plot(ir, lwd = 2)
# TTF shock -> PUN goes up (about 1-1.5% the first day), peak after 1-2 days
# and then it goes back to zero in about a week
# EUA shock -> PUN goes up too but less than with gas, lasts a bit longer
# PUN shock -> no effect on TTF and EUA (same result of the granger test)
# own shocks go to zero, ok with stationarity



# FEVD --------------------------------------------------------------------

# share of the forecast error variance explained by each variable

vd <- fevd(var_mod, n.ahead = 10)
plot(vd)
print(round(vd$rpun, 3))
print(round(vd$rttf, 3))
print(round(vd$reua, 3))
# most of the PUN variance still comes from its own shocks (renewables,
# demand...), this is why we try the VARX below with wind, radiation and load



# Diagnostics -------------------------------------------------------------

plot(var_mod)

# H0: residual cross-correlation matrices are jointly zero up to lag m.
res_var <- residuals(var_mod)
mq(res_var, lag = 24, adj = 66)
# No auto- cross-correlation up to lag 8



# Refinement --------------------------------------------------------------

var_mts <- MTS::VAR(data[, endog_names], p = 7)
var_ref <- refVAR(var_mts, thres = 1.00) # More parsimonious

round(var_mts$aic, 4); round(var_mts$bic, 4)
round(var_ref$aic, 4); round(var_ref$bic, 4)



# Forecast ----------------------------------------------------------------

H <- 8 # forecast horizon

fc_var     <- VARpred(var_mts, H)
fc_var_ref <- VARpred(var_ref, H)

fc_var$pred
fc_var_ref$pred

sample_means <- colMeans(data[, endog_names])
round(sample_means, 4)
# Both forecast paths converge to the sample means as h grows (stationarity)

sample_sd <- apply(data[, endog_names], 2, sd)
round(sample_sd, 4)
fc_var_ref$se.err




# VARX --------------------------------------------------------------------

#   - wind speed forecast       -> drives wind generation and hence supply    
#   - solar radiation forecast  -> drives PV generation and hence supply      
#   - load forecast             -> drives demand                              

X_in <- as.matrix(data[, exog_names])

# standardize X, so each coefficient is the effect (in % returns) of a
# 1 sd change of the regressor
X_in_std <- scale(X_in)
X_means  <- attr(X_in_std, "scaled:center")
X_sds    <- attr(X_in_std, "scaled:scale")

varx_mod <- vars::VAR(data[, endog_names], p = 7,
                      type = "const", exogen = X_in_std)
summary(varx_mod)
# For rpun:
# wind      -3.13990    0.26771 -11.729  < 2e-16 ***
# radiation -1.14290    0.26636  -4.291 1.94e-05 ***
# forecast   4.24347    0.30916  13.726  < 2e-16 ***



# IRF ---------------------------------------------------------------------

ir_x <- vars::irf(varx_mod, n.ahead = 10, ortho = TRUE,
                  boot = TRUE, runs = 200, ci = 0.95)
plot(ir_x, lwd = 2)



# FEVD --------------------------------------------------------------------

vd_x <- fevd(varx_mod, n.ahead = 10)
plot(vd_x)



# Diagnostics -------------------------------------------------------------

res_varx <- residuals(varx_mod)
mq(res_varx, lag = 24, adj = 75)
vars::arch.test(varx_mod, lags.multi = 5)

# compare the residual covariance matrices of VAR and VARX
Sigma_var  <- summary(var_mod)$covres
Sigma_varx <- summary(varx_mod)$covres
det_var  <- det(Sigma_var)
det_varx <- det(Sigma_varx)
cat("Generalised variance reduction (det Sigma):",
    round(1 - det_varx/det_var, 4), "\n")
# e.g. 0.30 = the exogenous variables reduce the residual variance by 30%
# with respect to the VAR



# Refinement --------------------------------------------------------------

varx_mts <- MTS::VARX(zt = data[, endog_names], p = 7,
                      xt = X_in_std, m = 0)
varx_mts_ref <- refVARX(varx_mts, thres = 1.00)

X_future_raw <- as.matrix(future_X[, exog_names])
X_future_std <- scale(X_future_raw,
                      center = X_means,
                      scale  = X_sds)

X_path_std <- matrix(rep(X_future_std, each = H),
                     nrow = H, ncol = length(exog_names),
                     dimnames = list(NULL, exog_names))

fc_varx <- predict(varx_mod, n.ahead = H, dumvar = X_path_std, ci = 0.95)
fc_varx$fcst$rpun
fc_varx

fc_varx_mts <- VARXpred(varx_mts, newxt = X_path_std, hstep = H)
fc_varx_mts$pred

rmse_var  <- sqrt(colMeans(res_var^2))
rmse_varx <- sqrt(colMeans(res_varx^2))
gain      <- 1 - rmse_varx / rmse_var

(cmp <- rbind(VAR  = rmse_var,
             VARX = rmse_varx,
             "% reduction" = round(100 * gain, 2)))
