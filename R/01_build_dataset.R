
library(readxl)
library(tsibble)
library(dplyr)
library(tidyr)
library(lubridate)
library(feasts)



pun.data <- read_excel("data/raw/PUN.xlsx")
colnames(pun.data) <- c("date", "pun")
pun.data <- pun.data |> 
  mutate(date  = dmy(date),
         pun = as.numeric(gsub(",", ".", pun))) |> 
  arrange(date)
pun_ts <- pun.data |> 
  as_tsibble(index = date)



ttf.data <- read.csv("data/raw/TTF.csv", header = T, sep = ";")
ttf.data <- ttf.data |> 
  rename(ttf = "Ultimo") |>
  mutate(date = mdy(Data)) |> 
  select(date, ttf) |> 
  arrange(date)
ttf_ts <- ttf.data |> 
  as_tsibble(index = date)


eua.data <- read.csv("data/raw/EUA.csv", sep = ";")
eua.data <- eua.data |> 
  rename(eua = "Ultimo") |>
  mutate(date = mdy(Data)) |>  
  select(date, eua) |> 
  arrange(date)
eua_ts <- eua.data |> 
  as_tsibble(index = date)


meteo.data <- read.csv("data/raw/open_meteo.csv", header = T, sep = ";")
colnames(meteo.data) <- c("location", "date", "temperature", "wind", "radiation")
meteo.data <- meteo.data |> 
  mutate(date = as.Date(date)) |> 
  summarize(.by = c(location, date),
            temperature = mean(temperature),
            wind = mean(wind), 
            radiation = mean(radiation)) |> 
  pivot_wider(names_from = location,
              values_from = c(temperature, wind, radiation)) |> 
  mutate(temperature = 0.3 * temperature_0 + 0.25 * temperature_1 +
           0.15 * temperature_2 + 0.15 * temperature_3 + 0.15 * temperature_4,
         wind = 0 * wind_0 + 0.05 * wind_1 + 0.35 * wind_2 +
           0.25 * wind_3 + 0.35 * wind_4,
         radiation = 0.2 * radiation_0 + 0.15 * radiation_1 +
           0.25 * radiation_2 + 0.2 * radiation_3 + 0.2 * radiation_4) |> 
  select(date, temperature, wind, radiation) |> 
  arrange(date)
meteo_ts <- meteo.data |> 
  as_tsibble(index = date)


load.data <- read_xlsx("data/raw/load_forecast.xlsx")
load.data <- load.data |> 
  mutate(date = as.Date(date)) |> 
  summarize(.by = date,
            forecast = sum(forecast)) |> 
  select(date, forecast)
load_ts <- load.data |> 
  as_tsibble(index = date)



data <- full_join(pun_ts, ttf_ts, by = "date") |> 
  mutate(ttf_dummy = as.factor(is.na(ttf))) |> 
  fill(ttf)
levels(data$ttf_dummy) <- c("Open", "Close")
data <-  data |> 
  full_join(eua_ts, by = "date") |> 
  fill(eua) |> 
  full_join(meteo_ts, by = "date") |> 
  full_join(load_ts, by = "date")
data <- as_tsibble(data)


write.csv(data, "data/PUN_eua.csv", row.names = FALSE)