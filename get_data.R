library(jsonlite)
library(dplyr)

fetch_era5 <- function(start_d, end_d) {
  url <- paste0(
    "https://archive-api.open-meteo.com/v1/archive?",
    "latitude=3.0851&longitude=101.5328", # Shah Alam, Selangor
    "&start_date=", start_d, "&end_date=", end_d,
    "&daily=precipitation_sum,temperature_2m_max,wind_speed_10m_max",
    "&timezone=Asia%2FKuala_Lumpur"
  )
  res <- fromJSON(url)
  data.frame(
    Date = as.Date(res$daily$time),
    Precipitation = res$daily$precipitation_sum,
    Max_Temp = res$daily$temperature_2m_max,
    Wind_Speed = res$daily$wind_speed_10m_max
  )
}

part1 <- fetch_era5("1975-01-01", "1999-12-31")
Sys.sleep(2)
part2 <- fetch_era5("2000-01-01", "2024-12-31")

climate_data <- bind_rows(part1, part2) %>%
  mutate(
    Year = as.numeric(format(Date, "%Y")),
    Month = as.numeric(format(Date, "%m")),
    Wind_Speed = round(Wind_Speed / 3.6, 3),
    Season = case_when(
      Month %in% c(11, 12, 1, 2, 3) ~ "Northeast Monsoon (Wet)",
      Month %in% c(5, 6, 7, 8, 9)   ~ "Southwest Monsoon (Dry)",
      TRUE                          ~ "Inter-Monsoon"
    )
  ) %>%
  select(Date, Year, Month, Precipitation, Max_Temp, Wind_Speed, Season)

saveRDS(climate_data, "malaysia_climate_50yr.rds")
cat("DONE! Saved", nrow(climate_data), "rows to STS3409_Project.\n")