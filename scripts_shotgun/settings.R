# Общие параметры shotgun-пайплайна
cfg <- list(
  results_dir = "/home/panishevasa/airlab/pipeline/results/shotgun",
  samples = "/home/panishevasa/airlab/test_shotgun_data/samples.tsv",
  events = "/home/panishevasa/airlab/test_shotgun_data/extreme_events.tsv",
  threshold_decontam = 0.5,
  permutations = 999,
  timezone = "Europe/Moscow",
  lag_hours = c(24, 72),
  weather_predictors = c("temp_c", "rh_pct", "wind_ms", "precip_mm", "pressure_hpa", "pm25", "pm10")
)

dir.create(cfg$results_dir, recursive = TRUE, showWarnings = FALSE)

read_metadata <- function(ids) {
  if (file.exists(cfg$samples)) {
    m <- read.delim(cfg$samples, na.strings = "NA", check.names = FALSE)
    m <- m[match(ids, m$sample_id), , drop = FALSE]
  } else {
    m <- data.frame(
      sample_id = ids,
      is_control = grepl("BLANK", ids)
    )
  }
  rownames(m) <- ids
  m
}
