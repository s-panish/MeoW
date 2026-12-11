# Связь разнообразия 16S с погодными условиями
source(if (file.exists("common.R")) "common.R" else "scripts_16S/common.R")

alpha <- readRDS(file.path(outdir, "diversity", "alpha_diversity.rds"))
meta_for_ps <- meta[match(alpha$sample_id, meta$sample_id), , drop=FALSE]
weather_dir <- file.path(outdir, "weather")
dir.create(weather_dir, recursive=TRUE, showWarnings=FALSE)

weather_columns <- c("temp_c", "rh_pct", "wind_ms", "precip_mm",
                     "pressure_hpa", "pm25", "pm10")
weather_rows <- list()

for (field in intersect(weather_columns, names(meta_for_ps))) {
  x <- suppressWarnings(as.numeric(meta_for_ps[[field]]))
  y <- alpha$Shannon
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) >= 8 && length(unique(x[ok])) >= 3) {
    test <- stats::cor.test(x[ok], y[ok], method="spearman", exact=FALSE)
    weather_rows[[field]] <- data.frame(variable=field, n=sum(ok),
      rho=unname(test$estimate), p_value=test$p.value)
  }
}

if (length(weather_rows)) {
  result <- do.call(rbind, weather_rows)
  result$p_BH <- p.adjust(result$p_value, method="BH")
  write_rows(result, "weather/weather_shannon_spearman.tsv")
  print(result, row.names=FALSE)
} else {
  cat("Нет достаточных метеоданных для корреляций с Shannon.\n")
}

if ("extreme_event" %in% names(meta_for_ps)) {
  event <- toupper(as.character(meta_for_ps$extreme_event))
  event[event %in% c("1", "T")] <- "TRUE"
  event[event %in% c("0", "F")] <- "FALSE"
  valid <- event %in% c("TRUE", "FALSE") & is.finite(alpha$Shannon)
  if (any(valid)) {
    groups <- split(alpha$Shannon[valid], event[valid])
    summary <- data.frame(
      extreme_event=names(groups),
      n=vapply(groups, length, integer(1)),
      mean_shannon=vapply(groups, mean, numeric(1)),
      median_shannon=vapply(groups, median, numeric(1)),
      row.names=NULL
    )
    write_rows(summary, "weather/event_shannon_summary.tsv")
    print(summary, row.names=FALSE)
  }
}
