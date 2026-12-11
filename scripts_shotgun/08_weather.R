# События и метеофакторы: расчёты выполняются только при наличии реальных метаданных.
suppressPackageStartupMessages({
  library(vegan)
})

root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))), ".."))
setwd(root)
source("scripts_shotgun/settings.R")
out <- cfg$results_dir
mat <- as.matrix(read.delim(file.path(out, "counts_clean.tsv"), row.names=1, check.names=FALSE))
meta <- read_metadata(rownames(mat))
storage.mode(mat) <- "numeric"
meta <- meta[rownames(mat), , drop=FALSE]
if (!all(c("site_id", "datetime_start", "datetime_end") %in% names(meta))) {
  write.table(data.frame(step="weather", status="skipped", reason="Нет метеометаданных"),
              file.path(out, "weather_analysis_status.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
  cat("Метеоанализ пропущен: нет данных о погоде и времени отбора\n")
  quit(save="no", status=0)
}
rel <- sweep(mat, 1, rowSums(mat), "/")
alpha <- read.delim(file.path(out, "diversity", "alpha_diversity.tsv"))
rownames(alpha) <- alpha$sample_id

status <- data.frame(step=character(), status=character(), reason=character())
mark <- function(step, state, reason="") {
  status <<- rbind(status, data.frame(step=step, status=state, reason=reason))
}
parse_time <- function(x) as.POSIXct(x, format="%Y-%m-%dT%H:%M", tz=cfg$timezone)
meta$event_group <- NA_character_
meta$event_type <- NA_character_
meta$matched_events <- NA_character_

# Важное условие: не считаем «фон» без официально определённых событий.
if (file.exists(cfg$events)) {
  events <- read.delim(cfg$events, na.strings="NA")
  if (nrow(events)) {
    start <- parse_time(events$start)
    end <- parse_time(events$end)
    t0 <- parse_time(meta$datetime_start)
    t1 <- parse_time(meta$datetime_end)
    meta$event_group <- ifelse(is.na(t0) | is.na(t1), "unassigned", "background")
    for (i in which(!is.na(t0) & !is.na(t1))) {
      site <- if (is.na(meta$site_id[i])) events$site_id=="ALL" else
        events$site_id %in% c("ALL", meta$site_id[i])
      site[is.na(site)] <- FALSE
      during <- site & start < t1[i] & end > t0[i]
      lag <- as.numeric(difftime(t0[i], end, units="hours"))
      early <- site & lag >= 0 & lag < cfg$lag_hours[1]
      late <- site & lag >= cfg$lag_hours[1] & lag < cfg$lag_hours[2]
      matched <- if (any(during)) which(during) else if (any(early)) which(early) else which(late)
      if (!length(matched)) next
      meta$event_group[i] <- if (any(during)) "during" else if (any(early))
        paste0("post_0_", cfg$lag_hours[1], "h") else
        paste0("post_", cfg$lag_hours[1], "_", cfg$lag_hours[2], "h")
      meta$event_type[i] <- paste(unique(events$event_type[matched]), collapse=";")
      meta$matched_events[i] <- paste(unique(events$event_id[matched]), collapse=";")
    }
    mark("event_matching", "ok")
  } else mark("event_matching", "skipped", "В таблице событий нет строк")
} else mark("event_matching", "skipped", "Нет проверенного файла событий")
write.table(meta, file.path(out, "metadata_with_events.tsv"), sep="\t", quote=FALSE, row.names=FALSE, na="NA")

# PERMANOVA по периодам «фон / событие / восстановление».
idx <- which(!is.na(meta$event_group) & meta$event_group!="unassigned")
groups <- meta$event_group[idx]
if (length(idx)>=6 && length(unique(groups))>=2 && all(table(groups)>=2) &&
    any(groups!="background")) {
  d <- vegdist(rel[idx,,drop=FALSE], "bray")
  dat <- meta[idx,,drop=FALSE]
  dat$event_group <- factor(dat$event_group)
  conf <- character()
  aliased <- FALSE
  for (nm in c("season", "extraction_batch", "library_batch")) {
    if (!nm %in% names(dat) || anyNA(dat[[nm]]) || length(unique(dat[[nm]]))<2) next
    terms <- c("event_group", conf, nm)
    mm <- model.matrix(reformulate(terms), data=dat)
    if (qr(mm)$rank < ncol(mm)) aliased <- TRUE
    else if (ncol(mm) <= nrow(dat)-3) conf <- c(conf, nm)
  }
  if (!aliased) {
    formula <- reformulate(c("event_group", conf), response="d")
    perm <- adonis2(formula, data=dat, permutations=cfg$permutations, by="margin")
    write.table(data.frame(term=rownames(perm), perm), file.path(out, "permanova_events.tsv"),
                sep="\t", quote=FALSE, row.names=FALSE)
    bd <- permutest(betadisper(d, dat$event_group), permutations=cfg$permutations)
    write.table(as.data.frame(bd$tab), file.path(out, "betadisper_events.tsv"),
                sep="\t", quote=FALSE, col.names=NA)
    mark("PERMANOVA", "ok", paste("Поправка на:", paste(conf,collapse=", ")))
  } else mark("PERMANOVA", "skipped", "Событие неотделимо от сезона или партии")
} else mark("PERMANOVA", "skipped", "Нет сопоставимых фоновых/событийных групп")

# Ограниченная ординация по непрерывным измеренным факторам (Hellinger-RDA).
for (name in intersect(cfg$weather_predictors, names(meta))) {
  meta[[name]] <- suppressWarnings(as.numeric(meta[[name]]))
}
predictors <- intersect(cfg$weather_predictors, names(meta))
predictors <- predictors[vapply(predictors, function(n) sum(is.finite(meta[[n]])) >= 8 &&
                           length(unique(meta[[n]][is.finite(meta[[n]])])) >= 3, logical(1))]
predictors <- head(predictors, max(0, floor((nrow(meta)-4)/3)))
if (length(predictors)) {
  idx <- which(complete.cases(meta[,predictors,drop=FALSE]))
  if (length(idx) >= length(predictors)+6) {
    dat <- meta[idx,,drop=FALSE]
    for (n in predictors) dat[[n]] <- as.numeric(scale(dat[[n]]))
    Y <- sqrt(rel[idx,,drop=FALSE])
    f <- reformulate(predictors, response="Y")
    fit <- rda(f, data=dat)
    test <- anova.cca(fit, by="margin", permutations=cfg$permutations)
    saveRDS(fit, file.path(out, "weather_rda.rds"))
    write.table(data.frame(term=rownames(test), test), file.path(out, "weather_rda_tests.tsv"),
                sep="\t", row.names=FALSE, quote=FALSE)
    dat$Shannon <- alpha[rownames(dat), "Shannon"]
    lmfit <- lm(reformulate(predictors, response="Shannon"), data=dat)
    co <- summary(lmfit)$coefficients
    write.table(data.frame(term=rownames(co), co), file.path(out,"shannon_weather_regression.tsv"),
                sep="\t", row.names=FALSE, quote=FALSE)
    mark("weather_RDA", "ok", paste(predictors, collapse=", "))
  } else mark("weather_RDA", "skipped", "Недостаточно полных наблюдений")
} else mark("weather_RDA", "skipped", "Нет пригодных числовых метеоданных")

# Поисковая корреляция родов с погодой: не причинный вывод.
if (length(predictors) && nrow(meta) >= 8) {
  genus <- as.matrix(read.delim(file.path(out, "diversity", "relative_genus.tsv"), row.names=1, check.names=FALSE))
  genus <- genus[, head(order(colMeans(genus), decreasing=TRUE), 40), drop=FALSE]
  res <- list()
  for (p in predictors) for (taxon in colnames(genus)) {
    keep <- which(is.finite(meta[[p]]) & is.finite(genus[,taxon]))
    if (length(keep)<8 || mean(genus[keep,taxon]>0)<0.1 ||
        length(unique(genus[keep,taxon]))<3) next
    t <- suppressWarnings(cor.test(genus[keep,taxon], meta[[p]][keep], method="spearman", exact=FALSE))
    res[[length(res)+1]] <- data.frame(taxon=taxon, predictor=p, rho=unname(t$estimate),
                                        p_value=t$p.value, n=length(keep))
  }
  if (length(res)) {
    tab <- do.call(rbind, res)
    tab$p_adj_BH <- p.adjust(tab$p_value, "BH")
    write.table(tab, file.path(out,"taxa_weather_correlations_exploratory.tsv"),
                sep="\t", quote=FALSE, row.names=FALSE)
    mark("taxa_weather_correlations", "ok", "Описательная проверка с BH")
  }
}
write.table(status, file.path(out, "weather_analysis_status.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(status)
