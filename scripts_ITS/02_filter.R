# Фильтрация ITS по качеству (без фиксированного truncLen)
source(if (file.exists("common.R")) "common.R" else "scripts_ITS/common.R")

trimdir <- file.path(outdir, "trimmed")
filtered_dir <- file.path(outdir, "filtered")
dir.create(filtered_dir, recursive=TRUE, showWarnings=FALSE)

trim_f <- file.path(trimdir, paste0(sample_ids, "_R1.fastq.gz"))
trim_r <- file.path(trimdir, paste0(sample_ids, "_R2.fastq.gz"))
filt_f <- file.path(filtered_dir, paste0(sample_ids, "_R1.fastq.gz"))
filt_r <- file.path(filtered_dir, paste0(sample_ids, "_R2.fastq.gz"))

filter_stats <- dada2::filterAndTrim(trim_f, filt_f, trim_r, filt_r,
  truncLen=trunc_len, maxN=0, maxEE=max_ee, truncQ=2,
  minLen=min_len, rm.phix=TRUE, compress=TRUE,
  multithread=threads, verbose=TRUE)
rownames(filter_stats) <- sample_ids
saveRDS(filter_stats, file.path(outdir, "filter_stats.rds"))
write_matrix(filter_stats, "filter_stats.tsv")
print(filter_stats)
cat("Retained after filtering:",
    round(100 * sum(filter_stats[, "reads.out"]) / sum(filter_stats[, "reads.in"]), 1),
    "% | samples:", sum(filter_stats[, "reads.out"] >= min_reads),
    "/", length(sample_ids), "\n")
