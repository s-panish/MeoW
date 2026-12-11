# DADA2: денойзинг, объединение пар и удаление химер (16S)
source(if (file.exists("common.R")) "common.R" else "scripts_16S/common.R")

dada2dir <- file.path(outdir, "dada2")
dir.create(dada2dir, recursive=TRUE, showWarnings=FALSE)

filtered_dir <- file.path(outdir, "filtered")
filt_f <- setNames(file.path(filtered_dir, paste0(sample_ids, "_R1.fastq.gz")), sample_ids)
filt_r <- setNames(file.path(filtered_dir, paste0(sample_ids, "_R2.fastq.gz")), sample_ids)
filter_stats <- readRDS(file.path(outdir, "filter_stats.rds"))
kept_ids <- sample_ids[filter_stats[sample_ids, "reads.out"] >= min_reads]

err_f <- dada2::learnErrors(unname(filt_f[kept_ids]), multithread=threads)
err_r <- dada2::learnErrors(unname(filt_r[kept_ids]), multithread=threads)
saveRDS(list(err_f=err_f, err_r=err_r), file.path(dada2dir, "error_models.rds"))

derep_f <- dada2::derepFastq(unname(filt_f[kept_ids]))
derep_r <- dada2::derepFastq(unname(filt_r[kept_ids]))
names(derep_f) <- names(derep_r) <- kept_ids

dada_f <- dada2::dada(derep_f, err=err_f, pool=pooling, multithread=threads)
dada_r <- dada2::dada(derep_r, err=err_r, pool=pooling, multithread=threads)
saveRDS(list(dada_f=dada_f, dada_r=dada_r), file.path(dada2dir, "denoised_pairs.rds"))

mergers <- dada2::mergePairs(dada_f, derep_f, dada_r, derep_r,
                            minOverlap=min_overlap, maxMismatch=0)
saveRDS(mergers, file.path(dada2dir, "mergers.rds"))

get_n <- function(x) sum(dada2::getUniques(x))
merged <- vapply(mergers, get_n, numeric(1))
denoised_f <- vapply(dada_f, get_n, numeric(1))
denoised_r <- vapply(dada_r, get_n, numeric(1))
merge_in <- pmin(denoised_f, denoised_r)
merge_qc <- data.frame(sample_id=kept_ids, denoised_R1=denoised_f,
                       denoised_R2=denoised_r, merged=merged,
                       merged_pct=round(100 * merged / pmax(merge_in, 1), 2))
write_rows(merge_qc, "dada2/merge_success.tsv")
print(merge_qc, row.names=FALSE)

seqtab <- dada2::makeSequenceTable(mergers)
seqtab_nochim <- dada2::removeBimeraDenovo(seqtab, method="consensus",
                                           multithread=threads)
saveRDS(seqtab_nochim, file.path(dada2dir, "seqtab_nochim.rds"))

cat("ASVs before chimera removal:", ncol(seqtab),
    "| after:", ncol(seqtab_nochim),
    "| non-chimeric reads:", sum(seqtab_nochim), "\n")
