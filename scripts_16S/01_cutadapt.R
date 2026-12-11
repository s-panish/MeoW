# Удаление праймеров 16S
source(if (file.exists("common.R")) "common.R" else "scripts_16S/common.R")

trimdir <- file.path(outdir, "trimmed")
logdir <- file.path(outdir, "logs")
dir.create(trimdir, recursive=TRUE, showWarnings=FALSE)
dir.create(logdir, recursive=TRUE, showWarnings=FALSE)

rc <- function(s) as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
linked_f <- paste0("^", primer_fwd, "...", rc(primer_rev))
linked_r <- paste0("^", primer_rev, "...", rc(primer_fwd))

for (i in seq_along(sample_ids)) {
  id <- sample_ids[i]
  cat("Cutadapt:", i, "/", length(sample_ids), id, "\n")
  run_cmd("cutadapt", c(
    "-a", linked_f, "-A", linked_r,
    "--discard-untrimmed", "--pair-filter=any",
    "--minimum-length", min_len, "-j", threads,
    "-o", file.path(trimdir, paste0(id, "_R1.fastq.gz")),
    "-p", file.path(trimdir, paste0(id, "_R2.fastq.gz")),
    fn_f[i], fn_r[i]
  ), file.path(logdir, paste0(id, ".cutadapt.log")))
}

cut_qc <- do.call(rbind, lapply(sample_ids, function(id) {
  x <- readLines(file.path(logdir, paste0(id, ".cutadapt.log")), warn=FALSE)
  before <- get_cutadapt_n(x, "Total read pairs processed:")
  after <- get_cutadapt_n(x, "Pairs written (passing filters):")
  data.frame(sample_id=id, raw_pairs=before, trimmed_pairs=after,
             retained_pct=round(100 * after / before, 2))
}))
write_rows(cut_qc, "cutadapt_retention.tsv")
print(cut_qc, row.names=FALSE)
cat("Median Cutadapt retention:", median(cut_qc$retained_pct), "%\n")
