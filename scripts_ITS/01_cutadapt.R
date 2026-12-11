# Удаление ITS-праймеров Cutadapt
source(if (file.exists("common.R")) "common.R" else "scripts_ITS/common.R")

trimdir <- file.path(outdir, "trimmed")
logdir <- file.path(outdir, "logs")
dir.create(trimdir, recursive=TRUE, showWarnings=FALSE)
dir.create(logdir, recursive=TRUE, showWarnings=FALSE)

trim_f <- file.path(trimdir, paste0(sample_ids, "_R1.fastq.gz"))
trim_r <- file.path(trimdir, paste0(sample_ids, "_R2.fastq.gz"))
rc_primer <- function(s) as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
linked_f <- paste0("^", primer_fwd, "...", rc_primer(primer_rev))
linked_r <- paste0("^", primer_rev, "...", rc_primer(primer_fwd))

for (i in seq_along(sample_ids)) {
  log_file <- file.path(logdir, paste0(sample_ids[i], ".cutadapt.log"))
  run_cmd("cutadapt", c("-a", linked_f, "-A", linked_r,
                        "--discard-untrimmed", "--pair-filter=any",
                        "--minimum-length", min_len, "-j", threads,
                        "-o", trim_f[i], "-p", trim_r[i], fn_f[i], fn_r[i]), log_file)
}

cut_qc <- do.call(rbind, lapply(sample_ids, function(id) {
  x <- readLines(file.path(logdir, paste0(id, ".cutadapt.log")), warn=FALSE)
  before <- get_cutadapt_n(x, "Total read pairs processed:")
  after <- get_cutadapt_n(x, "Pairs written (passing filters):")
  data.frame(sample_id=id, raw_pairs=before, trimmed_pairs=after,
             retained_pct=round(100 * after/before, 2))
}))
write_rows(cut_qc, "cutadapt_retention.tsv")
print(cut_qc, row.names=FALSE)
