# Общие настройки ITS
project_dir <- "/home/panishevasa/airlab/pipeline"
setwd(project_dir)
raw_dir <- "/home/panishevasa/airlab/test_16S_ITS_data"
env_bin <- "/home/panishevasa/airlab/envs/amplicon/bin"
marker <- "ITS"
primer_fwd <- "TAGAGGAAGTAAAAGTCGTAA"
primer_rev <- "TTYRCTRCGTTCTTCATC"
taxonomy_ref <- list.files(
  file.path(project_dir, "refdb/unite_2023_all"),
  pattern="^sh_general_release_dynamic.*\\.fasta$",
  full.names=TRUE,
  recursive=TRUE
)[1]
tax_levels <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")

run_fastqc <- TRUE
max_ee <- c(2, 2)
trunc_len <- c(0L, 0L)  # ITS переменной длины: без фиксированного обрезания
min_len <- 50L
min_reads <- 100L
min_boot <- 90L
pooling <- "pseudo"
min_overlap <- 12L
blast_min_identity <- 99
blast_min_coverage <- 85
blast_max_evalue <- 1e-20
blast_near_best_bits <- 10
blast_max_hits <- 500L
set.seed(139)

if (grepl("^sms", Sys.info()[["nodename"]])) stop("Run on a compute node, not sms")
Sys.setenv(PATH=paste(env_bin, Sys.getenv("PATH"), sep=":"))
allocated <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
if (is.na(allocated) || allocated < 1L) allocated <- 1L
threads <- min(4L, allocated)
outdir <- file.path(project_dir, "results", marker)
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

run_cmd <- function(exe, arguments, log_file) {
  dir.create(dirname(log_file), recursive=TRUE, showWarnings=FALSE)
  rc <- suppressWarnings(system2(Sys.which(exe), args=shQuote(as.character(arguments)),
                                 stdout=log_file, stderr=log_file))
  if (!identical(as.integer(rc), 0L)) {
    if (file.exists(log_file)) cat(tail(readLines(log_file, warn=FALSE), 25), sep="\n")
    stop(exe, " returned exit status ", rc, "; log: ", log_file)
  }
  invisible(rc)
}
write_matrix <- function(x, filename) {
  write.table(x, file.path(outdir, filename), sep="\t", quote=FALSE,
              col.names=NA, na="NA")
}
write_rows <- function(x, filename) {
  write.table(x, file.path(outdir, filename), sep="\t", quote=FALSE,
              row.names=FALSE, na="NA")
}
get_cutadapt_n <- function(log_lines, phrase) {
  hit <- grep(phrase, log_lines, value=TRUE, fixed=TRUE)
  if (!length(hit)) return(NA_real_)
  as.numeric(gsub(",", "", sub(".*:[[:space:]]*([0-9,]+).*", "\\1", hit[1])))
}

all_files <- list.files(raw_dir, full.names=TRUE)
suffix_f <- paste0("_1_", marker, ".fastq.gz")
suffix_r <- paste0("_2_", marker, ".fastq.gz")
fn_f <- all_files[endsWith(basename(all_files), suffix_f)]
fn_r <- all_files[endsWith(basename(all_files), suffix_r)]
ids_f <- substr(basename(fn_f), 1L, nchar(basename(fn_f))-nchar(suffix_f))
ids_r <- substr(basename(fn_r), 1L, nchar(basename(fn_r))-nchar(suffix_r))
if (!length(ids_f) || anyDuplicated(ids_f) || anyDuplicated(ids_r) || !setequal(ids_f, ids_r))
  stop("Incomplete or duplicated ITS R1/R2 pairs")
order_f <- order(ids_f)
fn_f <- fn_f[order_f]
sample_ids <- ids_f[order_f]
fn_r <- fn_r[match(sample_ids, ids_r)]
names(fn_f) <- names(fn_r) <- sample_ids

published <- read.delim(file.path(project_dir, "metadata", "samples_pnas.tsv"),
                        sep="\t", na.strings="NA", stringsAsFactors=FALSE,
                        check.names=FALSE, fileEncoding="UTF-8")
meta <- published[match(sample_ids, published$sample_id), , drop=FALSE]
rownames(meta) <- sample_ids
