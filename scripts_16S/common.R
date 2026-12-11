project_dir <- "/home/panishevasa/airlab/pipeline"
setwd(project_dir)
raw_dir <- "/home/panishevasa/airlab/test_16S_ITS_data"
env_bin <- "/home/panishevasa/airlab/envs/amplicon/bin"
marker <- "16S"
primer_fwd <- "CCTACGGGNGGCWGCAG"
primer_rev <- "GACTACHVGGGTATCTAATCC"
taxonomy_ref <- file.path(project_dir, "refdb/silva_v144/silva_nr99_v144_toGenus_trainset.fa.gz")
species_ref <- file.path(project_dir, "refdb/silva_v144/silva_v144_assignSpecies.fa.gz")
tax_levels <- c("Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
try_rc <- FALSE
fungi_only <- FALSE

run_fastqc <- TRUE
max_ee <- c(2, 2)
trunc_len <- c(0L, 0L)
min_len <- 50L
min_reads <- 100L
min_boot <- 80L
pooling <- "pseudo"
min_overlap <- 12L
min_pilot_retention <- 0.50  # защита от ошибочных праймеров
set.seed(139)

if (!dir.exists(project_dir)) stop("Missing project directory: ", project_dir)
if (!dir.exists(raw_dir)) stop("Missing raw FASTQ directory: ", raw_dir)
if (grepl("^sms", Sys.info()[["nodename"]])) stop("Compute on a SLURM compute node, not sms")

Sys.setenv(PATH=paste(env_bin, Sys.getenv("PATH"), sep=":"))
needed <- c("dada2", "ShortRead", "Biostrings", "phyloseq", "vegan", "ggplot2")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse=", "))
cli <- c("cutadapt", if (run_fastqc) c("fastqc", "multiqc"))
if (any(!nzchar(Sys.which(cli)))) stop("Missing commands: ", paste(cli[!nzchar(Sys.which(cli))], collapse=", "))
if (!file.exists(taxonomy_ref)) stop("Missing reference FASTA: ", taxonomy_ref)
if (!is.null(species_ref) && !file.exists(species_ref)) stop("Missing SILVA species FASTA: ", species_ref)

allocated <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
if (!is.finite(allocated) || allocated < 1L) allocated <- 1L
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
ids_f <- substr(basename(fn_f), 1L, nchar(basename(fn_f)) - nchar(suffix_f))
ids_r <- substr(basename(fn_r), 1L, nchar(basename(fn_r)) - nchar(suffix_r))
if (!length(ids_f) || anyDuplicated(ids_f) || anyDuplicated(ids_r) || !setequal(ids_f, ids_r)) {
  cat("Missing R2 for:", paste(setdiff(ids_f, ids_r), collapse=", "), "\n")
  cat("Missing R1 for:", paste(setdiff(ids_r, ids_f), collapse=", "), "\n")
  stop("Incomplete or duplicated R1/R2 pairs")
}
order_f <- order(ids_f)
fn_f <- fn_f[order_f]; sample_ids <- ids_f[order_f]
fn_r <- fn_r[match(sample_ids, ids_r)]
names(fn_f) <- names(fn_r) <- sample_ids
if (!all(file.info(c(fn_f, fn_r))$size > 0)) stop("Empty FASTQ files detected")

metadata_path <- file.path(project_dir, "metadata", "samples_pnas.tsv")
published <- read.delim(metadata_path, sep="\t", na.strings="NA",
                          stringsAsFactors=FALSE, check.names=FALSE,
                          fileEncoding="UTF-8")
if (!"sample_id" %in% names(published) || anyDuplicated(published$sample_id))
  stop("Invalid sample_id in metadata")
if (!all(sample_ids %in% published$sample_id))
  stop("Metadata missing FASTQ IDs: ", paste(setdiff(sample_ids, published$sample_id), collapse=", "))
meta <- published[match(sample_ids, published$sample_id), , drop=FALSE]
rownames(meta) <- sample_ids
stopifnot(identical(meta$sample_id, sample_ids))

con <- if (grepl("\\.gz$", taxonomy_ref)) gzfile(taxonomy_ref, "rt") else file(taxonomy_ref, "rt")
ref_header <- readLines(con, n=1L, warn=FALSE); close(con)
if (!length(ref_header) || !startsWith(ref_header, ">")) stop("Reference file does not start with a FASTA header")

