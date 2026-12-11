# Версии инструментов ITS
source(if (file.exists("common.R")) "common.R" else "scripts_ITS/common.R")

mat <- readRDS(file.path(outdir, "taxonomy", "asv_counts_target.rds"))
versions_dir <- file.path(outdir, "versions")
dir.create(versions_dir, recursive=TRUE, showWarnings=FALSE)

cmd_version <- function(cmd, opt="--version")
  paste(system2(Sys.which(cmd), opt, stdout=TRUE), collapse=" ")

versions <- data.frame(
  tool=c("R", "FastQC", "MultiQC", "Cutadapt", "dada2", "Biostrings",
         "phyloseq", "vegan", "ggplot2", "BLASTN", "makeblastdb"),
  version=c(
    R.version.string,
    cmd_version("fastqc"),
    cmd_version("multiqc"),
    cmd_version("cutadapt"),
    as.character(packageVersion("dada2")),
    as.character(packageVersion("Biostrings")),
    as.character(packageVersion("phyloseq")),
    as.character(packageVersion("vegan")),
    as.character(packageVersion("ggplot2")),
    cmd_version("blastn", "-version"),
    cmd_version("makeblastdb", "-version")
  )
)
write_rows(versions, "versions/tool_versions.tsv")
writeLines(capture.output(sessionInfo()), file.path(versions_dir, "sessionInfo.txt"))

cat("ITS complete | samples:", nrow(mat), "| fungal ASVs:", ncol(mat),
    "| reads:", sum(mat), "\n")
