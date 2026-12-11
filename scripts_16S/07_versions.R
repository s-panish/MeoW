source(if (file.exists("common.R")) "common.R" else "scripts_16S/common.R")

mat <- readRDS(file.path(outdir, "taxonomy", "asv_counts_target.rds"))
versions_dir <- file.path(outdir, "versions")
dir.create(versions_dir, recursive=TRUE, showWarnings=FALSE)

cmd_version <- function(cmd) paste(system2(Sys.which(cmd), "--version", stdout=TRUE), collapse=" ")

versions <- data.frame(
  tool = c("R", "FastQC", "MultiQC", "Cutadapt", "dada2", "Biostrings", "phyloseq", "vegan", "ggplot2"),
  version = c(
    R.version.string,
    cmd_version("fastqc"),
    cmd_version("multiqc"),
    cmd_version("cutadapt"),
    as.character(packageVersion("dada2")),
    as.character(packageVersion("Biostrings")),
    as.character(packageVersion("phyloseq")),
    as.character(packageVersion("vegan")),
    as.character(packageVersion("ggplot2"))
  )
)

write.table(versions, file.path(versions_dir, "tool_versions.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)
writeLines(capture.output(sessionInfo()), file.path(versions_dir, "sessionInfo.txt"))

cat("16S complete | samples:", nrow(mat), "| bacterial ASVs:", ncol(mat),
    "| reads:", sum(mat), "\n")
