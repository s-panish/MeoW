source(if (file.exists("common.R")) "common.R" else "scripts_16S/common.R")

if (run_fastqc) {
  qcdir <- file.path(outdir, "fastqc")
  mqdir <- file.path(outdir, "multiqc")
  logdir <- file.path(outdir, "logs")

  dir.create(qcdir, recursive=TRUE, showWarnings=FALSE)
  dir.create(mqdir, recursive=TRUE, showWarnings=FALSE)
  dir.create(logdir, recursive=TRUE, showWarnings=FALSE)

  run_cmd("fastqc",
          c("-t", threads, "--outdir", qcdir, unname(fn_f), unname(fn_r)),
          file.path(logdir, "fastqc.log"))

  run_cmd("multiqc",
          c("--force", "--outdir", mqdir, qcdir),
          file.path(logdir, "multiqc.log"))

  cat("MultiQC:", file.path(mqdir, "multiqc_report.html"), "\n")
}