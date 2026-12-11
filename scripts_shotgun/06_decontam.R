# Контроль фоновой контаминации и исключение бланков из анализа.
suppressPackageStartupMessages({
  library(phyloseq)
  library(decontam)
})

root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))), ".."))
setwd(root)
source("scripts_shotgun/settings.R")
out <- cfg$results_dir

counts <- as.matrix(read.delim(file.path(out, "bracken_species_counts.tsv"), row.names=1, check.names=FALSE))
storage.mode(counts) <- "numeric"
taxa <- as.matrix(read.delim(file.path(out, "bracken_taxonomy.tsv"), row.names=1, check.names=FALSE))
meta <- read_metadata(rownames(counts))
meta$is_control <- toupper(as.character(meta$is_control)) == "TRUE"

ps <- phyloseq(otu_table(counts, taxa_are_rows=FALSE),
              tax_table(taxa), sample_data(meta))
saveRDS(ps, file.path(out, "phyloseq_raw.rds"))

if (sum(meta$is_control) >= 2 && sum(!meta$is_control) >= 2) {
  result <- isContaminant(ps, method="prevalence", neg="is_control",
                          threshold=cfg$threshold_decontam)
  write.table(data.frame(taxon_id=rownames(result), result),
              file.path(out, "decontam_scores.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
  ps <- prune_taxa(!result[taxa_names(ps), "contaminant"], ps)
  cat("Исключено потенциальных контаминантов:", sum(result$contaminant), "\n")
} else {
  cat("decontam пропущен: недостаточно проб или контролей\n")
}

# Состав бланков сохраняем отдельно до фильтрации.
write.table(counts[meta$is_control, , drop=FALSE], file.path(out, "blank_species_counts.tsv"),
            sep="\t", quote=FALSE, col.names=NA)
ps <- prune_samples(!sample_data(ps)$is_control, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
saveRDS(ps, file.path(out, "phyloseq_clean.rds"))
write.table(as(otu_table(ps), "matrix"), file.path(out, "counts_clean.tsv"),
            sep="\t", quote=FALSE, col.names=NA)
write.table(as(tax_table(ps), "matrix"), file.path(out, "taxonomy_clean.tsv"),
            sep="\t", quote=FALSE, col.names=NA)
cat("Биологических проб:", nsamples(ps), "| таксонов:", ntaxa(ps), "\n")
