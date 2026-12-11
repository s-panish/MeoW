# Альфа/бета-разнообразие бактерий и архей.

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(ggplot2)
})

root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))), ".."))
setwd(root)
source("scripts_shotgun/settings.R")

out <- cfg$results_dir
diversity_dir <- file.path(out, "diversity_microbes")
dir.create(diversity_dir, recursive=TRUE, showWarnings=FALSE)

ps <- readRDS(file.path(out, "phyloseq_clean.rds"))

# В текущей таксономии Kraken2 группы бактерий и архей
# записаны в Kingdom не только как Bacteria/Archaea.
microbial_kingdoms <- c(
  "Bacteria", "Bacillati", "Pseudomonadati", "Fusobacteriati", "Thermotogati",
  "Archaea", "Methanobacteriati", "Thermoproteati", "Nanobdellati", "Promethearchaeati"
)
tax <- as(tax_table(ps), "matrix")
ps <- prune_taxa(rownames(tax)[tax[, "Kingdom"] %in% microbial_kingdoms], ps)


mat <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) mat <- t(mat)
mat <- mat[rowSums(mat) > 0, , drop=FALSE]

rel <- sweep(mat, 1, rowSums(mat), "/")

alpha <- data.frame(
  sample_id=rownames(mat),
  reads_estimated=rowSums(mat),
  Observed=rowSums(mat > 0),
  Shannon=diversity(mat, "shannon"),
  Simpson=diversity(mat, "simpson")
)

alpha$Pielou <- ifelse(
  alpha$Observed > 1,
  alpha$Shannon / log(alpha$Observed),
  NA
)

write.table(
  alpha,
  file.path(diversity_dir, "alpha_diversity.tsv"),
  sep="\t", row.names=FALSE, quote=FALSE
)

ranks <- as(tax_table(ps), "matrix")

for (rank in c("Phylum", "Family", "Genus", "Species")) {
  labels <- ranks[colnames(rel), rank]
  labels[is.na(labels) | !nzchar(labels)] <- "Unclassified"

  profile <- t(rowsum(t(rel), labels))

  write.table(
    profile,
    file.path(diversity_dir, paste0("relative_", tolower(rank), ".tsv")),
    sep="\t", quote=FALSE, col.names=NA
  )
}

if (nrow(mat) >= 3 && ncol(mat) >= 2) {

  bray <- vegdist(rel, "bray")
  jaccard <- vegdist(mat > 0, "jaccard", binary=TRUE)

  write.table(
    as.matrix(bray),
    file.path(diversity_dir, "bray_curtis.tsv"),
    sep="\t", quote=FALSE, col.names=NA
  )

  write.table(
    as.matrix(jaccard),
    file.path(diversity_dir, "jaccard.tsv"),
    sep="\t", quote=FALSE, col.names=NA
  )


  ord <- as.matrix(cmdscale(bray, k=2, add=TRUE)$points)
  if (ncol(ord) == 1) ord <- cbind(ord, 0)
    
  points <- data.frame(
    sample_id=rownames(mat),
    PCoA1=ord[,1],
    PCoA2=ord[,2]
  )

  write.table(
    points,
    file.path(diversity_dir, "pcoa.tsv"),
    sep="\t", quote=FALSE, row.names=FALSE
  )

  p <- ggplot(points, aes(PCoA1, PCoA2)) +
    geom_point(size=3) +
    geom_text(aes(label=sample_id), vjust=-0.6, size=3) +
    theme_bw()

  ggsave(
    file.path(diversity_dir, "pcoa.png"),
    p, width=7, height=5, dpi=160
  )

  if (nrow(mat) >= 4) {
    set.seed(139)

    nmds <- try(
      metaMDS(
        rel, distance="bray", k=2,
        trymax=40, autotransform=FALSE, trace=FALSE
      ),
      silent=TRUE
    )

    if (!inherits(nmds, "try-error")) {
      coords <- data.frame(
        sample_id=rownames(mat),
        scores(nmds, display="sites")
      )

      write.table(
        coords,
        file.path(diversity_dir, "nmds.tsv"),
        sep="\t", quote=FALSE, row.names=FALSE
      )
    }
  }
}

cat("Разнообразие бактерий и архей рассчитано для", nrow(mat), "образцов\n")
