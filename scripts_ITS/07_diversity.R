# Разнообразие и таксономический состав грибов (ITS)
source(if (file.exists("common.R")) "common.R" else "scripts_ITS/common.R")

ps <- readRDS(file.path(outdir, "taxonomy", "phyloseq.rds"))
divdir <- file.path(outdir, "diversity")
dir.create(divdir, recursive=TRUE, showWarnings=FALSE)

mat <- as(phyloseq::otu_table(ps), "matrix")
if (phyloseq::taxa_are_rows(ps)) mat <- t(mat)
tax_target <- as(phyloseq::tax_table(ps), "matrix")
meta_for_ps <- as(phyloseq::sample_data(ps), "data.frame")
meta_for_ps <- meta_for_ps[rownames(mat), , drop=FALSE]

rel <- sweep(mat, 1, rowSums(mat), "/")
alpha <- data.frame(
  sample_id=rownames(mat), reads=rowSums(mat),
  Observed=rowSums(mat > 0),
  Shannon=vegan::diversity(mat, "shannon"),
  Simpson=vegan::diversity(mat, "simpson")
)
alpha$Pielou <- ifelse(alpha$Observed > 1,
                       alpha$Shannon / log(alpha$Observed), NA_real_)
for (field in intersect(c("site_type", "sampling_date", "altitude_min_m",
                          "altitude_max_m", "air_volume_m3", "dna_yield_ng_m3"),
                        names(meta_for_ps))) {
  alpha[[field]] <- meta_for_ps[[field]][match(alpha$sample_id, rownames(meta_for_ps))]
}
write_rows(alpha, "diversity/alpha_diversity.tsv")
saveRDS(alpha, file.path(divdir, "alpha_diversity.rds"))
write_matrix(rel, "diversity/asv_relative_abundance.tsv")

p_alpha <- ggplot2::ggplot(alpha, ggplot2::aes(x=reorder(sample_id, Observed), y=Observed)) +
  ggplot2::geom_col(fill="steelblue") + ggplot2::coord_flip() +
  ggplot2::theme_bw() +
  ggplot2::labs(title="ITS: Observed ASVs", x="Sample", y="Observed ASVs")
ggplot2::ggsave(file.path(divdir, "observed_ASVs.png"), p_alpha,
                width=7, height=6, dpi=160)

if (nrow(mat) >= 2 && ncol(mat) >= 2) {
  png(file.path(divdir, "rarefaction_curves.png"), width=1200, height=750, res=140)
  vegan::rarecurve(mat, step=max(1L, floor(min(rowSums(mat))/25)),
                   sample=min(rowSums(mat)), label=FALSE,
                   xlab="Sequenced reads", ylab="Observed ASVs",
                   main="ITS: Rarefaction curves")
  invisible(dev.off())
}

genus <- sub("^g__", "", as.character(tax_target[colnames(rel), "Genus"]))
genus[is.na(genus) | !nzchar(genus)] <- "Unclassified"
genus_rel <- t(rowsum(t(rel), group=genus, reorder=TRUE))
write_matrix(genus_rel, "diversity/relative_genus.tsv")

leaders <- head(names(sort(colMeans(genus_rel), decreasing=TRUE)), 12L)
plot_tab <- genus_rel[, leaders, drop=FALSE]
if (ncol(plot_tab) < ncol(genus_rel)) {
  plot_tab <- cbind(plot_tab, Other=pmax(0, 1-rowSums(plot_tab)))
}
plot_df <- as.data.frame(as.table(plot_tab), stringsAsFactors=FALSE)
names(plot_df) <- c("Sample", "Genus", "Relative_abundance")
plot_df$Sample <- factor(plot_df$Sample, levels=rownames(genus_rel))
p_genus <- ggplot2::ggplot(plot_df,
                          ggplot2::aes(Sample, Relative_abundance, fill=Genus)) +
  ggplot2::geom_col() + ggplot2::theme_bw() +
  ggplot2::theme(axis.text.x=ggplot2::element_text(angle=60, hjust=1)) +
  ggplot2::labs(title="ITS: Genus profile", x="Sample", y="Relative abundance")
ggplot2::ggsave(file.path(divdir, "genus_profiles.png"), p_genus,
                width=12, height=6, dpi=160)

if (nrow(mat) >= 3 && ncol(mat) >= 2) {
  bray <- vegan::vegdist(rel, method="bray")
  jaccard <- vegan::vegdist(mat > 0, method="jaccard", binary=TRUE)
  write_matrix(as.matrix(bray), "diversity/bray_curtis.tsv")
  write_matrix(as.matrix(jaccard), "diversity/jaccard.tsv")

  pcoa <- stats::cmdscale(bray, k=2, eig=TRUE, add=TRUE)
  pcoa_points <- as.matrix(pcoa$points)
  if (ncol(pcoa_points) == 1L) pcoa_points <- cbind(pcoa_points, 0)
  pcoa_df <- data.frame(sample_id=rownames(mat),
                        Axis1=pcoa_points[, 1], Axis2=pcoa_points[, 2])
  for (field in intersect(c("site_type", "sampling_date"), names(meta_for_ps))) {
    pcoa_df[[field]] <- meta_for_ps[[field]][match(pcoa_df$sample_id, rownames(meta_for_ps))]
  }
  write_rows(pcoa_df, "diversity/pcoa_bray.tsv")

  if ("site_type" %in% names(pcoa_df)) {
    p_pcoa <- ggplot2::ggplot(pcoa_df,
                             ggplot2::aes(Axis1, Axis2, color=site_type, label=sample_id))
  } else {
    p_pcoa <- ggplot2::ggplot(pcoa_df,
                             ggplot2::aes(Axis1, Axis2, label=sample_id))
  }
  p_pcoa <- p_pcoa + ggplot2::geom_point(size=2.5) +
    ggplot2::geom_text(vjust=-0.6, check_overlap=TRUE, size=3) +
    ggplot2::theme_bw() + ggplot2::labs(title="ITS: Bray-Curtis PCoA")
  ggplot2::ggsave(file.path(divdir, "pcoa_bray.png"), p_pcoa,
                  width=7, height=5, dpi=160)

  if ("site_type" %in% names(meta_for_ps)) {
    group <- factor(meta_for_ps[["site_type"]][match(rownames(mat), rownames(meta_for_ps))])
    if (all(!is.na(group)) && length(levels(group)) == 2 && all(table(group) >= 2)) {
      perm_data <- data.frame(site_type=group, row.names=rownames(mat))
      perm <- vegan::adonis2(bray ~ site_type, data=perm_data, permutations=999)
      disp_test <- stats::anova(vegan::betadisper(bray, group))
      writeLines(capture.output(perm), file.path(divdir, "permanova_flight_ground.txt"))
      writeLines(capture.output(disp_test), file.path(divdir, "betadisper_flight_ground.txt"))
      print(perm)
      print(disp_test)
    }
  }
}
cat("Анализ разнообразия ITS выполнен для", nrow(mat), "образцов\n")
