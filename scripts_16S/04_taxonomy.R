# Таксономия ASV 16S и исключение нецелевых последовательностей
source(if (file.exists("common.R")) "common.R" else "scripts_16S/common.R")

taxdir <- file.path(outdir, "taxonomy")
dir.create(taxdir, recursive=TRUE, showWarnings=FALSE)

seqtab <- readRDS(file.path(outdir, "dada2", "seqtab_nochim.rds"))
sequences <- colnames(seqtab)
asv_ids <- sprintf("ASV%06d", seq_along(sequences))
colnames(seqtab) <- asv_ids

tax <- dada2::assignTaxonomy(sequences, taxonomy_ref,
                              minBoot=min_boot, taxLevels=tax_levels,
                              tryRC=try_rc, multithread=threads)
tax <- dada2::addSpecies(tax, species_ref)
rownames(tax) <- asv_ids

organelles <- apply(tax, 1, function(x)
  any(grepl("Chloroplast|Mitochondria", x, ignore.case=TRUE), na.rm=TRUE))
domain <- trimws(tax[, "Domain"])
non_bacteria <- is.na(domain) | tolower(domain) != "bacteria"
excluded <- organelles | non_bacteria

mat <- seqtab[, !excluded, drop=FALSE]
mat <- mat[rowSums(mat) > 0, , drop=FALSE]
tax_target <- tax[colnames(mat), , drop=FALSE]

meta_for_ps <- meta[match(rownames(mat), meta$sample_id), , drop=FALSE]
rownames(meta_for_ps) <- meta_for_ps$sample_id

ps <- phyloseq::phyloseq(
  phyloseq::otu_table(mat, taxa_are_rows=FALSE),
  phyloseq::tax_table(tax_target),
  phyloseq::sample_data(meta_for_ps)
)

# Полная таксономия, фильтрация и итоговые таблицы
write_matrix(seqtab, "taxonomy/asv_counts_all.tsv")
write_matrix(tax, "taxonomy/taxonomy_all_asvs.tsv")
write_rows(data.frame(ASV=asv_ids,
                      reason=ifelse(organelles, "Organelle",
                                    ifelse(non_bacteria, "Non-bacterial/unassigned", "Keep"))),
           "taxonomy/taxonomy_filter_audit.tsv")
write_matrix(mat, "taxonomy/asv_counts_target.tsv")
write_matrix(tax_target, "taxonomy/taxonomy_target.tsv")

saveRDS(mat, file.path(taxdir, "asv_counts_target.rds"))
saveRDS(tax_target, file.path(taxdir, "taxonomy_target.rds"))
saveRDS(ps, file.path(taxdir, "phyloseq.rds"))

fasta <- Biostrings::DNAStringSet(sequences)
names(fasta) <- asv_ids
Biostrings::writeXStringSet(fasta, file.path(taxdir, "asv_sequences_all.fasta"))

# Сохранность прочтений по этапам
filter_stats <- readRDS(file.path(outdir, "filter_stats.rds"))
cut_qc <- read.delim(file.path(outdir, "cutadapt_retention.tsv"))
cut_qc <- cut_qc[match(sample_ids, cut_qc$sample_id), , drop=FALSE]
paired <- readRDS(file.path(outdir, "dada2", "denoised_pairs.rds"))
mergers <- readRDS(file.path(outdir, "dada2", "mergers.rds"))

get_n <- function(x) sum(dada2::getUniques(x))
track <- data.frame(sample_id=sample_ids,
                    raw_pairs=cut_qc$raw_pairs,
                    after_cutadapt=cut_qc$trimmed_pairs,
                    filtered=filter_stats[sample_ids, "reads.out"],
                    denoisedF=NA_real_, denoisedR=NA_real_,
                    merged=NA_real_, nonchim=NA_real_, target=NA_real_)
rownames(track) <- sample_ids
track[names(paired$dada_f), "denoisedF"] <- vapply(paired$dada_f, get_n, numeric(1))
track[names(paired$dada_r), "denoisedR"] <- vapply(paired$dada_r, get_n, numeric(1))
track[names(mergers), "merged"] <- vapply(mergers, get_n, numeric(1))
track[rownames(seqtab), "nonchim"] <- rowSums(seqtab)
track[rownames(mat), "target"] <- rowSums(mat)
track$retained_raw_pct <- round(100 * track$target / track$raw_pairs, 2)
track$retained_trimmed_pct <- round(100 * track$target / track$after_cutadapt, 2)
write_rows(track, "taxonomy/read_tracking.tsv")

cat("ASV до фильтрации:", ncol(seqtab),
    "| исключено:", sum(excluded),
    "| бактериальных ASV:", ncol(mat),
    "| бактериальных прочтений:", sum(mat), "\n")
