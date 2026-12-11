# Таксономия ITS: согласование RDP90 и BLASTN, выделение грибных ASV

source(if (file.exists("common.R")) "common.R" else "scripts_ITS/common.R")

taxdir <- file.path(outdir, "taxonomy")
dir.create(taxdir, recursive=TRUE, showWarnings=FALSE)

seqtab <- readRDS(file.path(outdir, "dada2", "seqtab_nochim.rds"))
seq_map <- readRDS(file.path(outdir, "rdp", "asv_sequence_map.rds"))
asv_ids <- names(seq_map)
colnames(seqtab) <- asv_ids
rdp_tax <- readRDS(file.path(outdir, "rdp", "rdp_tax.rds"))
rdp_boot <- readRDS(file.path(outdir, "rdp", "rdp_boot.rds"))
blast_hits <- readRDS(file.path(outdir, "blast", "blast_hits.rds"))

plain_name <- function(x, prefix) {
  if (is.na(x) || !nzchar(x)) return(NA_character_)
  trimws(sub(paste0("^",prefix,"__"),"",x))
}
canonical_species <- function(genus, species) {
  if (is.na(genus) || is.na(species)) return(NA_character_)
  g <- plain_name(genus,"g")
  s <- gsub("_", " ", plain_name(species,"s"))
  if (!grepl("^[A-Z][A-Za-z-]+$", g) ||
      grepl("uncultured|unidentified|unknown|environmental|incertae|metagenom", s,
            ignore.case=TRUE)) return(NA_character_)
  if (startsWith(s, paste0(g," "))) s <- substring(s,nchar(g)+2L)
  if (!grepl("^[a-z][a-z0-9.-]+$", s) ||
      s %in% c("sp", "cf", "aff", "spp")) return(NA_character_)
  paste(g,s)
}



# Согласование таксономии RDP90 + BLASTN

empty_blast <- as.list(setNames(
  rep(NA_character_, length(tax_levels)), tax_levels
))

blast_summary_one <- function(h) {

  ans <- c(empty_blast, list(
    Best_subject=NA_character_,
    Best_identity=NA_real_,
    Best_coverage=NA_real_,
    Best_evalue=NA_real_,
    Best_bitscore=NA_real_,
    N_hits=0L,
    N_nearbest=0L,
    Nearbest_species=NA_character_,
    Binomial=NA_character_,
    Capped=FALSE,
    Status="no_hit"
  ))

  if (!nrow(h)) return(ans)

  h <- h[order(-h$BitScore, -h$Identity,
               -h$Coverage, h$Subject), , drop=FALSE]

  top <- h[
    h$BitScore >= h$BitScore[1] - blast_near_best_bits,
    , drop=FALSE
  ]

  quality_ok <- all(
    top$Identity >= blast_min_identity &
    top$Coverage >= blast_min_coverage &
    top$Evalue <= blast_max_evalue
  )

  capped <- nrow(h) >= blast_max_hits
    nearbest_complete <- !capped || min(h$BitScore) < h$BitScore[1] - blast_near_best_bits

  ans$Best_subject <- as.character(h$Subject[1])
  ans$Best_identity <- as.numeric(h$Identity[1])
  ans$Best_coverage <- as.numeric(h$Coverage[1])
  ans$Best_evalue <- as.numeric(h$Evalue[1])
  ans$Best_bitscore <- as.numeric(h$BitScore[1])
  ans$N_hits <- nrow(h)
  ans$N_nearbest <- nrow(top)
  ans$Capped <- capped

  species_list <- unique(top$Binomial[!is.na(top$Binomial)])

  ans$Nearbest_species <- if (length(species_list)) {
    paste(sort(species_list), collapse=" | ")
  } else {
    NA_character_
  }

  ans$Status <- if (!quality_ok) {
    "low_quality"
  } else if (capped) {
    "hit_limit_reached"
  } else {
    "high_quality"
  }

  if (quality_ok) {

    # Высшие ранги и род определяются независимо от лимита 500
    for (rank in setdiff(tax_levels, "Species")) {
      vals <- unique(top[[rank]])

      if (length(vals) == 1L &&
          !is.na(vals[1]) && nzchar(vals[1])) {
        ans[[rank]] <- vals[1]
      }
    }

    # Вид: только однозначные совпадения без достигнутого лимита
    vals <- unique(top$Binomial)

    if (nearbest_complete &&
        length(vals) == 1L &&
        !is.na(vals[1]) &&
        nzchar(vals[1])) {    

      ans$Binomial <- vals[1]
      ans$Species <- unique(top$Species)[1]
    }

    if (length(vals) > 1L) {
      ans$Status <- "ambiguous_top_species"
    }
  }

  ans
}

# Сводка BLASTN для каждой ASV
hits_split <- split(blast_hits, blast_hits$ASV)
blank_hits <- blast_hits[FALSE, , drop=FALSE]

blast_by_asv <- lapply(asv_ids, function(id) {
  h <- hits_split[[id]]
  blast_summary_one(if (is.null(h)) blank_hits else h)
})

blast_df <- do.call(rbind, lapply(blast_by_asv, function(z) {
  as.data.frame(z, stringsAsFactors=FALSE)
}))

rownames(blast_df) <- asv_ids

# Видовые определения RDP90
rdp_binomial <- mapply(
  canonical_species,
  rdp_tax[, "Genus"],
  rdp_tax[, "Species"],
  USE.NAMES=FALSE
)

# Согласованная таксономия
consensus_tax <- rdp_tax
consensus_tax[, "Species"] <- NA_character_

blast_binomial <- as.character(blast_df$Binomial)

# Вид принимается только при совпадении RDP90 и BLASTN
confirmed <- !is.na(rdp_binomial) &
             !is.na(blast_binomial) &
             (rdp_binomial == blast_binomial)

consensus_tax[confirmed, "Species"] <- rdp_tax[confirmed, "Species"]

# Определение рода
rdp_genus <- as.character(rdp_tax[, "Genus"])
blast_genus <- as.character(blast_df$Genus)

rdp_family <- as.character(rdp_tax[, "Family"])
blast_family <- as.character(blast_df$Family)

genus_source <- ifelse(
  !is.na(rdp_genus), "RDP90", "unassigned"
)

# Если RDP не определил род, используем BLAST при совпадении семейств
rescue_genus <- is.na(rdp_genus) &
                !is.na(blast_genus) &
                !is.na(rdp_family) &
                !is.na(blast_family) &
                (rdp_family == blast_family)

consensus_tax[rescue_genus, "Genus"] <- blast_genus[rescue_genus]

genus_source[rescue_genus] <- "BLAST_only_provisional_family_agrees"

genus_conflict <- !is.na(rdp_genus) &
                  !is.na(blast_genus) &
                  (rdp_genus != blast_genus)

# Статус видовой идентификации
species_decision <- ifelse(
  confirmed,
  "RDP90_BLAST_species_agree",
  ifelse(
    !is.na(rdp_binomial) & !is.na(blast_binomial),
    "RDP_BLAST_species_disagree",
    ifelse(
      !is.na(rdp_binomial),
      "RDP_species_unconfirmed",
      ifelse(
        !is.na(blast_binomial),
        "BLAST_species_unconfirmed",
        as.character(blast_df$Status)
      )
    )
  )
)

# Полная итоговая таблица таксономии
tax_complete <- data.frame(
  ASV=asv_ids,
  Sequence=unname(seq_map),
  Total_reads=as.numeric(colSums(seqtab)[asv_ids]),
  stringsAsFactors=FALSE
)

# Итоговые таксономические ранги
for (rank in tax_levels) {
  tax_complete[[rank]] <- unname(consensus_tax[, rank])
}

# Результаты RDP90
for (rank in tax_levels) {
  tax_complete[[paste0("RDP_", rank)]] <- unname(rdp_tax[, rank])
  tax_complete[[paste0("RDP_boot_", rank)]] <- as.integer(rdp_boot[, rank])
}

# Результаты BLASTN
for (rank in tax_levels) {
  tax_complete[[paste0("BLAST_", rank)]] <- as.character(blast_df[[rank]])
}

# Согласование методов
tax_complete$RDP_species_binomial <- rdp_binomial
tax_complete$BLAST_species_binomial <- blast_binomial

tax_complete$Accepted_species_binomial <- ifelse(
  confirmed, rdp_binomial, NA_character_
)

tax_complete$Species_decision <- species_decision
tax_complete$Genus_source <- genus_source
tax_complete$Genus_conflict <- genus_conflict

# Качество BLASTN
tax_complete$BLAST_status <- as.character(blast_df$Status)
tax_complete$BLAST_best_subject <- as.character(blast_df$Best_subject)
tax_complete$BLAST_best_identity_pct <- as.numeric(blast_df$Best_identity)
tax_complete$BLAST_best_query_coverage_pct <- as.numeric(blast_df$Best_coverage)
tax_complete$BLAST_best_evalue <- as.numeric(blast_df$Best_evalue)
tax_complete$BLAST_best_bitscore <- as.numeric(blast_df$Best_bitscore)
tax_complete$BLAST_nearbest_species <- as.character(blast_df$Nearbest_species)
tax_complete$BLAST_nearbest_hits <- as.integer(blast_df$N_nearbest)
tax_complete$BLAST_hits_reported <- as.integer(blast_df$N_hits)
tax_complete$BLAST_hit_limit_reached <- as.logical(blast_df$Capped)

tax_complete$Fungi_in_RDP90 <- !is.na(rdp_tax[, "Kingdom"]) &
                                rdp_tax[, "Kingdom"] == "k__Fungi"

# Итоговая сводка
cat(
  "Total ASVs:", nrow(tax_complete),
  "\nRDP Fungi:", sum(tax_complete$Fungi_in_RDP90),
  "\nSpecies confirmed:", sum(confirmed),
  "\nBLAST-only provisional genera:", sum(rescue_genus),
  "\nGenus conflicts:", sum(genus_conflict),
  "\nGenera assigned:", sum(!is.na(consensus_tax[, "Genus"])),
  "\n"
)

fungal_ids <- tax_complete$ASV[tax_complete$Fungi_in_RDP90]
if (!length(fungal_ids)) stop("RDP90 did not identify any fungal ASVs")
mat <- seqtab[,fungal_ids,drop=FALSE]
mat <- mat[rowSums(mat)>0,,drop=FALSE]
if (nrow(mat)<1L || ncol(mat)<1L) stop("No fungal ASVs / samples remain")

control_string <- tolower(trimws(as.character(meta$is_control)))
if (anyNA(control_string) || any(!control_string %in% c("true","false","1","0","t","f")))
  stop("is_control metadata must be explicitly TRUE or FALSE for each sample")
control <- control_string %in% c("true","1","t")
names(control) <- meta$sample_id
if (any(control[rownames(mat)])) {
  cat("Controls present: excluding from ecological comparisons, but retained for QC tracking.\n")
  mat <- mat[!control[rownames(mat)],,drop=FALSE]
}
if (!nrow(mat)) stop("No biological samples remain after control removal")
mat <- mat[,colSums(mat)>0,drop=FALSE]
tax_target <- consensus_tax[colnames(mat),,drop=FALSE]
stopifnot(identical(colnames(mat),rownames(tax_target)))
meta_for_ps <- meta[match(rownames(mat),meta$sample_id),,drop=FALSE]
rownames(meta_for_ps) <- meta_for_ps$sample_id
stopifnot(identical(rownames(meta_for_ps),rownames(mat)))

ps <- phyloseq::phyloseq(
  phyloseq::otu_table(mat,taxa_are_rows=FALSE),
  phyloseq::tax_table(as.matrix(tax_target)),
  phyloseq::sample_data(meta_for_ps)
)
reads_by_asv <- colSums(mat)
classified_genus_reads <- sum(reads_by_asv[!is.na(tax_target[,"Genus"])])
classified_species_reads <- sum(reads_by_asv[!is.na(tax_target[,"Species"])])
cat("Biological samples:",nrow(mat),"| Fungal ASVs:",ncol(mat),
    "| Fungal reads:",sum(mat),
    "\nGenus-level reads:",round(100*classified_genus_reads/sum(mat),2),"%",
    "| RDP × BLAST confirmed species reads:",
    round(100*classified_species_reads/sum(mat),2),"%\n")

# Полные таблицы и результаты по целевым грибам
write_rows(tax_complete, "taxonomy/taxonomy_complete.tsv")
write_matrix(seqtab, "taxonomy/asv_counts_all.tsv")
write_rows(data.frame(ASV=asv_ids,
                      reason=ifelse(asv_ids %in% colnames(mat), "Keep",
                                    ifelse(tax_complete$Fungi_in_RDP90,
                                           "Absent after sample filtering", "Non-fungal/unassigned"))),
           "taxonomy/taxonomy_filter_audit.tsv")
write_matrix(mat, "taxonomy/asv_counts_target.tsv")
write_matrix(tax_target, "taxonomy/taxonomy_target.tsv")
saveRDS(mat, file.path(taxdir, "asv_counts_target.rds"))
saveRDS(tax_target, file.path(taxdir, "taxonomy_target.rds"))
saveRDS(ps, file.path(taxdir, "phyloseq.rds"))

# Число прочтений на всех этапах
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
    "| исключено:", ncol(seqtab) - ncol(mat),
    "| грибных ASV:", ncol(mat),
    "| грибных прочтений:", sum(mat), "\n")
