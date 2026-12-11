# RDP (DADA2) с bootstrap 90 для ITS
source(if (file.exists("common.R")) "common.R" else "scripts_ITS/common.R")

rdpdir <- file.path(outdir, "rdp")
taxdir <- file.path(outdir, "taxonomy")
dir.create(rdpdir, recursive=TRUE, showWarnings=FALSE)
dir.create(taxdir, recursive=TRUE, showWarnings=FALSE)

seqtab <- readRDS(file.path(outdir, "dada2", "seqtab_nochim.rds"))
sequences <- colnames(seqtab)
asv_ids <- sprintf("ASV%06d", seq_along(sequences))
seq_map <- setNames(sequences, asv_ids)

rdp <- dada2::assignTaxonomy(sequences, taxonomy_ref,
                             minBoot=min_boot, taxLevels=tax_levels,
                             tryRC=TRUE, multithread=threads,
                             outputBootstraps=TRUE)
rdp_tax <- rdp$tax
rdp_boot <- rdp$boot
rownames(rdp_tax) <- rownames(rdp_boot) <- asv_ids

saveRDS(seq_map, file.path(rdpdir, "asv_sequence_map.rds"))
saveRDS(rdp_tax, file.path(rdpdir, "rdp_tax.rds"))
saveRDS(rdp_boot, file.path(rdpdir, "rdp_boot.rds"))
write_matrix(rdp_tax, "rdp/rdp_tax.tsv")
write_matrix(rdp_boot, "rdp/rdp_boot.tsv")

fasta <- Biostrings::DNAStringSet(unname(seq_map))
names(fasta) <- asv_ids
Biostrings::writeXStringSet(fasta, file.path(taxdir, "asv_sequences_all.fasta"))
cat("RDP90 taxonomy completed:", nrow(rdp_tax), "ASVs\n")
