# BLASTN для ITS: дополнительное сопоставление с той же базой UNITE

source(if (file.exists("common.R")) "common.R" else "scripts_ITS/common.R")

blastdir <- file.path(outdir, "blast")
dir.create(blastdir, recursive=TRUE, showWarnings=FALSE)
seq_map <- readRDS(file.path(outdir, "rdp", "asv_sequence_map.rds"))

unite_lineage <- function(header) {
  parts <- strsplit(header, "|", fixed=TRUE)[[1]]
  possible <- parts[grepl("(^|;)k__", parts)]
  if (length(possible)) return(trimws(possible[length(possible)]))
  if (grepl("(^|;)k__", header)) return(trimws(header))
  NA_character_
}
rank_from_unite <- function(lineage, prefix) {
  if (is.na(lineage)) return(NA_character_)
  parts <- trimws(strsplit(lineage, ";", fixed=TRUE)[[1]])
  rank <- parts[startsWith(parts, paste0(prefix,"__"))]
  if (!length(rank) || !nzchar(substring(rank[1],4L))) return(NA_character_)
  rank[1]
}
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

ref_sequences <- Biostrings::readDNAStringSet(taxonomy_ref)
ref_lineage <- vapply(names(ref_sequences), unite_lineage, character(1))
if (!length(ref_lineage) || mean(!is.na(ref_lineage)) < 0.90) {
  stop("UNITE headers could not be parsed. Check format of taxonomy_ref.")
}
ref_ids <- sprintf("REF%07d", seq_along(ref_sequences))
ref_map <- data.frame(REF=ref_ids, stringsAsFactors=FALSE)
rank_prefix <- c(Kingdom="k", Phylum="p", Class="c", Order="o",
                 Family="f", Genus="g", Species="s")
for (rank in tax_levels) {
  ref_map[[rank]] <- vapply(ref_lineage, rank_from_unite, character(1),
                            prefix=rank_prefix[[rank]])
}
ref_map$Binomial <- mapply(canonical_species, ref_map$Genus,
                          ref_map$Species, USE.NAMES=FALSE)
query_fasta <- file.path(outdir, "taxonomy", "asv_sequences_all.fasta")
names(ref_sequences) <- paste0("lcl|",ref_ids)
ref_fasta <- file.path(blastdir, "UNITE_BLAST_reference.fasta")
Biostrings::writeXStringSet(ref_sequences,ref_fasta)
rm(ref_sequences,ref_lineage)
invisible(gc())

blast_db <- file.path(blastdir, "UNITE_blastdb")
run_cmd("makeblastdb",
  c("-in",ref_fasta,"-dbtype","nucl","-parse_seqids","-out",blast_db),
  file.path(outdir,"logs","makeblastdb.log"))
cat("BLAST database prepared; mapped reference records:",nrow(ref_map),"\n")


blast_tsv <- file.path(blastdir,"blast_hits.tsv")
blast_outfmt <- "6 qseqid sseqid pident qcovhsp evalue bitscore length qlen"
run_cmd("blastn",
  c("-query",query_fasta,"-db",blast_db,"-task","blastn",
    "-dust","no","-evalue","1e-10","-max_target_seqs",blast_max_hits,
    "-max_hsps","1","-num_threads",threads,
    "-outfmt",blast_outfmt,"-out",blast_tsv),
  file.path(outdir,"logs","blastn.log"))

hit_names <- c("ASV","Subject","Identity","Coverage","Evalue","BitScore","AlignLen","QueryLen")
if (file.size(blast_tsv) > 0L) {
  blast_hits <- read.delim(blast_tsv,header=FALSE,sep="\t",
    col.names=hit_names,stringsAsFactors=FALSE)
} else {
  blast_hits <- as.data.frame(setNames(replicate(length(hit_names),character(),
    simplify=FALSE), hit_names), stringsAsFactors=FALSE)
}
blast_hits$REF <- sub("^lcl\\|", "", blast_hits$Subject)
ref_match <- match(blast_hits$REF,ref_map$REF)
if (nrow(blast_hits) && anyNA(ref_match)) {
  stop("Some BLAST subject IDs do not match UNITE mapping. First missing: ",
       blast_hits$Subject[which(is.na(ref_match))[1]])
}
for (rank in tax_levels) blast_hits[[rank]] <- ref_map[[rank]][ref_match]
blast_hits$Binomial <- ref_map$Binomial[ref_match]

cat("BLASTN finished. Reported hits:",nrow(blast_hits),
    "| ASVs with hits:",length(unique(blast_hits$ASV)),"\n")

saveRDS(blast_hits, file.path(blastdir, "blast_hits.rds"))
