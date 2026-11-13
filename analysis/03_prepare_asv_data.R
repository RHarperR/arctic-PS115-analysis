# Prepare the filtered ASV dataset.
# Uses the same five source files, quality filters and criteria_4 threshold.
# Run from any working directory with Rscript 03_prepare_asv_data.R.

suppressPackageStartupMessages({
  library(phyloseq)
  library(ape)
})

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- dirname(normalizePath(script_file))
input_dir <- file.path(script_dir, "input")

otu <- read.delim(file.path(input_dir, "01_otu_table_formated.txt"),
                  row.names = 1, check.names = FALSE)
otu <- as.matrix(otu)
storage.mode(otu) <- "numeric"
stopifnot(!anyNA(otu), all(otu >= 0))
colnames(otu) <- paste0("Sample_", colnames(otu))

metadata <- read.delim(file.path(input_dir, "01_metadata.txt"),
                       check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(metadata$Sample_id))
rownames(metadata) <- paste0("Sample_", metadata$Sample_id)

taxonomy <- read.delim(file.path(input_dir, "01_taxonomy_formated.tsv"),
                       row.names = 1, check.names = FALSE)
taxonomy <- as.matrix(taxonomy)
tree <- ape::read.tree(file.path(input_dir, "01_tree.nwk"))

# Source tables may contain extra samples/features. phyloseq intersects them.
full <- phyloseq(otu_table(otu, taxa_are_rows = TRUE),
                sample_data(metadata), tax_table(taxonomy), tree)
full <- subset_taxa(full, Domain != "Unassigned" &
                    Class != "Chloroplast" & Family != "Mitochondria")
sample_data(full)$UsableReads <- sample_sums(full)
sample_data(full)$logObs <- log(sample_data(full)$UsableReads)
full <- subset_samples(full, UsableReads >= 800)

# Original criteria_4 from 00_script_util.r.
criteria_4 <- function(x) {
  sum(x >= 8) >= 1 || sum(x >= 4) >= 2 || sum(x >= 3) >= 3
}
full.nobadOTUs.highcoverage.threshold <-
  filter_taxa(full, criteria_4, prune = TRUE)

save(full.nobadOTUs.highcoverage.threshold,
     file = file.path(script_dir, "filtered_asv_data.RData"))
writeLines(c(
  paste("Samples:", nsamples(full.nobadOTUs.highcoverage.threshold)),
  paste("ASVs:", ntaxa(full.nobadOTUs.highcoverage.threshold)),
  paste("Original sediments:", sum(sample_data(full.nobadOTUs.highcoverage.threshold)$Enrichment_Stage == "original_sediment")),
  paste("Initial incubations:", sum(sample_data(full.nobadOTUs.highcoverage.threshold)$Enrichment_Stage == "initial_incubation"))
), file.path(script_dir, "01_creation_summary.txt"))
message("Created filtered phyloseq object in ", script_dir)
quit(save = "no", status = 0L)
