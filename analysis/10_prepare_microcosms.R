# prepare the 143 analyzed bottles for the station-level diversity workflow.
# This stage writes data only; 11_analyze_microcosms.R fits the models.
suppressPackageStartupMessages(library(phyloseq))
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- dirname(normalizePath(script_file))
input_file <- file.path(script_dir, "filtered_asv_data.RData")
output_dir <- file.path(script_dir, "microcosm_results")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(input_file))
load(input_file)
ps <- full.nobadOTUs.highcoverage.threshold
ps <- subset_samples(ps, Enrichment_Stage == "initial_incubation" &
                       Sites != "7031" &
                       Substrate %in% c("control", "light_oil", "heavy_oil"))
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
sample_data(ps)$Source_sediment <-
  factor(sample_data(ps)$Original_Sample_id_alternative)
ps <- prune_samples(sample_sums(ps) >= 6000L, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
ps <- rarefy_even_depth(ps, sample.size = 6000L, rngseed = 999L,
                        replace = FALSE, trimOTUs = TRUE, verbose = FALSE)
stopifnot(nsamples(ps) == 143L)
saveRDS(ps, file.path(output_dir, "initial_incubation_rarefied_phyloseq.rds"))
md <- as(sample_data(ps), "data.frame")
md$Sample_id <- rownames(md)
md$Nutrient_amendment <- ifelse(md$Nutrition == "None", "unamended", "amended")
md$Pressure_status <- ifelse(md$OverPressure == "withoutPressure",
                             "ambient", "pressurized")
alpha <- estimate_richness(ps, measures = c("Shannon", "Chao1"))
alpha$Sample_id <- rownames(alpha)
alpha_data <- merge(md, alpha, by = "Sample_id", sort = FALSE)
stopifnot(nrow(alpha_data) == 143L, !anyDuplicated(alpha_data$Sample_id))
write.csv(alpha_data, file.path(output_dir, "all_sources_alpha_data.csv"),
          row.names = FALSE)
message("Prepared 143 rarefied microcosm bottles and alpha-diversity data.")
