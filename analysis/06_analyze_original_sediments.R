# Revised diversity analysis of original sediment samples
#
# Purpose
# -------
# This standalone script reanalyses alpha and beta diversity of the original
# sediment samples without modifying the historical analysis scripts or RData
# files. It implements a rarefaction-based workflow and explicitly accounts
# for the station/depth sampling structure.
#
# Main analyses
# -------------
# 1. Rarefy the already filtered ASV count table to a common library size.
# 2. Recalculate Shannon and Chao1 from the rarefied ASV table.
# 3. Compare Habitat and Region using one uppermost sample per station.
# 4. Test the original binary depth contrast with Station as a random
#    intercept. The source metadata call the lower group "core"; publication
#    figures label it "subsurface" to avoid confusing it with a core sample.
#    Exact depth intervals remain in the exported metadata.
# 5. Calculate weighted UniFrac distances and PCoA ordinations.
# 6. Test Habitat/Region using surface-sample dbRDA.
# 7. Test sediment depth using permutations restricted within Station.
# 8. Check multivariate dispersion for categorical spatial comparisons.
#
# Important
# ---------
# PCoA axes are used for visualization only. They are not fitted as separate
# response variables. Sequencing depth is not included as an offset or
# covariate because diversity metrics are calculated after rarefaction.

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(ape)
  library(ggplot2)
  library(gridExtra)
  library(lme4)
  library(lmerTest)
  library(permute)
})

set.seed(999)

# -----------------------------------------------------------------------------
# 1. Paths and user settings
# -----------------------------------------------------------------------------

get_script_directory <- function() {
  command_args <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", command_args, value = TRUE)
  if (length(file_argument) == 1L) {
    return(dirname(normalizePath(sub("^--file=", "", file_argument))))
  }
  normalizePath(getwd())
}

script_directory <- get_script_directory()
source(file.path(script_directory, "lib", "distance_ordination.R"))
input_rdata <- file.path(
  script_directory,
  "filtered_asv_data.RData"
)
sediment_metadata_file <- file.path(
  script_directory,
  "input", "01_sediment_metadata.txt"
)
output_root <- file.path(
  script_directory,
  "sediment_diversity"
)

# The historical diversity script excluded Miseq run R2014. Keep this explicit
# so the revised analysis can be matched to the historical sample set. Set this
# to character(0) if all original-sediment samples should be retained.
excluded_miseq_runs <- "R2014"

# Rarefaction curves support 6,000 reads as the analysis depth. The upstream
# 800-read sample QC threshold remains part of the shared filtered object.
main_rarefaction_depth <- 6000L
permutation_number <- 9999L
random_seed <- 999L

# Some station-depth combinations were sampled using more than one gear. For
# station-level inference, choose one representative deterministically and
# write all duplicate candidates to a diagnostic table for manual review.
gear_priority <- c("MUC", "BC", "GC")

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 2. Load the already filtered count table and attach sediment metadata
# -----------------------------------------------------------------------------

if (!file.exists(input_rdata)) stop("Missing input file: ", input_rdata)
if (!file.exists(sediment_metadata_file)) {
  stop("Missing sediment metadata: ", sediment_metadata_file)
}

loaded_objects <- load(input_rdata)
expected_object <- "full.nobadOTUs.highcoverage.threshold"
if (!expected_object %in% loaded_objects) {
  stop("Expected phyloseq object not found: ", expected_object)
}
ps_all <- get(expected_object)
stopifnot(inherits(ps_all, "phyloseq"))

ps_original <- subset_samples(ps_all, Enrichment_Stage == "original_sediment")
if (length(excluded_miseq_runs) > 0L) {
  ps_original <- subset_samples(
    ps_original,
    !Miseq_run %in% excluded_miseq_runs
  )
}
ps_original <- prune_taxa(taxa_sums(ps_original) > 0, ps_original)

sediment_metadata <- read.delim(
  sediment_metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
if (!all(c("Sample_id", "Sediment_depth", "Station") %in%
         colnames(sediment_metadata))) {
  stop("Sediment metadata lacks Sample_id, Sediment_depth, or Station.")
}

sample_metadata <- as(sample_data(ps_original), "data.frame")
# phyloseq row names carry a "Sample_" prefix, whereas the external sediment
# metadata and the Sample_id field use identifiers such as "2018_6752".
external_sample_ids <- as.character(sample_metadata$Sample_id)
metadata_match <- match(external_sample_ids, sediment_metadata$Sample_id)
if (anyNA(metadata_match)) {
  stop(
    "Missing sediment metadata for: ",
    paste(external_sample_ids[is.na(metadata_match)], collapse = ", ")
  )
}

extra_metadata <- sediment_metadata[metadata_match, , drop = FALSE]
stopifnot(identical(external_sample_ids, extra_metadata$Sample_id))
for (variable in setdiff(colnames(extra_metadata), "Sample_id")) {
  sample_data(ps_original)[[variable]] <- extra_metadata[[variable]]
}

parse_depth_interval <- function(depth_interval) {
  matched <- regexec("^([0-9]+)-([0-9]+)$", depth_interval)
  pieces <- regmatches(depth_interval, matched)
  if (any(lengths(pieces) != 3L)) {
    stop("Unrecognized Sediment_depth interval: ", depth_interval)
  }
  data.frame(
    Depth_start_cm = as.numeric(vapply(pieces, `[[`, character(1), 2L)),
    Depth_end_cm = as.numeric(vapply(pieces, `[[`, character(1), 3L))
  )
}

depth_values <- parse_depth_interval(sample_data(ps_original)$Sediment_depth)
sample_data(ps_original)$Depth_start_cm <- depth_values$Depth_start_cm
sample_data(ps_original)$Depth_end_cm <- depth_values$Depth_end_cm
sample_data(ps_original)$Depth_midpoint_cm <- rowMeans(depth_values)
sample_data(ps_original)$Station <- factor(sample_data(ps_original)$Station)
sample_data(ps_original)$Ecosystem <- droplevels(
  factor(sample_data(ps_original)$Ecosystem)
)
sample_data(ps_original)$Region <- droplevels(
  factor(sample_data(ps_original)$Region)
)
sample_data(ps_original)$Depth <- factor(
  sample_data(ps_original)$Depth,
  levels = c("surface", "core")
)

# -----------------------------------------------------------------------------
# 3. Library sizes, rarefaction curves, and duplicate station-depth diagnostics
# -----------------------------------------------------------------------------

library_table <- as(sample_data(ps_original), "data.frame")
library_table$Sample_id <- rownames(library_table)
library_table$Reads_before_rarefaction <- sample_sums(ps_original)[
  library_table$Sample_id
]
library_table$Retained_main <-
  library_table$Reads_before_rarefaction >= main_rarefaction_depth
write.csv(
  library_table,
  file.path(output_root, "original_sediment_library_sizes.csv"),
  row.names = FALSE
)

duplicate_key <- paste(library_table$Station, library_table$Sediment_depth)
duplicate_table <- library_table[
  duplicated(duplicate_key) | duplicated(duplicate_key, fromLast = TRUE),
  ,
  drop = FALSE
]
write.csv(
  duplicate_table,
  file.path(output_root, "duplicate_station_depth_candidates.csv"),
  row.names = FALSE
)

otu_for_curve <- as(otu_table(ps_original), "matrix")
if (taxa_are_rows(ps_original)) otu_for_curve <- t(otu_for_curve)
pdf(
  file.path(output_root, "original_sediment_rarefaction_curves.pdf"),
  width = 10,
  height = 8
)
rarecurve(
  otu_for_curve,
  step = 200,
  sample = min(max(sample_sums(ps_original)), 20000),
  label = FALSE,
  xlab = "Sequencing reads",
  ylab = "Observed ASVs",
  main = "Original sediment rarefaction curves"
)
abline(v = main_rarefaction_depth, col = "red", lty = 2, lwd = 2)
legend(
  "bottomright",
  legend = paste0("Analysis: ", main_rarefaction_depth),
  col = "red",
  lty = 2,
  bty = "n"
)
dev.off()

# -----------------------------------------------------------------------------
# 4. Reusable analysis helpers
# -----------------------------------------------------------------------------

select_one_per_station_depth <- function(metadata_frame) {
  metadata_frame$Gear_rank <- match(metadata_frame$Gear, gear_priority)
  metadata_frame$Gear_rank[is.na(metadata_frame$Gear_rank)] <-
    length(gear_priority) + 1L
  metadata_frame <- metadata_frame[
    order(
      metadata_frame$Station,
      metadata_frame$Depth_midpoint_cm,
      metadata_frame$Gear_rank,
      metadata_frame$Sample_id
    ),
    ,
    drop = FALSE
  ]
  key <- paste(metadata_frame$Station, metadata_frame$Sediment_depth)
  metadata_frame[!duplicated(key), , drop = FALSE]
}

select_surface_representatives <- function(metadata_frame) {
  candidates <- select_one_per_station_depth(metadata_frame)
  candidates <- candidates[
    order(
      candidates$Station,
      candidates$Depth_start_cm,
      candidates$Depth_end_cm,
      candidates$Gear_rank,
      candidates$Sample_id
    ),
    ,
    drop = FALSE
  ]
  candidates[!duplicated(candidates$Station), , drop = FALSE]
}

make_pcoa_table <- function(distance_object, metadata_frame, prefix) {
  ordination <- uncorrected_pcoa(distance_object)
  coordinates <- ordination$coordinates
  vectors <- as.data.frame(coordinates[, 1:3, drop = FALSE])
  colnames(vectors) <- paste0("PCoA", 1:3)
  vectors$Sample_id <- rownames(vectors)
  output <- merge(metadata_frame, vectors, by = "Sample_id", sort = FALSE)
  explained <- ordination$explained[1:3]
  write.csv(ordination$eigenvalues,
    file.path(current_output_directory, paste0(prefix, "_eigenvalues.csv")), row.names=FALSE)
  write.csv(
    data.frame(
      Axis = paste0("PCoA", 1:3),
      Explained_percent = explained
    ),
    file.path(current_output_directory, paste0(prefix, "_axis_variance.csv")),
    row.names = FALSE
  )
  attr(output, "explained") <- explained
  output
}

plot_pcoa <- function(pcoa_table, color_variable, explained, title) {
  ggplot(
    pcoa_table,
    aes(
      x = PCoA1,
      y = PCoA2,
      color = .data[[color_variable]]
    )
  ) +
    geom_point(size = 2.5, alpha = 0.85) +
    theme_bw(base_size = 19) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 20),
      axis.title = element_text(size = 19),
      axis.text = element_text(size = 17),
      legend.title = element_text(size = 18),
      legend.text = element_text(size = 17)
    ) +
    labs(
      title = title,
      x = sprintf("PCoA1 (%.1f%%)", explained[1]),
      y = sprintf("PCoA2 (%.1f%%)", explained[2]),
      color = color_variable
    )
}

plot_depth_pcoa <- function(pcoa_table, explained, title) {
  pcoa_table$Depth <- factor(
    pcoa_table$Depth,
    levels = c("surface", "core")
  )
  ggplot(pcoa_table, aes(x = PCoA1, y = PCoA2)) +
    geom_point(
      aes(color = Depth),
      size = 3.5,
      alpha = 0.9
    ) +
    scale_color_manual(
      values = c(surface = "#0072B2", core = "#D55E00"),
      labels = c(surface = "surface", core = "subsurface")
    ) +
    theme_bw(base_size = 19) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "right",
      plot.title = element_text(face = "bold", size = 20),
      axis.title = element_text(size = 19),
      axis.text = element_text(size = 17),
      legend.title = element_text(size = 18),
      legend.text = element_text(size = 17)
    ) +
    labs(
      title = title,
      x = sprintf("PCoA1 (%.1f%%)", explained[1]),
      y = sprintf("PCoA2 (%.1f%%)", explained[2]),
      color = "Depth"
    )
}

write_model_output <- function(model, filename) {
  capture.output(
    summary(model),
    anova(model, type = 3),
    if (inherits(model, "merMod")) {
      paste("Singular fit:", isSingular(model, tol = 1e-4))
    },
    file = filename
  )
}

run_permdisp <- function(
    distance_object,
    group,
    label,
    output_directory,
    blocks = NULL) {
  group <- droplevels(factor(group))
  dispersion <- betadisper(distance_object, group = group)
  if (is.null(blocks)) {
    permutation_result <- permutest(
      dispersion,
      permutations = permutation_number
    )
  } else {
    permutation_result <- permutest(
      dispersion,
      permutations = permutation_number,
      strata = blocks
    )
  }
  capture.output(
    anova(dispersion),
    permutation_result,
    file = file.path(output_directory, paste0("PERMDISP_", label, ".txt"))
  )
}

calculate_unifrac <- function(phyloseq_object) {
  # Keep computation single-threaded and preserve the supplied tree unchanged.
  phyloseq::UniFrac(
    phyloseq_object,
    weighted = TRUE,
    normalized = TRUE,
    parallel = FALSE
  )
}

run_one_rarefaction_depth <- function(rarefaction_depth, analysis_label) {
  set.seed(random_seed)
  current_output_directory <<- file.path(output_root, analysis_label)
  dir.create(current_output_directory, recursive = TRUE, showWarnings = FALSE)

  retained_samples <- sample_sums(ps_original) >= rarefaction_depth
  ps_retained <- prune_samples(retained_samples, ps_original)
  ps_retained <- prune_taxa(taxa_sums(ps_retained) > 0, ps_retained)
  if (nsamples(ps_retained) < 3L) {
    stop("Too few samples at rarefaction depth ", rarefaction_depth)
  }

  ps_rarefied <- rarefy_even_depth(
    ps_retained,
    sample.size = rarefaction_depth,
    rngseed = random_seed,
    replace = FALSE,
    trimOTUs = TRUE,
    verbose = FALSE
  )
  stopifnot(all(sample_sums(ps_rarefied) == rarefaction_depth))
  saveRDS(
    ps_rarefied,
    file.path(current_output_directory, "original_sediment_rarefied.rds")
  )

  metadata <- as(sample_data(ps_rarefied), "data.frame")
  metadata$Sample_id <- rownames(metadata)
  metadata$Station <- droplevels(factor(metadata$Station))
  metadata$Ecosystem <- droplevels(factor(metadata$Ecosystem))
  metadata$Region <- droplevels(factor(metadata$Region))

  alpha <- estimate_richness(
    ps_rarefied,
    measures = c("Observed", "Shannon", "Chao1")
  )
  alpha$Sample_id <- rownames(alpha)
  alpha_data <- merge(metadata, alpha, by = "Sample_id", sort = FALSE)
  write.csv(
    alpha_data,
    file.path(current_output_directory, "alpha_diversity_rarefied.csv"),
    row.names = FALSE
  )

  # ---------------------------------------------------------------------------
  # Surface spatial analyses: one uppermost representative per Station
  # ---------------------------------------------------------------------------

  surface_metadata <- select_surface_representatives(metadata)
  surface_samples <- surface_metadata$Sample_id
  ps_surface <- prune_samples(surface_samples, ps_rarefied)
  ps_surface <- prune_taxa(taxa_sums(ps_surface) > 0, ps_surface)
  alpha_surface <- alpha_data[
    match(surface_samples, alpha_data$Sample_id),
    ,
    drop = FALSE
  ]
  alpha_surface$Ecosystem <- droplevels(factor(alpha_surface$Ecosystem))
  alpha_surface$Region <- droplevels(factor(alpha_surface$Region))
  write.csv(
    alpha_surface,
    file.path(current_output_directory, "surface_station_representatives.csv"),
    row.names = FALSE
  )

  # Separate models preserve the original Table S3 questions. A combined model
  # should only be used after confirming that Habitat and Region are not
  # strongly confounded.
  surface_models <- list(
    Chao1_Habitat = lm(Chao1 ~ Ecosystem, data = alpha_surface),
    Shannon_Habitat = lm(Shannon ~ Ecosystem, data = alpha_surface),
    Chao1_Region = lm(Chao1 ~ Region, data = alpha_surface),
    Shannon_Region = lm(Shannon ~ Region, data = alpha_surface)
  )
  for (model_name in names(surface_models)) {
    capture.output(
      summary(surface_models[[model_name]]),
      anova(surface_models[[model_name]]),
      file = file.path(
        current_output_directory,
        paste0("surface_", model_name, "_lm.txt")
      )
    )
  }

  habitat_region_table <- with(
    alpha_surface,
    table(Ecosystem, Region, useNA = "ifany")
  )
  capture.output(
    habitat_region_table,
    file = file.path(
      current_output_directory,
      "surface_Habitat_by_Region_table.txt"
    )
  )

  surface_weighted <- calculate_unifrac(ps_surface)

  # Habitat and Region are tested separately to match the original table and
  # avoid claiming mutually adjusted effects if the spatial design is confounded.
  dbrda_surface <- list(
    weighted_Habitat = dbrda_table(
      surface_weighted ~ Ecosystem,
      data = surface_metadata,
      permutations = permutation_number
    ),
    weighted_Region = dbrda_table(
      surface_weighted ~ Region,
      data = surface_metadata,
      permutations = permutation_number
    )
  )
  for (result_name in names(dbrda_surface)) {
    write.csv(
      as.data.frame(dbrda_surface[[result_name]]),
      file.path(
        current_output_directory,
        paste0("surface_dbRDA_", result_name, ".csv")
      ),
      row.names = TRUE
    )
  }

  run_permdisp(
    surface_weighted,
    surface_metadata$Ecosystem,
    "surface_weighted_Habitat",
    current_output_directory
  )
  run_permdisp(
    surface_weighted,
    surface_metadata$Region,
    "surface_weighted_Region",
    current_output_directory
  )

  # ---------------------------------------------------------------------------
  # Within-station sediment-depth analyses
  # ---------------------------------------------------------------------------

  profile_metadata <- select_one_per_station_depth(metadata)
  # Retain stations containing both original Depth classes (surface and core).
  # Multiple exact core intervals remain as repeated within-station observations.
  station_depth_counts <- tapply(
    profile_metadata$Depth,
    profile_metadata$Station,
    function(x) length(unique(x))
  )
  profile_stations <- names(station_depth_counts[station_depth_counts >= 2L])
  profile_metadata <- profile_metadata[
    profile_metadata$Station %in% profile_stations,
    ,
    drop = FALSE
  ]
  profile_metadata$Station <- droplevels(factor(profile_metadata$Station))
  profile_samples <- profile_metadata$Sample_id
  ps_profile <- prune_samples(profile_samples, ps_rarefied)
  ps_profile <- prune_taxa(taxa_sums(ps_profile) > 0, ps_profile)
  alpha_profile <- alpha_data[
    match(profile_samples, alpha_data$Sample_id),
    ,
    drop = FALSE
  ]
  alpha_profile$Station <- droplevels(factor(alpha_profile$Station))
  alpha_profile$Depth <- factor(
    alpha_profile$Depth,
    levels = c("surface", "core")
  )
  profile_metadata$Depth <- factor(
    profile_metadata$Depth,
    levels = c("surface", "core")
  )
  write.csv(
    alpha_profile,
    file.path(current_output_directory, "depth_profile_samples.csv"),
    row.names = FALSE
  )

  depth_shannon_model <- lmer(
    Shannon ~ Depth + (1 | Station),
    data = alpha_profile,
    REML = TRUE
  )
  depth_chao1_model <- lmer(
    Chao1 ~ Depth + (1 | Station),
    data = alpha_profile,
    REML = TRUE
  )
  write_model_output(
    depth_shannon_model,
    file.path(current_output_directory, "depth_Shannon_mixed_model.txt")
  )
  write_model_output(
    depth_chao1_model,
    file.path(current_output_directory, "depth_Chao1_mixed_model.txt")
  )

  profile_weighted <- calculate_unifrac(ps_profile)
  depth_permutations <- permute::how(nperm = permutation_number)
  permute::setBlocks(depth_permutations) <- profile_metadata$Station

  depth_dbrda_weighted <- dbrda_table(
    profile_weighted ~ Depth + Condition(Station),
    data = profile_metadata,
    permutations = depth_permutations
  )
  write.csv(
    as.data.frame(depth_dbrda_weighted),
    file.path(
      current_output_directory,
      "depth_dbRDA_weighted_UniFrac.csv"
    ),
    row.names = TRUE
  )
  run_permdisp(
    profile_weighted,
    profile_metadata$Depth,
    "depth_weighted_surface_vs_core",
    current_output_directory,
    blocks = profile_metadata$Station
  )

  # ---------------------------------------------------------------------------
  # PCoA panels matched to the inferential datasets
  # ---------------------------------------------------------------------------

  surface_weighted_pcoa <- make_pcoa_table(
    surface_weighted,
    surface_metadata,
    "surface_weighted_UniFrac"
  )
  profile_weighted_pcoa <- make_pcoa_table(
    profile_weighted,
    profile_metadata,
    "depth_weighted_UniFrac"
  )

  write.csv(
    surface_weighted_pcoa,
    file.path(current_output_directory, "PCoA_surface_weighted_scores.csv"),
    row.names = FALSE
  )
  write.csv(
    profile_weighted_pcoa,
    file.path(current_output_directory, "PCoA_depth_weighted_scores.csv"),
    row.names = FALSE
  )

  summary_lines <- c(
    paste("Rarefaction depth:", rarefaction_depth, "reads/sample"),
    paste("Samples before rarefaction:", nsamples(ps_original)),
    paste("Samples retained:", nsamples(ps_rarefied)),
    paste("ASVs retained:", ntaxa(ps_rarefied)),
    paste("Surface station representatives:", nrow(surface_metadata)),
    paste("Depth-profile stations:", nlevels(profile_metadata$Station)),
    paste("Depth-profile samples:", nrow(profile_metadata)),
    paste("dbRDA permutations requested:", permutation_number),
    "Habitat and Region analyses used one uppermost sample per Station.",
    "Depth was tested as the original surface-versus-core classification.",
    "Depth alpha-diversity models included Station as a random intercept.",
    "Surface-versus-core dbRDA permutations were restricted within Station.",
    "PCoA axes were used for visualization only.",
    "Shannon and Chao1 were calculated from the rarefied ASV table."
  )
  writeLines(
    summary_lines,
    file.path(current_output_directory, "analysis_summary.txt")
  )
}

# -----------------------------------------------------------------------------
# 5. Run the 6,000-read analysis
# -----------------------------------------------------------------------------

run_one_rarefaction_depth(
  main_rarefaction_depth,
  paste0("rarefaction_", main_rarefaction_depth, "_main")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_root, "sessionInfo.txt")
)

message("Analysis completed. Results: ", output_root)
quit(save = "no", status = 0L)
