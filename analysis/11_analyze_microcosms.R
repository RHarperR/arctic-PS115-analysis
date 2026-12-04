# primary microcosm analysis using the 11 sampling stations as source groups.
# Source identifiers are mapped to station before model fitting.
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(permute)
  library(lme4)
  library(lmerTest)
  library(ape)
})
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- dirname(normalizePath(script_file))
source(file.path(script_dir, "lib", "distance_ordination.R"))
source(file.path(script_dir, "lib", "export_pcoa_axis_lmm.R"))
output_dir <- file.path(script_dir, "microcosm_results")
ps_all <- readRDS(file.path(output_dir, "initial_incubation_rarefied_phyloseq.rds"))
set.seed(999)

station_map <- c(
  `6752` = "PS115-04", `6769` = "PS115-05",
  `6841` = "PS115-09", `6849` = "PS115-09",
  `6893` = "PS115-17", `6918` = "PS115-19",
  `6944` = "PS115-26", `7008` = "PS115-47",
  `7036` = "PS115-48", `7043` = "PS115-50",
  `7088` = "PS115-51", `7136` = "PS115-C11"
)

analyse <- function(ps, label) {
  md <- as(sample_data(ps), "data.frame")
  md$Sample_id <- rownames(md)
  md$Station <- factor(unname(station_map[as.character(md$Source_sediment)]))
  md$Substrate <- factor(md$Substrate,
                         levels = c("control", "light_oil", "heavy_oil"))
  md$Nutrient_amendment <- factor(
    ifelse(md$Nutrition == "None", "unamended", "amended"),
    levels = c("unamended", "amended"))
  md$Pressure_status <- factor(
    ifelse(md$OverPressure == "withoutPressure", "ambient", "pressurized"),
    levels = c("ambient", "pressurized"))
  stopifnot(!anyNA(md[, c("Station", "Substrate", "Nutrient_amendment",
                          "Pressure_status")]))
  counts <- as.data.frame(table(md$Station, md$Source_sediment))
  names(counts) <- c("Station", "Source_sediment", "n_bottles")
  counts <- counts[counts$n_bottles > 0, , drop = FALSE]
  write.csv(counts, file.path(output_dir, paste0(label, "_station_source_map.csv")),
            row.names = FALSE)

  alpha <- estimate_richness(ps, measures = c("Shannon", "Chao1"))
  alpha$Sample_id <- rownames(alpha)
  ad <- merge(md, alpha, by = "Sample_id", sort = FALSE)
  write.csv(ad, file.path(output_dir, paste0(label, "_alpha_data.csv")), row.names=FALSE)
  for (response in c("Shannon", "Chao1")) {
    alpha_specs <- c(station_random_intercept =
      "Substrate + Nutrient_amendment + Pressure_status + (1 | Station)")
    for (stem in names(alpha_specs)) {
      form <- as.formula(paste0(response, " ~ ", alpha_specs[[stem]]))
      fit <- lmer(form, data = ad, REML = TRUE)
      capture.output(
        cat("Station random intercept; 11 station groups.\n"),
        cat("Formula:", deparse(form), "\n"),
        print(summary(fit)),
        cat("\nType III fixed-effect tests:\n"),
        print(anova(fit, type = 3, ddf = "Satterthwaite")),
        cat("\nSingular fit:", isSingular(fit), "\n"),
        file = file.path(output_dir, paste0(label, "_", response, "_", stem, ".txt")))
    }
  }

  design <- model.matrix(
    ~ Station + Substrate + Nutrient_amendment + Pressure_status, data = md)
  stopifnot(qr(design)$rank == ncol(design))
  permutation_scheme <- permute::how(nperm = 9999L)
  permute::setBlocks(permutation_scheme) <- md$Station
  lmm <- list()
  dispersion <- list()
  for (metric in "weighted_UniFrac") {
    d <- phyloseq::UniFrac(ps, weighted = TRUE, normalized = TRUE,
                          parallel = FALSE)
    d <- as.dist(as.matrix(d)[md$Sample_id, md$Sample_id])
    fit <- permanova_table(
      d ~ Substrate + Nutrient_amendment + Pressure_status + Station,
      data = md, permutations = permutation_scheme, by = "margin")
    tab <- as.data.frame(fit)
    tab$Term <- rownames(tab)
    tab <- tab[, c("Term", "Df", "SumOfSqs", "R2", "F", "Pr(>F)")]
    tab$`Pr(>F)`[tab$Term == "Station"] <- NA
    # Unbiased effect size (omega squared) and the permutation effort, so that
    # degrees of freedom, R2, omega2 and the permutation scheme are reported
    # together with the P value.
    ms_resid <- tab$SumOfSqs[tab$Term == "Residual"] /
      tab$Df[tab$Term == "Residual"]
    ss_total <- tab$SumOfSqs[tab$Term == "Total"]
    tab$Omega2 <- (tab$SumOfSqs - tab$Df * ms_resid) / (ss_total + ms_resid)
    tab$Omega2[tab$Term %in% c("Residual", "Total")] <- NA
    tab$Permutations_requested <- 9999L
    tab <- tab[, c("Term", "Df", "SumOfSqs", "R2", "Omega2", "F",
                   "Permutations_requested", "Pr(>F)")]
    write.csv(tab, file.path(output_dir, paste0(label, "_PERMANOVA_", metric,
                                                  "_station_adjusted.csv")),
              row.names = FALSE)
    # Sensitivity analyses: leading PCoA axes with a Station random intercept,
    # and PERMDISP-style dispersion tests. PERMANOVA conditions on Station, and
    # a PERMANOVA result can reflect dispersion rather than centroid shifts.
    lmm[[metric]] <- export_pcoa_axis_lmm(d, md, ad, metric, n_axes = 3L)
    dispersion[[metric]] <- export_dispersion(d, md, metric)
  }
  axis_terms <- do.call(rbind, lapply(lmm, `[[`, "terms"))
  axis_coefs <- do.call(rbind, lapply(lmm, `[[`, "coefficients"))
  write.csv(axis_terms, file.path(output_dir, paste0(label, "_PCoA_axis_LMM.csv")),
            row.names = FALSE)
  write.csv(axis_coefs, file.path(output_dir,
                                  paste0(label, "_PCoA_axis_LMM_coefficients.csv")),
            row.names = FALSE)
  disp_tests <- do.call(rbind, lapply(dispersion, `[[`, "tests"))
  disp_dist <- do.call(rbind, lapply(dispersion, `[[`, "distances"))
  write.csv(disp_tests, file.path(output_dir, paste0(label, "_betadisper_tests.csv")),
            row.names = FALSE)
  write.csv(disp_dist, file.path(output_dir, paste0(label, "_betadisper_distances.csv")),
            row.names = FALSE)
}

analyse(ps_all, "all_sources")
source(file.path(script_dir, "lib", "export_alpha_comparison.R"))
export_alpha_comparison(read.csv(file.path(output_dir, "all_sources_alpha_data.csv")), output_dir)
message("Primary station-level results written to: ", output_dir)

quit(save="no", status=0L)
