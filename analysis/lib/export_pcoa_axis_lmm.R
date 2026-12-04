# Sensitivity analyses for beta diversity beyond the station-restricted
# PERMANOVA: (1) mixed models on the leading PCoA axes with a Station random
# intercept, and (2) PERMDISP-style tests of multivariate dispersion.
#
# Neither function replaces the station-restricted PERMANOVA in 11_analyze_
# microcosms.R; both are reported as sensitivity checks because PERMANOVA does not
# fit random effects and a PERMANOVA result can reflect dispersion rather than a
# shift in centroids.

# Mixed models on PCoA axes 1..n_axes with Station as a random intercept.
# Nakagawa R2 computed directly from the fitted variance components. performance::r2
# returns NA conditional R2 when a variance component is estimated very close to zero,
# which happens for the smaller PCoA axes.
nakagawa_r2 <- function(fit) {
  vc <- as.data.frame(lme4::VarCorr(fit))
  var_rand <- sum(vc$vcov[vc$grp != "Residual"])
  var_res <- sum(vc$vcov[vc$grp == "Residual"])
  var_fix <- stats::var(stats::predict(fit, re.form = NA))
  total <- var_fix + var_rand + var_res
  c(marginal = var_fix / total, conditional = (var_fix + var_rand) / total)
}

export_pcoa_axis_lmm <- function(d, md, ad, metric, n_axes = 3L) {
  ord <- uncorrected_pcoa(d)
  explained <- ord$explained
  coordinates <- ord$coordinates
  stopifnot(nrow(coordinates) >= n_axes)
  scores <- data.frame(Sample_id = rownames(coordinates),
                       coordinates[, seq_len(n_axes), drop = FALSE],
                       check.names = FALSE)
  names(scores)[-1] <- paste0("PCoA", seq_len(n_axes))
  dat <- merge(ad, scores, by = "Sample_id", sort = FALSE)
  stopifnot(nrow(dat) == nrow(ad))
  specifications <- c(Treatments_only =
    "Substrate + Nutrient_amendment + Pressure_status")

  term_rows <- list()
  coef_rows <- list()
  for (spec in names(specifications)) for (ax in seq_len(n_axes)) {
    response <- paste0("PCoA", ax)
    form <- as.formula(paste(response, "~", specifications[[spec]], "+ (1 | Station)"))
    fit <- lmerTest::lmer(form, data = dat, REML = TRUE)
    vc <- as.data.frame(lme4::VarCorr(fit))
    station_var <- sum(vc$vcov[vc$grp == "Station"])
    residual_var <- sum(vc$vcov[vc$grp == "Residual"])

    tab <- as.data.frame(anova(fit, type = 3, ddf = "Satterthwaite"))
    ss_resid <- sum(residuals(fit)^2)
    r2 <- nakagawa_r2(fit)
    marginal_r2 <- unname(r2[["marginal"]])
    conditional_r2 <- unname(r2[["conditional"]])
    tab$Term <- rownames(tab)
    tab$Metric <- metric
    tab$Specification <- spec
    tab$Axis <- response
    tab$Axis_explained_percent <- explained[ax]
    tab$Partial_R2 <- tab[["Sum Sq"]] / (tab[["Sum Sq"]] + ss_resid)
    tab$Marginal_R2 <- marginal_r2
    tab$Conditional_R2 <- conditional_r2
    tab$Station_variance_share <- station_var / (station_var + residual_var)
    tab$Singular <- lme4::isSingular(fit)
    names(tab) <- c("SumSq", "MeanSq", "NumDF", "DenDF", "F_value", "p_raw",
                    "Term", "Metric", "Specification", "Axis",
                    "Axis_explained_percent", "Partial_R2", "Marginal_R2",
                    "Conditional_R2", "Station_variance_share", "Singular")
    term_rows[[length(term_rows) + 1L]] <- tab

    co <- as.data.frame(summary(fit)$coefficients)
    names(co) <- c("Estimate", "Std_error", "df", "t_value", "p_raw")
    co$Contrast <- rownames(co)
    co$Metric <- metric
    co$Specification <- spec
    co$Axis <- response
    co$Axis_explained_percent <- explained[ax]
    coef_rows[[length(coef_rows) + 1L]] <- co
  }

  term_table <- do.call(rbind, term_rows)
  # Multiplicity across the three axes within each metric, model and term.
  # Multiplicity across every axis-by-term test reported for a given metric and
  # model, i.e. the nine tests (three axes x three terms) shown in the table.
  term_table$p_bh <- ave(term_table$p_raw, term_table$Metric,
                         term_table$Specification,
                         FUN = function(p) p.adjust(p, method = "BH"))
  term_table <- term_table[, c("Metric", "Specification", "Axis",
                               "Axis_explained_percent", "Term",
                               "NumDF", "DenDF", "F_value", "p_raw", "p_bh",
                               "SumSq", "MeanSq", "Partial_R2", "Marginal_R2",
                               "Conditional_R2", "Station_variance_share", "Singular")]
  coef_table <- do.call(rbind, coef_rows)
  coef_table <- coef_table[, c("Metric", "Specification", "Axis",
                               "Axis_explained_percent", "Contrast", "Estimate",
                               "Std_error", "df", "t_value", "p_raw")]
  list(terms = term_table, coefficients = coef_table,
       explained = data.frame(Axis = paste0("PCoA", seq_along(explained)),
                              Explained_percent = explained))
}

# PERMDISP-style dispersion tests for each experimental grouping factor.
# The RNG state is saved and restored so that seeding these permutations cannot
# shift the stream used by the station-restricted PERMANOVA permutations.
export_dispersion <- function(d, md, metric, nperm = 9999L, seed = 999L) {
  groups <- c(Substrate = "Substrate",
              Nutrient_amendment = "Nutrient_amendment",
              Pressure_status = "Pressure_status")
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  test_rows <- list()
  dist_rows <- list()
  for (column in groups) {
    group <- factor(md[[column]])
    bd <- vegan::betadisper(d, group = group)
    set.seed(seed)
    pt <- vegan::permutest(bd, permutations = nperm)
    tab <- as.data.frame(pt$tab)
    test_rows[[length(test_rows) + 1L]] <- data.frame(
      Metric = metric, Group_variable = column,
      Df = tab$Df[1], F_value = tab$`F`[1],
      p_raw = tab$`Pr(>F)`[1], Permutations = nperm)
    means <- data.frame(Metric = metric, Group_variable = column,
                        Level = names(tapply(bd$distances, group, mean)),
                        Mean_distance = as.numeric(tapply(bd$distances, group, mean)),
                        N = as.integer(table(group)))
    dist_rows[[length(dist_rows) + 1L]] <- means
  }
  list(tests = do.call(rbind, test_rows), distances = do.call(rbind, dist_rows))
}
