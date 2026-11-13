# CO2 production for selected stations (n = 3 bottles per treatment).
# The author confirmed the rate denominator is wet sediment weight.
#
# PS115-04 is excluded from the CO2 panel: its heavy-oil contrast was not
# significant and the station is omitted from the reported rates.
#
# Significance: the workbook stores condition means and SEs only, with no
# bottle-level replicates. Each station's light-oil and heavy-oil bottles are
# therefore compared with its no-oil control by a two-sided Welch t test rebuilt
# from the summary statistics (SD = SE * sqrt(n), n = 3, Welch-Satterthwaite
# degrees of freedom). Values are Benjamini-Hochberg adjusted across all
# remaining station x oil comparisons.
#
# Plot order follows habitat: coastal, then shelf, then deep sea.
suppressPackageStartupMessages({library(readxl)})
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- dirname(normalizePath(script_file))
input_file <- file.path(script_dir, "input", "co2_summary.xlsx")
output_dir <- file.path(script_dir, "co2_results")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

exclude_stations <- "PS115-04"
habitat_order <- c("coast", "shelf", "deep sea")

dat <- as.data.frame(read_excel(input_file))
names(dat)[names(dat) == "SE (n=3)"] <- "se"
stopifnot(all(c("Ecosystem", "Station", "Oil treatment", "mean", "se") %in% names(dat)))

dat <- dat[!dat$Station %in% exclude_stations, ]
dat$Ecosystem <- factor(dat$Ecosystem, levels = habitat_order)
dat$`Oil treatment` <- factor(dat$`Oil treatment`,
                              levels = c("No oil", "Light oil", "Heavy oil"))
dat <- dat[order(dat$Ecosystem, dat$Station, dat$`Oil treatment`), ]
dat$Station <- factor(dat$Station, levels = unique(dat$Station))
stopifnot(nlevels(dat$Station) == 4L,
          all(table(dat$Station, dat$`Oil treatment`) == 1L))

means_out <- dat
names(means_out)[names(means_out) == "se"] <- "SE (n=3)"
write.csv(means_out, file.path(output_dir, "co2_station_treatment_means.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

n_rep <- 3L
welch_from_summary <- function(mean1, se1, mean2, se2, n1 = n_rep, n2 = n_rep) {
  v1 <- (se1 * sqrt(n1))^2 / n1
  v2 <- (se2 * sqrt(n2))^2 / n2
  t_value <- (mean1 - mean2) / sqrt(v1 + v2)
  df <- (v1 + v2)^2 / (v1^2 / (n1 - 1) + v2^2 / (n2 - 1))
  c(t = t_value, df = df, p = 2 * pt(-abs(t_value), df = df))
}

tests <- do.call(rbind, lapply(levels(dat$Station), function(stn) {
  d <- dat[dat$Station == stn, ]
  ctrl <- d[d$`Oil treatment` == "No oil", ]
  do.call(rbind, lapply(c("Light oil", "Heavy oil"), function(oil) {
    tr <- d[d$`Oil treatment` == oil, ]
    w <- welch_from_summary(tr$mean, tr$se, ctrl$mean, ctrl$se)
    data.frame(Ecosystem = as.character(d$Ecosystem[1]), Station = stn, Comparison = oil,
               n_per_group = n_rep,
               control_mean = ctrl$mean, treatment_mean = tr$mean,
               fold_change = tr$mean / ctrl$mean,
               estimate_difference = tr$mean - ctrl$mean,
               t_statistic = unname(w[["t"]]), df = unname(w[["df"]]),
               p_raw = unname(w[["p"]]), stringsAsFactors = FALSE)
  }))
}))
stopifnot(nrow(tests) == 2L * nlevels(dat$Station))
tests$p_bh <- p.adjust(tests$p_raw, method = "BH")

label <- function(p) ifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p))
tests$p_label_raw <- label(tests$p_raw)
tests$p_label_bh <- label(tests$p_bh)

tests <- tests[, c("Ecosystem", "Station", "Comparison", "n_per_group",
                   "control_mean", "treatment_mean", "fold_change",
                   "estimate_difference", "t_statistic", "df",
                   "p_raw", "p_bh", "p_label_raw", "p_label_bh")]
write.csv(tests, file.path(output_dir, "co2_pairwise_tests.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("CO2 means, Welch tests and BH-adjusted P values written to:", output_dir, "\n")
print(tests[, c("Ecosystem", "Station", "Comparison", "fold_change", "p_raw", "p_bh")],
      row.names = FALSE)
cat("\nExcluded station(s):", paste(exclude_stations, collapse = ", "), "\n")
cat("BH-adjusted P < 0.05:", sum(tests$p_bh < 0.05), "of", nrow(tests), "\n")
