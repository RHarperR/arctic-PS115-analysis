# Station-fixed DESeq2 oil contrasts on original unrarefied counts.
suppressPackageStartupMessages(library(DESeq2))
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
root <- normalizePath(file.path(dirname(script_file), ".."))
source(file.path(root, "analysis", "lib", "read_fixed_size_factors.R"))
out <- file.path(root, "analysis", "oil_response", "deseq2")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "analysis", "lib", "read_microcosm_input.R"))
input <- read_microcosm_input(file.path(root, "analysis", "input"))
raw <- input$counts
md <- input$metadata
stopifnot(identical(colnames(raw), rownames(md)), ncol(raw) == 143L)
station_map <- c(`6752`="PS115-04", `6769`="PS115-05", `6841`="PS115-09",
                 `6849`="PS115-09", `6893`="PS115-17", `6918`="PS115-19",
                 `6944`="PS115-26", `7008`="PS115-47", `7036`="PS115-48",
                 `7043`="PS115-50", `7088`="PS115-51", `7136`="PS115-C11")
md$Station <- factor(unname(station_map[as.character(md$Original_Sample_id_alternative)]))
md$Oil <- factor(md$Substrate, levels = c("control", "light_oil", "heavy_oil"))
md$Nutrient <- factor(ifelse(md$Nutrition == "None", "unamended", "amended"),
                      levels = c("unamended", "amended"))
md$Pressure <- factor(ifelse(md$OverPressure == "withoutPressure", "ambient", "pressurized"),
                      levels = c("ambient", "pressurized"))
stopifnot(!anyNA(md[, c("Station", "Oil", "Nutrient", "Pressure")]))
design_formula <- ~ Station + Oil + Nutrient + Pressure
x <- model.matrix(design_formula, md)
stopifnot(qr(x)$rank == ncol(x))
dds <- DESeqDataSetFromMatrix(raw, colData = md, design = design_formula)
# Read the fixed table explicitly, independently of values stored in the input object.
fixed_factors <- read_fixed_size_factors(
  file.path(root, "analysis", "provenance", "size_factors.csv"), colnames(dds))
sizeFactors(dds) <- fixed_factors
dds <- DESeq(dds, quiet = TRUE)
stopifnot(identical(sizeFactors(dds), fixed_factors))
tabs <- list()
for (oil in c("light", "heavy")) {
  tab <- as.data.frame(results(dds, contrast = c("Oil", paste0(oil, "_oil"), "control"),
                               alpha = 0.05))
  tab$ASV <- rownames(tab)
  tab$positive_BH_hit <- !is.na(tab$padj) & tab$padj < 0.05 &
    !is.na(tab$log2FoldChange) & tab$log2FoldChange > 0
  tab <- tab[, c("ASV", setdiff(names(tab), "ASV"))]
  tab <- tab[order(tab$padj, na.last = TRUE), ]
  write.csv(tab, file.path(out, paste0(oil, "_vs_control_all_ASVs.csv")), row.names = FALSE)
  tabs[[oil]] <- tab
}
# Positive BH counts are reported in the summary only. The auxiliary screen in
# 17_select_focal_asvs.py reads padj and log2FoldChange from the *_all_ASVs.csv
# tables, so separate positive-hit tables would duplicate them.
hits <- union(tabs$light$ASV[tabs$light$positive_BH_hit],
              tabs$heavy$ASV[tabs$heavy$positive_BH_hit])
writeLines(c(
  paste("Samples:", ncol(dds)), "Stations: 11",
  paste("ASVs:", nrow(dds)),
  paste("Design:", deparse(design_formula)),
  "Station is fixed, not random. Ecosystem omitted because it is determined by Station.",
  "Nutrient: None vs any addition; Pressure: ambient vs 30/150 bar.",
  "Fixed provenance/size_factors.csv used without estimation; dispersions and coefficients refitted.",
  "Positive hits: padj < 0.05 and log2FoldChange > 0, each contrast separately.",
  paste("Light positive hits:", sum(tabs$light$positive_BH_hit)),
  paste("Heavy positive hits:", sum(tabs$heavy$positive_BH_hit)),
  paste("Any-oil positive union:", length(hits))
), file.path(out, "analysis_summary.txt"))
capture.output(sessionInfo(), file = file.path(out, "session_info.txt"))
cat("Light", sum(tabs$light$positive_BH_hit), "Heavy",
    sum(tabs$heavy$positive_BH_hit), "Union", length(hits), "\n")
