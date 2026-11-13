# Exact random-intercept model via variancePartition::dream (limma-based LMM).
# Model: ~ Oil + Nutrient + Pressure + (1 | Station), all 3,254 ASVs, 143 bottles.
suppressPackageStartupMessages({
  library(edgeR)
  library(variancePartition)
  library(BiocParallel)
})

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
root <- dirname(dirname(normalizePath(script_file)))
out <- file.path(root, "analysis", "oil_response", "dream")

dir.create(out, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "analysis", "lib", "read_microcosm_input.R"))
input <- read_microcosm_input(file.path(root, "analysis", "input"))
raw <- input$counts
md <- input$metadata
stopifnot(identical(colnames(raw), rownames(md)), ncol(raw) == 143L, nrow(raw) == 3254L)

station_map <- c(`6752` = "PS115-04", `6769` = "PS115-05", `6841` = "PS115-09",
                 `6849` = "PS115-09", `6893` = "PS115-17", `6918` = "PS115-19",
                 `6944` = "PS115-26", `7008` = "PS115-47", `7036` = "PS115-48",
                 `7043` = "PS115-50", `7088` = "PS115-51", `7136` = "PS115-C11")
md$Station <- factor(unname(station_map[as.character(md$Original_Sample_id_alternative)]))
md$Oil <- factor(md$Substrate, levels = c("control", "light_oil", "heavy_oil"))
md$Nutrient <- factor(ifelse(md$Nutrition == "None", "unamended", "amended"),
                      levels = c("unamended", "amended"))
md$Pressure <- factor(ifelse(md$OverPressure == "withoutPressure", "ambient", "pressurized"),
                      levels = c("ambient", "pressurized"))
stopifnot(!anyNA(md[, c("Station", "Oil", "Nutrient", "Pressure")]))

z <- log2(raw + 1)
expr <- sweep(z, 2, colMeans(z), "-")
f <- ~ Oil + Nutrient + Pressure + (1 | Station)

L <- matrix(0, 5, 2, dimnames = list(
  c("(Intercept)", "Oillight_oil", "Oilheavy_oil", "Nutrientamended", "Pressurepressurized"),
  c("light", "heavy")))
L["Oillight_oil", "light"] <- 1
L["Oilheavy_oil", "heavy"] <- 1

bp <- SerialParam()
res <- dream(expr, f, data = md, L = L, useWeights = FALSE, BPPARAM = bp, quiet = TRUE)

coef <- res$coefficients[, c("light", "heavy"), drop = FALSE]
pval <- res$p.value[, c("light", "heavy"), drop = FALSE]
padj <- apply(pval, 2, p.adjust, method = "BH")

outdf <- data.frame(
  ASV = rownames(expr),
  light_logFC = coef[, "light"],
  heavy_logFC = coef[, "heavy"],
  light_p = pval[, "light"],
  heavy_p = pval[, "heavy"],
  light_BH = padj[, "light"],
  heavy_BH = padj[, "heavy"],
  check.names = FALSE
)
outdf$positive_0.05 <- (outdf$light_logFC > 0 & outdf$light_BH < 0.05) |
  (outdf$heavy_logFC > 0 & outdf$heavy_BH < 0.05)
outdf$positive_1e4 <- (outdf$light_logFC > 0 & outdf$light_BH < 1e-4) |
  (outdf$heavy_logFC > 0 & outdf$heavy_BH < 1e-4)
outdf <- outdf[order(pmin(outdf$light_BH, outdf$heavy_BH), na.last = TRUE), ]

rel <- sweep(raw, 2, colSums(raw), "/")
outdf$pooled_oil_mean_relative_pct <- (rowMeans(rel[, md$Oil != "control", drop = FALSE]) * 100)[outdf$ASV]

write.csv(outdf, file.path(out, "dream_all_ASVs.csv"), row.names = FALSE)
write.csv(data.frame(ASV = outdf$ASV[outdf$positive_0.05]),
          file.path(out, "any_oil_positive_union_BH0.05.csv"), row.names = FALSE)
write.csv(data.frame(ASV = outdf$ASV[outdf$positive_1e4]),
          file.path(out, "any_oil_positive_union_BH1e-4.csv"), row.names = FALSE)

cand <- outdf[outdf$positive_0.05, ]
cand <- cand[order(-cand$pooled_oil_mean_relative_pct), ]
cand$rank <- seq_len(nrow(cand))
write.csv(cand, file.path(out, "union_BH0.05_ranked_by_oil_abundance.csv"), row.names = FALSE)

writeLines(c(
  "variancePartition::dream linear mixed model with random intercept for Station",
  paste("Samples:", ncol(raw), "| Stations:", nlevels(md$Station), "| ASVs:", nrow(raw)),
  "Model: ~ Oil + Nutrient + Pressure + (1 | Station)",
  "Expression: CLR log2(count + 1), geometric mean across all ASVs; useWeights = FALSE.",
  "No expression filter: all 3,254 ASVs tested.",
  "Positive hit: BH-adjusted P < 0.05 and logFC > 0, each contrast separately.",
  paste("Light positive hits (BH<0.05):",
        sum(outdf$light_logFC > 0 & outdf$light_BH < 0.05)),
  paste("Heavy positive hits (BH<0.05):",
        sum(outdf$heavy_logFC > 0 & outdf$heavy_BH < 0.05)),
  paste("Any-oil union (BH<0.05):", sum(outdf$positive_0.05)),
  paste("Any-oil union (BH<1e-4):", sum(outdf$positive_1e4))
), file.path(out, "analysis_summary.txt"))

capture.output(sessionInfo(), file = file.path(out, "session_info.txt"))
cat("dream: light", sum(outdf$light_logFC > 0 & outdf$light_BH < 0.05),
    "heavy", sum(outdf$heavy_logFC > 0 & outdf$heavy_BH < 0.05),
    "union", sum(outdf$positive_0.05),
    "| BH<1e-4 union", sum(outdf$positive_1e4), "\n")
