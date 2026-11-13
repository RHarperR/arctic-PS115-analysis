# Rebuild node statistics from selected ASVs, taxonomy and original counts.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
a <- dirname(dirname(normalizePath(script)))
source(file.path(a, "lib", "read_microcosm_input.R"))
input <- read_microcosm_input(file.path(a, "input"))
focal <- read.csv(file.path(a, "oil_response", "focal_intersection.csv"), check.names=FALSE)
tax <- read.delim(file.path(a, "input", "01_taxonomy_formated.tsv"),
                  check.names=FALSE, stringsAsFactors=FALSE)
raw <- input$counts
md <- input$metadata
stopifnot(!anyDuplicated(focal$ASV), !anyDuplicated(tax$OTUID),
          all(focal$ASV %in% rownames(raw)), all(focal$ASV %in% tax$OTUID),
          identical(colnames(raw), rownames(md)))
nodes <- focal[, c("rank", setdiff(names(focal), "rank"))]
nodes$light_hit <- nodes$light_logFC > 2.5 & nodes$light_BH < .05
nodes$heavy_hit <- nodes$heavy_logFC > 2.5 & nodes$heavy_BH < .05
nodes$Genus <- tax$Genus[match(nodes$ASV, tax$OTUID)]
for (oil in c("control", "light_oil", "heavy_oil")) {
  nodes[[paste0("detected_", oil)]] <- rowSums(raw[nodes$ASV, md$Substrate == oil, drop=FALSE] > 0)
}
nodes$detected_total <- rowSums(raw[nodes$ASV, , drop=FALSE] > 0)
out <- file.path(a, "focal_network")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
write.csv(nodes, file.path(out, "nodes.csv"), row.names=FALSE)
cat("Rebuilt", nrow(nodes), "network nodes from selection, taxonomy and counts.\n")
