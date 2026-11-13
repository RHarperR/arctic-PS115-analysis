# Export weighted UniFrac coordinates and eigenvalue diagnostics for Figure 3.
suppressPackageStartupMessages(library(phyloseq))
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
a <- dirname(normalizePath(script_file))
source(file.path(a,"lib","distance_ordination.R"))
ps <- readRDS(file.path(a,"microcosm_results","initial_incubation_rarefied_phyloseq.rds"))
out <- file.path(a,"microcosm_results","ordination")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- phyloseq::UniFrac(ps,weighted=TRUE,normalized=TRUE,parallel=FALSE)
ord <- uncorrected_pcoa(d)
stopifnot(nrow(ord$coordinates)==143L)
scores <- data.frame(Sample_id=rownames(ord$coordinates),
                     PCoA1=ord$coordinates[,1],PCoA2=ord$coordinates[,2])
write.csv(scores,file.path(out,"weighted_UniFrac_scores.csv"),row.names=FALSE)
write.csv(data.frame(Axis=c("PCoA1","PCoA2"),Explained_percent=ord$explained[1:2]),
          file.path(out,"weighted_UniFrac_axis_variance.csv"),row.names=FALSE)
write.csv(ord$eigenvalues,file.path(out,"weighted_UniFrac_eigenvalues.csv"),row.names=FALSE)
cat("Exported Figure 3 ordination inputs.\n")
quit(save="no",status=0L)
